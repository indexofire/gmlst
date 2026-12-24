"""Catalog persistence, default copying, collision healing, and API refresh."""

from __future__ import annotations

import importlib.resources as pkg_resources
import json
import logging
import os
import threading
from collections import OrderedDict
from pathlib import Path
from typing import TYPE_CHECKING, Any

from gmlst.database._cache_naming import has_higher_priority_collision
from gmlst.database._cache_paths import _load_blocked_schemes, is_scheme_blocked
from gmlst.database.atomic import atomic_write_text
from gmlst.fasta_io import utc_now_iso

if TYPE_CHECKING:
    from gmlst.database.cache import DatabaseCache

logger = logging.getLogger(__name__)

_CATALOG_CACHE_MAX_ENTRIES = 64
_HEALED_CATALOG_CACHE_MAX_ENTRIES = 64
_CATALOG_CACHE_LOCK = threading.Lock()

_CatalogPayloadKey = tuple[str, int, int]
_HealedCatalogKey = tuple[str, str, int, int, tuple[tuple[str, int, int], ...]]

_CATALOG_PAYLOAD_CACHE: OrderedDict[_CatalogPayloadKey, dict[str, Any]] = OrderedDict()
_HEALED_CATALOG_CACHE: OrderedDict[_HealedCatalogKey, None] = OrderedDict()


def clear_catalog_cache() -> None:
    """Clear in-memory parsed catalog and collision-heal caches."""
    with _CATALOG_CACHE_LOCK:
        _CATALOG_PAYLOAD_CACHE.clear()
        _HEALED_CATALOG_CACHE.clear()


def _clone_json(value: Any) -> Any:
    """Return a fresh deep copy of a JSON-decoded structure."""
    if isinstance(value, dict):
        return {k: _clone_json(v) for k, v in value.items()}
    if isinstance(value, list):
        return [_clone_json(item) for item in value]
    return value


def _read_catalog_payload_cached(catalog_file: Path) -> dict[str, Any]:
    """Read and parse *catalog_file*, caching immutable dicts by stat key.

    Callers that mutate or expose returned data must copy it first via
    :func:`_clone_json`.
    """
    st = catalog_file.stat()
    key: _CatalogPayloadKey = (str(catalog_file), st.st_mtime_ns, st.st_size)
    with _CATALOG_CACHE_LOCK:
        cached = _CATALOG_PAYLOAD_CACHE.get(key)
        if cached is not None:
            _CATALOG_PAYLOAD_CACHE.move_to_end(key)
            return cached

    with catalog_file.open("r", encoding="utf-8") as fh:
        f_st = os.fstat(fh.fileno())
        raw = fh.read()
    parsed = json.loads(raw)
    if not isinstance(parsed, dict):
        raise json.JSONDecodeError("Expected catalog JSON object", raw, 0)

    path_str = str(catalog_file)
    actual_key: _CatalogPayloadKey = (
        path_str,
        f_st.st_mtime_ns,
        f_st.st_size,
    )
    with _CATALOG_CACHE_LOCK:
        stale = [
            k for k in _CATALOG_PAYLOAD_CACHE if k[0] == path_str and k != actual_key
        ]
        for k in stale:
            _CATALOG_PAYLOAD_CACHE.pop(k, None)
        _CATALOG_PAYLOAD_CACHE[actual_key] = parsed
        _CATALOG_PAYLOAD_CACHE.move_to_end(actual_key)
        while len(_CATALOG_PAYLOAD_CACHE) > _CATALOG_CACHE_MAX_ENTRIES:
            _CATALOG_PAYLOAD_CACHE.popitem(last=False)
    return parsed


def _invalidate_catalog_cache(cache_root: Path, catalog_path: Path) -> None:
    """Evict cached payload for *catalog_path* and heal state for *cache_root*."""
    root_str = str(cache_root)
    path_str = str(catalog_path)
    with _CATALOG_CACHE_LOCK:
        stale_payloads = [k for k in _CATALOG_PAYLOAD_CACHE if k[0] == path_str]
        for k in stale_payloads:
            _CATALOG_PAYLOAD_CACHE.pop(k, None)
        stale_healed = [k for k in _HEALED_CATALOG_CACHE if k[0] == root_str]
        for k in stale_healed:
            _HEALED_CATALOG_CACHE.pop(k, None)


def _catalog_heal_key(cache: DatabaseCache, provider: str) -> _HealedCatalogKey | None:
    """Return a stat fingerprint across *provider* and all sibling catalogs."""
    cat_dir = cache._catalog_dir()
    self_path = cat_dir / f"{provider}.json"
    try:
        self_st = self_path.stat()
        entries = sorted(cat_dir.glob("*.json"))
        other_stats: list[tuple[str, int, int]] = []
        for catalog_file in entries:
            if catalog_file.stem == provider:
                continue
            st = catalog_file.stat()
            other_stats.append((catalog_file.name, st.st_mtime_ns, st.st_size))
    except OSError:
        return None
    return (
        str(cache.root),
        provider,
        self_st.st_mtime_ns,
        self_st.st_size,
        tuple(other_stats),
    )


def _is_catalog_healed(key: _HealedCatalogKey) -> bool:
    with _CATALOG_CACHE_LOCK:
        if key in _HEALED_CATALOG_CACHE:
            _HEALED_CATALOG_CACHE.move_to_end(key)
            return True
    return False


def _mark_catalog_healed(key: _HealedCatalogKey | None) -> None:
    if key is None:
        return
    with _CATALOG_CACHE_LOCK:
        stale = [
            k
            for k in _HEALED_CATALOG_CACHE
            if k[0] == key[0] and k[1] == key[1] and k != key
        ]
        for k in stale:
            _HEALED_CATALOG_CACHE.pop(k, None)
        _HEALED_CATALOG_CACHE[key] = None
        _HEALED_CATALOG_CACHE.move_to_end(key)
        while len(_HEALED_CATALOG_CACHE) > _HEALED_CATALOG_CACHE_MAX_ENTRIES:
            _HEALED_CATALOG_CACHE.popitem(last=False)


def catalog_dir(root: Path) -> Path:
    """Return (and create) the catalog cache directory under *root*."""
    d = root / "_catalog"
    d.mkdir(parents=True, exist_ok=True)
    return d


def get_existing_scheme_owners(
    cache: DatabaseCache, exclude_provider: str | None = None
) -> dict[str, str]:
    """Map scheme names from all cached catalogs to their owning provider.

    When several stale catalogs hold the same name, the
    highest-priority provider (earliest in ``AVAILABLE_PROVIDERS``)
    is recorded as the owner, because yielding is only correct while
    every other owner has lower priority.
    """
    from gmlst.database.providers import AVAILABLE_PROVIDERS

    priority = {p: i for i, p in enumerate(AVAILABLE_PROVIDERS)}

    def rank(provider: str) -> int:
        return priority.get(provider, len(priority))

    owners: dict[str, str] = {}
    for catalog_file in cache._catalog_dir().glob("*.json"):
        file_provider = catalog_file.stem
        if exclude_provider and file_provider == exclude_provider:
            continue
        try:
            data = _read_catalog_payload_cached(catalog_file)
            for scheme in data.get("schemes", []):
                name = scheme.get("scheme_name", "")
                current = owners.get(name)
                if current is None or rank(file_provider) < rank(current):
                    owners[name] = file_provider
        except (OSError, json.JSONDecodeError):
            continue
    return owners


def heal_cross_provider_collisions(
    cache: DatabaseCache, provider: str, schemes: list[dict[str, Any]]
) -> None:
    """Repair catalogs written before cross-provider uniqueness existed.

    When entries of *provider* collide with a higher-priority
    provider's cached names (e.g. the historical abaumannii_1 mlst vs
    cgMLST collision), the catalog is re-saved through
    :meth:`DatabaseCache.save_catalog`, renaming only the conflicting entries.
    """
    heal_key = _catalog_heal_key(cache, provider)
    if heal_key is not None and _is_catalog_healed(heal_key):
        return
    owners = cache._get_existing_scheme_owners(exclude_provider=provider)
    if not owners:
        _mark_catalog_healed(heal_key)
        return
    if has_higher_priority_collision(provider, schemes, owners):
        cache.save_catalog(provider, schemes)
        _mark_catalog_healed(_catalog_heal_key(cache, provider))
        return
    _mark_catalog_healed(heal_key)


def load_name_history(cache: DatabaseCache, provider: str) -> dict[str, str] | None:
    """Identity -> name map from the current catalog, or None if absent.

    Catalogs written before histories existed seed it from their
    current scheme names so upgrading does not renumber anything.
    """
    path = cache._catalog_path(provider)
    if not path.exists():
        return None
    try:
        data = _read_catalog_payload_cached(path)
    except (OSError, json.JSONDecodeError):
        return None
    history = dict(data.get("name_history") or {})
    schemes = data.get("schemes", [])
    for key, scheme in zip(cache._scheme_identity_keys(schemes), schemes, strict=True):
        name = scheme.get("scheme_name")
        if name:
            history.setdefault(key, name)
    return history


def copy_default_catalog(cache: DatabaseCache, provider: str) -> bool:
    """Copy default catalog from package data to cache.

    Ensures global uniqueness by processing through save_catalog.
    Returns True if successful.
    """
    try:
        default_file = f"{provider}.json"
        pkg_path = pkg_resources.files("gmlst") / "data" / "catalogs" / default_file

        if pkg_path.is_file():
            data = json.loads(pkg_path.read_text())
            schemes = data.get("schemes", [])

            cache.save_catalog(provider, schemes)
            logger.info("Copied and processed default catalog: %s", provider)
            return True
    except (OSError, json.JSONDecodeError) as e:
        logger.warning("Failed to copy default catalog: %s", e)
    return False


def load_catalog(cache: DatabaseCache, provider: str) -> list[dict[str, Any]] | None:
    """Load cached catalog; return None if missing or corrupt.

    If no local cache exists, attempts to copy default catalog from
    package data.
    """
    path = cache._catalog_path(provider)
    if not path.exists():
        cache._copy_default_catalog(provider)

    if not path.exists():
        return None

    try:
        data = _read_catalog_payload_cached(path)
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("Failed to load catalog %s: %s", path, exc)
        return None
    raw_schemes = data.get("schemes", [])
    schemes: list[dict[str, Any]] = (
        _clone_json(raw_schemes) if isinstance(raw_schemes, list) else []
    )
    cache._heal_cross_provider_collisions(provider, schemes)
    cache._reclassify_catalog(provider, schemes)
    return schemes


def save_catalog(
    cache: DatabaseCache, provider: str, schemes: list[dict[str, Any]]
) -> None:
    """Write catalog JSON to cache with globally unique scheme names.

    Ensures scheme names are unique across all providers by checking
    existing catalogs and adjusting suffixes as needed. Blocked schemes
    are filtered out before saving.
    """
    history = cache._load_name_history(provider)
    owners = cache._get_existing_scheme_owners(exclude_provider=provider)
    schemes = cache._normalize_scheme_names(schemes, history, set(owners))

    # Rename only genuine cross-provider conflicts; every other name
    # keeps its identity (stability first).
    if owners:
        schemes = cache._resolve_cross_provider_conflicts(
            provider, schemes, owners, retired=set((history or {}).values())
        )

    # Record upstream identity -> canonical name BEFORE filtering blocked
    # schemes so retired numbers are never shifted onto sibling schemes.
    name_history = dict(history or {})
    name_history.update(
        zip(
            cache._scheme_identity_keys(schemes),
            (s["scheme_name"] for s in schemes),
            strict=True,
        )
    )

    blocked_map = _load_blocked_schemes()
    if blocked_map.get(provider):
        before = len(schemes)
        schemes = [
            s
            for s in schemes
            if not is_scheme_blocked(
                provider,
                str(s.get("scheme_name") or ""),
                s.get("extra"),
                blocked_map,
            )
        ]
        if before != len(schemes):
            logger.info(
                "Filtered %d blocked scheme(s) for '%s'",
                before - len(schemes),
                provider,
            )

    path = cache._catalog_path(provider)
    scheme_types = {s.get("scheme_type", "mlst") for s in schemes}
    scheme_type = scheme_types.pop() if len(scheme_types) == 1 else "mixed"

    payload = {
        "provider": provider,
        "scheme_type": scheme_type,
        "updated_at": utc_now_iso(),
        "count": len(schemes),
        "schemes": schemes,
        "name_history": name_history,
    }
    atomic_write_text(path, json.dumps(payload, indent=2))
    _invalidate_catalog_cache(cache.root, path)
    logger.info("Saved catalog: %s (%d schemes)", path, len(schemes))


def update_catalog(
    cache: DatabaseCache,
    provider: str,
    scheme_type: str = "mlst",
    token: str | None = None,
) -> list[dict[str, Any]]:
    """Fetch fresh catalog from provider API and cache it.

    Returns the list of scheme dicts.
    """
    from gmlst.database.providers import get_provider

    p = get_provider(provider)

    logger.info("Fetching catalog from %s (%s) ...", p.label, scheme_type)
    if provider == "enterobase" and token is not None:
        provider_obj: Any = p
        scheme_infos = provider_obj.list_schemes(scheme_type=scheme_type, token=token)
    else:
        scheme_infos = p.list_schemes(scheme_type=scheme_type)

    schemes = [
        {
            "scheme_name": s.scheme_name,
            "display_name": s.display_name,
            "organism": s.organism,
            "scheme_type": s.scheme_type,
            "compute_type": s.compute_type,
            "n_loci": s.n_loci,
            "provider": s.provider,
            "extra": s.extra,
        }
        for s in scheme_infos
    ]
    cache.save_catalog(provider, schemes)
    return schemes
