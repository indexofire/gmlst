"""Catalog persistence, default copying, collision healing, and API refresh."""

from __future__ import annotations

import importlib.resources as pkg_resources
import json
import logging
from pathlib import Path
from typing import TYPE_CHECKING, Any

from gmlst.database._cache_naming import has_higher_priority_collision
from gmlst.database._cache_paths import _load_blocked_schemes, is_scheme_blocked
from gmlst.database.atomic import atomic_write_text
from gmlst.fasta_io import utc_now_iso

if TYPE_CHECKING:
    from gmlst.database.cache import DatabaseCache

logger = logging.getLogger(__name__)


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
            data = json.loads(catalog_file.read_text())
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
    owners = cache._get_existing_scheme_owners(exclude_provider=provider)
    if not owners:
        return
    if has_higher_priority_collision(provider, schemes, owners):
        cache.save_catalog(provider, schemes)


def load_name_history(cache: DatabaseCache, provider: str) -> dict[str, str] | None:
    """Identity -> name map from the current catalog, or None if absent.

    Catalogs written before histories existed seed it from their
    current scheme names so upgrading does not renumber anything.
    """
    path = cache._catalog_path(provider)
    if not path.exists():
        return None
    try:
        data = json.loads(path.read_text())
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
        data = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("Failed to load catalog %s: %s", path, exc)
        return None
    schemes = data.get("schemes", [])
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
