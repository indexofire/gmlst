"""Scheme download, update, loading, listing, provider detection, and metadata I/O."""

from __future__ import annotations

import contextlib
import json
import logging
import os
import shutil
from collections.abc import Iterator
from pathlib import Path
from typing import TYPE_CHECKING, Any

from gmlst.database._cache_paths import (
    _validate_scheme_identifier,
    is_scheme_blocked,
)
from gmlst.database.atomic import atomic_write_text
from gmlst.database.download import DownloadTool
from gmlst.database.schema import Scheme
from gmlst.fasta_io import utc_now_iso

if TYPE_CHECKING:
    from gmlst.database.cache import DatabaseCache

_fcntl: Any
try:
    import fcntl as _fcntl
except ImportError:  # pragma: no cover - non-POSIX platforms
    _fcntl = None

logger = logging.getLogger(__name__)


@contextlib.contextmanager
def scheme_lock(cache: DatabaseCache, name: str, provider: str) -> Iterator[None]:
    """Acquire an exclusive per-scheme advisory file lock across processes.

    Lock files live under ``<cache_root>/.locks/<provider>_<scheme>.lock``.
    Falls back to a no-op when ``fcntl`` is unavailable (non-POSIX platforms).
    """
    _validate_scheme_identifier(name, "scheme name")
    _validate_scheme_identifier(provider, "provider")
    if _fcntl is None:
        yield
        return
    locks_dir = cache.root / ".locks"
    locks_dir.mkdir(parents=True, exist_ok=True)
    lock_path = locks_dir / f"{provider}_{name}.lock"
    with lock_path.open("a+b") as lock_file:
        _fcntl.flock(lock_file.fileno(), _fcntl.LOCK_EX)
        try:
            yield
        finally:
            _fcntl.flock(lock_file.fileno(), _fcntl.LOCK_UN)


def detect_provider(
    cache: DatabaseCache, name: str, prefer_type: str | None = None
) -> str | None:
    """Guess which provider owns *name*: type match, downloads, then catalogs."""
    from gmlst.database.providers import AVAILABLE_PROVIDERS

    # "local" schemes (scheme create) participate in download/catalog
    # detection after the registered providers, so typing can resolve
    # custom schemes without an explicit provider flag.
    providers = [*AVAILABLE_PROVIDERS, "local"]

    if prefer_type is not None:
        wanted = prefer_type.strip().lower()
        wanted_types = {"cgmlst", "wgmlst"} if wanted == "cgmlst" else {wanted}
        for provider in providers:
            catalog = cache.load_catalog(provider)
            if catalog and any(
                item.get("scheme_name") == name
                and str(
                    item.get("compute_type") or item.get("scheme_type") or ""
                ).lower()
                in wanted_types
                for item in catalog
            ):
                return provider

    for provider in providers:
        if cache.is_downloaded(name, provider):
            return provider

    for provider in providers:
        catalog = cache.load_catalog(provider)
        if catalog and any(item.get("scheme_name") == name for item in catalog):
            return provider

    return None


def _lookup_catalog_extra(
    cache: DatabaseCache, provider: str, name: str, context: str
) -> dict[str, Any]:
    """Return the catalog ``extra`` dict for *name* under *provider*, or ``{}``."""
    try:
        catalog = cache.load_catalog(provider)
        if catalog:
            for entry in catalog:
                if entry.get("scheme_name") == name:
                    return entry.get("extra", {})
    except (OSError, json.JSONDecodeError) as exc:
        logger.debug("Failed to load catalog for %s: %s", context, exc)
    return {}


def ensure_scheme(
    cache: DatabaseCache,
    name: str,
    *,
    provider: str = "pubmlst",
    scheme_type: str = "mlst",
    force: bool = False,
    token: str | None = None,
    download_tool: DownloadTool = "auto",
    max_connections: int | None = None,
) -> Scheme:
    """Return a :class:`Scheme`, downloading it first if necessary."""
    scheme_dir = cache.scheme_dir(name, provider)
    if not force and cache.is_downloaded(name, provider):
        return cache.load_scheme(name, provider=provider)

    with scheme_lock(cache, name, provider):
        backup_dir: Path | None = None
        if force and scheme_dir.exists():
            # Defense in depth: even though scheme_dir() validates
            # name/provider, verify the resolved path stays inside the
            # cache root before moving the existing cache aside.
            resolved = scheme_dir.resolve()
            try:
                resolved.relative_to(cache.root.resolve())
            except ValueError as exc:
                raise ValueError(
                    f"Refusing to delete path outside cache root: {resolved}"
                ) from exc
            backup_dir = scheme_dir.with_name(
                f".{scheme_dir.name}.backup.{os.getpid()}"
            )
            if backup_dir.exists():
                shutil.rmtree(backup_dir)
            scheme_dir.rename(backup_dir)
        if force or not cache.is_downloaded(name, provider):
            try:
                cache._download(
                    name,
                    provider=provider,
                    scheme_type=scheme_type,
                    token=token,
                    download_tool=download_tool,
                    max_connections=max_connections,
                )
            except BaseException:
                if backup_dir is not None and backup_dir.exists():
                    if scheme_dir.exists():
                        shutil.rmtree(scheme_dir, ignore_errors=True)
                    backup_dir.rename(scheme_dir)
                raise
            else:
                if backup_dir is not None and backup_dir.exists():
                    shutil.rmtree(backup_dir, ignore_errors=True)
                if force:
                    cache.prune_scheme_indexes(name, provider=provider)
    return cache.load_scheme(name, provider=provider)


def update_scheme(
    cache: DatabaseCache,
    name: str,
    *,
    provider: str = "pubmlst",
    scheme_type: str = "mlst",
    token: str | None = None,
    download_tool: DownloadTool = "auto",
    max_connections: int | None = None,
) -> tuple[Scheme, bool]:
    """Update a cached scheme in place, returning ``(scheme, changed)``."""
    from gmlst.database.providers import get_provider

    with scheme_lock(cache, name, provider):
        resolved_scheme_type = scheme_type
        meta_file = cache.scheme_dir(name, provider) / ".meta.json"
        meta: dict[str, Any] = {}
        if meta_file.exists():
            try:
                loaded_meta = json.loads(meta_file.read_text())
                meta = loaded_meta if isinstance(loaded_meta, dict) else {}
                meta_scheme_type = str(meta.get("scheme_type", "")).strip().lower()
                if scheme_type == "mlst" and meta_scheme_type:
                    resolved_scheme_type = meta_scheme_type
            except (OSError, json.JSONDecodeError) as exc:
                logger.warning("Failed to read scheme metadata %s: %s", meta_file, exc)
        original_downloaded_at = str(meta.get("downloaded_at", "")) if meta else ""

        if not cache.is_downloaded(name, provider):
            cache._download(
                name,
                provider=provider,
                scheme_type=resolved_scheme_type,
                token=token,
                download_tool=download_tool,
                max_connections=max_connections,
            )
            return (cache.load_scheme(name, provider=provider), True)

        p = get_provider(provider)
        extra = _lookup_catalog_extra(cache, provider, name, context="update")

        if is_scheme_blocked(provider, name, extra):
            raise ValueError(f"Scheme '{name}' is blocked for provider '{provider}'.")

        changed = False
        updater = getattr(p, "update_scheme", None)
        if callable(updater):
            update_kwargs: dict[str, Any] = {
                "download_tool": download_tool,
                "max_connections": max_connections,
                "extra": extra,
            }
            if provider == "enterobase" and token is not None:
                update_kwargs["token"] = token
            changed = bool(
                updater(
                    name,
                    cache.scheme_dir(name, provider),
                    resolved_scheme_type,
                    **update_kwargs,
                )
            )
        else:
            cache._download(
                name,
                provider=provider,
                scheme_type=resolved_scheme_type,
                token=token,
                download_tool=download_tool,
                max_connections=max_connections,
            )
            changed = True

        cache._record_update_metadata(
            name,
            provider=provider,
            original_downloaded_at=original_downloaded_at,
        )
        return (cache.load_scheme(name, provider=provider), changed)


def download_scheme(
    cache: DatabaseCache,
    name: str,
    *,
    provider: str,
    scheme_type: str,
    token: str | None,
    download_tool: DownloadTool,
    max_connections: int | None,
) -> None:
    """Download *name* from *provider* into the cache and record metadata."""
    from gmlst.database.providers import get_provider

    p = get_provider(provider)
    extra = _lookup_catalog_extra(cache, provider, name, context="download")

    if is_scheme_blocked(provider, name, extra):
        raise ValueError(f"Scheme '{name}' is blocked for provider '{provider}'.")

    dest = cache.scheme_dir(name, provider)
    dl_kwargs: dict[str, Any] = {
        "scheme_type": scheme_type,
        "download_tool": download_tool,
        "max_connections": max_connections,
        "extra": extra,
    }
    if provider == "enterobase" and token is not None:
        dl_kwargs["token"] = token
    p.download_scheme(name, dest, **dl_kwargs)
    cache._record_download_metadata(name, provider=provider)


def load_scheme(cache: DatabaseCache, name: str, provider: str = "pubmlst") -> Scheme:
    """Load a scheme from local cache, raising FileNotFoundError if absent."""
    scheme_dir = cache.scheme_dir(name, provider)
    if not scheme_dir.exists():
        raise FileNotFoundError(
            f"Scheme '{name}' (provider: {provider}) not found in cache. "
            f"Run: gmlst scheme download -s {name}"
        )

    meta_file = scheme_dir / ".meta.json"
    loci: list[str] = []
    if meta_file.exists():
        meta = json.loads(meta_file.read_text())
        loci = meta.get("loci", [])

    # Discover allele files (.tfa from bigsdb/enterobase, .fasta from cgmlst.org)
    allele_files: dict[str, Path] = {}
    loci_set = set(loci)
    for pattern in ("*.tfa", "*.fasta"):
        for f in sorted(scheme_dir.glob(pattern)):
            if f.name.startswith("_"):
                continue
            locus = f.stem
            if locus not in allele_files:  # .tfa takes priority
                allele_files[locus] = f
                if locus not in loci_set:
                    loci.append(locus)
                    loci_set.add(locus)

    if not allele_files:
        raise FileNotFoundError(
            f"No allele files found in {scheme_dir}. "
            f"Try: gmlst scheme download -s {name} --force"
        )

    # Find profile file (prefer .txt, fallback .tsv)
    profile_file: Path | None = None
    for pattern in ("*.txt", "*.tsv"):
        candidates = list(scheme_dir.glob(pattern))
        if candidates:
            profile_file = candidates[0]
            break

    return Scheme(
        name=name,
        loci=loci,
        allele_files=allele_files,
        profile_file=profile_file,
    )


def list_cached(root: Path) -> list[dict[str, Any]]:
    """Return metadata dicts for all locally cached schemes under *root*."""
    results = []
    for provider_dir in sorted(root.iterdir()):
        if not provider_dir.is_dir() or provider_dir.name.startswith(("_", ".")):
            continue
        for scheme_dir in sorted(provider_dir.iterdir()):
            meta_file = scheme_dir / ".meta.json"
            if not meta_file.exists():
                continue
            try:
                meta = json.loads(meta_file.read_text())
            except (OSError, json.JSONDecodeError) as exc:
                logger.warning("Failed to read scheme metadata %s: %s", meta_file, exc)
                meta = {}
            results.append(
                {
                    "scheme": scheme_dir.name,
                    "provider": provider_dir.name,
                    "scheme_type": meta.get("scheme_type", "mlst"),
                    "loci": len(meta.get("loci", [])),
                    "downloaded_at": meta.get("downloaded_at", ""),
                    "updated_at": meta.get("updated_at", ""),
                }
            )
    return results


def read_scheme_metadata(
    cache: DatabaseCache, name: str, provider: str
) -> dict[str, Any]:
    """Read ``.meta.json`` for a cached scheme, returning ``{}`` on error/absence."""
    meta_file = cache.scheme_dir(name, provider) / ".meta.json"
    if not meta_file.exists():
        return {}
    try:
        data = json.loads(meta_file.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("Failed to read scheme metadata %s: %s", meta_file, exc)
        return {}
    return data if isinstance(data, dict) else {}


def write_scheme_metadata(
    cache: DatabaseCache, name: str, provider: str, metadata: dict[str, Any]
) -> None:
    """Atomically write ``.meta.json`` for a cached scheme."""
    meta_file = cache.scheme_dir(name, provider) / ".meta.json"
    atomic_write_text(meta_file, json.dumps(metadata, indent=2))


def record_download_metadata(cache: DatabaseCache, name: str, *, provider: str) -> None:
    """Stamp ``downloaded_at`` if missing on a freshly downloaded scheme."""
    metadata = cache._read_scheme_metadata(name, provider)
    if not metadata:
        return
    if not metadata.get("downloaded_at"):
        metadata["downloaded_at"] = utc_now_iso()
        cache._write_scheme_metadata(name, provider, metadata)


def record_update_metadata(
    cache: DatabaseCache,
    name: str,
    *,
    provider: str,
    original_downloaded_at: str,
) -> None:
    """Stamp ``updated_at`` while preserving the original ``downloaded_at``."""
    metadata = cache._read_scheme_metadata(name, provider)
    if not metadata:
        return
    now = utc_now_iso()
    if original_downloaded_at:
        metadata["downloaded_at"] = original_downloaded_at
    elif not metadata.get("downloaded_at"):
        metadata["downloaded_at"] = now
    metadata["updated_at"] = now
    cache._write_scheme_metadata(name, provider, metadata)
