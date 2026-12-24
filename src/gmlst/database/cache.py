"""Local database cache management.

Schemes are stored under the cache root at ``<provider>/<scheme_name>/``.
Each scheme directory contains:
  - ``<locus>.tfa``   allele FASTA files
  - ``<scheme>.txt``  ST profile TSV
  - ``.meta.json``    download metadata (provider, scheme_type, loci list, …)

Catalogs are stored under ``<cache_root>/_catalog/<provider>.json``.

Cache root resolution order (first match wins):
  1. Explicit ``root`` parameter passed to :class:`DatabaseCache`
  2. ``GMLST_CACHE_DIR`` environment variable
  3. ``$XDG_DATA_HOME/gmlst`` or ``~/.local/share/gmlst`` (default, shared
     across conda/pixi/virtualenv environments — consistent with tools like
     bacmap)

Legacy caches written by older versions (``$CONDA_PREFIX/share/gmlst``,
``$VIRTUAL_ENV/.cache/gmlst``, ``~/.cache/gmlst``) are migrated into the
shared root automatically the first time the default root is resolved and it
is still empty.
"""

from __future__ import annotations

import logging
import shutil
from pathlib import Path
from typing import Any

from gmlst.database import (
    _cache_catalog,
    _cache_naming,
    _cache_sync,
)
from gmlst.database._cache_paths import (
    _SCHEME_IDENTIFIER_RE as _SCHEME_IDENTIFIER_RE,
)
from gmlst.database._cache_paths import (
    _default_data_root as _default_data_root,
)
from gmlst.database._cache_paths import (
    _dir_has_data as _dir_has_data,
)
from gmlst.database._cache_paths import (
    _legacy_cache_roots as _legacy_cache_roots,
)
from gmlst.database._cache_paths import (
    _load_blocked_schemes as _load_blocked_schemes,
)
from gmlst.database._cache_paths import (
    _merge_move as _merge_move,
)
from gmlst.database._cache_paths import (
    _migrate_legacy_cache as _migrate_legacy_cache,
)
from gmlst.database._cache_paths import (
    _resolve_cache_root as _resolve_cache_root,
)
from gmlst.database._cache_paths import (
    _validate_scheme_identifier as _validate_scheme_identifier,
)
from gmlst.database._cache_paths import (
    is_scheme_blocked as is_scheme_blocked,
)
from gmlst.database.download import DownloadTool
from gmlst.database.schema import Scheme

logger = logging.getLogger(__name__)


class DatabaseCache:
    """Manage locally cached MLST schemes from any provider.

    Parameters
    ----------
    root:
        Root cache directory.  When *None*, the cache root is resolved
        from the ``GMLST_CACHE_DIR`` environment variable with a fallback
        to the shared XDG data root (``$XDG_DATA_HOME/gmlst`` or
        ``~/.local/share/gmlst``).
    """

    def __init__(self, root: Path | None = None) -> None:
        self.root = root or _resolve_cache_root()
        self.root.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # Path helpers
    # ------------------------------------------------------------------

    def scheme_dir(self, name: str, provider: str = "pubmlst") -> Path:
        """Return the directory for a cached scheme."""
        _validate_scheme_identifier(name, "scheme name")
        _validate_scheme_identifier(provider, "provider")
        return self.root / provider / name

    def is_downloaded(self, name: str, provider: str = "pubmlst") -> bool:
        """Return True when the scheme has a ``.meta.json`` in the cache."""
        return (self.scheme_dir(name, provider) / ".meta.json").exists()

    def detect_provider(self, name: str, prefer_type: str | None = None) -> str | None:
        """Guess which provider owns *name*: type match, downloads, then catalogs."""
        return _cache_sync.detect_provider(self, name, prefer_type=prefer_type)

    def index_dir(
        self, scheme_name: str, backend: str, provider: str = "pubmlst"
    ) -> Path:
        """Return (and create) the aligner index directory for a scheme."""
        _validate_scheme_identifier(scheme_name, "scheme name")
        _validate_scheme_identifier(backend, "backend")
        _validate_scheme_identifier(provider, "provider")
        idx = self.root / "_indexes" / provider / backend / scheme_name
        idx.mkdir(parents=True, exist_ok=True)
        return idx

    def prune_scheme_indexes(self, name: str, provider: str = "pubmlst") -> list[Path]:
        """Remove all cached aligner/prefilter index directories for a scheme.

        Indexes live under ``<cache_root>/_indexes/<provider>/<backend>/<name>``.
        Returns the list of removed index directories.
        """
        _validate_scheme_identifier(name, "scheme name")
        _validate_scheme_identifier(provider, "provider")
        provider_indexes = self.root / "_indexes" / provider
        if not provider_indexes.is_dir():
            return []

        resolved_root = self.root.resolve()
        removed: list[Path] = []
        for backend_dir in sorted(provider_indexes.iterdir()):
            if not backend_dir.is_dir():
                continue
            target = backend_dir / name
            if not target.exists() and not target.is_symlink():
                continue
            resolved_target = target.resolve()
            try:
                resolved_target.relative_to(resolved_root)
            except ValueError as exc:
                raise ValueError(
                    f"Refusing to delete index path outside cache root: "
                    f"{resolved_target}"
                ) from exc
            try:
                if target.is_dir() and not target.is_symlink():
                    shutil.rmtree(target)
                else:
                    target.unlink(missing_ok=True)
                removed.append(target)
            except OSError as exc:
                logger.warning("Failed to prune index directory %s: %s", target, exc)
        return removed

    # ------------------------------------------------------------------
    # Ensure / update / load / list
    # ------------------------------------------------------------------

    def ensure_scheme(
        self,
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
        return _cache_sync.ensure_scheme(
            self,
            name,
            provider=provider,
            scheme_type=scheme_type,
            force=force,
            token=token,
            download_tool=download_tool,
            max_connections=max_connections,
        )

    def update_scheme(
        self,
        name: str,
        *,
        provider: str = "pubmlst",
        scheme_type: str = "mlst",
        token: str | None = None,
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
    ) -> tuple[Scheme, bool]:
        """Update a cached scheme in place, returning ``(scheme, changed)``."""
        return _cache_sync.update_scheme(
            self,
            name,
            provider=provider,
            scheme_type=scheme_type,
            token=token,
            download_tool=download_tool,
            max_connections=max_connections,
        )

    def load_scheme(self, name: str, provider: str = "pubmlst") -> Scheme:
        """Load a scheme from local cache, raising FileNotFoundError if absent."""
        return _cache_sync.load_scheme(self, name, provider=provider)

    def list_cached(self) -> list[dict[str, Any]]:
        """Return metadata dicts for all locally cached schemes."""
        return _cache_sync.list_cached(self.root)

    # ------------------------------------------------------------------
    # Scheme download & metadata
    # ------------------------------------------------------------------

    def _download(
        self,
        name: str,
        *,
        provider: str,
        scheme_type: str,
        token: str | None,
        download_tool: DownloadTool,
        max_connections: int | None,
    ) -> None:
        _cache_sync.download_scheme(
            self,
            name,
            provider=provider,
            scheme_type=scheme_type,
            token=token,
            download_tool=download_tool,
            max_connections=max_connections,
        )

    def get_scheme_metadata(
        self, name: str, provider: str = "pubmlst"
    ) -> dict[str, Any]:
        """Return metadata dict for a cached scheme, or empty dict."""
        return self._read_scheme_metadata(name, provider)

    def _read_scheme_metadata(self, name: str, provider: str) -> dict[str, Any]:
        return _cache_sync.read_scheme_metadata(self, name, provider)

    def write_scheme_metadata(
        self,
        name: str,
        provider: str,
        metadata: dict[str, Any],
    ) -> None:
        """Public writer for scheme ``.meta.json`` (atomic)."""
        self._write_scheme_metadata(name, provider, metadata)

    def _write_scheme_metadata(
        self,
        name: str,
        provider: str,
        metadata: dict[str, Any],
    ) -> None:
        _cache_sync.write_scheme_metadata(self, name, provider, metadata)

    def _record_download_metadata(self, name: str, *, provider: str) -> None:
        _cache_sync.record_download_metadata(self, name, provider=provider)

    def _record_update_metadata(
        self,
        name: str,
        *,
        provider: str,
        original_downloaded_at: str,
    ) -> None:
        _cache_sync.record_update_metadata(
            self,
            name,
            provider=provider,
            original_downloaded_at=original_downloaded_at,
        )

    # ------------------------------------------------------------------
    # Catalog (scheme list) caching
    # ------------------------------------------------------------------

    def _catalog_dir(self) -> Path:
        """Return the catalog cache directory."""
        return _cache_catalog.catalog_dir(self.root)

    def local_catalog_path(self) -> Path:
        """Return the on-disk path of the ``local`` provider catalog."""
        return self._catalog_path("local")

    def _catalog_path(self, provider: str) -> Path:
        """Path to cached catalog JSON for a provider."""
        _validate_scheme_identifier(provider, "provider")
        return self._catalog_dir() / f"{provider}.json"

    def has_catalog(self, provider: str) -> bool:
        """Check if a cached catalog exists."""
        return self._catalog_path(provider).exists()

    def _get_existing_scheme_owners(
        self, exclude_provider: str | None = None
    ) -> dict[str, str]:
        return _cache_catalog.get_existing_scheme_owners(
            self, exclude_provider=exclude_provider
        )

    def _resolve_cross_provider_conflicts(
        self,
        provider: str,
        schemes: list[dict[str, Any]],
        owners: dict[str, str],
        retired: set[str] | None = None,
    ) -> list[dict[str, Any]]:
        return _cache_naming.resolve_cross_provider_conflicts(
            provider, schemes, owners, retired=retired
        )

    def _heal_cross_provider_collisions(
        self, provider: str, schemes: list[dict[str, Any]]
    ) -> None:
        _cache_catalog.heal_cross_provider_collisions(self, provider, schemes)

    def load_catalog(self, provider: str) -> list[dict[str, Any]] | None:
        """Load cached catalog; return None if missing or corrupt."""
        return _cache_catalog.load_catalog(self, provider)

    @staticmethod
    def _reclassify_catalog(provider: str, schemes: list[dict[str, Any]]) -> None:
        _cache_naming.reclassify_catalog(provider, schemes)

    @staticmethod
    def _scheme_identity_keys(schemes: list[dict[str, Any]]) -> list[str]:
        return _cache_naming.scheme_identity_keys(schemes)

    def _load_name_history(self, provider: str) -> dict[str, str] | None:
        return _cache_catalog.load_name_history(self, provider)

    @staticmethod
    def _next_free_name(base: str, taken: set[str]) -> str:
        return _cache_naming.next_free_name(base, taken)

    def _normalize_scheme_names(
        self,
        schemes: list[dict[str, Any]],
        history: dict[str, str] | None = None,
        reserved: set[str] | None = None,
    ) -> list[dict[str, Any]]:
        return _cache_naming.normalize_scheme_names(
            schemes, history=history, reserved=reserved
        )

    def _copy_default_catalog(self, provider: str) -> bool:
        return _cache_catalog.copy_default_catalog(self, provider)

    def save_catalog(self, provider: str, schemes: list[dict[str, Any]]) -> None:
        """Write catalog JSON to cache with globally unique scheme names."""
        _cache_catalog.save_catalog(self, provider, schemes)

    def update_catalog(
        self, provider: str, scheme_type: str = "mlst", token: str | None = None
    ) -> list[dict[str, Any]]:
        """Fetch fresh catalog from provider API and cache it."""
        return _cache_catalog.update_catalog(
            self, provider, scheme_type=scheme_type, token=token
        )
