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

import contextlib
import json
import logging
import os
import re
import shutil
from collections import defaultdict
from pathlib import Path
from typing import Any

from gmlst.database.atomic import atomic_write_text
from gmlst.database.download import DownloadTool
from gmlst.database.schema import Scheme
from gmlst.fasta_io import utc_now_iso

logger = logging.getLogger(__name__)


def _load_blocked_schemes() -> dict[str, set[str]]:
    """Load blocked scheme names per provider from data/blocked_schemes.json."""
    try:
        import importlib.resources as pkg_resources

        blocked_path = Path(
            str(pkg_resources.files("gmlst") / "data" / "blocked_schemes.json")
        )
        if blocked_path.is_file():
            with blocked_path.open() as f:
                data = json.load(f)
                return {
                    k: set(v)
                    for k, v in data.items()
                    if not k.startswith("_") and isinstance(v, list)
                }
    except (OSError, json.JSONDecodeError):
        # blocked_schemes.json is optional; treat missing/corrupt as empty
        pass
    return {}


def is_scheme_blocked(
    provider: str,
    scheme_name: str,
    extra: dict[str, Any] | None = None,
    blocked: dict[str, set[str]] | None = None,
) -> bool:
    """Return True when *scheme_name* or its upstream identity is blocked."""
    provider_blocked = (
        blocked if blocked is not None else _load_blocked_schemes()
    ).get(provider, set())
    if not provider_blocked:
        return False
    if scheme_name and scheme_name in provider_blocked:
        return True
    meta = extra or {}
    directory = str(meta.get("directory") or "")
    if directory and directory in provider_blocked:
        return True
    scheme_url = str(meta.get("scheme_url") or "")
    return bool(scheme_url and scheme_url in provider_blocked)


def _default_data_root() -> Path:
    """Return the shared XDG data root: ``$XDG_DATA_HOME/gmlst``.

    Falls back to ``~/.local/share/gmlst`` when ``XDG_DATA_HOME`` is unset,
    matching the XDG Base Directory specification and tools like bacmap.
    """
    xdg = os.environ.get("XDG_DATA_HOME")
    if xdg:
        return Path(xdg) / "gmlst"
    return Path.home() / ".local" / "share" / "gmlst"


def _legacy_cache_roots() -> list[Path]:
    """Return env-local cache roots used by gmlst <= 0.5.4, priority order.

    ``$CONDA_PREFIX/share/gmlst`` first (the most recently used location,
    including pixi environments), then ``$VIRTUAL_ENV/.cache/gmlst``, then
    the old user-wide ``~/.cache/gmlst``.
    """
    roots: list[Path] = []
    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        roots.append(Path(conda_prefix) / "share" / "gmlst")
    venv = os.environ.get("VIRTUAL_ENV")
    if venv:
        roots.append(Path(venv) / ".cache" / "gmlst")
    roots.append(Path.home() / ".cache" / "gmlst")
    return roots


def _dir_has_data(path: Path) -> bool:
    """Return True when *path* exists and contains at least one entry."""
    try:
        return any(path.iterdir())
    except OSError:
        return False


def _merge_move(src: Path, dest: Path) -> None:
    """Move *src* to *dest*, merging directories; existing files win.

    File conflicts keep the destination copy and leave the source in place
    so no data is ever deleted by a migration.
    """
    if not dest.exists():
        shutil.move(str(src), str(dest))
        return
    if src.is_dir() and dest.is_dir():
        for child in sorted(src.iterdir()):
            _merge_move(child, dest / child.name)
    else:
        logger.debug("Migration conflict: keeping %s, leaving %s", dest, src)


def _migrate_legacy_cache(default_root: Path) -> None:
    """Move legacy env-local caches into the shared data root (one-time).

    Only runs when *default_root* holds no data yet, so it happens at most
    once per machine. Legacy roots owned by another user (e.g. a shared
    system conda install) are skipped for safety. The empty legacy
    directories are removed when possible.
    """
    if _dir_has_data(default_root):
        return
    try:
        euid = os.geteuid()
    except AttributeError:  # pragma: no cover - non-POSIX platforms
        euid = None
    for legacy in _legacy_cache_roots():
        if legacy == default_root or not _dir_has_data(legacy):
            continue
        try:
            if euid is not None and legacy.stat().st_uid != euid:
                logger.warning(
                    "Skipping legacy cache %s: owned by another user", legacy
                )
                continue
        except OSError:
            continue
        default_root.mkdir(parents=True, exist_ok=True)
        for entry in sorted(legacy.iterdir()):
            _merge_move(entry, default_root / entry.name)
        logger.info("Migrated legacy gmlst cache %s -> %s", legacy, default_root)
        with contextlib.suppress(OSError):
            legacy.rmdir()  # remove the now-empty legacy dir when possible


def _resolve_cache_root() -> Path:
    """Resolve the default cache root.

    ``GMLST_CACHE_DIR`` wins when set; otherwise the shared XDG data root
    is used, migrating any legacy env-local cache into it first.
    """
    env_dir = os.environ.get("GMLST_CACHE_DIR")
    if env_dir:
        return Path(env_dir)

    default_root = _default_data_root()
    _migrate_legacy_cache(default_root)
    return default_root


# Strict whitelist for path-component identifiers (scheme names, providers,
# aligner backends). The first character must be a letter, digit, or
# underscore; subsequent characters may also include ``.`` and ``-``. This
# implicitly rejects path separators, leading dots, absolute paths, drive
# letters, and most shell metacharacters.
_SCHEME_IDENTIFIER_RE = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9_.-]*$")


def _validate_scheme_identifier(value: str, label: str) -> str:
    """Validate that *value* is safe as a single path component.

    Scheme names, providers, and backends are joined directly into filesystem
    paths under the cache root, so a value like ``"../etc"`` could escape it.
    Enforces layered checks: empty, null bytes, separators, ``..`` substrings,
    and a strict whitelist regex (defends-in-depth even though each later
    check is mostly redundant with the regex).

    Raises ``ValueError`` on any violation; returns *value* unchanged on success.
    """
    if not value:
        raise ValueError(f"Invalid {label}: {value!r} (must be non-empty)")
    if "\x00" in value:
        raise ValueError(f"Invalid {label}: {value!r} (contains null byte)")
    # Path separators are never allowed in a single path component.
    if "/" in value or "\\" in value:
        raise ValueError(
            f"Invalid {label}: {value!r} (path separators are not allowed)"
        )
    # Reject any parent-directory reference, even as a substring (e.g. ``a..b``)
    # so that future relaxation of the whitelist cannot reintroduce traversal.
    if ".." in value:
        raise ValueError(f"Invalid {label}: {value!r} ('..' sequences are not allowed)")
    # Strict whitelist. Implicitly rejects leading dots (hidden files),
    # absolute paths, drive letters, and any other shell metacharacters.
    if not _SCHEME_IDENTIFIER_RE.fullmatch(value):
        raise ValueError(
            f"Invalid {label}: {value!r} "
            "(allowed: letters, digits, '_', '-', '.'; "
            "must start with a letter, digit, or '_')"
        )
    return value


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
        """Guess which provider owns *name*: type match, downloads, then catalogs.

        With *prefer_type* (e.g. ``"mlst"`` / ``"cgmlst"``), providers whose
        catalog entry for *name* has that scheme type win over downloaded
        copies of a differently-typed same-name scheme — so
        ``typing cgmlst -s abaumannii_1`` resolves to the cgMLST entry even
        when the MLST provider scans first or the other copy is downloaded.
        Returns ``None`` when no provider claims the name.
        """
        from gmlst.database.providers import AVAILABLE_PROVIDERS

        # "local" schemes (scheme create) participate in download/catalog
        # detection after the registered providers, so typing can resolve
        # custom schemes without an explicit provider flag.
        providers = [*AVAILABLE_PROVIDERS, "local"]

        if prefer_type is not None:
            wanted = prefer_type.strip().lower()
            wanted_types = {"cgmlst", "wgmlst"} if wanted == "cgmlst" else {wanted}
            for provider in providers:
                catalog = self.load_catalog(provider)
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
            if self.is_downloaded(name, provider):
                return provider

        for provider in providers:
            catalog = self.load_catalog(provider)
            if catalog and any(item.get("scheme_name") == name for item in catalog):
                return provider

        return None

    # ------------------------------------------------------------------
    # Ensure / load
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
        backup_dir: Path | None = None
        scheme_dir = self.scheme_dir(name, provider)
        if force and scheme_dir.exists():
            # Defense in depth: even though scheme_dir() validates
            # name/provider, verify the resolved path stays inside the
            # cache root before moving the existing cache aside.
            resolved = scheme_dir.resolve()
            try:
                resolved.relative_to(self.root.resolve())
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
        if force or not self.is_downloaded(name, provider):
            try:
                self._download(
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
        return self.load_scheme(name, provider=provider)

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
        """Update a cached scheme in place, returning ``(scheme, changed)``.

        When the scheme is not cached yet, downloads it and reports
        ``changed=True``. Otherwise delegates change detection to the
        provider's ``update_scheme`` (providers without one are fully
        re-downloaded and always count as changed), records
        ``updated_at`` while preserving the original ``downloaded_at``,
        and returns the freshly loaded scheme plus whether any local
        content actually changed.
        """
        from gmlst.database.providers import get_provider

        resolved_scheme_type = scheme_type
        meta_file = self.scheme_dir(name, provider) / ".meta.json"
        meta: dict[str, Any] = {}
        if meta_file.exists():
            try:
                loaded_meta = json.loads(meta_file.read_text())
                meta = loaded_meta if isinstance(loaded_meta, dict) else {}
                meta_scheme_type = str(meta.get("scheme_type", "")).strip().lower()
                if scheme_type == "mlst" and meta_scheme_type:
                    resolved_scheme_type = meta_scheme_type
            except (OSError, json.JSONDecodeError) as exc:
                logger.warning(
                    "Failed to read scheme metadata %s: %s",
                    meta_file,
                    exc,
                )
        original_downloaded_at = str(meta.get("downloaded_at", "")) if meta else ""

        if not self.is_downloaded(name, provider):
            self._download(
                name,
                provider=provider,
                scheme_type=resolved_scheme_type,
                token=token,
                download_tool=download_tool,
                max_connections=max_connections,
            )
            return (self.load_scheme(name, provider=provider), True)

        p = get_provider(provider)

        extra: dict[str, Any] = {}
        try:
            catalog = self.load_catalog(provider)
            if catalog:
                for entry in catalog:
                    if entry.get("scheme_name") == name:
                        extra = entry.get("extra", {})
                        break
        except (OSError, json.JSONDecodeError) as exc:
            logger.debug("Failed to load catalog for update: %s", exc)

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
                    self.scheme_dir(name, provider),
                    resolved_scheme_type,
                    **update_kwargs,
                )
            )
        else:
            self._download(
                name,
                provider=provider,
                scheme_type=resolved_scheme_type,
                token=token,
                download_tool=download_tool,
                max_connections=max_connections,
            )
            changed = True

        self._record_update_metadata(
            name,
            provider=provider,
            original_downloaded_at=original_downloaded_at,
        )
        return (self.load_scheme(name, provider=provider), changed)

    def load_scheme(self, name: str, provider: str = "pubmlst") -> Scheme:
        """Load a scheme from local cache.

        Raises
        ------
        FileNotFoundError
            If the scheme has not been downloaded yet.
        """
        scheme_dir = self.scheme_dir(name, provider)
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

    def list_cached(self) -> list[dict[str, Any]]:
        """Return metadata dicts for all locally cached schemes."""
        results = []
        for provider_dir in sorted(self.root.iterdir()):
            if not provider_dir.is_dir() or provider_dir.name.startswith("_"):
                continue
            for scheme_dir in sorted(provider_dir.iterdir()):
                meta_file = scheme_dir / ".meta.json"
                if not meta_file.exists():
                    continue
                try:
                    meta = json.loads(meta_file.read_text())
                except (OSError, json.JSONDecodeError) as exc:
                    logger.warning(
                        "Failed to read scheme metadata %s: %s", meta_file, exc
                    )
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

    # ------------------------------------------------------------------
    # Internal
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
        from gmlst.database.providers import get_provider

        p = get_provider(provider)

        # Resolve extra metadata from catalog (e.g. Enterobase directory name)
        extra: dict[str, Any] = {}
        try:
            catalog = self.load_catalog(provider)
            if catalog:
                for entry in catalog:
                    if entry.get("scheme_name") == name:
                        extra = entry.get("extra", {})
                        break
        except (OSError, json.JSONDecodeError) as exc:
            logger.debug("Failed to load catalog for download: %s", exc)

        if is_scheme_blocked(provider, name, extra):
            raise ValueError(f"Scheme '{name}' is blocked for provider '{provider}'.")

        dest = self.scheme_dir(name, provider)
        dl_kwargs: dict[str, Any] = {
            "scheme_type": scheme_type,
            "download_tool": download_tool,
            "max_connections": max_connections,
            "extra": extra,
        }
        if provider == "enterobase" and token is not None:
            dl_kwargs["token"] = token
        p.download_scheme(name, dest, **dl_kwargs)
        self._record_download_metadata(name, provider=provider)

    def get_scheme_metadata(
        self, name: str, provider: str = "pubmlst"
    ) -> dict[str, Any]:
        """Return metadata dict for a cached scheme, or empty dict."""
        return self._read_scheme_metadata(name, provider)

    def _read_scheme_metadata(self, name: str, provider: str) -> dict[str, Any]:
        meta_file = self.scheme_dir(name, provider) / ".meta.json"
        if not meta_file.exists():
            return {}
        try:
            data = json.loads(meta_file.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            logger.warning("Failed to read scheme metadata %s: %s", meta_file, exc)
            return {}
        return data if isinstance(data, dict) else {}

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
        meta_file = self.scheme_dir(name, provider) / ".meta.json"
        atomic_write_text(meta_file, json.dumps(metadata, indent=2))

    def _record_download_metadata(self, name: str, *, provider: str) -> None:
        metadata = self._read_scheme_metadata(name, provider)
        if not metadata:
            return
        if not metadata.get("downloaded_at"):
            metadata["downloaded_at"] = utc_now_iso()
            self._write_scheme_metadata(name, provider, metadata)

    def _record_update_metadata(
        self,
        name: str,
        *,
        provider: str,
        original_downloaded_at: str,
    ) -> None:
        metadata = self._read_scheme_metadata(name, provider)
        if not metadata:
            return
        now = utc_now_iso()
        if original_downloaded_at:
            metadata["downloaded_at"] = original_downloaded_at
        elif not metadata.get("downloaded_at"):
            metadata["downloaded_at"] = now
        metadata["updated_at"] = now
        self._write_scheme_metadata(name, provider, metadata)

    # ------------------------------------------------------------------
    # Catalog (scheme list) caching
    # ------------------------------------------------------------------

    def _catalog_dir(self) -> Path:
        """Return the catalog cache directory."""
        d = self.root / "_catalog"
        d.mkdir(parents=True, exist_ok=True)
        return d

    def local_catalog_path(self) -> Path:
        """Return the on-disk path of the ``local`` provider catalog."""
        return self._catalog_path("local")

    def _catalog_path(self, provider: str) -> Path:
        """Path to cached catalog JSON for a provider."""
        return self._catalog_dir() / f"{provider}.json"

    def has_catalog(self, provider: str) -> bool:
        """Check if a cached catalog exists."""
        return self._catalog_path(provider).exists()

    def _get_existing_scheme_owners(
        self, exclude_provider: str | None = None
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
        for catalog_file in self._catalog_dir().glob("*.json"):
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

    def _resolve_cross_provider_conflicts(
        self,
        provider: str,
        schemes: list[dict[str, Any]],
        owners: dict[str, str],
        retired: set[str] | None = None,
    ) -> list[dict[str, Any]]:
        """Rename schemes whose names collide with higher-priority providers.

        Names owned by lower-priority providers are kept as-is — the stale
        owner is repaired by its own load-time heal. Names not present in
        any other catalog never change.
        """
        from gmlst.database.providers import AVAILABLE_PROVIDERS

        priority = {p: i for i, p in enumerate(AVAILABLE_PROVIDERS)}
        my_priority = priority.get(provider, len(priority))

        existing_max_suffix: dict[str, int] = {}
        for name in owners:
            base, _, suffix_str = name.rpartition("_")
            if base and suffix_str.isdigit():
                existing_max_suffix[base] = max(
                    existing_max_suffix.get(base, 0), int(suffix_str)
                )

        current = {s["scheme_name"] for s in schemes}
        taken = set(owners) | ((retired or set()) - current)
        for scheme in schemes:
            name = scheme["scheme_name"]
            if name not in taken:
                taken.add(name)
                continue
            owner = owners.get(name)
            if owner is not None and priority.get(owner, len(priority)) >= my_priority:
                continue
            base, _, suffix_str = name.rpartition("_")
            if not suffix_str.isdigit():
                base, suffix_str = name, "0"
            new_suffix = max(existing_max_suffix.get(base, 0), int(suffix_str)) + 1
            while f"{base}_{new_suffix}" in taken:
                new_suffix += 1
            new_name = f"{base}_{new_suffix}"
            logger.info(
                "Renamed scheme '%s' -> '%s' to ensure global uniqueness",
                name,
                new_name,
            )
            scheme["scheme_name"] = new_name
            taken.add(new_name)
        return schemes

    def _heal_cross_provider_collisions(
        self, provider: str, schemes: list[dict[str, Any]]
    ) -> None:
        """Repair catalogs written before cross-provider uniqueness existed.

        When entries of *provider* collide with a higher-priority
        provider's cached names (e.g. the historical abaumannii_1 mlst vs
        cgMLST collision), the catalog is re-saved through
        :meth:`save_catalog`, renaming only the conflicting entries.
        """
        owners = self._get_existing_scheme_owners(exclude_provider=provider)
        if not owners:
            return
        from gmlst.database.providers import AVAILABLE_PROVIDERS

        priority = {p: i for i, p in enumerate(AVAILABLE_PROVIDERS)}
        my_priority = priority.get(provider, len(priority))
        collides = any(
            scheme.get("scheme_name") in owners
            and priority.get(owners[scheme["scheme_name"]], len(priority)) < my_priority
            for scheme in schemes
        )
        if collides:
            self.save_catalog(provider, schemes)

    def load_catalog(self, provider: str) -> list[dict[str, Any]] | None:
        """Load cached catalog; return None if missing or corrupt.

        If no local cache exists, attempts to copy default catalog from
        package data.
        """
        path = self._catalog_path(provider)
        if not path.exists():
            # Try to copy default catalog from package data
            self._copy_default_catalog(provider)

        if not path.exists():
            return None

        try:
            data = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError) as exc:
            logger.warning("Failed to load catalog %s: %s", path, exc)
            return None
        schemes = data.get("schemes", [])
        self._heal_cross_provider_collisions(provider, schemes)
        self._reclassify_catalog(provider, schemes)
        return schemes

    @staticmethod
    def _reclassify_catalog(provider: str, schemes: list[dict[str, Any]]) -> None:
        """Apply the current display/compute classifier to cached catalogs.

        Cached catalogs can predate classifier fixes (notably Pasteur panels
        once stored as ``mlst``).  Reclassifying on load keeps ``scheme list
        -t mlst`` and ``typing`` correct without requiring a full catalog
        refresh; the next ``scheme update`` persists the values.
        """
        if provider in {"pubmlst", "pasteur"}:
            from gmlst.database.providers.bigsdb import (
                _classify_scheme_type,
                _compute_scheme_type,
            )

            for scheme in schemes:
                display = str(scheme.get("display_name", "")).strip()
                if not display:
                    scheme.setdefault(
                        "compute_type", str(scheme.get("scheme_type", ""))
                    )
                    continue
                scheme["scheme_type"] = _classify_scheme_type(display)
                scheme["compute_type"] = _compute_scheme_type(display)
        else:
            for scheme in schemes:
                scheme.setdefault("compute_type", str(scheme.get("scheme_type", "")))

    @staticmethod
    def _scheme_identity_keys(schemes: list[dict[str, Any]]) -> list[str]:
        """Stable upstream identity per scheme, used to keep names sticky.

        BIGSdb schemes are keyed by scheme URL, Enterobase by directory,
        others by type + display name (falling back to organism + loci).
        Repeated keys within one listing get an occurrence suffix.
        """
        keys: list[str] = []
        seen: dict[str, int] = defaultdict(int)
        for scheme in schemes:
            extra = scheme.get("extra") or {}
            raw = (
                extra.get("scheme_url")
                or extra.get("directory")
                or (
                    f"{scheme.get('scheme_type', '')}:{scheme['display_name']}"
                    if scheme.get("display_name")
                    else f"{scheme.get('scheme_type', '')}:"
                    f"{scheme.get('organism', '')}:{scheme.get('n_loci', '')}"
                )
            )
            seen[raw] += 1
            keys.append(raw if seen[raw] == 1 else f"{raw}#{seen[raw]}")
        return keys

    def _load_name_history(self, provider: str) -> dict[str, str] | None:
        """Identity -> name map from the current catalog, or None if absent.

        Catalogs written before histories existed seed it from their
        current scheme names so upgrading does not renumber anything.
        """
        path = self._catalog_path(provider)
        if not path.exists():
            return None
        try:
            data = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError):
            return None
        history = dict(data.get("name_history") or {})
        schemes = data.get("schemes", [])
        for key, scheme in zip(
            self._scheme_identity_keys(schemes), schemes, strict=True
        ):
            name = scheme.get("scheme_name")
            if name:
                history.setdefault(key, name)
        return history

    @staticmethod
    def _next_free_name(base: str, taken: set[str]) -> str:
        highest = 0
        for name in taken:
            head, _, suffix = name.rpartition("_")
            if head == base and suffix.isdigit():
                highest = max(highest, int(suffix))
        return f"{base}_{highest + 1}"

    def _normalize_scheme_names(
        self,
        schemes: list[dict[str, Any]],
        history: dict[str, str] | None = None,
        reserved: set[str] | None = None,
    ) -> list[dict[str, Any]]:
        """Assign short names (e.g. 'lmonocytogenes_1').

        Without *history* (first save) names follow organism grouping and
        listing order. With history, known schemes keep their names and
        only new ones are numbered after every name ever used here or in
        *reserved* (other providers' names), so names never shift or get
        recycled onto different data.
        """
        from gmlst.database.providers.base import generate_scheme_base_name

        keys = self._scheme_identity_keys(schemes)
        if history is None:
            organism_groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
            for scheme in schemes:
                organism_groups[scheme.get("organism", "")].append(scheme)
            name_counters: dict[str, int] = defaultdict(int)
            for organism, group_schemes in organism_groups.items():
                base_name = generate_scheme_base_name(organism)
                for scheme in group_schemes:
                    name_counters[base_name] += 1
                    scheme["scheme_name"] = f"{base_name}_{name_counters[base_name]}"
            return schemes

        taken = set(history.values()) | (reserved or set())
        for key, scheme in zip(keys, schemes, strict=True):
            known = history.get(key)
            if known:
                scheme["scheme_name"] = known
                continue
            name = self._next_free_name(
                generate_scheme_base_name(scheme.get("organism", "")), taken
            )
            scheme["scheme_name"] = name
            taken.add(name)
        return schemes

    def _copy_default_catalog(self, provider: str) -> bool:
        """Copy default catalog from package data to cache.

        Ensures global uniqueness by processing through save_catalog.
        Returns True if successful.
        """
        try:
            import importlib.resources as pkg_resources
            import json

            default_file = f"{provider}.json"
            pkg_path = pkg_resources.files("gmlst") / "data" / "catalogs" / default_file

            if pkg_path.is_file():
                # Read schemes from package data
                data = json.loads(pkg_path.read_text())
                schemes = data.get("schemes", [])

                # Process through save_catalog to ensure global uniqueness
                self.save_catalog(provider, schemes)
                logger.info("Copied and processed default catalog: %s", provider)
                return True
        except (OSError, json.JSONDecodeError) as e:  # pyright: ignore[reportPossiblyUnboundVariable]  # json is module-level import; pyright false positive
            logger.warning("Failed to copy default catalog: %s", e)
        return False

    def save_catalog(self, provider: str, schemes: list[dict[str, Any]]) -> None:
        """Write catalog JSON to cache with globally unique scheme names.

        Ensures scheme names are unique across all providers by checking
        existing catalogs and adjusting suffixes as needed. Blocked schemes
        are filtered out before saving.
        """

        history = self._load_name_history(provider)
        owners = self._get_existing_scheme_owners(exclude_provider=provider)
        schemes = self._normalize_scheme_names(schemes, history, set(owners))

        # Rename only genuine cross-provider conflicts; every other name
        # keeps its identity (stability first).
        if owners:
            schemes = self._resolve_cross_provider_conflicts(
                provider, schemes, owners, retired=set((history or {}).values())
            )

        # Record upstream identity -> canonical name BEFORE filtering blocked
        # schemes so retired numbers are never shifted onto sibling schemes.
        name_history = dict(history or {})
        name_history.update(
            zip(
                self._scheme_identity_keys(schemes),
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

        path = self._catalog_path(provider)
        # Determine scheme_type from schemes (use first one or 'mixed')
        scheme_types = set(s.get("scheme_type", "mlst") for s in schemes)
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
        self, provider: str, scheme_type: str = "mlst", token: str | None = None
    ) -> list[dict[str, Any]]:
        """Fetch fresh catalog from provider API and cache it.

        Returns the list of scheme dicts.
        """
        from gmlst.database.providers import get_provider

        p = get_provider(provider)

        logger.info("Fetching catalog from %s (%s) ...", p.label, scheme_type)
        if provider == "enterobase" and token is not None:
            provider_obj: Any = p
            scheme_infos = provider_obj.list_schemes(
                scheme_type=scheme_type, token=token
            )
        else:
            scheme_infos = p.list_schemes(scheme_type=scheme_type)

        # Convert SchemeInfo to serializable dicts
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
        self.save_catalog(provider, schemes)
        return schemes
