"""Cache root resolution, legacy migration, identifier validation, and blocklist."""

from __future__ import annotations

import contextlib
import importlib.resources as pkg_resources
import json
import logging
import os
import re
import shutil
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)


def _load_blocked_schemes() -> dict[str, set[str]]:
    """Load blocked scheme names per provider from data/blocked_schemes.json."""
    try:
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
