"""Tolerant JSON metadata I/O for cache and scheme bookkeeping files.

Reads never raise: missing or malformed metadata falls back to a caller
supplied default so pipelines keep running with partial cache state.
"""

from __future__ import annotations

import json
import logging
import os
import tempfile
from contextlib import suppress
from pathlib import Path
from typing import Any

logger = logging.getLogger(__name__)


def read_json_metadata(path: Path, *, default: Any) -> Any:
    """Load JSON from *path*; return *default* if it is missing, unreadable,
    or malformed (a warning is logged)."""
    if not path.exists():
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        logger.warning("Failed to read metadata %s: %s", path, exc)
        return default


def write_json_metadata(path: Path, payload: Any) -> None:
    """Atomically write *payload* as UTF-8 JSON to *path*, creating parents."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload)
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=f".{path.name}.", suffix=".tmp"
    )
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(text)
        os.replace(tmp_path, path)
    except BaseException:
        with suppress(OSError):
            # Temp file may already have been replaced or removed; keep original error.
            tmp_path.unlink(missing_ok=True)
        raise
