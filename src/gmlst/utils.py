"""Shared utilities: subprocess, logging, temp directories, tool checks."""

from __future__ import annotations

import gzip
import logging
import os
import shutil
import subprocess
import tempfile
from collections.abc import Generator, Iterator, Sequence
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Logging setup
# ---------------------------------------------------------------------------


def setup_logging(
    verbose: bool = False,
    quiet: bool = False,
    log_file: str | None = None,
) -> None:
    """Configure root gmlst logger.  Call once from CLI entry point.

    Parameters
    ----------
    verbose:
        If True, enable INFO level logging to console.
    log_file:
        If provided, log DEBUG level to file (implies verbose=True).
    """
    if verbose and quiet:
        raise ValueError("verbose and quiet cannot be enabled together")

    gmlst_logger = logging.getLogger("gmlst")
    gmlst_logger.handlers = []
    gmlst_logger.propagate = False

    level = logging.ERROR if quiet else logging.DEBUG if verbose else logging.WARNING
    gmlst_logger.setLevel(logging.DEBUG if log_file else level)

    formatter = logging.Formatter("%(asctime)s [%(levelname)s] %(name)s: %(message)s")

    if not quiet:
        console_handler = logging.StreamHandler()
        console_handler.setLevel(logging.INFO if verbose else logging.WARNING)
        console_handler.setFormatter(formatter)
        gmlst_logger.addHandler(console_handler)

    if log_file:
        file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
        file_handler.setLevel(logging.DEBUG)
        file_handler.setFormatter(formatter)
        gmlst_logger.addHandler(file_handler)


# ---------------------------------------------------------------------------
# Subprocess helpers
# ---------------------------------------------------------------------------


def run_cmd(
    cmd: Sequence[str],
    *,
    cwd: Path | None = None,
    capture: bool = True,
    check: bool = True,
) -> subprocess.CompletedProcess[str]:
    """Run an external command with consistent error handling.

    Parameters
    ----------
    cmd:
        Command as a sequence of strings (no shell escaping needed).
    cwd:
        Working directory for the subprocess.
    capture:
        If ``True``, capture stdout/stderr; otherwise inherit from parent.
    check:
        If ``True``, raise :class:`RuntimeError` on non-zero exit status.

    Returns
    -------
    subprocess.CompletedProcess
        The completed process with ``.stdout`` and ``.stderr`` attributes.
    """
    logger.debug("Running: %s", " ".join(str(c) for c in cmd))
    result = subprocess.run(
        [str(c) for c in cmd],
        cwd=str(cwd) if cwd else None,
        capture_output=capture,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    if check and result.returncode != 0:
        stderr_text = (result.stderr or "").strip()
        raise RuntimeError(
            f"Command failed (exit {result.returncode}):\n"
            f"  cmd : {' '.join(str(c) for c in cmd)}\n"
            f"  stderr: {stderr_text}"
        )
    return result


# ---------------------------------------------------------------------------
# Tool availability
# ---------------------------------------------------------------------------


def require_tool(tool: str) -> Path:
    """Return the full path to *tool*, or raise ``RuntimeError`` if absent."""
    path = shutil.which(tool)
    if path is None:
        raise RuntimeError(
            f"Required tool '{tool}' not found on PATH. "
            "Install it via pixi or conda-forge/bioconda."
        )
    return Path(path)


# ---------------------------------------------------------------------------
# Temporary directory context manager
# ---------------------------------------------------------------------------


@contextmanager
def temp_dir(prefix: str = "gmlst_") -> Generator[Path, None, None]:
    """Yield a temporary directory that is cleaned up on exit."""
    root = get_temp_root()
    tmp = tempfile.mkdtemp(prefix=prefix, dir=str(root) if root is not None else None)
    try:
        yield Path(tmp)
    finally:
        _force_rmtree(Path(tmp))


def new_temp_dir(prefix: str = "gmlst_") -> Path:
    """Create a temp dir under ``GMLST_TMPDIR`` cleaned up at process exit.

    Unlike :func:`temp_dir` the directory outlives the creating scope —
    for paths that are handed to a caller and consumed after the current
    function returns.
    """
    import atexit

    root = get_temp_root()
    tmp = Path(
        tempfile.mkdtemp(prefix=prefix, dir=str(root) if root is not None else None)
    )
    atexit.register(_force_rmtree, tmp)
    return tmp


def _force_rmtree(path: Path, retries: int = 3, delay: float = 0.5) -> None:
    """Remove a directory tree, retrying on failure to handle lingering file handles."""
    import time

    for attempt in range(retries):
        try:
            shutil.rmtree(path)
            return
        except OSError:
            if attempt < retries - 1:
                time.sleep(delay)
    shutil.rmtree(path, ignore_errors=True)


def get_temp_root() -> Path | None:
    """Return the configured ``GMLST_TMPDIR`` root (created if missing), or
    ``None`` when unset so callers fall back to the system default."""
    configured = os.getenv("GMLST_TMPDIR")
    if not configured:
        return None
    root = Path(configured)
    root.mkdir(parents=True, exist_ok=True)
    return root


# ---------------------------------------------------------------------------
# Text I/O helper
# ---------------------------------------------------------------------------


@contextmanager
def open_text(
    path: str | Path,
    *,
    encoding: str = "utf-8",
    errors: str = "replace",
) -> Iterator[TextIO]:
    """Open a text file for reading, transparently handling .gz compression."""
    path = Path(path)
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding=encoding, errors=errors) as fh:
            yield fh
    else:
        with path.open("r", encoding=encoding, errors=errors) as fh:
            yield fh


# ---------------------------------------------------------------------------
# FASTA helpers
# ---------------------------------------------------------------------------
