"""Shared download policy, constants, error classification, and backoff helpers."""

from __future__ import annotations

import contextlib
import json
import logging
import os
import time
from pathlib import Path
from typing import Literal
from urllib.parse import urlparse

import requests

from gmlst.database._rate_limit import (
    get_host_gate,
    is_rate_limit_exception,
    parse_retry_after,
)
from gmlst.database.url_guard import UrlGuardError, assert_safe_url_text

logger = logging.getLogger(__name__)

DownloadTool = Literal["auto", "aria2c", "curl", "wget", "httpx", "requests"]

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
_DEFAULT_TIMEOUT = 120.0
_CHUNK_SIZE = 1024 * 1024  # 1 MB
_MAX_RETRIES = 3
_RETRY_DELAY = 5.0

# Politeness throttling. Sustained request bursts get gmlst IPs rate-limited
# or banned by provider hosts (PubMLST/Pasteur answer HTTP 429 or drop the
# connection). Large batch downloads (> _BATCH_SIZE files) pause between
# chunks; per-request delays are opt-in for stricter hosts. Both are
# overridable via environment variables.
_BATCH_SIZE = 500
_DEFAULT_CHUNK_PAUSE = 20.0
_DEFAULT_REQUEST_DELAY = 0.0
_MAX_RETRY_BACKOFF = 120.0
_RATE_LIMIT_BASE_DELAY = 15.0
_DEFAULT_429_RETRIES = 5

# Batch-level auto-retry. Transient network failures (TLS resets, connection
# drops) on large scheme downloads used to abort the whole command and force
# the user to re-run it manually. Failed batches are now retried within the
# same run after a long pause, re-downloading only the still-missing files.
_DEFAULT_RETRY_ROUNDS = 3
_DEFAULT_RETRY_PAUSE = 60.0


class _NonRetryableDownloadError(RuntimeError):
    """Deterministic HTTP 4xx (excluding 429) that must not be batch-retried."""

    def __init__(
        self,
        message: str,
        *,
        status_code: int,
        upstream_message: str = "",
    ) -> None:
        super().__init__(message)
        self.status_code = status_code
        self.upstream_message = upstream_message


def _extract_error_message(exc: BaseException) -> str:
    """Extract a short upstream JSON ``message`` field from an HTTP error."""
    response = getattr(exc, "response", None)
    if response is None:
        return ""
    msg = ""
    json_fn = getattr(response, "json", None)
    if callable(json_fn):
        with contextlib.suppress(Exception):  # response body may not be valid JSON
            data = json_fn()
            if isinstance(data, dict):
                msg = str(data.get("message") or "").strip()
    if not msg:
        text = getattr(response, "text", None)
        if isinstance(text, str) and text.lstrip().startswith("{"):
            with contextlib.suppress(Exception):  # fallback text may not parse as JSON
                data = json.loads(text)
                if isinstance(data, dict):
                    msg = str(data.get("message") or "").strip()
    if not msg:
        return ""
    return " ".join(msg.split())[:240]


def _is_download_complete(path: Path) -> bool:
    """Return True when *path* is non-empty and has no ``.aria2`` partial sidecar."""
    return (
        path.exists() and path.stat().st_size > 0 and not Path(f"{path}.aria2").exists()
    )


def _cleanup_partial_download(dest: Path, *, backend: str) -> None:
    """Remove partial download output unless managed atomically or by aria2c."""
    if backend == "aria2c":
        logger.info("Preserving partial file for aria2c resume: %s", dest)
        return
    if backend in ("curl", "wget", "httpx"):
        # These backends write to a sibling temp file and clean it up in
        # finally, so dest is either untouched or another backend's resume file.
        return
    if dest.exists():
        dest.unlink()


def _non_retryable_status(exc: BaseException) -> int | None:
    """Return the HTTP status if *exc* is a deterministic 4xx (except 429)."""
    if isinstance(exc, requests.HTTPError):
        response = exc.response
        if response is not None:
            status = response.status_code
            if 400 <= status < 500 and status != 429:
                return status
    return None


def _classify_network_error(exc: BaseException) -> str:
    """Categorize a requests exception into a short human-readable reason."""
    if isinstance(exc, requests.exceptions.ConnectTimeout):
        return "connection timeout"
    if isinstance(exc, requests.exceptions.ReadTimeout):
        return "read timeout"
    if isinstance(exc, requests.exceptions.ConnectionError):
        return "connection error"
    if isinstance(exc, requests.exceptions.HTTPError):
        return (
            f"HTTP {exc.response.status_code}"
            if exc.response is not None
            else "HTTP error"
        )
    if isinstance(exc, requests.exceptions.TooManyRedirects):
        return "too many redirects"
    if isinstance(exc, ValueError):
        # covers requests JSONDecodeError (a ValueError subclass)
        return "invalid JSON response"
    return type(exc).__name__


def _short_host(url: str) -> str:
    """Extract hostname from a URL for concise error messages."""
    return urlparse(url).netloc or url


def _env_seconds(name: str, default: float) -> float:
    """Read a non-negative float seconds value from env var *name*."""
    raw = os.environ.get(name, "")
    if not raw:
        return default
    try:
        value = float(raw)
    except ValueError:
        logger.warning("Invalid %s=%r; using default %.1fs", name, raw, default)
        return default
    return max(0.0, value)


def _chunk_pause_seconds() -> float:
    """Pause between large-batch chunks (``GMLST_DOWNLOAD_CHUNK_PAUSE``)."""
    return _env_seconds("GMLST_DOWNLOAD_CHUNK_PAUSE", _DEFAULT_CHUNK_PAUSE)


def _retry_rounds() -> int:
    """Batch retry rounds (``GMLST_DOWNLOAD_RETRY_ROUNDS``, 0 disables)."""
    raw = os.environ.get("GMLST_DOWNLOAD_RETRY_ROUNDS", "")
    if not raw:
        return _DEFAULT_RETRY_ROUNDS
    try:
        return max(0, int(raw))
    except ValueError:
        logger.warning(
            "Invalid GMLST_DOWNLOAD_RETRY_ROUNDS=%r; using %d",
            raw,
            _DEFAULT_RETRY_ROUNDS,
        )
        return _DEFAULT_RETRY_ROUNDS


def _retry_pause_seconds() -> float:
    """Pause between batch retry rounds (``GMLST_DOWNLOAD_RETRY_PAUSE``)."""
    return _env_seconds("GMLST_DOWNLOAD_RETRY_PAUSE", _DEFAULT_RETRY_PAUSE)


def _rate_limit_retries() -> int:
    """Per-request retry budget on HTTP 429 (``GMLST_DOWNLOAD_429_RETRIES``)."""
    raw = os.environ.get("GMLST_DOWNLOAD_429_RETRIES", "")
    if not raw:
        return _DEFAULT_429_RETRIES
    try:
        return max(1, int(raw))
    except ValueError:
        logger.warning(
            "Invalid GMLST_DOWNLOAD_429_RETRIES=%r; using %d",
            raw,
            _DEFAULT_429_RETRIES,
        )
        return _DEFAULT_429_RETRIES


def _throttle_request() -> None:
    """Sleep ``GMLST_DOWNLOAD_DELAY`` seconds; no-op when unset or zero.

    Called before each provider HTTP request so sequential API walks (e.g.
    ``scheme update`` checking every locus) cannot hammer the server.
    """
    delay = _env_seconds("GMLST_DOWNLOAD_DELAY", _DEFAULT_REQUEST_DELAY)
    if delay > 0:
        time.sleep(delay)


def _retry_wait_seconds(exc: BaseException, attempt: int, base_delay: float) -> float:
    """Exponential backoff for retry *attempt*, honoring ``Retry-After``.

    Grows as ``effective_base * 2^(attempt-1)`` and is raised to the server's
    ``Retry-After`` header (seconds or RFC 7231 HTTP-date) when present,
    capped at ``_MAX_RETRY_BACKOFF``. HTTP 429 responses use a higher minimum
    base backoff so retries clear typical upstream rate-limit windows.
    """
    effective_base = (
        max(base_delay, _RATE_LIMIT_BASE_DELAY)
        if base_delay > 0 and is_rate_limit_exception(exc)
        else base_delay
    )
    delay = effective_base * (2 ** (attempt - 1))
    response = getattr(exc, "response", None)
    retry_after = None
    if response is not None:
        headers = getattr(response, "headers", None) or {}
        retry_after = headers.get("Retry-After")
    parsed_ra = parse_retry_after(str(retry_after) if retry_after is not None else None)
    if parsed_ra is not None:
        delay = max(delay, parsed_ra)
    return min(delay, _MAX_RETRY_BACKOFF)


def _handle_retry_backoff(
    exc: BaseException,
    *,
    host: str,
    url: str,
    attempt: int,
    max_attempts: int,
    retry_delay: float,
    label: str | None = None,
) -> None:
    """Sleep before retrying a transient request failure, coordinating 429 cooldowns."""
    gate = get_host_gate(host)
    if is_rate_limit_exception(exc):
        suggested = _retry_wait_seconds(exc, attempt, retry_delay)
        min_cd = 30.0 if retry_delay > 0 else 0.0
        wait, pace, should_log = gate.report_rate_limit(suggested, min_cooldown=min_cd)
        target_until = time.monotonic() + wait
        if should_log:
            logger.warning(
                "Rate-limited by %s (HTTP 429) — cooling down workers for %.0fs "
                "(pace %.2fs/req)",
                host,
                wait,
                pace,
            )
        time.sleep(wait)
        gate.acknowledge_sleep(target_until)
        return

    wait = _retry_wait_seconds(exc, attempt, retry_delay)
    if label is not None:
        logger.warning(
            "retry %d/%d [%s] %s — %s — waiting %.0fs",
            attempt,
            max_attempts,
            _classify_network_error(exc),
            host,
            label,
            wait,
        )
    else:
        logger.warning(
            "retry %d/%d [%s] %s — waiting %.0fs",
            attempt,
            max_attempts,
            _classify_network_error(exc),
            host,
            wait,
        )
    time.sleep(wait)


def _assert_safe_batch_entry(url: str, dest: Path) -> None:
    """Reject entries that could inject lines/options into an aria2c input file."""
    assert_safe_url_text(url)
    name = dest.name
    if (
        not name
        or name in (".", "..")
        or "/" in name
        or "\\" in name
        or any(ord(ch) < 0x20 or 0x7F <= ord(ch) <= 0x9F for ch in name)
    ):
        raise UrlGuardError(f"Refusing unsafe download file name: {name!r}")
