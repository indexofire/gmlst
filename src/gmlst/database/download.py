"""Unified download utilities for gmlst providers.

Provides a layered download strategy:
  1. External tools (aria2c → curl → wget) if available — fastest, with native progress
  2. httpx async — pure Python, streaming with Rich progress bar
  3. requests — simple fallback for small files or when httpx is unavailable

Usage:
    from gmlst.database.download import download_file, download_file_requests

    # Full strategy (aria2c → curl → wget → httpx), shows progress bar
    download_file(url, dest)

    # Plain requests (for JSON APIs, small files, when in a sync context)
    download_file_requests(url, dest)
"""

from __future__ import annotations

import logging
import shutil as shutil
import subprocess as subprocess
import time as time
from pathlib import Path

import requests

from gmlst.database import _download_policy as _policy
from gmlst.database import _rate_limit as _rate_limit
from gmlst.database import url_guard as _url_guard
from gmlst.database._download_batch import (
    download_batch_threadpool_impl,
    download_files_batch_impl,
    download_single_batch_impl,
    download_with_chunks_impl,
)
from gmlst.database._download_http import (
    download_file_requests_impl,
    fetch_json_impl,
    fetch_with_retry_impl,
)
from gmlst.database._download_policy import (
    _BATCH_SIZE,
    _CHUNK_SIZE,
    _DEFAULT_TIMEOUT,
    _MAX_RETRIES,
    _RETRY_DELAY,
    DownloadTool,
    _chunk_pause_seconds,
    _cleanup_partial_download,
    _retry_pause_seconds,
    _retry_rounds,
    _throttle_request,
)
from gmlst.database._download_tools import (
    _try_aria2c,
    _try_curl,
    _try_httpx_async,
    _try_wget,
    download_with_tool_fallback,
)
from gmlst.database.url_guard import assert_public_url

logger = logging.getLogger(__name__)

# Re-exported policy constants, error types, and helpers preserved on this facade.
_DEFAULT_CHUNK_PAUSE = _policy._DEFAULT_CHUNK_PAUSE
_DEFAULT_REQUEST_DELAY = _policy._DEFAULT_REQUEST_DELAY
_MAX_RETRY_BACKOFF = _policy._MAX_RETRY_BACKOFF
_RATE_LIMIT_BASE_DELAY = _policy._RATE_LIMIT_BASE_DELAY
_DEFAULT_429_RETRIES = _policy._DEFAULT_429_RETRIES
_DEFAULT_RETRY_ROUNDS = _policy._DEFAULT_RETRY_ROUNDS
_DEFAULT_RETRY_PAUSE = _policy._DEFAULT_RETRY_PAUSE
_NonRetryableDownloadError = _policy._NonRetryableDownloadError
_extract_error_message = _policy._extract_error_message
_non_retryable_status = _policy._non_retryable_status
_classify_network_error = _policy._classify_network_error
_short_host = _policy._short_host
_env_seconds = _policy._env_seconds
_rate_limit_retries = _policy._rate_limit_retries
_retry_wait_seconds = _policy._retry_wait_seconds
_handle_retry_backoff = _policy._handle_retry_backoff
_assert_safe_batch_entry = _policy._assert_safe_batch_entry
_RateLimitDetectedError = _rate_limit._RateLimitDetectedError
get_host_gate = _rate_limit.get_host_gate
host_was_rate_limited = _rate_limit.host_was_rate_limited
is_rate_limit_exception = _rate_limit.is_rate_limit_exception
parse_retry_after = _rate_limit.parse_retry_after
UrlGuardError = _url_guard.UrlGuardError
assert_safe_url_text = _url_guard.assert_safe_url_text


class _RedirectValidatingSession(requests.Session):
    """Session that re-checks every redirect hop against the SSRF guard.

    requests invokes ``rebuild_auth`` on each redirect hop (before the
    redirected request is sent), making it a reliable per-hop hook. URLs
    from untrusted API responses therefore stay guarded even after a
    3xx redirect to a different host.
    """

    def rebuild_auth(
        self,
        prepared_request: requests.PreparedRequest,
        response: requests.Response,
    ) -> None:
        """Re-validate every redirect hop against the SSRF guard.

        SECURITY: requests calls this hook on each redirect before the
        redirected request is sent, so re-checking ``prepared_request.url``
        here prevents an attacker-controlled redirect (e.g. from a URL
        obtained via an external API response) from reaching an internal
        network address that the originally validated URL would never
        have been allowed to touch.
        """
        assert_public_url(str(prepared_request.url))
        super().rebuild_auth(prepared_request, response)


def _public_session() -> requests.Session:
    return _RedirectValidatingSession()


def download_file(
    url: str,
    dest: Path,
    *,
    timeout: float = _DEFAULT_TIMEOUT,
    tool: DownloadTool = "auto",
    max_connections: int | None = None,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
) -> None:
    """Download url to dest using the best available method.

    Tries in order: aria2c → curl → wget → httpx (async with progress bar).
    All methods support resume/continue on partial downloads.

    Raises RuntimeError if all methods fail.
    """
    del max_connections  # retained in public signature for caller compatibility
    download_with_tool_fallback(
        url,
        dest,
        timeout=timeout,
        tool=tool,
        headers=headers,
        min_interval=min_interval,
        validate_url=assert_public_url,
        requests_fallback=download_file_requests,
        aria2c_fn=_try_aria2c,
        curl_fn=_try_curl,
        wget_fn=_try_wget,
        httpx_async_fn=_try_httpx_async,
        cleanup_fn=_cleanup_partial_download,
    )


def download_file_requests(
    url: str,
    dest: Path,
    *,
    timeout: float = _DEFAULT_TIMEOUT,
    retries: int = _MAX_RETRIES,
    retry_delay: float = _RETRY_DELAY,
    chunk_size: int = _CHUNK_SIZE,
    headers: dict[str, str] | None = None,
    session: requests.Session | None = None,
    min_interval: float = 0.0,
) -> None:
    """Download url to dest using requests with streaming and retry.

    Used for bigsdb (PubMLST/Pasteur) where files are moderate-sized and
    called in a synchronous context (JSON API, allele FASTA, profiles CSV).

    Raises RuntimeError after exhausting retries.
    """
    download_file_requests_impl(
        url,
        dest,
        timeout=timeout,
        retries=retries,
        retry_delay=retry_delay,
        chunk_size=chunk_size,
        headers=headers,
        session=session,
        min_interval=min_interval,
        validate_url=assert_public_url,
        session_factory=_public_session,
        throttle_fn=_throttle_request,
    )


def fetch_json(
    url: str,
    *,
    timeout: float = 60.0,
    retries: int = _MAX_RETRIES,
    retry_delay: float = _RETRY_DELAY,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
) -> dict | list:
    """GET a JSON endpoint with retry. Returns parsed data.

    Used by bigsdb (PubMLST/Pasteur) for API calls. Client errors (4xx
    except 429) fail immediately without retry: the server's answer is
    deterministic for the same request.
    """
    return fetch_json_impl(
        url,
        timeout=timeout,
        retries=retries,
        retry_delay=retry_delay,
        headers=headers,
        min_interval=min_interval,
        validate_url=assert_public_url,
        session_factory=_public_session,
        throttle_fn=_throttle_request,
    )


def fetch_with_retry(
    method: str,
    url: str,
    *,
    timeout: float = 60.0,
    retries: int = _MAX_RETRIES,
    retry_delay: float = _RETRY_DELAY,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
) -> requests.Response:
    """Send one HTTP request with exponential-backoff retry.

    Used for non-JSON endpoints (directory listings, HEAD fingerprints)
    where a raw transport failure — e.g. a TLS reset mid-connection —
    must not escape unwrapped or unretried. Honors server ``Retry-After``
    headers; deterministic client errors (4xx except 429) fail
    immediately. Raises ``RuntimeError`` with a classified reason when
    retries are exhausted.
    """
    return fetch_with_retry_impl(
        method,
        url,
        timeout=timeout,
        retries=retries,
        retry_delay=retry_delay,
        headers=headers,
        min_interval=min_interval,
        validate_url=assert_public_url,
        session_factory=_public_session,
        throttle_fn=_throttle_request,
    )


def _download_batch_threadpool(
    pending: list[tuple[str, Path]],
    already_done: int,
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
    permanent_failures: set[str] | None = None,
) -> tuple[int, int]:
    """Parallel download using ThreadPoolExecutor with pooled Keep-Alive sessions."""
    return download_batch_threadpool_impl(
        pending,
        already_done,
        max_concurrent,
        timeout,
        tool,
        headers=headers,
        min_interval=min_interval,
        permanent_failures=permanent_failures,
        session_factory=_public_session,
        download_requests_fn=download_file_requests,
        download_file_fn=download_file,
        throttle_fn=_throttle_request,
    )


def _download_with_chunks(
    pending: list[tuple[str, Path]],
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    min_interval: float = 0.0,
    batch_size: int | None = None,
    permanent_failures: set[str] | None = None,
) -> tuple[int, int]:
    """One full pass over *pending*, chunked for large batches."""
    return download_with_chunks_impl(
        pending,
        max_concurrent,
        timeout,
        tool,
        headers,
        min_interval=min_interval,
        batch_size=batch_size,
        permanent_failures=permanent_failures,
        default_batch_size=_BATCH_SIZE,
        single_batch_fn=_download_single_batch,
        chunk_pause_fn=_chunk_pause_seconds,
    )


def _download_single_batch(
    pending: list[tuple[str, Path]],
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    *,
    min_interval: float = 0.0,
    permanent_failures: set[str] | None = None,
) -> tuple[int, int]:
    return download_single_batch_impl(
        pending,
        max_concurrent,
        timeout,
        tool,
        headers,
        min_interval=min_interval,
        permanent_failures=permanent_failures,
        validate_url=assert_public_url,
        download_requests_fn=download_file_requests,
        download_file_fn=download_file,
        threadpool_fn=_download_batch_threadpool,
    )


def download_files_batch(
    url_dest_pairs: list[tuple[str, Path]],
    *,
    max_concurrent: int = 16,
    timeout: float = _DEFAULT_TIMEOUT,
    tool: DownloadTool = "auto",
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
    batch_size: int | None = None,
) -> tuple[int, int]:
    """Download multiple files in parallel, retrying transient failures.

    Args:
        url_dest_pairs: List of (url, dest_path) tuples
        max_concurrent: Maximum concurrent downloads (default 16)
        timeout: Timeout per file
        tool: Download backend selection
        headers: Optional HTTP headers passed to each request
        min_interval: Minimum spacing (seconds) between requests to the same host
        batch_size: Optional chunk size override (defaults to ``_BATCH_SIZE``)

    Returns:
        Tuple of (success_count, fail_count)

    Uses aria2c's -i option for efficient parallel downloads when selected/auto
    without auth headers, or pooled ThreadPoolExecutor requests when
    ``tool="requests"`` or aria2c is unavailable. Transient network failures
    (TLS resets, dropped connections, HTTP 429) are retried inside the same
    run; files that succeeded are never re-downloaded.
    """
    return download_files_batch_impl(
        url_dest_pairs,
        max_concurrent=max_concurrent,
        timeout=timeout,
        tool=tool,
        headers=headers,
        min_interval=min_interval,
        batch_size=batch_size,
        with_chunks_fn=_download_with_chunks,
        retry_rounds_fn=_retry_rounds,
        retry_pause_fn=_retry_pause_seconds,
    )


__all__ = [
    "DownloadTool",
    "download_file",
    "download_file_requests",
    "download_files_batch",
    "fetch_json",
    "fetch_with_retry",
]
