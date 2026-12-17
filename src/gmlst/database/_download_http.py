"""Python requests-based streaming download, JSON API fetch, and retry helpers."""

from __future__ import annotations

import contextlib
import os
import tempfile
import time
from collections.abc import Callable
from pathlib import Path

import requests

from gmlst.database._download_policy import (
    _CHUNK_SIZE,
    _DEFAULT_TIMEOUT,
    _MAX_RETRIES,
    _RETRY_DELAY,
    _classify_network_error,
    _extract_error_message,
    _handle_retry_backoff,
    _non_retryable_status,
    _NonRetryableDownloadError,
    _rate_limit_retries,
    _short_host,
    _throttle_request,
)
from gmlst.database._rate_limit import get_host_gate, is_rate_limit_exception
from gmlst.database.url_guard import UrlGuardError, assert_public_url


def _raise_if_non_retryable(
    exc: BaseException,
    *,
    prefix: str,
    url: str,
    dest: Path | None = None,
) -> None:
    """Raise ``_NonRetryableDownloadError`` when *exc* is a deterministic 4xx."""
    status = _non_retryable_status(exc)
    if status is None:
        return
    detail = _extract_error_message(exc)
    if dest is not None:
        dest.unlink(missing_ok=True)
    msg = f"{prefix} (HTTP {status}) for {url}"
    if detail:
        msg = f"{msg}: {detail}"
    raise _NonRetryableDownloadError(
        msg, status_code=status, upstream_message=detail
    ) from exc


def download_file_requests_impl(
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
    validate_url: Callable[[str], None] = assert_public_url,
    session_factory: Callable[[], requests.Session] | None = None,
    throttle_fn: Callable[[], None] = _throttle_request,
) -> None:
    """Download *url* to *dest* using requests with streaming and retry."""
    validate_url(url)

    req_headers = headers or {}
    host = _short_host(url)
    gate = get_host_gate(host)

    dest.parent.mkdir(parents=True, exist_ok=True)

    throttle_fn()

    attempt = 0
    max_attempts = retries
    while attempt < max_attempts:
        attempt += 1
        gate.wait_turn(min_interval, sleep_fn=time.sleep)
        try:
            if session is not None:
                session_cm: contextlib.AbstractContextManager[requests.Session] = (
                    contextlib.nullcontext(session)
                )
            elif session_factory is not None:
                session_cm = session_factory()
            else:
                session_cm = requests.Session()
            with session_cm as active_session:
                resp = active_session.get(
                    url, timeout=timeout, stream=True, headers=req_headers
                )
                try:
                    resp.raise_for_status()
                    fd, tmp_name = tempfile.mkstemp(
                        dir=dest.parent, prefix=f"{dest.name}.", suffix=".tmp"
                    )
                    try:
                        with os.fdopen(fd, "wb") as fh:
                            for chunk in resp.iter_content(chunk_size=chunk_size):
                                fh.write(chunk)
                        os.replace(tmp_name, dest)
                    except BaseException:
                        # Temp file may already be gone; keep original error.
                        with contextlib.suppress(OSError):
                            os.unlink(tmp_name)
                        raise
                    Path(f"{dest}.aria2").unlink(missing_ok=True)
                except requests.HTTPError as http_exc:
                    _raise_if_non_retryable(http_exc, prefix="Download failed", url=url)
                    raise
                finally:
                    close_fn = getattr(resp, "close", None)
                    if callable(close_fn):
                        close_fn()
            gate.report_success()
            return
        except (UrlGuardError, _NonRetryableDownloadError):
            raise
        except requests.RequestException as exc:
            _raise_if_non_retryable(exc, prefix="Download failed", url=url)
            if is_rate_limit_exception(exc) and retries == _MAX_RETRIES:
                max_attempts = max(max_attempts, _rate_limit_retries())
            if attempt >= max_attempts:
                raise RuntimeError(
                    f"[network:{_classify_network_error(exc)}] "
                    f"cannot reach {host} after {max_attempts} attempts — {url}"
                ) from exc
            _handle_retry_backoff(
                exc,
                host=host,
                url=url,
                attempt=attempt,
                max_attempts=max_attempts,
                retry_delay=retry_delay,
            )


def fetch_json_impl(
    url: str,
    *,
    timeout: float = 60.0,
    retries: int = _MAX_RETRIES,
    retry_delay: float = _RETRY_DELAY,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
    validate_url: Callable[[str], None] = assert_public_url,
    session_factory: Callable[[], requests.Session] | None = None,
    throttle_fn: Callable[[], None] = _throttle_request,
) -> dict | list:
    """GET a JSON endpoint with retry, returning the parsed payload."""
    validate_url(url)

    req_headers = headers or {}
    host = _short_host(url)
    gate = get_host_gate(host)

    throttle_fn()
    attempt = 0
    max_attempts = retries
    label = (
        url.split("/loci/")[-1].split("/alleles")[0]
        if "/loci/" in url
        else url.rstrip("/").split("/")[-1]
    )
    make_session = session_factory or requests.Session
    while attempt < max_attempts:
        attempt += 1
        gate.wait_turn(min_interval, sleep_fn=time.sleep)
        try:
            with make_session() as session:
                resp = session.get(url, timeout=timeout, headers=req_headers)
            resp.raise_for_status()
            data = resp.json()
            gate.report_success()
            return data
        except UrlGuardError:
            raise
        except (requests.RequestException, ValueError) as exc:
            _raise_if_non_retryable(exc, prefix="JSON fetch failed", url=url)
            if is_rate_limit_exception(exc) and retries == _MAX_RETRIES:
                max_attempts = max(max_attempts, _rate_limit_retries())
            if attempt >= max_attempts:
                raise RuntimeError(
                    f"[network:{_classify_network_error(exc)}] "
                    f"cannot reach {host} after {max_attempts} attempts — {url}"
                ) from exc
            _handle_retry_backoff(
                exc,
                host=host,
                url=url,
                attempt=attempt,
                max_attempts=max_attempts,
                retry_delay=retry_delay,
                label=label,
            )
    # unreachable, but satisfies type checkers
    raise RuntimeError(f"JSON fetch failed: {url}")


def fetch_with_retry_impl(
    method: str,
    url: str,
    *,
    timeout: float = 60.0,
    retries: int = _MAX_RETRIES,
    retry_delay: float = _RETRY_DELAY,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
    validate_url: Callable[[str], None] = assert_public_url,
    session_factory: Callable[[], requests.Session] | None = None,
    throttle_fn: Callable[[], None] = _throttle_request,
) -> requests.Response:
    """Send one HTTP request with exponential-backoff retry."""
    validate_url(url)

    req_headers = headers or {}
    host = _short_host(url)
    gate = get_host_gate(host)

    throttle_fn()

    attempt = 0
    max_attempts = retries
    make_session = session_factory or requests.Session
    while attempt < max_attempts:
        attempt += 1
        gate.wait_turn(min_interval, sleep_fn=time.sleep)
        try:
            with make_session() as session:
                resp = session.request(
                    method, url, timeout=timeout, headers=req_headers
                )
            resp.raise_for_status()
            gate.report_success()
            return resp
        except requests.RequestException as exc:
            status = _non_retryable_status(exc)
            if status is not None:
                raise RuntimeError(f"Request failed (HTTP {status}) for {url}") from exc
            if is_rate_limit_exception(exc) and retries == _MAX_RETRIES:
                max_attempts = max(max_attempts, _rate_limit_retries())
            if attempt >= max_attempts:
                raise RuntimeError(
                    f"[network:{_classify_network_error(exc)}] "
                    f"cannot reach {host} after {max_attempts} attempts — {url}"
                ) from exc
            _handle_retry_backoff(
                exc,
                host=host,
                url=url,
                attempt=attempt,
                max_attempts=max_attempts,
                retry_delay=retry_delay,
            )
    # unreachable, but satisfies type checkers
    raise RuntimeError(f"Request failed: {url}")
