"""Concurrent batch download, chunking, and multi-round retry orchestration."""

from __future__ import annotations

import concurrent.futures
import contextlib
import logging
import shutil
import threading
import time
from collections.abc import Callable
from pathlib import Path

import requests

from gmlst.database._download_policy import (
    _BATCH_SIZE,
    DownloadTool,
    _assert_safe_batch_entry,
    _chunk_pause_seconds,
    _NonRetryableDownloadError,
    _retry_pause_seconds,
    _retry_rounds,
    _short_host,
    _throttle_request,
)
from gmlst.database._download_policy import (
    _is_download_complete as _is_download_complete,
)
from gmlst.database._download_tools import _run_aria2c_batch
from gmlst.database._rate_limit import get_host_gate
from gmlst.database.url_guard import UrlGuardError, assert_public_url

logger = logging.getLogger(__name__)

_MAX_BATCH_SUBPROCESS_TIMEOUT = 3600.0


def download_batch_threadpool_impl(
    pending: list[tuple[str, Path]],
    already_done: int,
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    *,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
    permanent_failures: set[str] | None = None,
    session_factory: Callable[[], requests.Session],
    download_requests_fn: Callable[..., None],
    download_file_fn: Callable[..., None],
    throttle_fn: Callable[[], None] = _throttle_request,
) -> tuple[int, int]:
    """Parallel download using ThreadPoolExecutor with pooled Keep-Alive sessions."""
    if headers and tool not in ("auto", "requests"):
        logger.warning(
            "Forcing download tool 'requests' instead of '%s' because "
            "HTTP headers are present (avoids exposing credentials in "
            "subprocess arguments or dropping headers)",
            tool,
        )
        tool = "requests"
    use_pooled_requests = tool in ("auto", "requests")
    logger.info(
        "Batch downloading %d files with ThreadPoolExecutor "
        "(concurrency: %d, backend: %s) ...",
        len(pending),
        max_concurrent,
        "requests" if use_pooled_requests else tool,
    )

    success_count = already_done
    fail_count = 0
    thread_local = threading.local()
    sessions_lock = threading.Lock()
    failures_lock = threading.Lock()
    created_sessions: list[requests.Session] = []

    def _thread_session() -> requests.Session:
        sess: requests.Session | None = getattr(thread_local, "session", None)
        if sess is None:
            sess = session_factory()
            thread_local.session = sess
            with sessions_lock:
                created_sessions.append(sess)
        return sess

    def _download_one(pair: tuple[str, Path]) -> bool:
        url, dest = pair
        try:
            if use_pooled_requests:
                download_requests_fn(
                    url,
                    dest,
                    timeout=timeout,
                    headers=headers,
                    session=_thread_session(),
                    min_interval=min_interval,
                )
            else:
                throttle_fn()
                get_host_gate(_short_host(url)).wait_turn(
                    min_interval, sleep_fn=time.sleep
                )
                download_file_fn(
                    url,
                    dest,
                    timeout=timeout,
                    tool=tool,
                    max_connections=max_concurrent,
                    headers=headers,
                    min_interval=min_interval,
                )
            return True
        except UrlGuardError:
            raise
        except _NonRetryableDownloadError as exc:
            if permanent_failures is not None:
                with failures_lock:
                    permanent_failures.add(url)
            logger.warning("Failed to download %s: %s", url, exc)
            return False
        except Exception as exc:
            logger.warning("Failed to download %s: %s", url, exc)
            return False

    try:
        with concurrent.futures.ThreadPoolExecutor(
            max_workers=max_concurrent
        ) as executor:
            futures = {executor.submit(_download_one, p): p for p in pending}
            try:
                for future in concurrent.futures.as_completed(futures):
                    if future.result():
                        success_count += 1
                    else:
                        fail_count += 1
            except BaseException:
                for pending_future in futures:
                    pending_future.cancel()
                raise
    finally:
        for sess in created_sessions:
            with contextlib.suppress(Exception):  # best-effort session cleanup
                sess.close()

    logger.info(
        "Batch download complete: %d success, %d failed",
        success_count,
        fail_count,
    )
    return (success_count, fail_count)


def download_with_chunks_impl(
    pending: list[tuple[str, Path]],
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    *,
    min_interval: float = 0.0,
    batch_size: int | None = None,
    permanent_failures: set[str] | None = None,
    default_batch_size: int = _BATCH_SIZE,
    single_batch_fn: Callable[..., tuple[int, int]],
    chunk_pause_fn: Callable[[], float] = _chunk_pause_seconds,
) -> tuple[int, int]:
    """One full pass over *pending*, chunked with pauses for large batches."""
    chunk_limit = batch_size if batch_size and batch_size > 0 else default_batch_size
    if len(pending) <= chunk_limit:
        return single_batch_fn(
            pending,
            max_concurrent,
            timeout,
            tool,
            headers,
            min_interval=min_interval,
            permanent_failures=permanent_failures,
        )

    total_fail = 0
    chunks = [pending[i : i + chunk_limit] for i in range(0, len(pending), chunk_limit)]
    for batch_num, chunk in enumerate(chunks, 1):
        logger.info(
            "Downloading batch %d/%d (%d files) ...",
            batch_num,
            len(chunks),
            len(chunk),
        )
        _successes, f = single_batch_fn(
            chunk,
            max_concurrent,
            timeout,
            tool,
            headers,
            min_interval=min_interval,
            permanent_failures=permanent_failures,
        )
        total_fail += f
        if (
            permanent_failures is not None
            and chunk
            and all(u in permanent_failures for u, _ in chunk)
        ):
            logger.warning(
                "Batch %d failed with %d non-retryable HTTP client errors; "
                "aborting remaining batches",
                batch_num,
                len(chunk),
            )
            remaining_skipped = sum(len(c) for c in chunks[batch_num:])
            for skipped_chunk in chunks[batch_num:]:
                for skipped_url, _ in skipped_chunk:
                    permanent_failures.add(skipped_url)
            total_fail += remaining_skipped
            break
        if f > 0:
            logger.warning(
                "Batch %d had %d failures, continuing to next batch",
                batch_num,
                f,
            )
        if batch_num < len(chunks):
            pause = chunk_pause_fn()
            if pause > 0:
                logger.info(
                    "Pausing %.0fs before next batch "
                    "(rate-limit protection; override with "
                    "GMLST_DOWNLOAD_CHUNK_PAUSE) ...",
                    pause,
                )
                time.sleep(pause)
    return (len(pending) - total_fail, total_fail)


def download_single_batch_impl(
    pending: list[tuple[str, Path]],
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    *,
    min_interval: float = 0.0,
    permanent_failures: set[str] | None = None,
    validate_url: Callable[[str], None] = assert_public_url,
    download_requests_fn: Callable[..., None],
    download_file_fn: Callable[..., None],
    threadpool_fn: Callable[..., tuple[int, int]],
) -> tuple[int, int]:
    """Download one validated chunk via single-file, threadpool, or aria2c -i."""
    if not pending:
        return (0, 0)

    for url, dest in pending:
        _assert_safe_batch_entry(url, dest)
        validate_url(url)

    # Never pass auth headers via subprocess CLI argv (visible to ps) or drop
    # them on explicit external/httpx backends; always force Python requests.
    if headers and tool != "requests":
        if tool != "auto":
            logger.warning(
                "Forcing download tool 'requests' instead of '%s' because "
                "HTTP headers are present (avoids exposing credentials in "
                "subprocess arguments or dropping headers)",
                tool,
            )
        tool = "requests"

    # Single file: use regular download
    if len(pending) == 1:
        url, dest = pending[0]
        try:
            if tool == "requests":
                download_requests_fn(
                    url,
                    dest,
                    timeout=timeout,
                    headers=headers,
                    min_interval=min_interval,
                )
            else:
                download_file_fn(
                    url,
                    dest,
                    timeout=timeout,
                    tool=tool,
                    max_connections=max_concurrent,
                    headers=headers,
                    min_interval=min_interval,
                )
            return (1, 0)
        except UrlGuardError:
            raise
        except _NonRetryableDownloadError as exc:
            if permanent_failures is not None:
                permanent_failures.add(url)
            logger.warning("Single-file download failed for %s: %s", url, exc)
            return (0, 1)
        except Exception as exc:
            logger.warning("Single-file download failed for %s: %s", url, exc)
            return (0, 1)

    if headers:
        return threadpool_fn(
            pending,
            0,
            max_concurrent,
            timeout,
            "requests",
            headers=headers,
            min_interval=min_interval,
            permanent_failures=permanent_failures,
        )

    if tool != "auto" and tool != "aria2c":
        logger.info("Batch mode using selected tool '%s' via ThreadPoolExecutor", tool)
        return threadpool_fn(
            pending,
            0,
            max_concurrent,
            timeout,
            tool,
            headers=headers,
            min_interval=min_interval,
            permanent_failures=permanent_failures,
        )

    # Check if aria2c is available
    if not shutil.which("aria2c"):
        if tool == "aria2c":
            raise RuntimeError("Requested download tool not found in PATH: aria2c")
        logger.warning("aria2c not found, using ThreadPoolExecutor")
        return threadpool_fn(
            pending,
            0,
            max_concurrent,
            timeout,
            tool,
            headers=headers,
            min_interval=min_interval,
            permanent_failures=permanent_failures,
        )

    concurrency = max(1, max_concurrent)
    waves = max(1, (len(pending) + concurrency - 1) // concurrency)
    batch_timeout = min(_MAX_BATCH_SUBPROCESS_TIMEOUT, max(timeout, timeout * waves))
    return _run_aria2c_batch(
        pending, max_concurrent, tool, headers, timeout=batch_timeout
    )


def download_files_batch_impl(
    url_dest_pairs: list[tuple[str, Path]],
    *,
    max_concurrent: int,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    min_interval: float,
    batch_size: int | None,
    with_chunks_fn: Callable[..., tuple[int, int]],
    retry_rounds_fn: Callable[[], int] = _retry_rounds,
    retry_pause_fn: Callable[[], float] = _retry_pause_seconds,
) -> tuple[int, int]:
    """Download multiple files in parallel, retrying transient failures."""
    if not url_dest_pairs:
        return (0, 0)

    pending = [
        (url, dest) for url, dest in url_dest_pairs if not _is_download_complete(dest)
    ]
    already_done = len(url_dest_pairs) - len(pending)

    if already_done > 0:
        logger.info("Skipping %d already downloaded files", already_done)

    if not pending:
        return (already_done, 0)

    rounds = retry_rounds_fn()
    permanent_failures: set[str] = set()
    for attempt in range(rounds + 1):
        if attempt > 0:
            pause = retry_pause_fn()
            logger.warning(
                "Retry round %d/%d: %d file(s) still missing — pausing %.0fs "
                "(override with GMLST_DOWNLOAD_RETRY_PAUSE) ...",
                attempt,
                rounds,
                len(pending),
                pause,
            )
            time.sleep(pause)
        with_chunks_fn(
            pending,
            max_concurrent,
            timeout,
            tool,
            headers,
            min_interval=min_interval,
            batch_size=batch_size,
            permanent_failures=permanent_failures,
        )
        pending = [
            (url, dest)
            for url, dest in pending
            if not _is_download_complete(dest) and url not in permanent_failures
        ]
        if not pending:
            break

    final_missing = sum(
        1 for _url, dest in url_dest_pairs if not _is_download_complete(dest)
    )
    return (len(url_dest_pairs) - final_missing, final_missing)
