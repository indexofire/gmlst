"""External CLI download backends (aria2c, curl, wget) and httpx async streaming."""

from __future__ import annotations

import asyncio
import logging
import os
import shutil
import subprocess
import tempfile
from collections.abc import Callable, Coroutine
from pathlib import Path
from typing import Any

from gmlst.database._download_policy import (
    _CHUNK_SIZE,
    DownloadTool,
    _cleanup_partial_download,
    _is_download_complete,
    _short_host,
)
from gmlst.database._rate_limit import (
    _RateLimitDetectedError,
    get_host_gate,
    host_was_rate_limited,
    parse_retry_after,
)
from gmlst.database.url_guard import UrlGuardError, assert_public_url

logger = logging.getLogger(__name__)

_DEFAULT_TOOL_TIMEOUT = 300.0
_DEFAULT_BATCH_TOOL_TIMEOUT = 1800.0


def _try_aria2c(
    url: str,
    dest: Path,
    *,
    silent: bool = True,
    headers: dict[str, str] | None = None,
    timeout: float = _DEFAULT_TOOL_TIMEOUT,
) -> bool:
    if not shutil.which("aria2c"):
        return False
    # Single connection per server: allele FASTA/profile files are small, so
    # extra parallel connections only multiply the request rate and trip
    # provider rate limiters (PubMLST bans bursty IPs).
    per_server = 1
    cmd = [
        "aria2c",
        "--continue=true",
        f"--max-connection-per-server={per_server}",
        f"--split={per_server}",
        "--file-allocation=none",
        "--auto-file-renaming=false",
        "--allow-overwrite=true",
        "--out",
        dest.name,
        "--dir",
        str(dest.parent),
    ]
    if headers:
        for key, value in headers.items():
            cmd.append(f"--header={key}: {value}")
    cmd.append(url)
    try:
        result = subprocess.run(
            cmd,
            stdout=subprocess.DEVNULL if silent else None,
            stderr=subprocess.DEVNULL if silent else None,
            timeout=timeout,
        )
    except subprocess.TimeoutExpired:
        logger.warning("aria2c timed out after %.1fs for %s", timeout, url)
        return False
    return result.returncode == 0 and _is_download_complete(dest)


def _try_curl(
    url: str,
    dest: Path,
    *,
    silent: bool = True,
    headers: dict[str, str] | None = None,
    timeout: float = _DEFAULT_TOOL_TIMEOUT,
) -> bool:
    if not shutil.which("curl"):
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=dest.parent, prefix=f"{dest.name}.", suffix=".tmp"
    )
    os.close(fd)
    tmp_path = Path(tmp_name)
    try:
        cmd = [
            "curl",
            "--fail",
            "--location",
            "--progress-bar",
            "--output",
            str(tmp_path),
        ]
        if headers:
            for key, value in headers.items():
                cmd.extend(["-H", f"{key}: {value}"])
        if silent:
            cmd.extend(["-w", "%{http_code}"])
        cmd.append(url)
        try:
            result = subprocess.run(
                cmd,
                stdout=subprocess.PIPE if silent else None,
                stderr=subprocess.DEVNULL if silent else None,
                timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            logger.warning("curl timed out after %.1fs for %s", timeout, url)
            return False
        if silent and result.returncode != 0:
            status_out = (result.stdout or b"").strip()
            if status_out.endswith(b"429"):
                raise _RateLimitDetectedError(30.0)
        if result.returncode == 0 and tmp_path.exists():
            os.replace(tmp_path, dest)
            Path(f"{dest}.aria2").unlink(missing_ok=True)
            return True
        return False
    finally:
        tmp_path.unlink(missing_ok=True)


def _try_wget(
    url: str,
    dest: Path,
    *,
    silent: bool = True,
    headers: dict[str, str] | None = None,
    timeout: float = _DEFAULT_TOOL_TIMEOUT,
) -> bool:
    if not shutil.which("wget"):
        return False
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=dest.parent, prefix=f"{dest.name}.", suffix=".tmp"
    )
    os.close(fd)
    tmp_path = Path(tmp_name)
    try:
        cmd = [
            "wget",
            "--show-progress",
            "--progress=bar:force",
            "--output-document",
            str(tmp_path),
        ]
        if headers:
            for key, value in headers.items():
                cmd.extend(["--header", f"{key}: {value}"])
        cmd.append(url)
        try:
            result = subprocess.run(
                cmd,
                stdout=subprocess.DEVNULL if silent else None,
                stderr=subprocess.DEVNULL if silent else None,
                timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            logger.warning("wget timed out after %.1fs for %s", timeout, url)
            return False
        if result.returncode == 0 and tmp_path.exists():
            os.replace(tmp_path, dest)
            Path(f"{dest}.aria2").unlink(missing_ok=True)
            return True
        return False
    finally:
        tmp_path.unlink(missing_ok=True)


async def _try_httpx_async(url: str, dest: Path, timeout: float) -> bool:
    """Download with httpx async + Rich progress bar. Returns True on success."""
    try:
        import httpx  # type: ignore[import-not-found]  # httpx is an optional dependency, guarded by try/except ImportError
        from rich.console import Console
        from rich.progress import (
            BarColumn,
            DownloadColumn,
            Progress,
            TextColumn,
            TimeRemainingColumn,
            TransferSpeedColumn,
        )
    except ImportError:
        logger.debug("httpx or rich not available")
        return False

    async def _guard_request(request: Any) -> None:
        assert_public_url(str(request.url))

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_path: Path | None = None
    try:
        async with httpx.AsyncClient(
            follow_redirects=True,
            timeout=timeout,
            event_hooks={"request": [_guard_request]},
        ) as client:
            progress = Progress(
                TextColumn("[bold blue]{task.fields[filename]}"),
                BarColumn(),
                DownloadColumn(),
                TransferSpeedColumn(),
                TimeRemainingColumn(),
                console=Console(stderr=True),
                redirect_stdout=False,
            )
            with progress:
                task_id = progress.add_task(
                    "Downloading", total=None, filename=dest.name
                )
                async with client.stream("GET", url) as resp:
                    if resp.status_code == 429:
                        ra = parse_retry_after(resp.headers.get("Retry-After"))
                        raise _RateLimitDetectedError(ra if ra is not None else 30.0)
                    resp.raise_for_status()
                    total = int(resp.headers.get("content-length", 0))
                    if total:
                        progress.update(task_id, total=total)
                    fd, tmp_name = tempfile.mkstemp(
                        dir=dest.parent, prefix=f"{dest.name}.", suffix=".tmp"
                    )
                    tmp_path = Path(tmp_name)
                    with os.fdopen(fd, "wb") as f:
                        async for chunk in resp.aiter_bytes(_CHUNK_SIZE):
                            f.write(chunk)
                            progress.update(task_id, advance=len(chunk))
        if tmp_path is not None and tmp_path.exists():
            os.replace(tmp_path, dest)
            Path(f"{dest}.aria2").unlink(missing_ok=True)
            return True
        return False
    except (UrlGuardError, _RateLimitDetectedError):
        raise
    except Exception as exc:
        logger.debug("httpx download failed: %s", exc)
        return False
    finally:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)


def download_with_tool_fallback(
    url: str,
    dest: Path,
    *,
    timeout: float,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    min_interval: float,
    validate_url: Callable[[str], None],
    requests_fallback: Callable[..., None],
    aria2c_fn: Callable[..., bool] = _try_aria2c,
    curl_fn: Callable[..., bool] = _try_curl,
    wget_fn: Callable[..., bool] = _try_wget,
    httpx_async_fn: Callable[[str, Path, float], Coroutine[Any, Any, bool]] = (
        _try_httpx_async
    ),
    cleanup_fn: Callable[..., None] = _cleanup_partial_download,
) -> None:
    """Download *url* to *dest* through the layered tool/httpx/requests strategy."""
    # SSRF guard: validate the URL *before* handing it to any backend so a
    # value that came from an external API response can never reach an
    # internal network. UrlGuardError propagates to the caller unchanged.
    validate_url(url)

    dest.parent.mkdir(parents=True, exist_ok=True)

    req_headers = headers or {}
    host = _short_host(url)

    # Credential headers must not leak into the process argument list
    # (visible to other local users via ps on shared machines) or be silently
    # dropped by explicit backends, so always route authenticated downloads
    # through requests.
    # Likewise, once a host has returned HTTP 429, go straight to requests so
    # the shared cooldown gate and Retry-After handling govern all retries.
    if req_headers:
        if tool not in ("auto", "requests"):
            logger.warning(
                "Forcing download tool 'requests' instead of '%s' because "
                "HTTP headers are present (avoids exposing credentials in "
                "subprocess arguments or dropping headers)",
                tool,
            )
        tool = "requests"
    elif tool == "auto" and host_was_rate_limited(host):
        tool = "requests"

    backends: list[tuple[str, Callable[[], bool]]] = [
        (
            "aria2c",
            lambda: aria2c_fn(
                url,
                dest,
                silent=True,
                headers=req_headers or None,
                timeout=timeout,
            ),
        ),
        (
            "curl",
            lambda: curl_fn(
                url,
                dest,
                headers=req_headers or None,
                timeout=timeout,
            ),
        ),
        (
            "wget",
            lambda: wget_fn(
                url,
                dest,
                headers=req_headers or None,
                timeout=timeout,
            ),
        ),
        ("httpx", lambda: asyncio.run(httpx_async_fn(url, dest, timeout))),
    ]

    if tool == "requests":
        requests_fallback(
            url,
            dest,
            timeout=timeout,
            headers=req_headers or None,
            min_interval=min_interval,
        )
        return

    if tool != "auto":
        selected = next((item for item in backends if item[0] == tool), None)
        if selected is None:
            raise RuntimeError(f"Unknown download tool: {tool}")
        name, fn = selected
        if name != "httpx" and not shutil.which(name):
            raise RuntimeError(f"Requested download tool not found in PATH: {name}")
        if name == "aria2c":
            ok = aria2c_fn(url, dest, silent=False, timeout=timeout)
        elif name == "curl":
            ok = curl_fn(url, dest, silent=False, timeout=timeout)
        elif name == "wget":
            ok = wget_fn(url, dest, silent=False, timeout=timeout)
        else:
            ok = bool(fn())
        if ok:
            return
        cleanup_fn(dest, backend=name)
        raise RuntimeError(f"Requested download tool failed: {name} ({url})")

    for name, fn in backends:
        if name != "httpx" and not shutil.which(name):
            logger.debug("Skipping %s (not found)", name)
            continue
        logger.info("Downloading via %s ...", name)
        try:
            if fn():
                return
            logger.warning("%s failed, trying next ...", name)
        except _RateLimitDetectedError as exc:
            gate = get_host_gate(host)
            wait, pace, should_log = gate.report_rate_limit(exc.wait_seconds)
            if should_log:
                logger.warning(
                    "Rate-limited by %s (HTTP 429 via %s) — switching to "
                    "requests with %.0fs cooldown (pace %.2fs/req)",
                    host,
                    name,
                    wait,
                    pace,
                )
            cleanup_fn(dest, backend=name)
            break
        except UrlGuardError:
            cleanup_fn(dest, backend=name)
            raise
        except Exception as exc:
            logger.warning("%s error: %s, trying next ...", name, exc)
        cleanup_fn(dest, backend=name)

    logger.info("Falling back to requests (with retry) ...")
    requests_fallback(
        url,
        dest,
        timeout=timeout,
        headers=req_headers or None,
        min_interval=min_interval,
    )


def _run_aria2c_batch(
    pending: list[tuple[str, Path]],
    max_concurrent: int,
    tool: DownloadTool,
    headers: dict[str, str] | None,
    *,
    timeout: float = _DEFAULT_BATCH_TOOL_TIMEOUT,
) -> tuple[int, int]:
    """Download *pending* files into a shared directory using ``aria2c -i``."""
    # All files must go to same directory for aria2c -i
    dest_dir = pending[0][1].parent
    dest_dir.mkdir(parents=True, exist_ok=True)

    # Build aria2c input file: URL per line, followed by out=filename
    input_lines: list[str] = []
    for url, dest in pending:
        input_lines.append(url)
        input_lines.append(f"  out={dest.name}")

    with tempfile.NamedTemporaryFile(mode="w", suffix=".txt", delete=False) as f:
        f.write("\n".join(input_lines))
        input_file = Path(f.name)

    try:
        logger.info(
            "Batch downloading %d files with aria2c (concurrency: %d) ...",
            len(pending),
            max_concurrent,
        )
        show_progress = tool == "aria2c"
        aria_cmd = [
            "aria2c",
            "--input-file",
            str(input_file),
            "--dir",
            str(dest_dir),
            "--continue=true",
            # Single connection per file: the per-request rate matters far
            # more than per-file parallelism for small allele FASTAs, and
            # multi-connection splits multiply the request burst that gets
            # gmlst IPs banned by provider rate limiters.
            "--max-connection-per-server=1",
            "--split=1",
            "--max-concurrent-downloads",
            str(max_concurrent),
            "--max-tries=5",
            "--retry-wait=3",
            "--connect-timeout=30",
            "--timeout=120",
            "--auto-file-renaming=false",
            "--allow-overwrite=true",
            "--summary-interval=10",
        ]
        if headers:
            for key, value in headers.items():
                aria_cmd.append(f"--header={key}: {value}")
        try:
            result = subprocess.run(
                aria_cmd,
                stdout=None if show_progress else subprocess.DEVNULL,
                stderr=None if show_progress else subprocess.DEVNULL,
                timeout=timeout,
            )
        except subprocess.TimeoutExpired:
            logger.warning("aria2c batch download timed out after %.1fs", timeout)
            success = sum(1 for _, d in pending if _is_download_complete(d))
            return (success, len(pending) - success)

        if result.returncode != 0:
            logger.warning(
                "aria2c batch download failed with exit code %d", result.returncode
            )
            success = sum(1 for _, d in pending if _is_download_complete(d))
            return (success, len(pending) - success)

        success, fail = 0, 0
        for url, dest in pending:
            if _is_download_complete(dest):
                success += 1
            else:
                fail += 1
                logger.warning("Failed to download: %s", url)

        logger.info("Batch download complete: %d success, %d failed", success, fail)
        return (success, fail)

    finally:
        input_file.unlink(missing_ok=True)
