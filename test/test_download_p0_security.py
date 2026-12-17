"""Regression tests for P0 download security, SSRF propagation, and atomic writes."""

from __future__ import annotations

import asyncio
import socket
import subprocess
import sys
import types
from collections.abc import AsyncIterator, Callable, Iterator
from pathlib import Path
from types import TracebackType
from typing import Any

import pytest
import requests

import gmlst.database._download_batch as dl_batch
import gmlst.database._download_tools as dl_tools
import gmlst.database.download as dl
from gmlst.database._rate_limit import reset_rate_gates
from gmlst.database.url_guard import UrlGuardError


@pytest.fixture(autouse=True)
def _offline_dns_and_gates(monkeypatch: pytest.MonkeyPatch) -> None:
    """Resolve example.com without live DNS and isolate rate-limit gates."""
    reset_rate_gates()
    monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_ROUNDS", "2")
    monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_PAUSE", "0")
    monkeypatch.setenv("GMLST_DOWNLOAD_CHUNK_PAUSE", "0")

    def _fake_getaddrinfo(
        host: Any, _port: Any, *_args: Any, **_kwargs: Any
    ) -> list[Any]:
        if host == "example.com":
            return [(socket.AF_INET, socket.SOCK_STREAM, 0, "", ("93.184.216.34", 0))]
        raise OSError(f"unexpected DNS lookup in offline test: {host}")

    monkeypatch.setattr(
        "gmlst.database.url_guard.socket.getaddrinfo", _fake_getaddrinfo
    )


# ---------------------------------------------------------------------------
# SSRF UrlGuardError propagation (never retried or swallowed)
# ---------------------------------------------------------------------------


def test_fetch_json_propagates_url_guard_error_without_retry(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    attempts = 0
    sleeps: list[float] = []

    class _RedirectSession:
        def get(self, *_args: object, **_kwargs: object) -> object:
            nonlocal attempts
            attempts += 1
            raise UrlGuardError("redirect to 169.254.169.254 blocked")

        def __enter__(self) -> _RedirectSession:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

    monkeypatch.setattr(dl, "_public_session", _RedirectSession)
    monkeypatch.setattr(dl.time, "sleep", sleeps.append)

    with pytest.raises(UrlGuardError, match="169.254.169.254"):
        dl.fetch_json("https://example.com/api", retries=3, retry_delay=1.0)

    assert attempts == 1
    assert sleeps == []


def test_download_file_auto_propagates_url_guard_error_without_fallback(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(dl.shutil, "which", lambda _name: None)

    async def _guard_fail(_url: str, _dest: Path, _timeout: float) -> bool:
        raise UrlGuardError("redirect blocked")

    def _requests_must_not_run(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("requests fallback must not run after UrlGuardError")

    monkeypatch.setattr(dl, "_try_httpx_async", _guard_fail)
    monkeypatch.setattr(dl, "download_file_requests", _requests_must_not_run)

    with pytest.raises(UrlGuardError, match="redirect blocked"):
        dl.download_file("https://example.com/file.tfa", tmp_path / "file.tfa")


@pytest.mark.parametrize("count", [1, 2])
def test_download_files_batch_propagates_url_guard_error_without_retry(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    count: int,
) -> None:
    calls = 0

    def _guard_fail(*_args: object, **_kwargs: object) -> None:
        nonlocal calls
        calls += 1
        raise UrlGuardError("redirect to 127.0.0.1 blocked")

    monkeypatch.setattr(dl, "download_file_requests", _guard_fail)
    pairs = [
        (f"https://example.com/f{i}.tfa", tmp_path / f"f{i}.tfa") for i in range(count)
    ]

    with pytest.raises(UrlGuardError, match="127.0.0.1"):
        dl.download_files_batch(pairs, tool="requests", max_concurrent=1)

    assert 1 <= calls <= count


# ---------------------------------------------------------------------------
# httpx redirect hook + atomic write
# ---------------------------------------------------------------------------


def _install_fake_httpx(
    monkeypatch: pytest.MonkeyPatch,
    *,
    hops: list[str],
    chunks: list[bytes],
    fail_after_first_chunk: bool = False,
) -> dict[str, Any]:
    recorded: dict[str, Any] = {}

    class _FakeRequest:
        def __init__(self, url: str) -> None:
            self.url = url

    class _FakeResponse:
        status_code = 200
        headers: dict[str, str] = {}

        def raise_for_status(self) -> None:
            return None

        async def aiter_bytes(self, _size: int) -> AsyncIterator[bytes]:
            for idx, chunk in enumerate(chunks):
                yield chunk
                if fail_after_first_chunk and idx == 0:
                    raise OSError("connection dropped mid-stream")

    class _FakeStreamCM:
        def __init__(
            self, request_hooks: list[Callable[[Any], Any]], initial_url: str
        ) -> None:
            self._hooks = request_hooks
            self._initial_url = initial_url

        async def __aenter__(self) -> _FakeResponse:
            for hop_url in [self._initial_url, *hops]:
                req = _FakeRequest(hop_url)
                for hook in self._hooks:
                    await hook(req)
            return _FakeResponse()

        async def __aexit__(
            self,
            _exc_type: type[BaseException] | None,
            _exc: BaseException | None,
            _tb: TracebackType | None,
        ) -> None:
            return None

    class _FakeAsyncClient:
        def __init__(self, **kwargs: Any) -> None:
            recorded["client_kwargs"] = kwargs
            hooks = kwargs.get("event_hooks") or {}
            self._request_hooks: list[Callable[[Any], Any]] = list(
                hooks.get("request") or []
            )

        async def __aenter__(self) -> _FakeAsyncClient:
            return self

        async def __aexit__(self, *_args: object) -> None:
            return None

        def stream(self, _method: str, url: str) -> _FakeStreamCM:
            return _FakeStreamCM(self._request_hooks, url)

    fake_module = types.ModuleType("httpx")
    fake_module.AsyncClient = _FakeAsyncClient  # type: ignore[attr-defined]  # synthetic module stub for optional httpx
    monkeypatch.setitem(sys.modules, "httpx", fake_module)
    return recorded


def test_httpx_async_blocks_private_redirect_hop(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    recorded = _install_fake_httpx(
        monkeypatch,
        hops=["http://169.254.169.254/latest/meta-data/"],
        chunks=[b"secret"],
    )
    dest = tmp_path / "out.tfa"

    with pytest.raises(UrlGuardError, match="169.254.169.254"):
        asyncio.run(dl_tools._try_httpx_async("https://example.com/start", dest, 10.0))

    assert "request" in recorded["client_kwargs"]["event_hooks"]
    assert not dest.exists()
    assert list(tmp_path.iterdir()) == []


def test_httpx_async_atomic_write_and_cleanup(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "out.tfa"
    dest.write_bytes(b"existing-good")
    sidecar = tmp_path / "out.tfa.aria2"
    sidecar.write_text("stale")

    _install_fake_httpx(
        monkeypatch,
        hops=[],
        chunks=[b"partial", b"rest"],
        fail_after_first_chunk=True,
    )
    ok = asyncio.run(dl_tools._try_httpx_async("https://example.com/f", dest, 10.0))
    assert ok is False
    assert dest.read_bytes() == b"existing-good"
    assert list(tmp_path.glob("*.tmp")) == []

    _install_fake_httpx(monkeypatch, hops=[], chunks=[b"new-content"])
    ok = asyncio.run(dl_tools._try_httpx_async("https://example.com/f", dest, 10.0))
    assert ok is True
    assert dest.read_bytes() == b"new-content"
    assert not sidecar.exists()
    assert list(tmp_path.glob("*.tmp")) == []


# ---------------------------------------------------------------------------
# Auth headers always force requests
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("tool", ["aria2c", "curl", "wget", "httpx"])
def test_download_file_forces_requests_when_headers_present(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    tmp_path: Path,
    tool: dl.DownloadTool,
) -> None:
    monkeypatch.setattr(dl.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(
        dl.subprocess,
        "run",
        lambda *_a, **_k: pytest.fail("external subprocess must not run with headers"),
    )
    captured: list[dict[str, Any]] = []

    def _fake_requests(url: str, dest: Path, **kwargs: Any) -> None:
        captured.append({"url": url, "dest": dest, **kwargs})
        dest.write_bytes(b"ok")

    monkeypatch.setattr(dl, "download_file_requests", _fake_requests)
    headers = {"X-API-Key": "super-secret"}
    dest = tmp_path / "profile.txt"

    with caplog.at_level("WARNING", logger=dl_tools.__name__):
        dl.download_file(
            "https://example.com/profile.txt", dest, tool=tool, headers=headers
        )

    assert len(captured) == 1
    assert captured[0]["headers"] == headers
    assert "Forcing download tool 'requests'" in caplog.text


@pytest.mark.parametrize("tool", ["auto", "requests"])
def test_download_file_headers_auto_or_requests_no_warning(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    tmp_path: Path,
    tool: dl.DownloadTool,
) -> None:
    monkeypatch.setattr(dl, "download_file_requests", lambda *_a, **_k: None)

    with caplog.at_level("WARNING", logger=dl_tools.__name__):
        dl.download_file(
            "https://example.com/p",
            tmp_path / "p",
            tool=tool,
            headers={"X-API-Key": "k"},
        )

    assert caplog.text == ""


@pytest.mark.parametrize("tool", ["aria2c", "curl", "wget", "httpx"])
@pytest.mark.parametrize("count", [1, 2])
def test_download_files_batch_forces_requests_when_headers_present(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    tmp_path: Path,
    tool: dl.DownloadTool,
    count: int,
) -> None:
    monkeypatch.setattr(dl.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(
        dl.subprocess,
        "run",
        lambda *_a, **_k: pytest.fail("external subprocess must not run with headers"),
    )
    seen_headers: list[dict[str, str] | None] = []

    def _fake_requests(_url: str, dest: Path, **kwargs: Any) -> None:
        seen_headers.append(kwargs.get("headers"))
        dest.write_text(">a\nACGT\n")

    monkeypatch.setattr(dl, "download_file_requests", _fake_requests)
    headers = {"X-API-Key": "batch-secret"}
    pairs = [
        (f"https://example.com/L{i}.tfa", tmp_path / f"L{i}.tfa") for i in range(count)
    ]

    with caplog.at_level("WARNING", logger=dl_batch.__name__):
        ok, fail = dl.download_files_batch(
            pairs, tool=tool, headers=headers, max_concurrent=2
        )

    assert (ok, fail) == (count, 0)
    assert seen_headers == [headers] * count
    assert "Forcing download tool 'requests'" in caplog.text


# ---------------------------------------------------------------------------
# Atomic writes and temp-file cleanup
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("exc", "expected"),
    [
        (requests.ConnectionError("reset"), RuntimeError),
        (OSError("disk error"), OSError),
        (KeyboardInterrupt(), KeyboardInterrupt),
    ],
)
def test_download_file_requests_atomic_cleanup_on_failure(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    exc: BaseException,
    expected: type[BaseException],
) -> None:
    dest = tmp_path / "locus.tfa"
    dest.write_bytes(b"original")

    class _FakeResp:
        def raise_for_status(self) -> None:
            return None

        def iter_content(self, chunk_size: int = 1024) -> Iterator[bytes]:
            yield b"partial-"
            raise exc

        def close(self) -> None:
            return None

    class _FakeSession:
        def get(self, *_args: object, **_kwargs: object) -> _FakeResp:
            return _FakeResp()

        def __enter__(self) -> _FakeSession:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

    monkeypatch.setattr(dl, "_public_session", _FakeSession)

    with pytest.raises(expected):
        dl.download_file_requests(
            "https://example.com/locus.tfa", dest, retries=1, retry_delay=0
        )

    assert dest.read_bytes() == b"original"
    assert list(tmp_path.glob("*.tmp")) == []


def test_download_file_requests_success_replaces_atomically_and_removes_aria2(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "locus.tfa"
    dest.write_bytes(b"stale-partial")
    sidecar = tmp_path / "locus.tfa.aria2"
    sidecar.write_text("control")

    class _FakeResp:
        def raise_for_status(self) -> None:
            return None

        def iter_content(self, chunk_size: int = 1024) -> Iterator[bytes]:
            # During streaming, dest must still hold the previous contents.
            assert dest.read_bytes() == b"stale-partial"
            assert len(list(tmp_path.glob("*.tmp"))) == 1
            yield b"complete-data"

        def close(self) -> None:
            return None

    class _FakeSession:
        def get(self, *_args: object, **_kwargs: object) -> _FakeResp:
            return _FakeResp()

        def __enter__(self) -> _FakeSession:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

    monkeypatch.setattr(dl, "_public_session", _FakeSession)

    dl.download_file_requests("https://example.com/locus.tfa", dest, retries=1)

    assert dest.read_bytes() == b"complete-data"
    assert not sidecar.exists()
    assert list(tmp_path.glob("*.tmp")) == []


@pytest.mark.parametrize(
    ("tool_fn", "tool_name", "output_flag"),
    [
        (dl_tools._try_curl, "curl", "--output"),
        (dl_tools._try_wget, "wget", "--output-document"),
    ],
)
def test_curl_and_wget_atomic_write_and_cleanup(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    tool_fn: Callable[..., bool],
    tool_name: str,
    output_flag: str,
) -> None:
    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: f"/usr/bin/{tool_name}")
    dest = tmp_path / "data.tfa"
    dest.write_bytes(b"keep-me")
    sidecar = tmp_path / "data.tfa.aria2"
    sidecar.write_text("stale")

    def _fail_run(
        cmd: list[str], **_kwargs: object
    ) -> subprocess.CompletedProcess[str]:
        out = Path(cmd[cmd.index(output_flag) + 1])
        assert out != dest
        assert out.parent == dest.parent
        out.write_bytes(b"truncated")
        return subprocess.CompletedProcess(cmd, 1)

    monkeypatch.setattr(dl_tools.subprocess, "run", _fail_run)
    assert tool_fn("https://example.com/data.tfa", dest) is False
    assert dest.read_bytes() == b"keep-me"
    assert list(tmp_path.glob("*.tmp")) == []

    def _ok_run(cmd: list[str], **_kwargs: object) -> subprocess.CompletedProcess[str]:
        out = Path(cmd[cmd.index(output_flag) + 1])
        assert out != dest
        assert out.parent == dest.parent
        out.write_bytes(b"fresh")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(dl_tools.subprocess, "run", _ok_run)
    assert tool_fn("https://example.com/data.tfa", dest) is True
    assert dest.read_bytes() == b"fresh"
    assert not sidecar.exists()
    assert list(tmp_path.glob("*.tmp")) == []


def test_download_file_explicit_curl_failure_preserves_existing_dest(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(dl.shutil, "which", lambda _name: "/usr/bin/curl")
    monkeypatch.setattr(
        dl.subprocess,
        "run",
        lambda cmd, **_k: subprocess.CompletedProcess(cmd, 22),
    )
    dest = tmp_path / "data.tfa"
    dest.write_bytes(b"existing")

    with pytest.raises(RuntimeError, match="Requested download tool failed: curl"):
        dl.download_file("https://example.com/data.tfa", dest, tool="curl")

    assert dest.read_bytes() == b"existing"
    assert list(tmp_path.glob("*.tmp")) == []


def test_try_aria2c_keeps_resume_semantics(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: "/usr/bin/aria2c")
    captured_cmd: list[str] = []

    def _fake_run(
        cmd: list[str], **_kwargs: object
    ) -> subprocess.CompletedProcess[str]:
        captured_cmd.extend(cmd)
        return subprocess.CompletedProcess(cmd, 1)

    monkeypatch.setattr(dl_tools.subprocess, "run", _fake_run)
    dest = tmp_path / "archive.zip"
    dest.write_bytes(b"partial")
    sidecar = tmp_path / "archive.zip.aria2"
    sidecar.write_text("state")

    assert dl_tools._try_aria2c("https://example.com/archive.zip", dest) is False
    assert "--continue=true" in captured_cmd
    assert "--file-allocation=none" in captured_cmd
    assert "--auto-file-renaming=false" in captured_cmd
    assert "--allow-overwrite=true" in captured_cmd
    assert dest.exists()
    assert sidecar.exists()
