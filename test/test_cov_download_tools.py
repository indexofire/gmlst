"""Unit tests covering external CLI downloaders, httpx streaming, and fallbacks."""

from __future__ import annotations

import asyncio
import subprocess
import sys
import types
from collections.abc import AsyncIterator
from pathlib import Path
from typing import Any

import pytest

import gmlst.database._download_tools as dl_tools
from gmlst.database._rate_limit import (
    _RateLimitDetectedError,
    get_host_gate,
    reset_rate_gates,
)
from gmlst.database.url_guard import UrlGuardError


@pytest.fixture(autouse=True)
def _reset_rate_limit_state() -> None:
    reset_rate_gates()


def test_try_aria2c_missing_headers_and_success(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "locus.tfa"

    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: None)
    assert dl_tools._try_aria2c("https://example.com/locus.tfa", dest) is False

    seen_cmds: list[list[str]] = []
    seen_kwargs: list[dict[str, Any]] = []

    def _fake_run(
        cmd: list[str],
        **kwargs: Any,
    ) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd)
        seen_kwargs.append(kwargs)
        dest.write_text(">L1_1\nATGC\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: "/usr/bin/aria2c")
    monkeypatch.setattr(dl_tools.subprocess, "run", _fake_run)

    ok = dl_tools._try_aria2c(
        "https://example.com/locus.tfa",
        dest,
        silent=False,
        headers={"X-Token": "abc"},
    )
    assert ok is True
    assert "--header=X-Token: abc" in seen_cmds[0]
    assert seen_kwargs[0]["stdout"] is None
    assert seen_kwargs[0]["stderr"] is None


def test_try_curl_missing_headers_429_and_success(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "locus.tfa"

    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: None)
    assert dl_tools._try_curl("https://example.com/locus.tfa", dest) is False

    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: "/usr/bin/curl")

    # HTTP 429 in silent mode raises _RateLimitDetectedError and cleans up temp file.
    def _run_429(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[bytes]:
        return subprocess.CompletedProcess(cmd, 22, stdout=b"429")

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_429)
    with pytest.raises(_RateLimitDetectedError) as exc_info:
        dl_tools._try_curl(
            "https://example.com/locus.tfa",
            dest,
            silent=True,
            headers={"Authorization": "Bearer secret"},
        )
    assert exc_info.value.wait_seconds == 30.0
    assert list(tmp_path.iterdir()) == []

    # Non-429 failure returns False and cleans up temp file.
    monkeypatch.setattr(
        dl_tools.subprocess,
        "run",
        lambda cmd, **_kw: subprocess.CompletedProcess(cmd, 22, stdout=b"500"),
    )
    assert dl_tools._try_curl("https://example.com/locus.tfa", dest) is False

    # Success writes to temp path, moves to dest, removes stale .aria2, passes headers.
    aria_stale = Path(f"{dest}.aria2")
    aria_stale.write_text("stale", encoding="utf-8")
    seen_cmds: list[list[str]] = []

    def _run_ok(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd)
        out_path = Path(cmd[cmd.index("--output") + 1])
        out_path.write_text("payload", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, stdout=b"200")

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_ok)
    ok = dl_tools._try_curl(
        "https://example.com/locus.tfa",
        dest,
        silent=True,
        headers={"X-Custom": "val"},
    )
    assert ok is True
    assert dest.read_text(encoding="utf-8") == "payload"
    assert not aria_stale.exists()
    assert "-H" in seen_cmds[0]
    assert "X-Custom: val" in seen_cmds[0]


def test_try_wget_missing_headers_and_success(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "locus.tfa"

    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: None)
    assert dl_tools._try_wget("https://example.com/locus.tfa", dest) is False

    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: "/usr/bin/wget")
    seen_cmds: list[list[str]] = []

    def _run_ok(cmd: list[str], **_kwargs: Any) -> subprocess.CompletedProcess[bytes]:
        seen_cmds.append(cmd)
        out_path = Path(cmd[cmd.index("--output-document") + 1])
        out_path.write_text("wget-data", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_ok)
    ok = dl_tools._try_wget(
        "https://example.com/locus.tfa",
        dest,
        silent=True,
        headers={"Accept": "text/plain"},
    )
    assert ok is True
    assert dest.read_text(encoding="utf-8") == "wget-data"
    assert "--header" in seen_cmds[0]
    assert "Accept: text/plain" in seen_cmds[0]

    # Non-zero exit returns False and does not overwrite dest.
    dest2 = tmp_path / "failed.tfa"
    monkeypatch.setattr(
        dl_tools.subprocess,
        "run",
        lambda cmd, **_kw: subprocess.CompletedProcess(cmd, 8),
    )
    assert dl_tools._try_wget("https://example.com/failed.tfa", dest2) is False
    assert not dest2.exists()


def _install_fake_httpx(
    monkeypatch: pytest.MonkeyPatch,
    *,
    status_code: int = 200,
    headers: dict[str, str] | None = None,
    chunks: list[bytes] | None = None,
    on_stream_exit: Any = None,
    guard_error: bool = False,
) -> None:
    resp_headers = headers or {}
    resp_chunks = chunks if chunks is not None else [b"hello", b" world"]

    class _FakeResp:
        def __init__(self) -> None:
            self.status_code = status_code
            self.headers = resp_headers

        def raise_for_status(self) -> None:
            if self.status_code >= 400:
                raise RuntimeError(f"HTTP {self.status_code}")

        async def aiter_bytes(self, _chunk_size: int) -> AsyncIterator[bytes]:
            for item in resp_chunks:
                yield item

    class _FakeStreamCtx:
        def __init__(self, url: str, hooks: list[Any]) -> None:
            self._url = url
            self._hooks = hooks

        async def __aenter__(self) -> _FakeResp:
            if guard_error:
                raise UrlGuardError("private ip blocked")
            req = types.SimpleNamespace(url=self._url)
            for hook in self._hooks:
                await hook(req)
            return _FakeResp()

        async def __aexit__(self, *_args: object) -> None:
            if on_stream_exit is not None:
                on_stream_exit()

    class _FakeAsyncClient:
        def __init__(self, **kwargs: Any) -> None:
            event_hooks = kwargs.get("event_hooks") or {}
            self._req_hooks = list(event_hooks.get("request", []))

        async def __aenter__(self) -> _FakeAsyncClient:
            return self

        async def __aexit__(self, *_args: object) -> None:
            return None

        def stream(self, _method: str, url: str) -> _FakeStreamCtx:
            return _FakeStreamCtx(url, self._req_hooks)

    fake_mod = types.ModuleType("httpx")
    fake_mod.AsyncClient = _FakeAsyncClient  # type: ignore[attr-defined]  # synthetic module stub for offline test
    monkeypatch.setitem(sys.modules, "httpx", fake_mod)


def test_try_httpx_async_import_error_429_content_length_and_missing_tmp(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "file.tfa"

    # 1. Missing httpx dependency -> ImportError caught -> returns False.
    monkeypatch.setattr(dl_tools, "assert_public_url", lambda _u: None)
    monkeypatch.setitem(sys.modules, "httpx", None)
    assert (
        asyncio.run(dl_tools._try_httpx_async("https://example.com/a", dest, 5.0))
        is False
    )

    # 2. HTTP 429 with Retry-After -> raises _RateLimitDetectedError(12.0).
    _install_fake_httpx(monkeypatch, status_code=429, headers={"Retry-After": "12"})
    with pytest.raises(_RateLimitDetectedError) as exc_429:
        asyncio.run(dl_tools._try_httpx_async("https://example.com/a", dest, 5.0))
    assert exc_429.value.wait_seconds == pytest.approx(12.0)

    # 3. HTTP 200 with content-length -> writes payload and cleans stale .aria2.
    stale_aria = Path(f"{dest}.aria2")
    stale_aria.write_text("stale", encoding="utf-8")
    _install_fake_httpx(
        monkeypatch,
        status_code=200,
        headers={"content-length": "11"},
        chunks=[b"hello", b" world"],
    )
    ok = asyncio.run(dl_tools._try_httpx_async("https://example.com/a", dest, 5.0))
    assert ok is True
    assert dest.read_text(encoding="utf-8") == "hello world"
    assert not stale_aria.exists()

    # 4. If temp file disappears before rename -> returns False cleanly.
    def _delete_tmp_files() -> None:
        for tmp_file in tmp_path.glob("*.tmp"):
            tmp_file.unlink(missing_ok=True)

    dest2 = tmp_path / "vanished.tfa"
    _install_fake_httpx(
        monkeypatch,
        status_code=200,
        headers={"content-length": "4"},
        chunks=[b"data"],
        on_stream_exit=_delete_tmp_files,
    )
    assert (
        asyncio.run(dl_tools._try_httpx_async("https://example.com/b", dest2, 5.0))
        is False
    )
    assert not dest2.exists()

    # 5. HTTP 500 error caught by generic except -> returns False.
    _install_fake_httpx(monkeypatch, status_code=500)
    assert (
        asyncio.run(dl_tools._try_httpx_async("https://example.com/c", dest2, 5.0))
        is False
    )

    # 6. UrlGuardError propagates unchanged.
    _install_fake_httpx(monkeypatch, guard_error=True)
    with pytest.raises(UrlGuardError, match="private ip blocked"):
        asyncio.run(dl_tools._try_httpx_async("https://example.com/d", dest2, 5.0))


def test_download_with_tool_fallback_explicit_tools_and_errors(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "out.tfa"
    url = "https://example.com/out.tfa"
    cleaned: list[str] = []

    def _noop_validate(_u: str) -> None:
        return None

    def _forbid_requests(*_args: Any, **_kwargs: Any) -> None:
        raise AssertionError("requests fallback should not run")

    # Unknown tool -> RuntimeError.
    with pytest.raises(RuntimeError, match="Unknown download tool: ftp"):
        dl_tools.download_with_tool_fallback(
            url,
            dest,
            timeout=10.0,
            tool="ftp",  # type: ignore[arg-type]  # intentionally invalid tool for error-path test
            headers=None,
            min_interval=0.0,
            validate_url=_noop_validate,
            requests_fallback=_forbid_requests,
        )

    # Explicit CLI tool not in PATH -> RuntimeError.
    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: None)
    with pytest.raises(RuntimeError, match="Requested download tool not found in PATH"):
        dl_tools.download_with_tool_fallback(
            url,
            dest,
            timeout=10.0,
            tool="aria2c",
            headers=None,
            min_interval=0.0,
            validate_url=_noop_validate,
            requests_fallback=_forbid_requests,
        )

    # Explicit aria2c, curl, wget, httpx success paths.
    monkeypatch.setattr(dl_tools.shutil, "which", lambda name: f"/usr/bin/{name}")
    invoked: list[tuple[str, bool]] = []

    def _ok_aria2c(_u: str, _d: Path, *, silent: bool = True, **_kw: Any) -> bool:
        invoked.append(("aria2c", silent))
        return True

    def _ok_curl(_u: str, _d: Path, *, silent: bool = True, **_kw: Any) -> bool:
        invoked.append(("curl", silent))
        return True

    def _ok_wget(_u: str, _d: Path, *, silent: bool = True, **_kw: Any) -> bool:
        invoked.append(("wget", silent))
        return True

    async def _ok_httpx(_u: str, _d: Path, _t: float) -> bool:
        invoked.append(("httpx", True))
        return True

    for tool_name in ("aria2c", "curl", "wget", "httpx"):
        dl_tools.download_with_tool_fallback(
            url,
            dest,
            timeout=10.0,
            tool=tool_name,  # type: ignore[arg-type]  # iterating literal DownloadTool names
            headers=None,
            min_interval=0.0,
            validate_url=_noop_validate,
            requests_fallback=_forbid_requests,
            aria2c_fn=_ok_aria2c,
            curl_fn=_ok_curl,
            wget_fn=_ok_wget,
            httpx_async_fn=_ok_httpx,
        )

    assert invoked == [
        ("aria2c", False),
        ("curl", False),
        ("wget", False),
        ("httpx", True),
    ]

    # Explicit tool failure cleans up and raises RuntimeError.
    with pytest.raises(RuntimeError, match="Requested download tool failed: wget"):
        dl_tools.download_with_tool_fallback(
            url,
            dest,
            timeout=10.0,
            tool="wget",
            headers=None,
            min_interval=0.0,
            validate_url=_noop_validate,
            requests_fallback=_forbid_requests,
            wget_fn=lambda *_a, **_kw: False,
            cleanup_fn=lambda _d, *, backend: cleaned.append(backend),
        )
    assert cleaned == ["wget"]


def test_download_with_tool_fallback_auto_paths_and_rate_limit_switch(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "auto.tfa"
    url = "https://pubmlst.org/auto.tfa"

    def _noop_validate(_u: str) -> None:
        return None

    # 1. Auto mode succeeds on first backend without calling requests fallback.
    monkeypatch.setattr(dl_tools.shutil, "which", lambda name: f"/usr/bin/{name}")
    dl_tools.download_with_tool_fallback(
        url,
        dest,
        timeout=10.0,
        tool="auto",
        headers=None,
        min_interval=0.0,
        validate_url=_noop_validate,
        requests_fallback=lambda *_a, **_kw: (_ for _ in ()).throw(
            AssertionError("requests must not run")
        ),
        aria2c_fn=lambda *_a, **_kw: True,
    )

    # 2. Auto mode: aria2c returns False, curl raises RuntimeError, wget raises 429
    #    -> records host rate limit and breaks directly into requests_fallback.
    events: list[str] = []

    def _curl_boom(*_a: Any, **_kw: Any) -> bool:
        events.append("curl")
        raise RuntimeError("curl crash")

    def _wget_429(*_a: Any, **_kw: Any) -> bool:
        events.append("wget")
        raise _RateLimitDetectedError(15.0)

    async def _forbid_httpx(_u: str, _d: Path, _t: float) -> bool:
        raise AssertionError("httpx must be skipped after 429 break")

    def _record_requests(*_a: Any, **_kw: Any) -> None:
        events.append("requests")

    dl_tools.download_with_tool_fallback(
        url,
        dest,
        timeout=10.0,
        tool="auto",
        headers=None,
        min_interval=0.0,
        validate_url=_noop_validate,
        requests_fallback=_record_requests,
        aria2c_fn=lambda *_a, **_kw: False,
        curl_fn=_curl_boom,
        wget_fn=_wget_429,
        httpx_async_fn=_forbid_httpx,
        cleanup_fn=lambda _d, *, backend: events.append(f"cleanup:{backend}"),
    )
    assert events == [
        "cleanup:aria2c",
        "curl",
        "cleanup:curl",
        "wget",
        "cleanup:wget",
        "requests",
    ]

    # 3. Host is now marked rate-limited -> next auto call skips all CLI tools
    #    and goes straight to requests_fallback.
    assert get_host_gate("pubmlst.org").ever_rate_limited is True
    direct_requests: list[str] = []
    dl_tools.download_with_tool_fallback(
        url,
        dest,
        timeout=10.0,
        tool="auto",
        headers=None,
        min_interval=0.0,
        validate_url=_noop_validate,
        requests_fallback=lambda u, *_a, **_kw: direct_requests.append(u),
        aria2c_fn=lambda *_a, **_kw: (_ for _ in ()).throw(
            AssertionError("aria2c must be skipped for rate-limited host")
        ),
    )
    assert direct_requests == [url]

    # 4. Presence of HTTP headers forces requests even if explicit CLI tool asked.
    header_requests: list[dict[str, str] | None] = []
    dl_tools.download_with_tool_fallback(
        url,
        dest,
        timeout=10.0,
        tool="curl",
        headers={"Authorization": "Bearer secret"},
        min_interval=0.0,
        validate_url=_noop_validate,
        requests_fallback=lambda _u, _d, **kw: header_requests.append(kw["headers"]),
    )
    assert header_requests == [{"Authorization": "Bearer secret"}]

    # 5. Auto mode skips missing CLI tools and propagates UrlGuardError with cleanup.
    reset_rate_gates()
    monkeypatch.setattr(dl_tools.shutil, "which", lambda _name: None)
    guard_cleanups: list[str] = []

    async def _guard_httpx(_u: str, _d: Path, _t: float) -> bool:
        raise UrlGuardError("blocked redirect")

    with pytest.raises(UrlGuardError, match="blocked redirect"):
        dl_tools.download_with_tool_fallback(
            url,
            dest,
            timeout=10.0,
            tool="auto",
            headers=None,
            min_interval=0.0,
            validate_url=_noop_validate,
            requests_fallback=lambda *_a, **_kw: (_ for _ in ()).throw(
                AssertionError("requests must not run after UrlGuardError")
            ),
            httpx_async_fn=_guard_httpx,
            cleanup_fn=lambda _d, *, backend: guard_cleanups.append(backend),
        )
    assert guard_cleanups == ["httpx"]


def test_run_aria2c_batch_success_partial_failure_and_headers(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    d1 = tmp_path / "batch" / "a.tfa"
    d2 = tmp_path / "batch" / "b.tfa"
    pending = [("https://example.com/a.tfa", d1), ("https://example.com/b.tfa", d2)]

    captured_input_contents: list[str] = []
    captured_input_paths: list[Path] = []
    captured_cmds: list[list[str]] = []
    captured_stdout: list[Any] = []

    # 1. Exit code 0 with 1/2 files created -> returns (1, 1) and cleans input file.
    def _run_zero_partial(
        cmd: list[str],
        **kwargs: Any,
    ) -> subprocess.CompletedProcess[bytes]:
        captured_cmds.append(cmd)
        captured_stdout.append(kwargs.get("stdout"))
        in_file = Path(cmd[cmd.index("--input-file") + 1])
        captured_input_paths.append(in_file)
        captured_input_contents.append(in_file.read_text(encoding="utf-8"))
        d1.write_text(">a_1\nATGC\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_zero_partial)
    success, fail = dl_tools._run_aria2c_batch(
        pending,
        max_concurrent=2,
        tool="aria2c",
        headers={"X-Api-Key": "k1"},
    )
    assert (success, fail) == (1, 1)
    assert not captured_input_paths[0].exists()
    assert "https://example.com/a.tfa\n  out=a.tfa" in captured_input_contents[0]
    assert "--header=X-Api-Key: k1" in captured_cmds[0]
    assert captured_stdout[0] is None

    # 2. Exit code 0 with both files present and tool="auto" (DEVNULL output).
    def _run_zero_all(
        cmd: list[str],
        **kwargs: Any,
    ) -> subprocess.CompletedProcess[bytes]:
        captured_stdout.append(kwargs.get("stdout"))
        d1.write_text(">a_1\nATGC\n", encoding="utf-8")
        d2.write_text(">b_1\nATGC\n", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_zero_all)
    assert dl_tools._run_aria2c_batch(pending, 2, "auto", None) == (2, 0)
    assert captured_stdout[-1] == subprocess.DEVNULL

    # 3. Non-zero exit code counts existing files as success and rest as fail.
    d2.unlink()

    def _run_nonzero(
        cmd: list[str],
        **_kwargs: Any,
    ) -> subprocess.CompletedProcess[bytes]:
        return subprocess.CompletedProcess(cmd, 3)

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_nonzero)
    assert dl_tools._run_aria2c_batch(pending, 2, "auto", None) == (1, 1)


def test_external_tools_handle_timeout_expired_and_clean_temp_files(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(dl_tools.shutil, "which", lambda name: f"/usr/bin/{name}")
    seen_timeouts: list[float] = []

    # 1. aria2c timeout -> returns False without raising.
    dest_aria = tmp_path / "aria.tfa"

    def _aria_timeout(
        cmd: list[str], **kwargs: Any
    ) -> subprocess.CompletedProcess[bytes]:
        seen_timeouts.append(kwargs["timeout"])
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    monkeypatch.setattr(dl_tools.subprocess, "run", _aria_timeout)
    assert (
        dl_tools._try_aria2c("https://example.com/aria.tfa", dest_aria, timeout=12.5)
        is False
    )

    # 2. curl timeout -> returns False, leaves existing dest intact, cleans .tmp.
    dest_curl = tmp_path / "curl.tfa"
    dest_curl.write_text("original", encoding="utf-8")

    def _curl_timeout(
        cmd: list[str], **kwargs: Any
    ) -> subprocess.CompletedProcess[bytes]:
        seen_timeouts.append(kwargs["timeout"])
        out_path = Path(cmd[cmd.index("--output") + 1])
        out_path.write_text("partial", encoding="utf-8")
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    monkeypatch.setattr(dl_tools.subprocess, "run", _curl_timeout)
    assert (
        dl_tools._try_curl("https://example.com/curl.tfa", dest_curl, timeout=15.0)
        is False
    )
    assert dest_curl.read_text(encoding="utf-8") == "original"
    assert list(tmp_path.glob("*.tmp")) == []

    # 3. wget timeout -> returns False, leaves existing dest intact, cleans .tmp.
    dest_wget = tmp_path / "wget.tfa"
    dest_wget.write_text("original-wget", encoding="utf-8")

    def _wget_timeout(
        cmd: list[str], **kwargs: Any
    ) -> subprocess.CompletedProcess[bytes]:
        seen_timeouts.append(kwargs["timeout"])
        out_path = Path(cmd[cmd.index("--output-document") + 1])
        out_path.write_text("partial-wget", encoding="utf-8")
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    monkeypatch.setattr(dl_tools.subprocess, "run", _wget_timeout)
    assert (
        dl_tools._try_wget("https://example.com/wget.tfa", dest_wget, timeout=20.0)
        is False
    )
    assert dest_wget.read_text(encoding="utf-8") == "original-wget"
    assert list(tmp_path.glob("*.tmp")) == []
    assert seen_timeouts == [12.5, 15.0, 20.0]


def test_download_with_tool_fallback_passes_timeout_and_falls_back(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    dest = tmp_path / "fallback.tfa"
    url = "https://example.com/fallback.tfa"
    monkeypatch.setattr(dl_tools.shutil, "which", lambda name: f"/usr/bin/{name}")

    def _timeout_run(
        cmd: list[str], **kwargs: Any
    ) -> subprocess.CompletedProcess[bytes]:
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    monkeypatch.setattr(dl_tools.subprocess, "run", _timeout_run)

    fallback_calls: list[float] = []

    async def _fail_httpx(_u: str, _d: Path, _t: float) -> bool:
        return False

    dl_tools.download_with_tool_fallback(
        url,
        dest,
        timeout=9.5,
        tool="auto",
        headers=None,
        min_interval=0.0,
        validate_url=lambda _u: None,
        requests_fallback=lambda _u, _d, **kw: fallback_calls.append(kw["timeout"]),
        httpx_async_fn=_fail_httpx,
    )
    assert fallback_calls == [9.5]
    assert list(tmp_path.glob("*.tmp")) == []


def test_run_aria2c_batch_timeout_and_incomplete_file_detection(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    d_ok = tmp_path / "batch" / "ok.tfa"
    d_empty = tmp_path / "batch" / "empty.tfa"
    d_partial = tmp_path / "batch" / "partial.tfa"
    pending = [
        ("https://example.com/ok.tfa", d_ok),
        ("https://example.com/empty.tfa", d_empty),
        ("https://example.com/partial.tfa", d_partial),
    ]

    # 1. Exit code 0 must NOT count 0-byte or .aria2-accompanied files as complete.
    def _run_zero_incomplete(
        cmd: list[str], **_kwargs: Any
    ) -> subprocess.CompletedProcess[bytes]:
        d_ok.write_text(">ok_1\nATGC\n", encoding="utf-8")
        d_empty.write_bytes(b"")
        d_partial.write_text(">partial_1\nAT", encoding="utf-8")
        Path(f"{d_partial}.aria2").write_text("state", encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_zero_incomplete)
    assert dl_tools._run_aria2c_batch(pending, 2, "auto", None) == (1, 2)

    # 2. Non-zero exit code also uses _is_download_complete.
    monkeypatch.setattr(
        dl_tools.subprocess,
        "run",
        lambda cmd, **_kw: subprocess.CompletedProcess(cmd, 7),
    )
    assert dl_tools._run_aria2c_batch(pending, 2, "auto", None) == (1, 2)

    # 3. TimeoutExpired cleans up temp input file and counts only complete files.
    captured_input_files: list[Path] = []
    captured_timeouts: list[float] = []

    def _run_timeout(
        cmd: list[str], **kwargs: Any
    ) -> subprocess.CompletedProcess[bytes]:
        captured_input_files.append(Path(cmd[cmd.index("--input-file") + 1]))
        captured_timeouts.append(kwargs["timeout"])
        raise subprocess.TimeoutExpired(cmd, kwargs["timeout"])

    monkeypatch.setattr(dl_tools.subprocess, "run", _run_timeout)
    assert dl_tools._run_aria2c_batch(pending, 2, "auto", None, timeout=45.0) == (1, 2)
    assert captured_timeouts == [45.0]
    assert not captured_input_files[0].exists()
