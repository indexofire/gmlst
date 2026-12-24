"""Regression tests for Wave 2 Group W2-C database performance optimizations.

Covers:
1. Thread-local HTTP Keep-Alive session pooling in ``_download_http.py``
2. Stat-keyed catalog JSON & healed-status caching in ``_cache_catalog.py``
3. Short-TTL DNS caching and monkeypatch isolation in ``url_guard.py``
4. Thread-local read-only SQLite connection caching in ``schema.py``
5. Enterobase single-scan profile row counting in ``enterobase.py``
"""

from __future__ import annotations

import concurrent.futures
import gzip
import json
import os
import socket
import sqlite3
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest
import requests
from requests.adapters import HTTPAdapter

from gmlst.database import _cache_catalog, _download_http, download, url_guard
from gmlst.database import schema as schema_mod
from gmlst.database.cache import DatabaseCache
from gmlst.database.providers import enterobase as enterobase_mod
from gmlst.database.providers.enterobase import EnterobaseProvider

# ---------------------------------------------------------------------------
# 1. Thread-local HTTP Keep-Alive session pooling
# ---------------------------------------------------------------------------


class _StubResp:
    def __init__(
        self, payload: dict[str, Any] | None = None, body: bytes = b""
    ) -> None:
        self.status_code = 200
        self._payload = payload or {"ok": True}
        self._body = body
        self.headers: dict[str, str] = {}

    def raise_for_status(self) -> None:
        return None

    def json(self) -> dict[str, Any]:
        return self._payload

    def iter_content(self, chunk_size: int = 1024) -> Iterator[bytes]:
        if self._body:
            yield self._body

    def close(self) -> None:
        return None


def test_http_pooling_reuses_public_session_and_configures_adapters(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    _download_http.reset_thread_http_sessions()
    monkeypatch.setattr(download, "assert_public_url", lambda _url: None)

    created: list[requests.Session] = []
    closed: list[requests.Session] = []
    seen_sessions: list[requests.Session] = []

    class _TrackedRedirectSession(download._RedirectValidatingSession):
        def __init__(self) -> None:
            super().__init__()
            created.append(self)

        def get(self, url: str | bytes, **kwargs: Any) -> Any:
            seen_sessions.append(self)
            if kwargs.get("stream"):
                return _StubResp(body=b"stream-bytes")
            return _StubResp(payload={"url": url})

        def request(self, *args: Any, **kwargs: Any) -> Any:
            method, url = args[0], args[1]
            seen_sessions.append(self)
            return _StubResp(payload={"method": method, "url": url})

        def close(self) -> None:
            closed.append(self)
            super().close()

    monkeypatch.setattr(download, "_RedirectValidatingSession", _TrackedRedirectSession)

    try:
        res1 = download.fetch_json("https://example.com/a")
        res2 = download.fetch_with_retry("HEAD", "https://example.com/b")
        dest = tmp_path / "file.tfa"
        download.download_file_requests("https://example.com/c", dest)

        assert res1 == {"url": "https://example.com/a"}
        assert res2.status_code == 200
        assert dest.read_bytes() == b"stream-bytes"
        assert len(created) == 1
        assert len(seen_sessions) == 3
        assert all(s is created[0] for s in seen_sessions)
        assert closed == []

        for scheme in ("http://", "https://"):
            adapter = created[0].adapters[scheme]
            assert isinstance(adapter, HTTPAdapter)
            assert getattr(adapter, "_pool_connections", None) == 8
            assert getattr(adapter, "_pool_maxsize", None) == 16
    finally:
        _download_http.reset_thread_http_sessions()

    assert closed == created


def test_http_pooling_isolates_threads_and_resets_cleanly() -> None:
    _download_http.reset_thread_http_sessions()
    created: list[requests.Session] = []

    class _SubSession(requests.Session):
        def __init__(self) -> None:
            super().__init__()
            created.append(self)

        def get(self, url: str | bytes, **kwargs: Any) -> Any:
            return _StubResp(payload={"sid": id(self)})

    def _call_twice() -> tuple[int, int]:
        try:
            r1 = _download_http.fetch_json_impl(
                "https://example.com/1",
                validate_url=lambda _u: None,
                session_factory=_SubSession,
                throttle_fn=lambda: None,
            )
            r2 = _download_http.fetch_json_impl(
                "https://example.com/2",
                validate_url=lambda _u: None,
                session_factory=_SubSession,
                throttle_fn=lambda: None,
            )
            assert isinstance(r1, dict) and isinstance(r2, dict)
            return (int(r1["sid"]), int(r2["sid"]))
        finally:
            _download_http.reset_thread_http_sessions()

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        f1 = pool.submit(_call_twice)
        f2 = pool.submit(_call_twice)
        t1_a, t1_b = f1.result()
        t2_a, t2_b = f2.result()

    assert t1_a == t1_b
    assert t2_a == t2_b
    assert t1_a != t2_a
    assert len(created) == 2

    # Same thread gets a fresh session after reset_thread_http_sessions().
    first = _download_http.fetch_json_impl(
        "https://example.com/3",
        validate_url=lambda _u: None,
        session_factory=_SubSession,
        throttle_fn=lambda: None,
    )
    _download_http.reset_thread_http_sessions()
    second = _download_http.fetch_json_impl(
        "https://example.com/4",
        validate_url=lambda _u: None,
        session_factory=_SubSession,
        throttle_fn=lambda: None,
    )
    _download_http.reset_thread_http_sessions()
    assert isinstance(first, dict) and isinstance(second, dict)
    assert first["sid"] != second["sid"]


def test_http_pooling_does_not_pool_custom_mock_session_factories() -> None:
    events: list[str] = []

    class _MockSession:
        def __init__(self) -> None:
            events.append("init")

        def __enter__(self) -> _MockSession:
            events.append("enter")
            return self

        def __exit__(self, *_args: object) -> None:
            events.append("exit")

        def get(self, *_args: object, **_kwargs: object) -> _StubResp:
            events.append("get")
            return _StubResp(payload={"ok": True})

    for _ in range(2):
        data = _download_http.fetch_json_impl(
            "https://example.com/mock",
            validate_url=lambda _u: None,
            session_factory=_MockSession,  # type: ignore[arg-type]  # test double
            throttle_fn=lambda: None,
        )
        assert data == {"ok": True}

    assert events == ["init", "enter", "get", "exit"] * 2


# ---------------------------------------------------------------------------
# 2. In-memory stat-keyed catalog cache & healed-status cache
# ---------------------------------------------------------------------------


def _write_catalog_json(
    path: Path, provider: str, schemes: list[dict[str, Any]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"provider": provider, "schemes": schemes}))


def test_catalog_cache_hit_deep_copy_isolation_and_stat_invalidation(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    _cache_catalog.clear_catalog_cache()
    cache = DatabaseCache(tmp_path)
    cat_dir = tmp_path / "_catalog"
    pubmlst_file = cat_dir / "pubmlst.json"
    cgmlst_file = cat_dir / "cgmlst.json"

    _write_catalog_json(
        pubmlst_file,
        "pubmlst",
        [
            {
                "scheme_name": "ecoli_1",
                "display_name": "MLST",
                "organism": "Escherichia coli",
                "scheme_type": "mlst",
                "extra": {"scheme_url": "https://rest.pubmlst.org/s/1"},
            }
        ],
    )
    _write_catalog_json(
        cgmlst_file,
        "cgmlst",
        [
            {
                "scheme_name": "senterica_1",
                "display_name": "cgMLST",
                "organism": "Salmonella enterica",
                "scheme_type": "cgmlst",
                "extra": {"schema_id": "1"},
            }
        ],
    )

    real_loads = json.loads
    parse_calls = 0

    def _counting_loads(text: str, *args: Any, **kwargs: Any) -> Any:
        nonlocal parse_calls
        parse_calls += 1
        return real_loads(text, *args, **kwargs)

    owner_calls = 0
    real_owners = _cache_catalog.get_existing_scheme_owners

    def _counting_owners(
        c: DatabaseCache, exclude_provider: str | None = None
    ) -> dict[str, str]:
        nonlocal owner_calls
        owner_calls += 1
        return real_owners(c, exclude_provider=exclude_provider)

    monkeypatch.setattr(_cache_catalog.json, "loads", _counting_loads)
    monkeypatch.setattr(_cache_catalog, "get_existing_scheme_owners", _counting_owners)

    # First load: parses cgmlst.json + sibling pubmlst.json (via heal check).
    first = cache.load_catalog("cgmlst")
    assert first is not None
    assert [s["scheme_name"] for s in first] == ["senterica_1"]
    assert parse_calls == 2
    assert owner_calls == 1

    # Mutate returned list and nested dict aggressively.
    first[0]["scheme_name"] = "corrupted"
    first[0]["extra"]["schema_id"] = "999"
    first.append({"scheme_name": "injected"})

    # Second load: zero JSON parses, zero owner scans, uncorrupted fresh copy.
    second = cache.load_catalog("cgmlst")
    assert second is not None
    assert [s["scheme_name"] for s in second] == ["senterica_1"]
    assert second[0]["extra"]["schema_id"] == "1"
    assert parse_calls == 2
    assert owner_calls == 1

    # Modify cgmlst.json on disk (new size + bumped mtime_ns) -> invalidates cache.
    _write_catalog_json(
        cgmlst_file,
        "cgmlst",
        [
            {
                "scheme_name": "senterica_1",
                "display_name": "cgMLST",
                "organism": "Salmonella enterica",
                "scheme_type": "cgmlst",
                "extra": {"schema_id": "2", "note": "updated"},
            }
        ],
    )
    st = cgmlst_file.stat()
    os.utime(cgmlst_file, ns=(st.st_atime_ns, st.st_mtime_ns + 1_000_000))

    third = cache.load_catalog("cgmlst")
    assert third is not None
    assert third[0]["extra"]["schema_id"] == "2"
    assert parse_calls == 3
    assert owner_calls == 2  # heal re-checked, pubmlst.json hit payload cache!

    # Now mutate sibling pubmlst.json to introduce a collision -> heal cache misses
    # and renames cgmlst's colliding scheme.
    _write_catalog_json(
        pubmlst_file,
        "pubmlst",
        [
            {
                "scheme_name": "senterica_1",
                "display_name": "MLST",
                "organism": "Salmonella enterica",
                "scheme_type": "mlst",
            }
        ],
    )
    pub_st = pubmlst_file.stat()
    os.utime(pubmlst_file, ns=(pub_st.st_atime_ns, pub_st.st_mtime_ns + 1_000_000))

    fourth = cache.load_catalog("cgmlst")
    assert fourth is not None
    assert [s["scheme_name"] for s in fourth] == ["senterica_2"]
    assert owner_calls >= 3


# ---------------------------------------------------------------------------
# 3. Short-TTL DNS cache in url_guard.py
# ---------------------------------------------------------------------------


def test_dns_cache_hits_within_ttl_and_expires_after_60s(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    url_guard.clear_dns_cache()
    now = {"t": 1000.0}
    monkeypatch.setattr(url_guard.time, "monotonic", lambda: now["t"])

    calls = 0

    def _fake_gai(host: Any, _port: Any, *_args: Any, **_kwargs: Any) -> list[Any]:
        nonlocal calls
        calls += 1
        return [(socket.AF_INET, socket.SOCK_STREAM, 0, "", ("93.184.216.34", 0))]

    monkeypatch.setattr(url_guard.socket, "getaddrinfo", _fake_gai)

    url_guard.assert_public_url("https://Example.COM/a")
    url_guard.assert_public_url("https://example.com/b")
    assert calls == 1

    # Still fresh at 59.9 seconds.
    now["t"] = 1059.9
    url_guard.assert_public_url("https://example.com/c")
    assert calls == 1

    # Expired at 60.0 seconds -> resolves again.
    now["t"] = 1060.0
    url_guard.assert_public_url("https://example.com/d")
    assert calls == 2


def test_dns_cache_isolates_monkeypatched_resolvers_and_skips_failures(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    url_guard.clear_dns_cache()

    calls_a = 0

    def _resolver_public(host: Any, _port: Any) -> list[Any]:
        nonlocal calls_a
        calls_a += 1
        return [(socket.AF_INET, socket.SOCK_STREAM, 0, "", ("93.184.216.34", 0))]

    calls_b = 0

    def _resolver_private(host: Any, _port: Any) -> list[Any]:
        nonlocal calls_b
        calls_b += 1
        return [(socket.AF_INET, socket.SOCK_STREAM, 0, "", ("10.0.0.1", 0))]

    monkeypatch.setattr(url_guard.socket, "getaddrinfo", _resolver_public)
    url_guard.assert_public_url("https://cached-host.example/1")
    url_guard.assert_public_url("https://cached-host.example/2")
    assert calls_a == 1

    # Swapping resolver immediately isolates cache even for the same hostname.
    monkeypatch.setattr(url_guard.socket, "getaddrinfo", _resolver_private)
    with pytest.raises(url_guard.UrlGuardError):
        url_guard.assert_public_url("https://cached-host.example/3")
    # Cached blocked resolution still triggers _is_blocked_ip check.
    with pytest.raises(url_guard.UrlGuardError):
        url_guard.assert_public_url("https://cached-host.example/4")
    assert calls_b == 1

    # OSError failures are never cached.
    fail_calls = 0

    def _resolver_flaky(host: Any, _port: Any) -> list[Any]:
        nonlocal fail_calls
        fail_calls += 1
        if fail_calls == 1:
            raise OSError("temporary DNS failure")
        return [(socket.AF_INET, socket.SOCK_STREAM, 0, "", ("93.184.216.34", 0))]

    monkeypatch.setattr(url_guard.socket, "getaddrinfo", _resolver_flaky)
    with pytest.raises(url_guard.UrlGuardError, match="Could not resolve"):
        url_guard.assert_public_url("https://flaky.example/")
    url_guard.assert_public_url("https://flaky.example/")
    assert fail_calls == 2


# ---------------------------------------------------------------------------
# 4. Thread-local read-only SQLite connection cache in schema.py
# ---------------------------------------------------------------------------


def _build_hash_db(db_path: Path, mapping: dict[bytes, int]) -> None:
    conn = sqlite3.connect(str(db_path))
    try:
        conn.execute(
            "CREATE TABLE st_profiles ("
            "h BLOB PRIMARY KEY, st INTEGER NOT NULL) WITHOUT ROWID"
        )
        conn.executemany("INSERT INTO st_profiles VALUES (?, ?)", list(mapping.items()))
        conn.commit()
    finally:
        conn.close()


def test_profile_hash_db_reuses_connection_and_invalidates_on_replace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    schema_mod.reset_thread_profile_db_connections()
    db_path = tmp_path / "profiles.sqlite"
    h1 = schema_mod._profile_hash(["1", "2"])
    h2 = schema_mod._profile_hash(["3", "4"])
    _build_hash_db(db_path, {h1: 10, h2: 20})

    real_connect = sqlite3.connect
    opened_ro: list[sqlite3.Connection] = []

    def _counting_connect(*args: Any, **kwargs: Any) -> sqlite3.Connection:
        conn = real_connect(*args, **kwargs)
        if kwargs.get("uri"):
            opened_ro.append(conn)
        return conn

    monkeypatch.setattr(schema_mod.sqlite3, "connect", _counting_connect)

    try:
        assert schema_mod._query_profile_hash_db(db_path, h1) == 10
        assert schema_mod._query_profile_hash_db(db_path, h2) == 20
        assert schema_mod._query_profile_hash_db(db_path, h1) == 10
        assert len(opened_ro) == 1

        # Replace DB atomically with a new DB of the exact same size (same page
        # count, new values) -> must invalidate stale connection and read new ST.
        replacement = tmp_path / "profiles.sqlite.new"
        _build_hash_db(replacement, {h1: 99, h2: 20})
        os.replace(replacement, db_path)

        assert schema_mod._query_profile_hash_db(db_path, h1) == 99
        assert schema_mod._query_profile_hash_db(db_path, h2) == 20
        assert len(opened_ro) == 2
        # Stale connection was closed on invalidation.
        with pytest.raises(sqlite3.ProgrammingError):
            opened_ro[0].execute("SELECT 1")
        # Only one cached connection should remain for db_path.
        assert len(schema_mod._thread_profile_db_conns()) == 1
    finally:
        schema_mod.reset_thread_profile_db_connections()


def test_profile_hash_db_evicts_past_max_conns_and_handles_stat_failure(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    schema_mod.reset_thread_profile_db_connections()
    h = schema_mod._profile_hash(["1"])

    try:
        for i in range(schema_mod._SQLITE_RO_CACHE_MAX_CONNS + 3):
            p = tmp_path / f"db_{i}.sqlite"
            _build_hash_db(p, {h: i + 1})
            assert schema_mod._query_profile_hash_db(p, h) == i + 1

        assert (
            len(schema_mod._thread_profile_db_conns())
            == schema_mod._SQLITE_RO_CACHE_MAX_CONNS
        )

        # Fallback when stat() raises OSError.
        p0 = tmp_path / "db_0.sqlite"
        orig_stat = Path.stat

        def _failing_stat(self: Path, *args: Any, **kwargs: Any) -> os.stat_result:
            if self == p0:
                raise OSError("stat unavailable")
            return orig_stat(self, *args, **kwargs)

        monkeypatch.setattr(Path, "stat", _failing_stat)
        assert schema_mod._query_profile_hash_db(p0, h) == 1
    finally:
        schema_mod.reset_thread_profile_db_connections()


# ---------------------------------------------------------------------------
# 5. Enterobase single-scan profile row count
# ---------------------------------------------------------------------------


def test_enterobase_download_scheme_skips_count_profile_rows(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    provider = EnterobaseProvider()
    monkeypatch.setattr(provider, "_get_loci", lambda _dir: ["abc", "def"])
    monkeypatch.setattr(
        enterobase_mod,
        "download_required_files",
        lambda pairs, **_kw: [
            dest.write_bytes(gzip.compress(b">x_1\nATGC\n")) for _u, dest in pairs
        ],
    )

    def _fake_download_file(_url: str, dest: Path, **_kw: object) -> None:
        content = "ST\tabc\tdef\n1\t1\t1\n2\t1\t2\n3\t2\t2\n"
        dest.write_bytes(gzip.compress(content.encode("utf-8")))

    monkeypatch.setattr(enterobase_mod, "download_file", _fake_download_file)
    monkeypatch.setattr(
        enterobase_mod,
        "_head_remote_file",
        lambda _url: {"etag": "p1", "last_modified": "", "content_length": "10"},
    )
    monkeypatch.setattr(
        enterobase_mod,
        "count_profile_rows",
        lambda _p: pytest.fail("count_profile_rows must not re-scan converted TSV"),
    )

    provider.download_scheme(
        "ecoli_mlst",
        tmp_path,
        extra={"directory": "Escherichia.Achtman7GeneMLST"},
    )

    meta = json.loads((tmp_path / ".meta.json").read_text())
    assert meta["profile_meta"]["records"] == 3


def test_enterobase_build_scheme_meta_and_update_skip_rescan(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")
    (tmp_path / "ecoli_mlst.txt").write_text("ST\tabc\n1\t1\n2\t2\n")

    # Explicit profile_rows avoids count_profile_rows.
    monkeypatch.setattr(
        enterobase_mod,
        "count_profile_rows",
        lambda _p: pytest.fail("count_profile_rows must not be called"),
    )
    meta_direct = enterobase_mod._build_scheme_meta(
        scheme_name="ecoli_mlst",
        provider_name="enterobase",
        dir_name="Escherichia.Achtman7GeneMLST",
        dest_dir=tmp_path,
        loci=["abc"],
        profiles_remote={"etag": "e1"},
        locus_remote={},
        downloaded_at="2026-01-01T00:00:00Z",
        profile_rows=42,
    )
    assert meta_direct["profile_meta"]["records"] == 42

    # Unchanged profile during update_scheme reuses existing positive record count.
    (tmp_path / ".meta.json").write_text(json.dumps(meta_direct))
    provider = EnterobaseProvider()
    monkeypatch.setattr(provider, "_get_loci", lambda _d: ["abc"])
    monkeypatch.setattr(
        provider,
        "_fetch_locus_headers",
        lambda _d, _loci: {"abc": {"etag": "l1"}},
    )
    monkeypatch.setattr(
        enterobase_mod,
        "_head_remote_file",
        lambda _u: {"etag": "e1"},
    )
    changed = provider.update_scheme(
        "ecoli_mlst",
        tmp_path,
        extra={"directory": "Escherichia.Achtman7GeneMLST"},
    )
    assert changed is False
    updated_meta = json.loads((tmp_path / ".meta.json").read_text())
    assert updated_meta["profile_meta"]["records"] == 42

    # When profile_rows is omitted (None), _build_scheme_meta falls back cleanly.
    counted: list[Path] = []

    def _fake_count(path: Path) -> int:
        counted.append(path)
        return 2

    monkeypatch.setattr(enterobase_mod, "count_profile_rows", _fake_count)
    meta_fallback = enterobase_mod._build_scheme_meta(
        scheme_name="ecoli_mlst",
        provider_name="enterobase",
        dir_name="Escherichia.Achtman7GeneMLST",
        dest_dir=tmp_path,
        loci=["abc"],
        profiles_remote={"etag": "e1"},
        locus_remote={},
        downloaded_at="2026-01-01T00:00:00Z",
    )
    assert meta_fallback["profile_meta"]["records"] == 2
    assert counted == [tmp_path / "ecoli_mlst.txt"]
