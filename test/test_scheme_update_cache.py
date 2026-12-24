from __future__ import annotations

import fcntl
import json
import threading
from pathlib import Path

import pytest

from gmlst.database import _cache_sync
from gmlst.database.cache import DatabaseCache
from gmlst.database.download import DownloadTool


class _DummyProviderIncremental:
    def __init__(self) -> None:
        self.called = False
        self.last_scheme_type = ""

    def update_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "mlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict | None = None,
    ) -> bool:
        assert download_tool == "auto"
        assert max_connections is None
        self.called = True
        self.last_scheme_type = scheme_type
        (dest_dir / ".meta.json").write_text(
            json.dumps(
                {
                    "scheme": scheme_name,
                    "provider": "pubmlst",
                    "scheme_type": scheme_type,
                    "loci": ["abc"],
                }
            )
        )
        return False


class _DummyProviderFull:
    def __init__(self) -> None:
        self.download_called = False

    def download_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "mlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict | None = None,
    ) -> None:
        assert download_tool == "auto"
        assert max_connections is None
        self.download_called = True
        dest_dir.mkdir(parents=True, exist_ok=True)
        (dest_dir / "abc.tfa").write_text(">abc_1\nATGC\n")
        (dest_dir / f"{scheme_name}.txt").write_text("ST\tabc\n1\t1\n")
        (dest_dir / ".meta.json").write_text(
            json.dumps(
                {
                    "scheme": scheme_name,
                    "provider": "pubmlst",
                    "scheme_type": scheme_type,
                    "loci": ["abc"],
                }
            )
        )


def test_update_scheme_prefers_provider_incremental(
    monkeypatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("demo", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "abc.tfa").write_text(">abc_1\nATGC\n")
    (scheme_dir / "demo.txt").write_text("ST\tabc\n1\t1\n")
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "loci": ["abc"],
            }
        )
    )

    provider = _DummyProviderIncremental()
    monkeypatch.setattr("gmlst.database.providers.get_provider", lambda _name: provider)

    scheme, changed = cache.update_scheme("demo", provider="pubmlst")

    assert provider.called is True
    assert changed is False
    assert scheme.name == "demo"


def test_update_scheme_records_update_date_and_keeps_download_date(
    monkeypatch,
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("demo", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "abc.tfa").write_text(">abc_1\nATGC\n")
    (scheme_dir / "demo.txt").write_text("ST\tabc\n1\t1\n")
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "downloaded_at": "2026-01-01T00:00:00Z",
                "loci": ["abc"],
            }
        )
    )

    provider = _DummyProviderIncremental()
    monkeypatch.setattr("gmlst.database.providers.get_provider", lambda _name: provider)

    _, changed = cache.update_scheme("demo", provider="pubmlst")

    meta = json.loads((scheme_dir / ".meta.json").read_text())
    assert changed is False
    assert meta["downloaded_at"] == "2026-01-01T00:00:00Z"
    assert meta["updated_at"]


def test_update_scheme_downloads_if_missing(monkeypatch, tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    provider = _DummyProviderFull()
    monkeypatch.setattr("gmlst.database.providers.get_provider", lambda _name: provider)

    scheme, changed = cache.update_scheme("new_scheme", provider="pubmlst")

    assert provider.download_called is True
    assert changed is True
    assert scheme.name == "new_scheme"
    meta_file = cache.scheme_dir("new_scheme", "pubmlst") / ".meta.json"
    meta = json.loads(meta_file.read_text())
    assert meta["downloaded_at"]
    assert "updated_at" not in meta


def test_list_cached_includes_update_date(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("demo", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "loci": ["abc", "def"],
                "downloaded_at": "2026-01-01T00:00:00Z",
                "updated_at": "2026-01-02T00:00:00Z",
            }
        )
    )

    assert cache.list_cached() == [
        {
            "scheme": "demo",
            "provider": "pubmlst",
            "scheme_type": "mlst",
            "loci": 2,
            "downloaded_at": "2026-01-01T00:00:00Z",
            "updated_at": "2026-01-02T00:00:00Z",
        }
    ]


def test_update_scheme_prefers_cached_scheme_type(monkeypatch, tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("vp_scheme", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "abc.tfa").write_text(">abc_1\nATGC\n")
    (scheme_dir / "vp_scheme.txt").write_text("ST\tabc\n1\t1\n")
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "vp_scheme",
                "provider": "pubmlst",
                "scheme_type": "cgmlst",
                "loci": ["abc"],
            }
        )
    )

    provider = _DummyProviderIncremental()
    monkeypatch.setattr("gmlst.database.providers.get_provider", lambda _name: provider)

    _, _ = cache.update_scheme("vp_scheme", provider="pubmlst")

    assert provider.last_scheme_type == "cgmlst"


def test_ensure_scheme_force_clears_existing_directory(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("demo", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "stale.marker").write_text("old")
    (scheme_dir / "demo.txt").write_text("ST\tabc\n1\t1\n")
    (scheme_dir / "abc.tfa").write_text(">abc_1\nATGC\n")
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "loci": ["abc"],
            }
        )
    )

    def fake_download(
        name: str,
        *,
        provider: str,
        scheme_type: str,
        token: str | None,
        download_tool: DownloadTool,
        max_connections: int | None,
    ):
        assert download_tool == "auto"
        assert max_connections is None
        dest = cache.scheme_dir(name, provider)
        dest.mkdir(parents=True, exist_ok=True)
        (dest / "abc.tfa").write_text(">abc_1\nATGC\n")
        (dest / "demo.txt").write_text("ST\tabc\n2\t1\n")
        (dest / ".meta.json").write_text(
            json.dumps(
                {
                    "scheme": name,
                    "provider": provider,
                    "scheme_type": scheme_type,
                    "loci": ["abc"],
                }
            )
        )

    cache._download = fake_download  # type: ignore[method-assign]  # monkeypatch private method for test fixture

    cache.ensure_scheme("demo", provider="pubmlst", force=True)

    assert not (scheme_dir / "stale.marker").exists()


def _write_minimal_scheme(
    cache: DatabaseCache, name: str, provider: str = "pubmlst"
) -> Path:
    dest = cache.scheme_dir(name, provider)
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "abc.tfa").write_text(">abc_1\nATGC\n")
    (dest / f"{name}.txt").write_text("ST\tabc\n1\t1\n")
    (dest / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": name,
                "provider": provider,
                "scheme_type": "mlst",
                "loci": ["abc"],
            }
        )
    )
    return dest


def test_ensure_scheme_uses_per_scheme_flock_lock(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    lock_dir = tmp_path / ".locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    lock_path = lock_dir / "pubmlst_demo.lock"

    started = threading.Event()
    finished = threading.Event()
    errors: list[BaseException] = []

    def fake_download(
        name: str,
        *,
        provider: str,
        scheme_type: str,
        token: str | None,
        download_tool: DownloadTool,
        max_connections: int | None,
    ) -> None:
        started.set()
        _write_minimal_scheme(cache, name, provider)

    cache._download = fake_download  # type: ignore[method-assign]  # test stub

    def _worker() -> None:
        try:
            cache.ensure_scheme("demo", provider="pubmlst", force=True)
        except BaseException as exc:
            errors.append(exc)
        finally:
            finished.set()

    with lock_path.open("a+b") as holder:
        fcntl.flock(holder.fileno(), fcntl.LOCK_EX)
        worker = threading.Thread(target=_worker, daemon=True)
        worker.start()
        try:
            assert not started.wait(timeout=0.15)
        finally:
            fcntl.flock(holder.fileno(), fcntl.LOCK_UN)

    assert finished.wait(timeout=3.0)
    worker.join(timeout=1.0)
    assert errors == []
    assert started.is_set()
    assert cache.is_downloaded("demo", "pubmlst")


def test_ensure_scheme_double_checks_under_lock_skips_redundant_download(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    lock_dir = tmp_path / ".locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    lock_path = lock_dir / "pubmlst_demo.lock"

    download_calls = 0
    finished = threading.Event()
    errors: list[BaseException] = []

    def fake_download(*_args: object, **_kwargs: object) -> None:
        nonlocal download_calls
        download_calls += 1

    cache._download = fake_download  # type: ignore[method-assign]  # test stub

    def _worker() -> None:
        try:
            cache.ensure_scheme("demo", provider="pubmlst", force=False)
        except BaseException as exc:
            errors.append(exc)
        finally:
            finished.set()

    with lock_path.open("a+b") as holder:
        fcntl.flock(holder.fileno(), fcntl.LOCK_EX)
        worker = threading.Thread(target=_worker, daemon=True)
        worker.start()
        # Simulate peer finishing the download while holding the lock.
        _write_minimal_scheme(cache, "demo", "pubmlst")
        fcntl.flock(holder.fileno(), fcntl.LOCK_UN)

    assert finished.wait(timeout=3.0)
    worker.join(timeout=1.0)
    assert errors == []
    assert download_calls == 0


def test_update_scheme_uses_per_scheme_flock_lock(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    _write_minimal_scheme(cache, "demo", "pubmlst")
    lock_dir = tmp_path / ".locks"
    lock_dir.mkdir(parents=True, exist_ok=True)
    lock_path = lock_dir / "pubmlst_demo.lock"

    started = threading.Event()
    finished = threading.Event()
    errors: list[BaseException] = []

    class _TrackingProvider(_DummyProviderIncremental):
        def update_scheme(self, *args, **kwargs) -> bool:
            started.set()
            return super().update_scheme(*args, **kwargs)

    provider = _TrackingProvider()
    monkeypatch.setattr("gmlst.database.providers.get_provider", lambda _name: provider)

    def _worker() -> None:
        try:
            cache.update_scheme("demo", provider="pubmlst")
        except BaseException as exc:
            errors.append(exc)
        finally:
            finished.set()

    with lock_path.open("a+b") as holder:
        fcntl.flock(holder.fileno(), fcntl.LOCK_EX)
        worker = threading.Thread(target=_worker, daemon=True)
        worker.start()
        try:
            assert not started.wait(timeout=0.15)
        finally:
            fcntl.flock(holder.fileno(), fcntl.LOCK_UN)

    assert finished.wait(timeout=3.0)
    worker.join(timeout=1.0)
    assert errors == []
    assert provider.called is True


def test_scheme_lock_graceful_noop_when_fcntl_unavailable(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    monkeypatch.setattr(_cache_sync, "_fcntl", None)

    def fake_download(
        name: str,
        *,
        provider: str,
        scheme_type: str,
        token: str | None,
        download_tool: DownloadTool,
        max_connections: int | None,
    ) -> None:
        _write_minimal_scheme(cache, name, provider)

    cache._download = fake_download  # type: ignore[method-assign]  # test stub

    scheme = cache.ensure_scheme("demo", provider="pubmlst", force=True)
    assert scheme.name == "demo"
    assert not (tmp_path / ".locks").exists()


def test_list_cached_ignores_locks_directory(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    _write_minimal_scheme(cache, "demo", "pubmlst")
    with _cache_sync.scheme_lock(cache, "demo", "pubmlst"):
        pass

    assert (tmp_path / ".locks" / "pubmlst_demo.lock").exists()
    cached = cache.list_cached()
    assert [entry["scheme"] for entry in cached] == ["demo"]


def test_ensure_scheme_force_prunes_stale_indexes(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    _write_minimal_scheme(cache, "demo", "pubmlst")

    idx_blast = cache.index_dir("demo", "blastn", provider="pubmlst")
    idx_mmi = cache.index_dir("demo", "minimap2", provider="pubmlst")
    idx_other = cache.index_dir("other", "blastn", provider="pubmlst")
    (idx_blast / "alleles.nhr").write_bytes(b"idx")
    (idx_mmi / "alleles.asm5.mmi").write_bytes(b"idx")
    (idx_other / "alleles.nhr").write_bytes(b"keep")

    def fake_download(
        name: str,
        *,
        provider: str,
        scheme_type: str,
        token: str | None,
        download_tool: DownloadTool,
        max_connections: int | None,
    ) -> None:
        _write_minimal_scheme(cache, name, provider)

    cache._download = fake_download  # type: ignore[method-assign]  # test stub

    cache.ensure_scheme("demo", provider="pubmlst", force=True)

    assert not idx_blast.exists()
    assert not idx_mmi.exists()
    assert idx_other.exists()


def test_ensure_scheme_force_failure_preserves_scheme_and_indexes(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = _write_minimal_scheme(cache, "demo", "pubmlst")
    idx_blast = cache.index_dir("demo", "blastn", provider="pubmlst")
    (idx_blast / "alleles.nhr").write_bytes(b"idx")

    def failing_download(*_args: object, **_kwargs: object) -> None:
        raise RuntimeError("network error")

    cache._download = failing_download  # type: ignore[method-assign]  # test stub

    with pytest.raises(RuntimeError, match="network error"):
        cache.ensure_scheme("demo", provider="pubmlst", force=True)

    assert (scheme_dir / ".meta.json").exists()
    assert idx_blast.exists()


def test_prune_scheme_indexes_validates_and_handles_missing(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    assert cache.prune_scheme_indexes("demo", provider="pubmlst") == []

    with pytest.raises(ValueError, match="Invalid scheme name:"):
        cache.prune_scheme_indexes("../etc", provider="pubmlst")
    with pytest.raises(ValueError, match="Invalid provider:"):
        cache.prune_scheme_indexes("demo", provider="../etc")
