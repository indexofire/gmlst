"""Tests for per-host HTTP 429 cooldown gating and BIGSdb download politeness."""

from __future__ import annotations

import threading
from pathlib import Path
from unittest.mock import patch

import pytest
import requests

import gmlst.database.download as dl
from gmlst.database._rate_limit import (
    HostRateGate,
    _RateLimitDetectedError,
    get_host_gate,
    parse_retry_after,
    reset_rate_gates,
)
from gmlst.database.providers.bigsdb import BigSdbProvider


@pytest.fixture(autouse=True)
def _clean_rate_gates(monkeypatch: pytest.MonkeyPatch) -> None:
    for var in (
        "GMLST_PASTEUR_API_KEY",
        "GMLST_PUBMLST_API_KEY",
        "GMLST_BIGSDB_MAX_CONNECTIONS",
        "GMLST_DOWNLOAD_429_RETRIES",
    ):
        monkeypatch.delenv(var, raising=False)
    reset_rate_gates()
    yield
    reset_rate_gates()


class TestParseRetryAfter:
    def test_parses_numeric_seconds(self) -> None:
        assert parse_retry_after("45") == 45.0
        assert parse_retry_after("1.5") == 1.5
        assert parse_retry_after("0") == 0.0

    def test_parses_http_date_header(self) -> None:
        # Wed, 21 Oct 2015 07:28:00 GMT == epoch 1445412480
        delta = parse_retry_after(
            "Wed, 21 Oct 2015 07:28:00 GMT", now_epoch=1445412430.0
        )
        assert delta == pytest.approx(50.0)

    def test_invalid_values_return_none(self) -> None:
        assert parse_retry_after(None) is None
        assert parse_retry_after("") is None
        assert parse_retry_after("not-a-number") is None


class TestHostRateGate:
    def test_zero_interval_without_429_does_not_sleep(self) -> None:
        gate = HostRateGate()
        sleeps: list[float] = []
        assert gate.wait_turn(0.0, sleep_fn=sleeps.append, now_fn=lambda: 100.0) == 0.0
        assert sleeps == []

    def test_min_interval_staggers_requests(self) -> None:
        gate = HostRateGate()
        now = {"t": 100.0}
        sleeps: list[float] = []

        def _sleep(sec: float) -> None:
            sleeps.append(sec)
            now["t"] += sec

        assert gate.wait_turn(0.25, sleep_fn=_sleep, now_fn=lambda: now["t"]) == 0.0
        assert gate.wait_turn(
            0.25, sleep_fn=_sleep, now_fn=lambda: now["t"]
        ) == pytest.approx(0.25)
        assert sleeps == [pytest.approx(0.25)]

    def test_report_rate_limit_sets_shared_cooldown_and_deduplicates_log(self) -> None:
        gate = HostRateGate()
        now = {"t": 200.0}
        wait1, pace1, log1 = gate.report_rate_limit(
            45.0, min_cooldown=30.0, now_fn=lambda: now["t"]
        )
        assert wait1 == pytest.approx(45.0)
        assert pace1 >= 0.35
        assert log1 is True

        # Sibling thread seeing 429 in the same window merges into existing deadline.
        wait2, pace2, log2 = gate.report_rate_limit(
            20.0, min_cooldown=30.0, now_fn=lambda: now["t"]
        )
        assert wait2 >= 45.0
        assert pace2 >= pace1
        # Second 429 extended streak floor to 60s -> new deadline logs once;
        # a third identical report at the same deadline is deduplicated.
        assert log2 is True
        _, _, log3 = gate.report_rate_limit(
            10.0, min_cooldown=30.0, max_cooldown=60.0, now_fn=lambda: now["t"]
        )
        assert log3 is False


class TestDownload429Resilience:
    def test_batch_auto_uses_pooled_requests_and_recovers_from_429_burst(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        monkeypatch.setattr(dl, "assert_public_url", lambda _url: None)
        monkeypatch.setattr(dl.shutil, "which", lambda _name: None)
        monkeypatch.setattr(dl.time, "sleep", lambda _s: None)
        monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_ROUNDS", "0")

        # External backends must never be called when threadpool runs tool="auto".
        monkeypatch.setattr(
            dl, "_try_curl", lambda *a, **k: pytest.fail("curl should not be called")
        )
        monkeypatch.setattr(
            dl, "_try_wget", lambda *a, **k: pytest.fail("wget should not be called")
        )

        lock = threading.Lock()
        state = {"calls": 0, "sessions": 0, "closed": 0}

        class _FakeResponse:
            def __init__(
                self, status: int, body: bytes, retry_after: str | None = None
            ):
                self.status_code = status
                self._body = body
                self.headers = {"Retry-After": retry_after} if retry_after else {}

            def raise_for_status(self) -> None:
                if self.status_code >= 400:
                    raise requests.HTTPError(f"{self.status_code}", response=self)

            def iter_content(self, chunk_size: int = 1024):
                yield self._body

        class _FakeSession:
            def __init__(self) -> None:
                with lock:
                    state["sessions"] += 1

            def get(self, url: str, **_kwargs: object) -> _FakeResponse:
                with lock:
                    state["calls"] += 1
                    n = state["calls"]
                if 4 <= n <= 7:
                    return _FakeResponse(429, b"", retry_after="25")
                return _FakeResponse(200, b">seq\nATGC\n")

            def close(self) -> None:
                with lock:
                    state["closed"] += 1

            def __enter__(self) -> _FakeSession:
                return self

            def __exit__(self, *_args: object) -> None:
                return None

        monkeypatch.setattr(dl, "_public_session", _FakeSession)

        pairs = [
            (
                f"https://rest.pubmlst.org/db/loci/L{i}/alleles_fasta",
                tmp_path / f"L{i}.tfa",
            )
            for i in range(12)
        ]
        ok, fail = dl.download_files_batch(pairs, max_concurrent=2, tool="auto")

        assert (ok, fail) == (12, 0)
        assert state["sessions"] <= 2
        assert state["closed"] == state["sessions"]
        for _url, dest in pairs:
            assert dest.read_text() == ">seq\nATGC\n"

    def test_download_file_auto_short_circuits_external_chain_on_429(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        monkeypatch.setattr(dl, "assert_public_url", lambda _url: None)
        monkeypatch.setattr(dl.shutil, "which", lambda name: f"/usr/bin/{name}")

        called: list[str] = []

        def _aria(*_a: object, **_k: object) -> bool:
            called.append("aria2c")
            return False

        def _curl(*_a: object, **_k: object) -> bool:
            called.append("curl")
            raise _RateLimitDetectedError(30.0)

        def _wget(*_a: object, **_k: object) -> bool:
            called.append("wget")
            return False

        def _requests(url: str, dest: Path, **_k: object) -> None:
            called.append("requests")
            dest.write_text("ok")

        monkeypatch.setattr(dl, "_try_aria2c", _aria)
        monkeypatch.setattr(dl, "_try_curl", _curl)
        monkeypatch.setattr(dl, "_try_wget", _wget)
        monkeypatch.setattr(dl, "download_file_requests", _requests)

        dest = tmp_path / "L1.tfa"
        dl.download_file("https://bigsdb.pasteur.fr/api/L1", dest, tool="auto")

        # curl reported 429 -> wget must NOT be tried; went directly to requests.
        assert called == ["aria2c", "curl", "requests"]
        assert get_host_gate("bigsdb.pasteur.fr").ever_rate_limited is True

        # Subsequent download_file(tool="auto") on the same host skips external tools.
        called.clear()
        dl.download_file(
            "https://bigsdb.pasteur.fr/api/L2", tmp_path / "L2.tfa", tool="auto"
        )
        assert called == ["requests"]


class TestBigSdbPolitenessPolicy:
    def test_pasteur_vs_pubmlst_politeness_profiles(
        self, monkeypatch: pytest.MonkeyPatch
    ) -> None:
        monkeypatch.delenv("GMLST_PASTEUR_API_KEY", raising=False)
        monkeypatch.delenv("GMLST_PUBMLST_API_KEY", raising=False)
        monkeypatch.delenv("GMLST_BIGSDB_MAX_CONNECTIONS", raising=False)

        pasteur = BigSdbProvider(
            "pasteur", "https://bigsdb.pasteur.fr/api/db", "Pasteur"
        )
        pubmlst = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")

        # Small MLST: pubmlst stays fast (4 conn); pasteur stays polite (2 conn).
        assert pubmlst._batch_politeness(7, "auto", 4) == ("requests", 4, 0.0, 500)
        assert pasteur._batch_politeness(7, "auto", 4) == ("requests", 2, 0.10, 500)

        # Large cgMLST (e.g. saureus_2=1716, lmonocytogenes_13=1748): capped & paced.
        assert pubmlst._batch_politeness(1716, "auto", 4) == ("requests", 2, 0.15, 250)
        assert pasteur._batch_politeness(1748, "auto", 4) == ("requests", 2, 0.25, 200)

        # Explicit user choices (-x 1, --download-tool aria2c) are honored.
        assert pubmlst._batch_politeness(1716, "aria2c", 1) == ("aria2c", 1, 0.15, 250)
        assert pasteur._batch_politeness(1748, "curl", 1) == ("curl", 1, 0.25, 200)

    def test_large_scheme_downloads_profile_after_loci_sequentially(
        self, tmp_path: Path
    ) -> None:
        provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")
        loci = [f"https://rest.pubmlst.org/db/s/loci/L{i}" for i in range(30)]
        detail = {
            "loci": loci,
            "profiles_csv": "https://rest.pubmlst.org/db/s/schemes/20/profiles_csv",
        }
        order: list[str] = []
        captured_kwargs: dict[str, object] = {}

        def _fake_batch(pairs: list[tuple[str, Path]], **kwargs: object) -> None:
            order.append("loci")
            captured_kwargs.update(kwargs)
            for _url, dest in pairs:
                dest.write_text(">L_1\nATGC\n")

        def _fake_profile(_url: str, dest: Path, **_kwargs: object) -> None:
            order.append("profile")
            dest.write_text("ST\tL0\n1\t1\n")

        with (
            patch("gmlst.database.providers.bigsdb._get_json", return_value=detail),
            patch(
                "gmlst.database.providers.bigsdb.download_required_files",
                side_effect=_fake_batch,
            ),
            patch(
                "gmlst.database.providers.bigsdb._download_file",
                side_effect=_fake_profile,
            ),
        ):
            provider.download_scheme(
                "saureus_2",
                tmp_path / "saureus_2",
                scheme_type="cgmlst",
                download_tool="auto",
                max_connections=4,
                extra={
                    "seqdef_url": "https://rest.pubmlst.org/db/s",
                    "scheme_url": "https://rest.pubmlst.org/db/s/schemes/20",
                },
            )

        assert order == ["loci", "profile"]
        assert captured_kwargs["download_tool"] == "requests"
        assert captured_kwargs["max_connections"] == 2
        assert captured_kwargs["min_interval"] == 0.15
        assert captured_kwargs["batch_size"] == 250
