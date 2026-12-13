"""Regression tests for BIGSdb post-2024 auth cutoff and non-retryable 4xx handling."""

from __future__ import annotations

import json
import socket
from pathlib import Path
from typing import Any

import pytest
import requests

from gmlst.database import download as dl
from gmlst.database._rate_limit import reset_rate_gates
from gmlst.database.providers.bigsdb import BigSdbProvider

_RESTRICTION_BANNER = (
    "Please note that you are currently restricted to accessing data that was "
    "submitted on or prior to 2024-12-31. Please authenticate to access the "
    "full dataset."
)
_PASTEUR_SEQDEF = "https://bigsdb.pasteur.fr/api/db/pubmlst_listeria_seqdef"
_PASTEUR_SCHEME_15 = f"{_PASTEUR_SEQDEF}/schemes/15"
_PASTEUR_SCHEME_2 = f"{_PASTEUR_SEQDEF}/schemes/2"


@pytest.fixture(autouse=True)
def _isolate_env_and_dns(monkeypatch: pytest.MonkeyPatch) -> None:
    reset_rate_gates()
    for var in (
        "GMLST_PASTEUR_API_KEY",
        "GMLST_PUBMLST_API_KEY",
        "GMLST_BIGSDB_MAX_CONNECTIONS",
        "GMLST_DOWNLOAD_DELAY",
        "GMLST_DOWNLOAD_CHUNK_PAUSE",
        "GMLST_DOWNLOAD_RETRY_ROUNDS",
        "GMLST_DOWNLOAD_RETRY_PAUSE",
    ):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setattr(
        "gmlst.database.url_guard.socket.getaddrinfo",
        lambda *_args, **_kwargs: [
            (
                socket.AF_INET,
                socket.SOCK_STREAM,
                socket.IPPROTO_TCP,
                "",
                ("93.184.216.34", 443),
            )
        ],
    )


class _StubResponse:
    def __init__(
        self,
        status_code: int,
        *,
        body: bytes = b"",
        json_data: dict[str, Any] | None = None,
    ) -> None:
        self.status_code = status_code
        self._json_data = json_data
        self._body = (
            json.dumps(json_data).encode()
            if json_data is not None and not body
            else body
        )
        self.text = self._body.decode("utf-8", errors="replace")
        self.headers: dict[str, str] = {}
        self.closed = False

    def json(self) -> Any:
        if self._json_data is not None:
            return self._json_data
        return json.loads(self.text)

    def raise_for_status(self) -> None:
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}", response=self)

    def iter_content(self, chunk_size: int = 1024):
        if self._body:
            yield self._body

    def close(self) -> None:
        self.closed = True


def _install_fake_session(
    monkeypatch: pytest.MonkeyPatch,
    handler: Any,
) -> None:
    class _FakeSession:
        def __init__(self) -> None:
            self.headers: dict[str, str] = {}

        def get(self, url: str, **kwargs: Any) -> _StubResponse:
            return handler(url, kwargs)

        def __enter__(self) -> _FakeSession:
            return self

        def __exit__(self, *_args: object) -> None:
            return None

        def close(self) -> None:
            return None

    monkeypatch.setattr(dl, "_public_session", _FakeSession)


def test_unauthenticated_post2024_scheme_fails_fast_on_first_locus(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sleeps: list[float] = []
    monkeypatch.setattr(dl.time, "sleep", sleeps.append)

    loci_urls = [f"{_PASTEUR_SEQDEF}/loci/lmo{i:04d}_v2" for i in range(2, 1750)]
    requested_loci: list[str] = []

    def handler(url: str, _kwargs: dict[str, Any]) -> _StubResponse:
        if url == _PASTEUR_SCHEME_15:
            return _StubResponse(
                200,
                json_data={
                    "description": "cgMLST1748_v2",
                    "locus_count": len(loci_urls),
                    "loci": loci_urls,
                    "profiles_csv": f"{_PASTEUR_SCHEME_15}/profiles_csv",
                    "message": _RESTRICTION_BANNER,
                },
            )
        if url.endswith("/alleles_fasta"):
            requested_loci.append(url)
            locus = url.split("/loci/")[-1].split("/")[0]
            return _StubResponse(
                404,
                json_data={
                    "status": 404,
                    "title": "Error 404 - Not Found",
                    "message": f"No alleles for locus {locus} are defined.",
                },
            )
        raise AssertionError(f"Unexpected URL requested: {url}")

    _install_fake_session(monkeypatch, handler)

    provider = BigSdbProvider("pasteur", "https://bigsdb.pasteur.fr/api/db", "Pasteur")
    with pytest.raises(RuntimeError) as exc_info:
        provider.download_scheme(
            "lmonocytogenes_13",
            tmp_path,
            scheme_type="cgmlst",
            extra={
                "seqdef_url": _PASTEUR_SEQDEF,
                "scheme_url": _PASTEUR_SCHEME_15,
            },
        )

    message = str(exc_info.value)
    assert "requires BIGSdb authentication" in message
    assert "2024-12-31" in message
    assert "No alleles for locus lmo0002_v2 are defined." in message
    assert "GMLST_PASTEUR_API_KEY" in message
    assert "https://bigsdb.pasteur.fr/requesting-api-key/" in message
    assert len(requested_loci) == 1
    assert sleeps == []


def test_unauthenticated_pre2025_scheme_with_restriction_banner_still_downloads(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(dl.time, "sleep", lambda _s: None)

    loci = ["abcZ", "bglA", "cat", "dapE", "dat", "ldh", "lhkA"]
    loci_urls = [f"{_PASTEUR_SEQDEF}/loci/{name}" for name in loci]
    fasta_hits: dict[str, int] = {}

    def handler(url: str, _kwargs: dict[str, Any]) -> _StubResponse:
        if url == _PASTEUR_SCHEME_2:
            return _StubResponse(
                200,
                json_data={
                    "description": "MLST",
                    "locus_count": len(loci_urls),
                    "loci": loci_urls,
                    "profiles_csv": f"{_PASTEUR_SCHEME_2}/profiles_csv",
                    "message": _RESTRICTION_BANNER,
                },
            )
        if url.endswith("/alleles_fasta"):
            locus = url.split("/loci/")[-1].split("/")[0]
            fasta_hits[locus] = fasta_hits.get(locus, 0) + 1
            return _StubResponse(200, body=f">{locus}_1\nACGTACGT\n".encode())
        if url.endswith("/profiles_csv"):
            return _StubResponse(
                200,
                body=b"ST\tabcZ\tbglA\tcat\tdapE\tdat\tldh\tlhkA\n1\t1\t1\t1\t1\t1\t1\t1\n",
            )
        raise AssertionError(f"Unexpected URL requested: {url}")

    _install_fake_session(monkeypatch, handler)

    provider = BigSdbProvider("pasteur", "https://bigsdb.pasteur.fr/api/db", "Pasteur")
    provider.download_scheme(
        "lmonocytogenes_1",
        tmp_path,
        scheme_type="mlst",
        extra={
            "seqdef_url": _PASTEUR_SEQDEF,
            "scheme_url": _PASTEUR_SCHEME_2,
        },
    )

    assert fasta_hits == {name: 1 for name in loci}
    for name in loci:
        assert (tmp_path / f"{name}.tfa").read_text() == f">{name}_1\nACGTACGT\n"
    assert (tmp_path / "lmonocytogenes_1.txt").exists()


def test_invalid_api_key_surfaces_upstream_401_message(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GMLST_PASTEUR_API_KEY", "invalid_probe_key")
    captured_headers: list[dict[str, str]] = []

    def handler(url: str, kwargs: dict[str, Any]) -> _StubResponse:
        captured_headers.append(dict(kwargs.get("headers") or {}))
        return _StubResponse(
            401,
            json_data={
                "status": 401,
                "title": "Error 401 - Unauthorized",
                "message": "The API key used cannot access this resource",
            },
        )

    _install_fake_session(monkeypatch, handler)

    provider = BigSdbProvider("pasteur", "https://bigsdb.pasteur.fr/api/db", "Pasteur")
    with pytest.raises(RuntimeError) as exc_info:
        provider.download_scheme(
            "lmonocytogenes_13",
            tmp_path,
            scheme_type="cgmlst",
            extra={
                "seqdef_url": _PASTEUR_SEQDEF,
                "scheme_url": _PASTEUR_SCHEME_15,
            },
        )

    message = str(exc_info.value)
    assert "Authentication failed (HTTP 401)" in message
    assert "The API key used cannot access this resource" in message
    assert "GMLST_PASTEUR_API_KEY" in message
    assert captured_headers == [{"X-API-Key": "invalid_probe_key"}]


def test_batch_download_aborts_all_permanent_404_chunk_without_retry_rounds(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_ROUNDS", "3")
    monkeypatch.setenv("GMLST_DOWNLOAD_CHUNK_PAUSE", "20")
    monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_PAUSE", "60")

    sleeps: list[float] = []
    monkeypatch.setattr(dl.time, "sleep", sleeps.append)

    requested: list[str] = []

    def handler(url: str, _kwargs: dict[str, Any]) -> _StubResponse:
        requested.append(url)
        return _StubResponse(
            404,
            json_data={"status": 404, "message": "No alleles are defined."},
        )

    _install_fake_session(monkeypatch, handler)

    pairs = [
        (f"https://example.org/loci/L{i}/alleles_fasta", tmp_path / f"L{i}.tfa")
        for i in range(6)
    ]
    success, fail = dl.download_files_batch(
        pairs,
        max_concurrent=2,
        tool="requests",
        batch_size=2,
    )

    assert (success, fail) == (0, 6)
    assert len(requested) == 2
    assert sleeps == []


def test_batch_download_retries_only_transient_failures_not_404(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_ROUNDS", "1")
    monkeypatch.setenv("GMLST_DOWNLOAD_RETRY_PAUSE", "0")
    monkeypatch.setattr(dl.time, "sleep", lambda _s: None)

    counts: dict[str, int] = {}

    def handler(url: str, _kwargs: dict[str, Any]) -> _StubResponse:
        counts[url] = counts.get(url, 0) + 1
        if url.endswith("/ok"):
            return _StubResponse(200, body=b">ok_1\nACGT\n")
        if url.endswith("/flaky"):
            # Fails all 3 per-request attempts in round 0, then succeeds in round 1.
            if counts[url] <= 3:
                return _StubResponse(502, body=b"bad gateway")
            return _StubResponse(200, body=b">flaky_1\nTGCA\n")
        if url.endswith("/missing"):
            return _StubResponse(
                404,
                json_data={"status": 404, "message": "No alleles defined"},
            )
        raise AssertionError(f"Unexpected URL: {url}")

    _install_fake_session(monkeypatch, handler)

    pairs = [
        ("https://example.org/ok", tmp_path / "ok.tfa"),
        ("https://example.org/flaky", tmp_path / "flaky.tfa"),
        ("https://example.org/missing", tmp_path / "missing.tfa"),
    ]
    success, fail = dl.download_files_batch(
        pairs,
        max_concurrent=1,
        tool="requests",
    )

    assert (success, fail) == (2, 1)
    assert counts["https://example.org/ok"] == 1
    assert counts["https://example.org/flaky"] == 4
    assert counts["https://example.org/missing"] == 1
