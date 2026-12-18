"""WP-M (P1.5) regression tests for database providers and scheme preferences.

Covers:
- Bundled catalog scheme_name invariance for cgMLST.org, EnteroBase, PubMLST,
  and Pasteur (hard constraint).
- cgMLST.org schema_id resolution (with and without extra), alignment of
  Kpneumoniae_complex / Mtuberculosis_complex, _all_alleles.fasta exclusion,
  and staged FASTA validation before overwriting live files.
- EnteroBase organism derivation, token forwarding, SSRF redirect guarding,
  CRLF profile conversion, staged FASTA validation, and no-extra update.
- BIGSdb locus last_updated backfill, display_name classification, absent
  profiles_csv no-op updates, two-phase locus+profile commit, null/type guards,
  and 401/403 profile error translation.
- Provider.update_scheme protocol alignment, base helpers, and scheme_prefs
  corrupt-file handling.
"""

from __future__ import annotations

import gzip
import inspect
import json
import socket
import zipfile
import zlib
from collections import OrderedDict
from pathlib import Path
from types import SimpleNamespace
from typing import Any
from unittest.mock import MagicMock, patch

import pytest

import gmlst
import gmlst.database.providers.bigsdb as bigsdb
import gmlst.database.providers.cgmlst as cgmlst
import gmlst.database.providers.enterobase as enterobase
from gmlst.database.cache import DatabaseCache
from gmlst.database.download import _NonRetryableDownloadError
from gmlst.database.providers import AVAILABLE_PROVIDERS
from gmlst.database.providers.base import (
    Provider,
    SchemeInfo,
    generate_scheme_base_name,
)
from gmlst.database.providers.bigsdb import BigSdbProvider, _resolve_scheme_url
from gmlst.database.providers.cgmlst import CgmlstProvider
from gmlst.database.providers.cgmlst_schemes import _CGMLST_SCHEMES
from gmlst.database.providers.enterobase import (
    EnterobaseProvider,
    _convert_profiles_archive,
)
from gmlst.database.scheme_prefs import SchemePreference, load_scheme_preferences
from gmlst.database.url_guard import UrlGuardError

_CATALOG_DIR = Path(gmlst.__file__).resolve().parent / "data" / "catalogs"


def _scheme_info_to_dict(info: SchemeInfo) -> dict[str, Any]:
    return {
        "scheme_name": info.scheme_name,
        "display_name": info.display_name,
        "organism": info.organism,
        "scheme_type": info.scheme_type,
        "compute_type": info.compute_type,
        "n_loci": info.n_loci,
        "provider": info.provider,
        "extra": info.extra,
    }


def _mock_public_dns(monkeypatch: pytest.MonkeyPatch) -> None:
    def _fake_getaddrinfo(
        host: str, *_args: object, **_kwargs: object
    ) -> list[tuple[Any, ...]]:
        if host in ("127.0.0.1", "localhost"):
            return [
                (
                    socket.AF_INET,
                    socket.SOCK_STREAM,
                    socket.IPPROTO_TCP,
                    "",
                    ("127.0.0.1", 80),
                )
            ]
        return [
            (
                socket.AF_INET,
                socket.SOCK_STREAM,
                socket.IPPROTO_TCP,
                "",
                ("93.184.216.34", 443),
            )
        ]

    monkeypatch.setattr(
        "gmlst.database.url_guard.socket.getaddrinfo", _fake_getaddrinfo
    )


# ---------------------------------------------------------------------------
# Hard constraint: bundled catalog scheme_name invariance
# ---------------------------------------------------------------------------


def test_bundled_catalog_invariance_cgmlst(tmp_path: Path) -> None:
    """All 40 cgMLST.org schemes preserve names on standalone save and full refresh."""
    bundled = json.loads((_CATALOG_DIR / "cgmlst.json").read_text())["schemes"]
    assert len(bundled) == 40

    provider = CgmlstProvider()
    listed_infos = provider.list_schemes(scheme_type="all")
    assert len(listed_infos) == 40
    assert all(info.extra.get("schema_id") for info in listed_infos)
    listed = [_scheme_info_to_dict(info) for info in listed_infos]

    # Standalone save matches bundled cgmlst.json 100%.
    standalone_bundled = DatabaseCache(tmp_path / "standalone_bundled")
    standalone_bundled.save_catalog("cgmlst", [dict(s) for s in bundled])
    standalone_listed = DatabaseCache(tmp_path / "standalone_listed")
    standalone_listed.save_catalog("cgmlst", [dict(s) for s in listed])

    assert [
        s["scheme_name"] for s in standalone_listed.load_catalog("cgmlst") or []
    ] == [s["scheme_name"] for s in standalone_bundled.load_catalog("cgmlst") or []]

    # Full-cache refresh (all 4 providers loaded) preserves every scheme_name.
    full_cache = DatabaseCache(tmp_path / "full_cache")
    for prov in AVAILABLE_PROVIDERS:
        assert full_cache.load_catalog(prov) is not None
    before = [
        (s["display_name"], s["scheme_name"])
        for s in full_cache.load_catalog("cgmlst") or []
    ]
    full_cache.save_catalog("cgmlst", [dict(s) for s in listed])
    refreshed = full_cache.load_catalog("cgmlst") or []
    after = [(s["display_name"], s["scheme_name"]) for s in refreshed]

    assert after == before
    assert all(s["extra"].get("schema_id") for s in refreshed)
    by_display = dict(after)
    assert by_display["Klebsiella pneumoniae cgMLST"] == "kpneumoniae_25"
    assert by_display["Mycobacterium tuberculosis cgMLST"] == "mtuberculosis_1"


def test_bundled_catalog_invariance_enterobase(tmp_path: Path) -> None:
    """All 23 EnteroBase catalog entries derive exact organisms and keep names."""
    bundled = json.loads((_CATALOG_DIR / "enterobase.json").read_text())["schemes"]
    dirs = [s["extra"]["directory"] for s in bundled]
    loci_by_dir = {s["extra"]["directory"]: s["n_loci"] for s in bundled}

    provider = EnterobaseProvider()
    with (
        patch.object(provider, "_discover_remote_directories", return_value=dirs),
        patch.object(
            provider, "_count_loci", side_effect=lambda d, **_kw: loci_by_dir[d]
        ),
    ):
        listed = [_scheme_info_to_dict(info) for info in provider.list_schemes("all")]

    assert len(listed) == len(bundled)
    for expected, actual in zip(bundled, listed, strict=True):
        assert actual["organism"] == expected["organism"]
        assert actual["display_name"] == expected["display_name"]
        assert actual["scheme_type"] == expected["scheme_type"]
        assert actual["compute_type"] == expected["compute_type"]

    # Standalone and full-cache refresh both keep every scheme_name identical.
    c_bundled = DatabaseCache(tmp_path / "bundled")
    c_bundled.save_catalog("enterobase", [dict(s) for s in bundled])
    c_listed = DatabaseCache(tmp_path / "listed")
    c_listed.save_catalog("enterobase", [dict(s) for s in listed])
    assert [s["scheme_name"] for s in c_listed.load_catalog("enterobase") or []] == [
        s["scheme_name"] for s in c_bundled.load_catalog("enterobase") or []
    ]

    full_cache = DatabaseCache(tmp_path / "full")
    for prov in AVAILABLE_PROVIDERS:
        full_cache.load_catalog(prov)
    before = {
        s["extra"]["directory"]: s["scheme_name"]
        for s in full_cache.load_catalog("enterobase") or []
    }
    full_cache.save_catalog("enterobase", [dict(s) for s in listed])
    after = {
        s["extra"]["directory"]: s["scheme_name"]
        for s in full_cache.load_catalog("enterobase") or []
    }
    assert after == before


@pytest.mark.parametrize(
    ("prov", "base_url"),
    [
        ("pubmlst", "https://rest.pubmlst.org/db"),
        ("pasteur", "https://bigsdb.pasteur.fr/api/db"),
    ],
)
def test_bundled_catalog_invariance_bigsdb(
    tmp_path: Path, prov: str, base_url: str
) -> None:
    """Simulated BIGSdb list_schemes -> save_catalog preserves every bundled name."""
    bundled = json.loads((_CATALOG_DIR / f"{prov}.json").read_text())["schemes"]
    by_seqdef: OrderedDict[str, list[dict[str, Any]]] = OrderedDict()
    for scheme in bundled:
        by_seqdef.setdefault(scheme["extra"]["seqdef_url"], []).append(scheme)

    orgs: list[dict[str, Any]] = []
    schemes_by_seqdef: dict[str, list[dict[str, Any]]] = {}
    for idx, (seqdef_url, entries) in enumerate(by_seqdef.items()):
        org_name = entries[0]["organism"]
        db_name = seqdef_url.rstrip("/").split("/")[-1]
        orgs.append(
            {
                "name": f"org_{idx}",
                "description": org_name,
                "databases": [
                    {
                        "name": db_name,
                        "href": seqdef_url,
                        "description": f"{org_name} sequence/profile definitions",
                    }
                ],
            }
        )
        schemes_by_seqdef[seqdef_url] = [
            {
                "scheme": entry["extra"]["scheme_url"],
                "description": (
                    entry["display_name"][len(entry["organism"]) :].strip()
                    if entry["display_name"].startswith(entry["organism"])
                    else entry["display_name"]
                ),
                "locus_count": entry["n_loci"],
            }
            for entry in entries
        ]

    provider = BigSdbProvider(prov, base_url, prov.title())

    def _fake_get_json(url: str, **_kwargs: Any) -> Any:
        if url == base_url:
            return orgs
        if url.endswith("/schemes"):
            return {"schemes": schemes_by_seqdef[url[: -len("/schemes")]]}
        return {}

    with patch("gmlst.database.providers.bigsdb._get_json", side_effect=_fake_get_json):
        listed = [_scheme_info_to_dict(info) for info in provider.list_schemes("all")]

    assert len(listed) == len(bundled)
    for expected, actual in zip(bundled, listed, strict=True):
        assert actual["scheme_type"] == expected["scheme_type"], expected["scheme_name"]
        assert actual["compute_type"] == expected.get("compute_type", ""), expected[
            "scheme_name"
        ]

    c_bundled = DatabaseCache(tmp_path / f"{prov}_bundled")
    c_bundled.save_catalog(prov, [dict(s) for s in bundled])
    c_listed = DatabaseCache(tmp_path / f"{prov}_listed")
    c_listed.save_catalog(prov, [dict(s) for s in listed])

    expected_map = {
        s["extra"]["scheme_url"]: s["scheme_name"]
        for s in c_bundled.load_catalog(prov) or []
    }
    actual_map = {
        s["extra"]["scheme_url"]: s["scheme_name"]
        for s in c_listed.load_catalog(prov) or []
    }
    assert actual_map == expected_map


# ---------------------------------------------------------------------------
# cgMLST.org provider tests
# ---------------------------------------------------------------------------


def test_cgmlst_all_40_bundled_and_live_entries_resolve_with_empty_extra(
    tmp_path: Path,
) -> None:
    """Every entry in bundled cgmlst.json resolves even when extra={}."""
    bundled = json.loads((_CATALOG_DIR / "cgmlst.json").read_text())["schemes"]
    provider = CgmlstProvider()
    expected_by_display = {
        entry["display"]: entry["schema_id"] for entry in _CGMLST_SCHEMES
    }

    # 1. Bundled standalone names with extra={} and no sibling catalog.
    for entry in bundled:
        resolved = provider._resolve_scheme_entry(entry["scheme_name"], extra={})
        assert resolved["schema_id"] == expected_by_display[entry["display_name"]]

    # 2. Full-cache live names (brucella_4, bmallei_2, bmallei_3, campylobacter_14,
    # citrobacter_2, cronobacter_5, klebsiella_1, kpneumoniae_25, etc.) with extra={}.
    cache = DatabaseCache(tmp_path)
    for prov in AVAILABLE_PROVIDERS:
        cache.load_catalog(prov)
    live_cgmlst = cache.load_catalog("cgmlst") or []
    assert len(live_cgmlst) == 40
    for entry in live_cgmlst:
        # Both WITH sibling cache dir and WITHOUT sibling cache dir.
        dest = cache.scheme_dir(entry["scheme_name"], "cgmlst")
        resolved_with_cache = provider._resolve_scheme_entry(
            entry["scheme_name"], extra={}, dest_dir=dest
        )
        resolved_standalone = provider._resolve_scheme_entry(
            entry["scheme_name"], extra={}
        )
        want = expected_by_display[entry["display_name"]]
        assert resolved_with_cache["schema_id"] == want, entry["scheme_name"]
        assert resolved_standalone["schema_id"] == want, entry["scheme_name"]

    # 3. Explicit extra["schema_id"] takes precedence.
    override = provider._resolve_scheme_entry(
        "bmallei_1", extra={"schema_id": "Bmallei_rki"}
    )
    assert override["schema_id"] == "Bmallei_rki"

    # 4. Unknown/ambiguous scheme names still raise ValueError.
    with pytest.raises(ValueError, match="Unknown cgMLST scheme"):
        provider._resolve_scheme_entry("bmallei_99", extra={})


def test_cgmlst_excludes_all_alleles_fasta_and_detects_missing_locus(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """_all_alleles.fasta must never be counted as a locus or mask missing loci."""
    provider = CgmlstProvider()
    dest_dir = tmp_path / "brucella_4"
    dest_dir.mkdir()
    (dest_dir / "L1.fasta").write_text(">L1_1\nATGC\n")
    (dest_dir / "_all_alleles.fasta").write_text(">L1_1\nATGC\n")
    (dest_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "brucella_4",
                "schema_id": "Brucella",
                "remote": {
                    "version": "1",
                    "last_change": "2026-01-01",
                    "locus_count": "2",
                },
            }
        )
    )

    assert cgmlst._count_local_fasta_files(dest_dir) == 1

    monkeypatch.setattr(
        cgmlst,
        "_fetch_schema_status",
        lambda _sid: {"version": "1", "last_change": "2026-01-01", "locus_count": "2"},
    )
    downloaded: list[dict[str, Any]] = []

    def _fake_download(scheme_name: str, dest: Path, **kwargs: Any) -> None:
        downloaded.append({"scheme_name": scheme_name, "extra": kwargs.get("extra")})

    monkeypatch.setattr(provider, "download_scheme", _fake_download)

    changed = provider.update_scheme("brucella_4", dest_dir, extra={})
    assert changed is True
    assert downloaded == [
        {"scheme_name": "brucella_4", "extra": {"schema_id": "Brucella"}}
    ]


def test_cgmlst_validates_fastas_before_overwriting_live_files(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Invalid FASTA in update ZIP must leave live .fasta files intact."""
    provider = CgmlstProvider()
    dest_dir = tmp_path / "abaumannii_4"
    dest_dir.mkdir()
    live = dest_dir / "L1.fasta"
    live.write_text(">L1_1\nAAAA\n")

    def _fake_dl(_url: str, zip_path: Path, **_kwargs: Any) -> None:
        with zipfile.ZipFile(zip_path, "w") as zf:
            zf.writestr("L1.fasta", "<html>502 Bad Gateway</html>")

    monkeypatch.setattr(cgmlst, "download_file", _fake_dl)
    monkeypatch.setattr(
        cgmlst,
        "_fetch_schema_status",
        lambda _sid: {"version": "2", "last_change": "2026-02-01", "locus_count": "1"},
    )

    with pytest.raises(RuntimeError, match="Invalid FASTA content"):
        provider.download_scheme("abaumannii_4", dest_dir, overwrite=True)

    # Live file untouched, broken ZIP and staging dir cleaned up.
    assert live.read_text() == ">L1_1\nAAAA\n"
    assert not (dest_dir / "abaumannii_4.zip").exists()
    assert not list(dest_dir.glob(".extract.*"))


def test_cgmlst_extract_skips_dirs_normalizes_backslash_and_prunes_retired(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Extraction skips dirs, handles backslashes, ignores _*, and prunes retired."""
    provider = CgmlstProvider()
    dest_dir = tmp_path / "abaumannii_4"
    dest_dir.mkdir()
    (dest_dir / "retired.fasta").write_text(">retired_1\nTTTT\n")
    (dest_dir / "_all_alleles.fasta").write_text(">old\nAAAA\n")

    def _fake_dl(_url: str, zip_path: Path, **_kwargs: Any) -> None:
        with zipfile.ZipFile(zip_path, "w") as zf:
            zf.writestr("fake.fasta/", "")  # directory entry ending in .fasta/
            zf.writestr("nested\\L1.fasta", ">L1_1\nACGT\n")
            zf.writestr("_internal.fasta", ">x\nACGT\n")

    monkeypatch.setattr(cgmlst, "download_file", _fake_dl)
    monkeypatch.setattr(
        cgmlst,
        "_fetch_schema_status",
        lambda _sid: {"version": "2", "last_change": "2026-02-01", "locus_count": "1"},
    )

    provider.download_scheme("abaumannii_4", dest_dir, overwrite=True)

    assert (dest_dir / "L1.fasta").read_text() == ">L1_1\nACGT\n"
    assert not (dest_dir / "fake.fasta").exists()
    assert not (dest_dir / "_internal.fasta").exists()
    assert not (dest_dir / "retired.fasta").exists()
    meta = json.loads((dest_dir / ".meta.json").read_text())
    assert meta["loci"] == ["L1"]


def test_cgmlst_handles_corrupt_meta_and_zlib_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = CgmlstProvider()
    dest_dir = tmp_path / "abaumannii_4"
    dest_dir.mkdir()
    (dest_dir / ".meta.json").write_text("{corrupt-json")
    zip_path = dest_dir / "abaumannii_4.zip"
    zip_path.write_bytes(b"placeholder")

    monkeypatch.setattr(cgmlst, "_has_valid_zip", lambda _p: True)
    monkeypatch.setattr(
        cgmlst,
        "_extract_staged_fasta_entries",
        lambda *_a, **_kw: (_ for _ in ()).throw(zlib.error("corrupt deflate")),
    )

    with pytest.raises(RuntimeError, match="Invalid ZIP received"):
        provider.download_scheme("abaumannii_4", dest_dir)
    assert not zip_path.exists()


# ---------------------------------------------------------------------------
# EnteroBase provider tests
# ---------------------------------------------------------------------------


def test_enterobase_derive_organism_covers_all_bundled_directories() -> None:
    bundled = json.loads((_CATALOG_DIR / "enterobase.json").read_text())["schemes"]
    for entry in bundled:
        dir_name = entry["extra"]["directory"]
        assert EnterobaseProvider._derive_organism(dir_name) == entry["organism"], (
            dir_name
        )
    assert EnterobaseProvider._derive_organism("UnknownGenus.MLST") == "UnknownGenus"


def test_enterobase_count_loci_forwards_token_excludes_ref_and_guards_redirects(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    _mock_public_dns(monkeypatch)
    provider = EnterobaseProvider()
    seen_calls: list[tuple[str, dict[str, str]]] = []

    def _fake_get(url: str, **kwargs: Any) -> MagicMock:
        seen_calls.append((url, dict(kwargs.get("headers") or {})))
        resp = MagicMock()
        resp.status_code = 200
        resp.headers = {}
        resp.raise_for_status = lambda: None
        if url.endswith("/schemes/"):
            resp.text = (
                '<a href="../">../</a>'
                '<a href="bad/dir/">bad/dir/</a>'
                '<a href="Salmonella.cgMLSTv2/">Salmonella.cgMLSTv2/</a>'
            )
        else:
            resp.text = (
                '<a href="STMMW_0001.fasta.gz">a</a>\n'
                '<a href="STMMW_0002.fasta.gz">b</a>\n'
                '<a href="STMMW_0001_ref.fasta.gz">ref1</a>\n'
                '<a href="STMMW_0002.ref.fasta.gz">ref2</a>\n'
            )
        return resp

    monkeypatch.setattr("requests.get", _fake_get)

    schemes = provider.list_schemes(scheme_type="all", token="my-tok")
    assert len(schemes) == 1
    assert schemes[0].organism == "Salmonella enterica"
    assert schemes[0].n_loci == 2
    assert len(seen_calls) == 2
    assert all(hdrs == {"Authorization": "Basic my-tok"} for _u, hdrs in seen_calls)

    # Redirect to private loopback IP must raise UrlGuardError (and not be swallowed).
    redirect_resp = MagicMock()
    redirect_resp.status_code = 302
    redirect_resp.headers = {"Location": "http://127.0.0.1/internal"}
    monkeypatch.setattr("requests.get", lambda *_a, **_k: redirect_resp)

    with pytest.raises(UrlGuardError):
        provider._count_loci("Salmonella.cgMLSTv2", token="my-tok")

    with pytest.raises(UrlGuardError):
        provider.list_schemes(scheme_type="all", token="my-tok")


def test_enterobase_convert_profiles_archive_handles_crlf_and_bad_header(
    tmp_path: Path,
) -> None:
    gz = tmp_path / "profiles.list.gz"
    crlf_body = "ST\tlocB\tlocA\r\n1\tb1\ta1\r\n2\tb2\ta2\r\n"
    gz.write_bytes(gzip.compress(crlf_body.encode("utf-8")))
    dest = tmp_path / "senterica_2.txt"

    rows = _convert_profiles_archive(gz, dest, ["locA", "locB"])
    assert rows == 2
    assert dest.read_text() == "ST\tlocA\tlocB\n1\ta1\tb1\n2\ta2\tb2\n"

    bad_gz = tmp_path / "bad_profiles.list.gz"
    bad_gz.write_bytes(gzip.compress(b"<html><body>Error</body></html>\n"))
    bad_dest = tmp_path / "bad.txt"
    with pytest.raises(RuntimeError, match="Unexpected profiles archive header"):
        _convert_profiles_archive(bad_gz, bad_dest, ["locA"])
    assert not bad_dest.exists()
    assert not list(tmp_path.glob("*.tmp"))


def test_enterobase_update_without_extra_validates_fasta_and_prunes_removed(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = EnterobaseProvider()
    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")
    (tmp_path / "old_loc.tfa").write_text(">old_loc_1\nTTTT\n")
    (tmp_path / "senterica_2.txt").write_text("ST\tabc\n1\t1\n")
    (tmp_path / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "senterica_2",
                "directory": "Salmonella.cgMLSTv2",
                "loci": ["abc", "old_loc"],
                "locus_remote": {"abc": {"etag": "v1"}},
                "profiles_remote": {"etag": "p1"},
            }
        )
    )

    monkeypatch.setattr(provider, "_get_loci", lambda _d: ["abc"])
    monkeypatch.setattr(
        provider,
        "_fetch_locus_headers",
        lambda _d, _loci: {"abc": {"etag": "v2"}},
    )
    monkeypatch.setattr(enterobase, "_head_remote_file", lambda _url: {"etag": "p1"})

    # First attempt delivers valid gzip wrapping non-FASTA HTML -> must NOT
    # overwrite live abc.tfa or prune old_loc.tfa!
    def _bad_dl(pairs: list[tuple[str, Path]], **_kwargs: Any) -> None:
        for _url, dest in pairs:
            dest.write_bytes(gzip.compress(b"<html>error</html>"))

    monkeypatch.setattr(enterobase, "download_required_files", _bad_dl)
    with pytest.raises(RuntimeError, match="Invalid FASTA content"):
        provider.update_scheme("senterica_2", tmp_path)

    assert (tmp_path / "abc.tfa").read_text() == ">abc_1\nATGC\n"
    assert (tmp_path / "old_loc.tfa").exists()
    assert not (tmp_path / "abc.fasta.gz").exists()
    assert not list(tmp_path.glob("*.tmp"))

    # Second attempt delivers valid FASTA -> updates abc.tfa and prunes old_loc.tfa.
    def _good_dl(pairs: list[tuple[str, Path]], **_kwargs: Any) -> None:
        for _url, dest in pairs:
            dest.write_bytes(gzip.compress(b">abc_2\nGGGG\n"))

    monkeypatch.setattr(enterobase, "download_required_files", _good_dl)
    changed = provider.update_scheme("senterica_2", tmp_path)
    assert changed is True
    assert (tmp_path / "abc.tfa").read_text() == ">abc_2\nGGGG\n"
    assert not (tmp_path / "old_loc.tfa").exists()


def test_enterobase_rejects_empty_locus_list(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = EnterobaseProvider()

    monkeypatch.setattr(
        enterobase,
        "fetch_with_retry",
        lambda *_a, **_k: SimpleNamespace(text="<html>No loci</html>", headers={}),
    )
    with pytest.raises(RuntimeError, match="No loci found"):
        provider._get_loci("Salmonella.cgMLSTv2")

    # Even if _get_loci is stubbed to return [], download_scheme and update_scheme fail.
    monkeypatch.setattr(provider, "_get_loci", lambda _d: [])
    monkeypatch.setattr(enterobase, "_head_remote_file", lambda _u: {"etag": "p1"})
    with pytest.raises(RuntimeError, match="No loci found"):
        provider.download_scheme(
            "senterica_2", tmp_path, extra={"directory": "Salmonella.cgMLSTv2"}
        )
    with pytest.raises(RuntimeError, match="No loci found"):
        provider.update_scheme(
            "senterica_2", tmp_path, extra={"directory": "Salmonella.cgMLSTv2"}
        )


# ---------------------------------------------------------------------------
# BIGSdb provider tests
# ---------------------------------------------------------------------------


def test_bigsdb_update_backfills_locus_last_updated_and_detects_same_count_edit(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """First update after download_scheme persists last_updated for edit detection."""
    provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")
    seqdef = "https://rest.pubmlst.org/db/pubmlst_demo_seqdef"
    scheme_url = f"{seqdef}/schemes/1"

    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")
    (tmp_path / "demo_1.txt").write_text("ST\tabc\n1\t1\n")
    # State exactly as written by download_scheme: empty locus last_updated.
    (tmp_path / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo_1",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "seqdef_url": seqdef,
                "scheme_url": scheme_url,
                "loci": ["abc"],
                "locus_meta": {"abc": {"records": 1, "last_updated": ""}},
                "profile_meta": {"records": 1, "last_updated": "2026-01-01"},
            }
        )
    )

    remote_locus_updated = {"value": "2026-01-01"}

    def _fake_get_json(url: str, **_kwargs: Any) -> dict[str, Any]:
        if url == scheme_url:
            return {
                "loci": [f"{seqdef}/loci/abc"],
                "profiles_csv": f"{scheme_url}/profiles_csv",
                "records": 1,
                "last_updated": "2026-01-01",
            }
        if url == f"{seqdef}/loci/abc/alleles":
            return {"records": 1, "last_updated": remote_locus_updated["value"]}
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(bigsdb, "_get_json", _fake_get_json)
    dl_calls: list[list[tuple[str, Path]]] = []

    def _fake_dl(pairs: list[tuple[str, Path]], **_kwargs: Any) -> None:
        dl_calls.append(list(pairs))
        for _u, dest in pairs:
            dest.write_text(">abc_1\nGGGG\n")

    monkeypatch.setattr(bigsdb, "download_required_files", _fake_dl)

    # First update: no count change, returns False, BUT backfills last_updated!
    assert provider.update_scheme("demo_1", tmp_path) is False
    assert dl_calls == []
    meta = json.loads((tmp_path / ".meta.json").read_text())
    assert meta["locus_meta"]["abc"]["last_updated"] == "2026-01-01"

    # Second update: same record count (1) but newer last_updated -> MUST detect!
    remote_locus_updated["value"] = "2026-02-15"
    assert provider.update_scheme("demo_1", tmp_path) is True
    assert len(dl_calls) == 1
    assert dl_calls[0][0][0] == f"{seqdef}/loci/abc/alleles_fasta"
    assert (tmp_path / "abc.tfa").read_text() == ">abc_1\nGGGG\n"


def test_bigsdb_update_without_profiles_csv_returns_false_when_unchanged(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")
    seqdef = "https://rest.pubmlst.org/db/pubmlst_demo_seqdef"
    scheme_url = f"{seqdef}/schemes/1"

    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")
    (tmp_path / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo_1",
                "seqdef_url": seqdef,
                "scheme_url": scheme_url,
                "loci": ["abc"],
                "locus_meta": {"abc": {"records": 1, "last_updated": "2026-01-01"}},
                "profile_meta": {"records": 0, "last_updated": ""},
            }
        )
    )

    def _fake_get_json(url: str, **_kwargs: Any) -> dict[str, Any]:
        if url == scheme_url:
            return {"loci": [f"{seqdef}/loci/abc"]}  # no profiles_csv
        if url == f"{seqdef}/loci/abc/alleles":
            return {"records": 1, "last_updated": "2026-01-01"}
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(bigsdb, "_get_json", _fake_get_json)
    assert provider.update_scheme("demo_1", tmp_path) is False


def test_bigsdb_update_two_phase_rolls_back_loci_on_profile_failure_and_prunes(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")
    seqdef = "https://rest.pubmlst.org/db/pubmlst_demo_seqdef"
    scheme_url = f"{seqdef}/schemes/1"

    (tmp_path / "abc.tfa").write_text(">abc_1\nAAAA\n")
    (tmp_path / "retired.tfa").write_text(">retired_1\nTTTT\n")
    (tmp_path / "demo_1.txt").write_text("ST\tabc\n1\t1\n")
    (tmp_path / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo_1",
                "seqdef_url": seqdef,
                "scheme_url": scheme_url,
                "loci": ["abc", "retired"],
                "locus_meta": {"abc": {"records": 1, "last_updated": "2026-01-01"}},
                "profile_meta": {"records": 1, "last_updated": "2026-01-01"},
            }
        )
    )

    def _fake_get_json(url: str, **_kwargs: Any) -> dict[str, Any]:
        if url == scheme_url:
            return {
                "loci": [f"{seqdef}/loci/abc/"],  # trailing slash tested too
                "profiles_csv": f"{scheme_url}/profiles_csv",
                "records": 2,
                "last_updated": "2026-02-01",
            }
        if url == f"{seqdef}/loci/abc/alleles":
            return {"records": 2, "last_updated": "2026-02-01"}
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(bigsdb, "_get_json", _fake_get_json)
    seen_urls: list[str] = []

    def _fake_batch(pairs: list[tuple[str, Path]], **_kwargs: Any) -> None:
        for url, dest in pairs:
            seen_urls.append(url)
            dest.write_text(">abc_1\nAAAA\n>abc_2\nCCCC\n")

    monkeypatch.setattr(bigsdb, "download_required_files", _fake_batch)

    # Profile download fails with HTTP 401 -> loci must NOT be committed,
    # retired.tfa must NOT be deleted, and 401 must show API key hint!
    monkeypatch.setattr(
        bigsdb,
        "_download_file",
        lambda *_a, **_k: (_ for _ in ()).throw(
            _NonRetryableDownloadError(
                "Download failed (HTTP 401)",
                status_code=401,
                upstream_message="Key rejected",
            )
        ),
    )

    with pytest.raises(RuntimeError, match="GMLST_PUBMLST_API_KEY"):
        provider.update_scheme("demo_1", tmp_path)

    assert seen_urls == [f"{seqdef}/loci/abc/alleles_fasta"]
    assert (tmp_path / "abc.tfa").read_text() == ">abc_1\nAAAA\n"
    assert (tmp_path / "retired.tfa").exists()
    assert not list(tmp_path.glob("*.tmp"))

    # Now profile succeeds -> loci promoted, profile promoted, retired pruned!
    monkeypatch.setattr(
        bigsdb,
        "_download_file",
        lambda _u, dest, **_k: dest.write_text("ST\tabc\n1\t1\n2\t2\n"),
    )
    assert provider.update_scheme("demo_1", tmp_path) is True
    assert (tmp_path / "abc.tfa").read_text() == ">abc_1\nAAAA\n>abc_2\nCCCC\n"
    assert not (tmp_path / "retired.tfa").exists()
    assert (tmp_path / "demo_1.txt").read_text() == "ST\tabc\n1\t1\n2\t2\n"


def test_bigsdb_null_and_type_guards(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")

    # _fetch_locus_count handles null locus_count / null loci without TypeError.
    monkeypatch.setattr(
        bigsdb, "_get_json", lambda *_a, **_k: {"locus_count": None, "loci": ["a", "b"]}
    )
    assert provider._fetch_locus_count("https://x.invalid/schemes/1") == 2

    monkeypatch.setattr(
        bigsdb, "_get_json", lambda *_a, **_k: {"locus_count": None, "loci": None}
    )
    assert provider._fetch_locus_count("https://x.invalid/schemes/1") == 0

    # Non-list root API response raises ValueError cleanly.
    monkeypatch.setattr(bigsdb, "_get_json", lambda *_a, **_k: {"error": "oops"})
    with pytest.raises(ValueError, match="expected list"):
        provider.list_schemes("all")
    with pytest.raises(ValueError, match="expected list"):
        provider._resolve_seqdef_url("saureus_1")

    # Non-dict /schemes response raises ValueError cleanly.
    monkeypatch.setattr(bigsdb, "_get_json", lambda *_a, **_k: ["not-a-dict"])
    with pytest.raises(ValueError, match="expected object"):
        bigsdb._fetch_schemes("https://x.invalid/db/s")

    # update_scheme tolerates corrupt .meta.json and null numeric/string fields.
    seqdef = "https://rest.pubmlst.org/db/pubmlst_demo_seqdef"
    scheme_url = f"{seqdef}/schemes/1"
    (tmp_path / ".meta.json").write_text("{broken")
    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")

    def _null_fields_json(url: str, **_k: Any) -> dict[str, Any]:
        if url == scheme_url:
            return {
                "loci": [f"{seqdef}/loci/abc"],
                "records": None,
                "last_updated": None,
                "last_added": None,
            }
        return {"records": None, "last_updated": None}

    monkeypatch.setattr(bigsdb, "_get_json", _null_fields_json)
    assert (
        provider.update_scheme(
            "demo_1",
            tmp_path,
            extra={"seqdef_url": seqdef, "scheme_url": scheme_url},
        )
        is False
    )
    meta = json.loads((tmp_path / ".meta.json").read_text())
    assert meta["locus_meta"]["abc"]["last_updated"] == ""
    assert meta["profile_meta"]["last_updated"] == ""


def test_bigsdb_download_defers_profile_on_restriction_and_translates_profile_403(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")
    seqdef = "https://rest.pubmlst.org/db/pubmlst_demo_seqdef"
    scheme_url = f"{seqdef}/schemes/1"
    extra = {"seqdef_url": seqdef, "scheme_url": scheme_url}

    # 1. Restriction banner + failing probe -> profile download must NEVER start.
    monkeypatch.setattr(
        bigsdb,
        "_get_json",
        lambda *_a, **_k: {
            "loci": [f"{seqdef}/loci/abc"],
            "profiles_csv": f"{scheme_url}/profiles_csv",
            "message": "Please authenticate to access full dataset.",
        },
    )
    profile_started = False

    def _fail_if_profile_called(*_a: Any, **_k: Any) -> None:
        nonlocal profile_started
        profile_started = True

    monkeypatch.setattr(bigsdb, "_download_file", _fail_if_profile_called)
    monkeypatch.setattr(
        bigsdb,
        "_probe_first_locus",
        lambda *_a, **_k: (_ for _ in ()).throw(
            _NonRetryableDownloadError("404", status_code=404, upstream_message="none")
        ),
    )

    with pytest.raises(RuntimeError, match="requires BIGSdb authentication"):
        provider.download_scheme("demo_1", tmp_path / "run1", extra=extra)
    assert profile_started is False

    # 2. Profile HTTP 403 -> translated to actionable API key message.
    monkeypatch.setattr(
        bigsdb,
        "_get_json",
        lambda *_a, **_k: {
            "loci": [f"{seqdef}/loci/abc"],
            "profiles_csv": f"{scheme_url}/profiles_csv",
        },
    )
    monkeypatch.setattr(
        bigsdb,
        "download_required_files",
        lambda pairs, **_k: [dest.write_text(">abc_1\nATGC\n") for _u, dest in pairs],
    )
    monkeypatch.setattr(
        bigsdb,
        "_download_file",
        lambda *_a, **_k: (_ for _ in ()).throw(
            _NonRetryableDownloadError(
                "403", status_code=403, upstream_message="Forbidden"
            )
        ),
    )

    with pytest.raises(RuntimeError, match="GMLST_PUBMLST_API_KEY"):
        provider.download_scheme("demo_1", tmp_path / "run2", extra=extra)


def test_bigsdb_list_schemes_and_resolve_classify_display_name(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    provider = BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST")
    orgs = [
        {
            "name": "plasmid",
            "description": "Plasmid MLST",
            "databases": [
                {
                    "name": "pubmlst_plasmid_seqdef",
                    "href": "https://rest.pubmlst.org/db/pubmlst_plasmid_seqdef",
                    "description": "Plasmid MLST sequence/profile definitions",
                }
            ],
        },
        {
            "name": "llactis_phage",
            "description": "Lactococcus lactis 936-like bacteriophage",
            "databases": [
                {
                    "name": "pubmlst_llactis_seqdef",
                    "href": "https://rest.pubmlst.org/db/pubmlst_llactis_seqdef",
                    "description": (
                        "Lactococcus lactis 936-like bacteriophage "
                        "sequence/profile definitions"
                    ),
                }
            ],
        },
    ]

    def _fake_get_json(url: str, **_k: Any) -> Any:
        if url == "https://rest.pubmlst.org/db":
            return orgs
        if url.endswith("pubmlst_plasmid_seqdef/schemes"):
            return {
                "schemes": [
                    {
                        "scheme": "https://rest.pubmlst.org/db/pubmlst_plasmid_seqdef/schemes/3",
                        "description": "IncI1 MLST",
                        "locus_count": 5,
                    }
                ]
            }
        if url.endswith("pubmlst_llactis_seqdef/schemes"):
            return {
                "schemes": [
                    {
                        "scheme": "https://rest.pubmlst.org/db/pubmlst_llactis_seqdef/schemes/1",
                        "description": "MLST",
                        "locus_count": 6,
                    }
                ]
            }
        return {}

    monkeypatch.setattr(bigsdb, "_get_json", _fake_get_json)

    assert provider.list_schemes("mlst") == []
    all_schemes = provider.list_schemes("all")
    by_name = {s.scheme_name: s for s in all_schemes}
    assert by_name["pmlst_1"].scheme_type == "other"
    assert by_name["pmlst_1"].compute_type == ""
    assert by_name["llactis_1"].scheme_type == "other"
    assert by_name["llactis_1"].compute_type == "mlst"

    # _resolve_scheme_url honors organism_name context when supplied.
    resolved = _resolve_scheme_url(
        provider,
        "https://rest.pubmlst.org/db/pubmlst_plasmid_seqdef",
        "pmlst_1",
        "other",
        organism_name="Plasmid MLST",
    )
    assert resolved.endswith("/schemes/3")


# ---------------------------------------------------------------------------
# Provider protocol, base helpers, and scheme_prefs
# ---------------------------------------------------------------------------


def test_provider_protocol_includes_extra_and_base_helpers_handle_nulls() -> None:
    sig = inspect.signature(Provider.update_scheme)
    assert "extra" in sig.parameters

    for prov in (
        BigSdbProvider("pubmlst", "https://rest.pubmlst.org/db", "PubMLST"),
        EnterobaseProvider(),
        CgmlstProvider(),
    ):
        assert isinstance(prov, Provider)

    info = SchemeInfo.from_dict(
        {
            "scheme_name": None,
            "display_name": None,
            "organism": None,
            "scheme_type": None,
            "compute_type": None,
            "n_loci": None,
            "provider": None,
            "extra": "not-a-dict",
        }
    )
    assert info.scheme_name == ""
    assert info.display_name == ""
    assert info.organism == ""
    assert info.n_loci == 0
    assert info.extra == {}

    assert generate_scheme_base_name("   ") == "unknown"


def test_scheme_prefs_guards_corrupt_files_and_strips_aliases(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    pref = SchemePreference(
        organism="Escherichia spp.",
        type="mlst",
        order=["escherichia_1"],
        aliases=frozenset({"  Escherichia coli  "}),
    )
    assert pref.matches_organism("escherichia coli")

    with caplog.at_level("WARNING", logger="gmlst.database.scheme_prefs"):
        corrupt = tmp_path / "corrupt.json"
        corrupt.write_text("{not-json")
        assert load_scheme_preferences(corrupt) == []

        non_obj = tmp_path / "list.json"
        non_obj.write_text("[]")
        assert load_scheme_preferences(non_obj) == []

        bad_entries = tmp_path / "bad_entries.json"
        bad_entries.write_text(json.dumps({"entries": "not-a-list"}))
        assert load_scheme_preferences(bad_entries) == []

        mixed = tmp_path / "mixed.json"
        mixed.write_text(
            json.dumps(
                {
                    "entries": [
                        "not-a-dict",
                        {"organism": "Bad", "type": "mlst", "order": "not-a-list"},
                        {
                            "organism": "Good spp.",
                            "type": "mlst",
                            "order": ["good_1"],
                            "aliases": ["Good alias", 123],
                        },
                    ]
                }
            )
        )
        loaded = load_scheme_preferences(mixed)
        assert len(loaded) == 1
        assert loaded[0].organism == "Good spp."
        assert loaded[0].aliases == frozenset({"Good alias"})

    assert "Failed to load scheme preferences" in caplog.text
    assert "expected JSON object" in caplog.text
    assert "expected list" in caplog.text
