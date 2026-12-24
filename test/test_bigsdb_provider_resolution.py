from __future__ import annotations

import json
import os
import threading
import time
from pathlib import Path

import pytest

import gmlst.database.providers.bigsdb as bigsdb
from gmlst.database.providers.bigsdb import BigSdbProvider

_SEQDEF = "https://rest.pubmlst.org/db/pubmlst_demo_seqdef"
_SCHEME_URL = f"{_SEQDEF}/schemes/1"


def _mock_scheme_resolution(
    monkeypatch: pytest.MonkeyPatch,
    provider: BigSdbProvider,
    scheme_detail: dict,
) -> None:
    monkeypatch.setattr(
        provider,
        "_resolve_seqdef_url",
        lambda _scheme_name: (_SEQDEF, "demo"),
    )
    monkeypatch.setattr(
        bigsdb, "_resolve_scheme_url", lambda *_args, **_kwargs: _SCHEME_URL
    )
    monkeypatch.setattr(bigsdb, "_get_json", lambda url, **_kw: scheme_detail)


def test_resolve_seqdef_url_uses_provider_mapping(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    provider = BigSdbProvider(
        name="pasteur",
        base_url="https://bigsdb.pasteur.fr/api/db",
        label="Institut Pasteur",
    )

    def fake_get_json(url: str, headers=None):
        assert url == "https://bigsdb.pasteur.fr/api/db"
        return [
            {
                "name": "bordetella",
                "description": "Bordetella REST API group",
                "databases": [
                    {
                        "name": "pubmlst_bordetella_seqdef",
                        "href": "https://bigsdb.pasteur.fr/api/db/pubmlst_bordetella_seqdef",
                    }
                ],
            }
        ]

    monkeypatch.setattr("gmlst.database.providers.bigsdb._get_json", fake_get_json)

    seqdef_url, db_name = provider._resolve_seqdef_url("bpertussis_1")

    assert db_name == "pubmlst_bordetella_seqdef"
    assert seqdef_url == "https://bigsdb.pasteur.fr/api/db/pubmlst_bordetella_seqdef"


def test_resolve_seqdef_url_error_hint_uses_scheme_list(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    provider = BigSdbProvider(
        name="pasteur",
        base_url="https://bigsdb.pasteur.fr/api/db",
        label="Institut Pasteur",
    )

    monkeypatch.setattr(
        "gmlst.database.providers.bigsdb._get_json", lambda _u, **_k: []
    )

    with pytest.raises(ValueError, match="gmlst scheme list"):
        provider._resolve_seqdef_url("missing_1")


def test_resolve_scheme_url_prefers_suffix_index(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )

    monkeypatch.setattr(
        "gmlst.database.providers.bigsdb._fetch_schemes",
        lambda _seqdef_url: [
            {
                "scheme": "https://rest.pubmlst.org/db/pubmlst_vparahaemolyticus_seqdef/schemes/1",
                "description": "MLST",
            },
            {
                "scheme": "https://rest.pubmlst.org/db/pubmlst_vparahaemolyticus_seqdef/schemes/20",
                "description": "cgMLST alpha",
            },
            {
                "scheme": "https://rest.pubmlst.org/db/pubmlst_vparahaemolyticus_seqdef/schemes/31",
                "description": "cgMLST beta",
            },
            {
                "scheme": "https://rest.pubmlst.org/db/pubmlst_vparahaemolyticus_seqdef/schemes/55",
                "description": "cgMLST",
            },
        ],
    )

    resolved = bigsdb._resolve_scheme_url(
        provider,
        "https://rest.pubmlst.org/db/pubmlst_vparahaemolyticus_seqdef",
        "vparahaemolyticus_3",
        "cgmlst",
    )

    assert resolved.endswith("/schemes/55")


def test_download_scheme_uses_batch_download_with_selected_tool(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )

    monkeypatch.setattr(
        provider,
        "_resolve_seqdef_url",
        lambda _scheme_name: (
            "https://rest.pubmlst.org/db/pubmlst_demo_seqdef",
            "demo",
        ),
    )
    monkeypatch.setattr(
        bigsdb,
        "_resolve_scheme_url",
        lambda *_args, **_kwargs: (
            "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/schemes/1"
        ),
    )
    monkeypatch.setattr(
        bigsdb,
        "_get_json",
        lambda url, **_kw: (
            {
                "loci": [
                    "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/loci/abc",
                    "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/loci/def",
                ],
                "profiles_csv": "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/schemes/1/profiles_csv",
            }
            if url.endswith("/schemes/1")
            else {}
        ),
    )

    captured: dict[str, object] = {}

    def _fake_download_required_files(
        url_dest_pairs,
        *,
        provider_name,
        download_tool="auto",
        max_connections=None,
        headers=None,
    ):
        captured["pairs"] = url_dest_pairs
        captured["max_concurrent"] = max_connections
        captured["tool"] = download_tool
        captured["provider_name"] = provider_name
        for _, dest in url_dest_pairs:
            dest.write_text(">locus_1\nATGC\n")

    monkeypatch.setattr(
        bigsdb, "download_required_files", _fake_download_required_files
    )
    monkeypatch.setattr(
        bigsdb,
        "_download_file",
        lambda _url, dest, tool="auto", max_connections=None: dest.write_text(
            "ST\tabc\tdef\n1\t1\t1\n"
        ),
    )

    provider.download_scheme("demo_1", tmp_path, download_tool="aria2c")

    assert captured["tool"] == "aria2c"
    assert captured["max_concurrent"] == 4
    assert captured["provider_name"] == "pubmlst"
    assert len(captured["pairs"]) == 2


def test_update_scheme_noop_when_meta_missing_but_local_files_complete(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )

    monkeypatch.setattr(
        provider,
        "_resolve_seqdef_url",
        lambda _scheme_name: (
            "https://rest.pubmlst.org/db/pubmlst_demo_seqdef",
            "demo",
        ),
    )
    monkeypatch.setattr(
        bigsdb,
        "_resolve_scheme_url",
        lambda *_args, **_kwargs: (
            "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/schemes/1"
        ),
    )

    def _fake_get_json(url: str, headers=None):
        if url.endswith("/schemes/1"):
            return {
                "loci": [
                    "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/loci/abc",
                    "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/loci/def",
                ],
                "profiles_csv": "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/schemes/1/profiles_csv",
                "records": 1,
                "last_updated": "2026-01-01T00:00:00",
                "last_added": "2026-01-01T00:00:00",
            }
        if url.endswith("/loci/abc/alleles"):
            return {"records": 1, "last_updated": "2026-01-01T00:00:00"}
        if url.endswith("/loci/def/alleles"):
            return {"records": 1, "last_updated": "2026-01-01T00:00:00"}
        return {}

    monkeypatch.setattr(bigsdb, "_get_json", _fake_get_json)

    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")
    (tmp_path / "def.tfa").write_text(">def_1\nATGC\n")
    (tmp_path / "demo_1.txt").write_text("ST\tabc\tdef\n1\t1\t1\n")
    (tmp_path / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo_1",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "loci": ["abc", "def"],
            }
        )
    )

    calls = {"batch": 0, "single": 0}

    def _fake_download_required_files(*_args, **_kwargs):
        calls["batch"] += 1

    def _fake_download(*_args, **_kwargs):
        calls["single"] += 1

    monkeypatch.setattr(
        bigsdb, "download_required_files", _fake_download_required_files
    )
    monkeypatch.setattr(bigsdb, "_download_file", _fake_download)

    changed = provider.update_scheme("demo_1", tmp_path)

    assert changed is False
    assert calls["batch"] == 0
    assert calls["single"] == 0


def test_download_scheme_cleans_profile_tmp_when_loci_fail(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )
    _mock_scheme_resolution(
        monkeypatch,
        provider,
        {
            "loci": [f"{_SEQDEF}/loci/abc", f"{_SEQDEF}/loci/def"],
            "profiles_csv": f"{_SCHEME_URL}/profiles_csv",
        },
    )

    profile_written = threading.Event()

    def _fail_loci(url_dest_pairs, **_kwargs):
        profile_written.wait(timeout=5)
        raise RuntimeError("network down")

    monkeypatch.setattr(bigsdb, "download_required_files", _fail_loci)

    def _fake_profile_download(_url, dest, **_kwargs):
        dest.write_text("ST\tabc\tdef\n1\t1\t1\n")
        profile_written.set()

    monkeypatch.setattr(bigsdb, "_download_file", _fake_profile_download)

    with pytest.raises(RuntimeError, match="network down"):
        provider.download_scheme("demo_1", tmp_path)

    assert not (tmp_path / "demo_1.txt.tmp").exists()


def test_download_scheme_removes_stale_temp_files_on_success(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )
    _mock_scheme_resolution(
        monkeypatch,
        provider,
        {
            "loci": [f"{_SEQDEF}/loci/abc", f"{_SEQDEF}/loci/def"],
            "profiles_csv": f"{_SCHEME_URL}/profiles_csv",
        },
    )

    def _fake_batch(url_dest_pairs, **_kwargs):
        for _url, dest in url_dest_pairs:
            dest.write_text(">locus_1\nATGC\n")

    monkeypatch.setattr(bigsdb, "download_required_files", _fake_batch)
    monkeypatch.setattr(
        bigsdb,
        "_download_file",
        lambda _url, dest, **_kwargs: dest.write_text("ST\tabc\tdef\n1\t1\t1\n"),
    )

    stale_tmp = tmp_path / "removed_locus.tfa.tmp"
    stale_aria = tmp_path / "abc.tfa.aria2"
    fresh_tmp = tmp_path / "in_flight.tfa.tmp"
    fresh_aria = tmp_path / "in_flight.tfa.aria2"
    stale_tmp.write_text("stale from failed run")
    stale_aria.write_text("stale aria2 control file")
    fresh_tmp.write_text("active peer staging file")
    fresh_aria.write_text("active peer aria2 control file")
    old_mtime = time.time() - 7200.0
    os.utime(stale_tmp, (old_mtime, old_mtime))
    os.utime(stale_aria, (old_mtime, old_mtime))

    provider.download_scheme("demo_1", tmp_path)

    assert not stale_tmp.exists()
    assert not stale_aria.exists()
    assert fresh_tmp.exists()
    assert fresh_aria.exists()
    assert (tmp_path / "abc.tfa").exists()
    assert (tmp_path / "demo_1.txt").exists()


def test_sweep_stale_temp_files_respects_grace_period(tmp_path: Path) -> None:
    old_tmp = tmp_path / "old.tfa.tmp"
    old_aria = tmp_path / "old.tfa.aria2"
    recent_tmp = tmp_path / "recent.tfa.tmp"
    recent_aria = tmp_path / "recent.tfa.aria2"
    for path in (old_tmp, old_aria, recent_tmp, recent_aria):
        path.write_text("data")

    expired = time.time() - 3700.0
    os.utime(old_tmp, (expired, expired))
    os.utime(old_aria, (expired, expired))

    bigsdb._sweep_stale_temp_files(tmp_path)

    assert not old_tmp.exists()
    assert not old_aria.exists()
    assert recent_tmp.exists()
    assert recent_aria.exists()


def test_update_scheme_cleans_locus_tmp_files_on_verification_failure(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )
    monkeypatch.setattr(
        provider,
        "_resolve_seqdef_url",
        lambda _scheme_name: (_SEQDEF, "demo"),
    )
    monkeypatch.setattr(
        bigsdb, "_resolve_scheme_url", lambda *_args, **_kwargs: _SCHEME_URL
    )

    def _fake_alleles(url: str, headers=None):
        if url.endswith("/schemes/1"):
            return {
                "loci": [f"{_SEQDEF}/loci/abc", f"{_SEQDEF}/loci/def"],
                "profiles_csv": f"{_SCHEME_URL}/profiles_csv",
                "records": 1,
                "last_updated": "2026-01-01T00:00:00",
                "last_added": "2026-01-01T00:00:00",
            }
        if url.endswith("/loci/abc/alleles"):
            return {"records": 2, "last_updated": "2026-01-02T00:00:00"}
        if url.endswith("/loci/def/alleles"):
            return {"records": 1, "last_updated": "2026-01-01T00:00:00"}
        return {}

    monkeypatch.setattr(bigsdb, "_get_json", _fake_alleles)

    (tmp_path / "abc.tfa").write_text(">abc_1\nATGC\n")
    (tmp_path / "def.tfa").write_text(">def_1\nATGC\n")
    (tmp_path / "demo_1.txt").write_text("ST\tabc\tdef\n1\t1\t1\n")
    (tmp_path / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo_1",
                "provider": "pubmlst",
                "scheme_type": "mlst",
                "loci": ["abc", "def"],
            }
        )
    )

    def _fake_batch(url_dest_pairs, **_kwargs):
        for _url, dest in url_dest_pairs:
            dest.write_text(">abc_1\nATGC\n")

    monkeypatch.setattr(bigsdb, "download_required_files", _fake_batch)

    with pytest.raises(RuntimeError, match="Incomplete locus download"):
        provider.update_scheme("demo_1", tmp_path)

    assert not (tmp_path / "abc.tfa.tmp").exists()
    assert (tmp_path / "abc.tfa").exists()


def test_resolve_seqdef_url_db_alias_beats_org_order(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Aliases pin exact seqdef DBs where org-level ordering would mispick.

    PubMLST groups several species under one REST org whose database list
    order is arbitrary (e.g. cutibacterium lists cavidum before pacnes),
    so scheme bases carry explicit DB aliases.
    """
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )

    def fake_get_json(url: str, headers=None):
        return [
            {
                "name": "cutibacterium",
                "description": "Cutibacterium spp.",
                "databases": [
                    {
                        "name": "pubmlst_cavidum_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_cavidum_seqdef",
                    },
                    {
                        "name": "pubmlst_pacnes_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_pacnes_seqdef",
                    },
                ],
            },
            {
                "name": "burkholderia",
                "description": "Burkholderia spp.",
                "databases": [
                    {
                        "name": "pubmlst_bcc_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_bcc_seqdef",
                    },
                    {
                        "name": "pubmlst_bmallei_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_bmallei_seqdef",
                    },
                ],
            },
        ]

    monkeypatch.setattr("gmlst.database.providers.bigsdb._get_json", fake_get_json)

    url, db = provider._resolve_seqdef_url("cacnes_1")
    assert db == "pubmlst_pacnes_seqdef"  # not cavidum despite list order

    url, db = provider._resolve_seqdef_url("bcepacia_1")
    assert db == "pubmlst_bcc_seqdef"


def test_resolve_seqdef_url_unrelated_scheme_unaffected_by_aliases(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )

    def fake_get_json(url: str, headers=None):
        return [
            {
                "name": "burkholderia",
                "description": "Burkholderia spp.",
                "databases": [
                    {
                        "name": "pubmlst_bcc_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_bcc_seqdef",
                    },
                    {
                        "name": "pubmlst_bmallei_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_bmallei_seqdef",
                    },
                ],
            }
        ]

    monkeypatch.setattr("gmlst.database.providers.bigsdb._get_json", fake_get_json)

    url, db = provider._resolve_seqdef_url("bmallei_1")
    assert db == "pubmlst_bmallei_seqdef"


def test_resolve_seqdef_url_pmlst_family(monkeypatch: pytest.MonkeyPatch) -> None:
    provider = BigSdbProvider(
        name="pubmlst",
        base_url="https://rest.pubmlst.org/db",
        label="PubMLST",
    )

    def fake_get_json(url: str, headers=None):
        return [
            {
                "name": "plasmid",
                "description": "Plasmid MLST",
                "databases": [
                    {
                        "name": "pubmlst_plasmid_seqdef",
                        "href": "https://rest.pubmlst.org/db/pubmlst_plasmid_seqdef",
                    }
                ],
            }
        ]

    monkeypatch.setattr("gmlst.database.providers.bigsdb._get_json", fake_get_json)

    url, db = provider._resolve_seqdef_url("pmlst_1")
    assert db == "pubmlst_plasmid_seqdef"
