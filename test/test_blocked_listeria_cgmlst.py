"""Regression tests for filtering Pasteur's deprecated Listeria cgMLST1748."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from gmlst.cli import main
from gmlst.core.species_id import schemes_for_organism
from gmlst.database.cache import DatabaseCache
from gmlst.database.providers import AVAILABLE_PROVIDERS
from gmlst.database.providers import bigsdb as bigsdb_mod
from gmlst.database.providers.bigsdb import BigSdbProvider, _resolve_scheme_url
from gmlst.database.scheme_prefs import load_scheme_preferences

_DEPRECATED_URL = "https://bigsdb.pasteur.fr/api/db/pubmlst_listeria_seqdef/schemes/3"
_V2_URL = "https://bigsdb.pasteur.fr/api/db/pubmlst_listeria_seqdef/schemes/15"
_MLST_URL = "https://bigsdb.pasteur.fr/api/db/pubmlst_listeria_seqdef/schemes/2"


def test_fresh_catalog_filters_deprecated_cgmlst1748_and_preserves_numbering(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)

    all_active_names: set[str] = set()
    for provider in AVAILABLE_PROVIDERS:
        catalog = cache.load_catalog(provider) or []
        all_active_names.update(str(s.get("scheme_name") or "") for s in catalog)

    pasteur = cache.load_catalog("pasteur") or []
    pasteur_listeria_cgmlst = [
        s
        for s in pasteur
        if s.get("organism") == "Listeria monocytogenes"
        and s.get("scheme_type") == "cgmlst"
    ]

    assert [s["scheme_name"] for s in pasteur_listeria_cgmlst] == ["lmonocytogenes_13"]
    assert pasteur_listeria_cgmlst[0]["extra"]["scheme_url"] == _V2_URL
    assert all(s.get("scheme_name") != "lmonocytogenes_2" for s in pasteur)
    assert all(
        (s.get("extra") or {}).get("scheme_url") != _DEPRECATED_URL for s in pasteur
    )

    # Retired lmonocytogenes_2 stays recorded in name_history so numbering never shifts.
    raw_pasteur = json.loads(cache._catalog_path("pasteur").read_text())
    assert raw_pasteur["name_history"][_DEPRECATED_URL] == "lmonocytogenes_2"
    assert raw_pasteur["name_history"][_V2_URL] == "lmonocytogenes_13"

    # Cross-provider cgmlst.org Listeria scheme keeps its canonical lmonocytogenes_15.
    cgmlst = cache.load_catalog("cgmlst") or []
    cgmlst_listeria = [
        s for s in cgmlst if s.get("organism") == "Listeria monocytogenes"
    ]
    assert [s["scheme_name"] for s in cgmlst_listeria] == ["lmonocytogenes_15"]

    # Every curated scheme_preferences.json target still resolves to an active scheme.
    missing = [
        name
        for pref in load_scheme_preferences()
        for name in pref.order_names
        if name not in all_active_names
    ]
    assert missing == []


def test_existing_cached_pasteur_catalog_hides_and_blocks_cgmlst1748(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GMLST_CACHE_DIR", str(tmp_path))

    cache = DatabaseCache(tmp_path)
    catalogs_dir = cache._catalog_dir()
    catalogs_dir.mkdir(parents=True, exist_ok=True)

    # Pre-existing cache created before cgMLST1748 was blocked still contains both.
    stale_pasteur = {
        "provider": "pasteur",
        "scheme_type": "mixed",
        "count": 2,
        "schemes": [
            {
                "scheme_name": "lmonocytogenes_2",
                "display_name": "Listeria monocytogenes cgMLST1748",
                "organism": "Listeria monocytogenes",
                "scheme_type": "cgmlst",
                "compute_type": "cgmlst",
                "n_loci": 1748,
                "provider": "pasteur",
                "extra": {"scheme_url": _DEPRECATED_URL},
            },
            {
                "scheme_name": "lmonocytogenes_13",
                "display_name": "Listeria monocytogenes cgMLST1748_v2",
                "organism": "Listeria monocytogenes",
                "scheme_type": "cgmlst",
                "compute_type": "cgmlst",
                "n_loci": 1748,
                "provider": "pasteur",
                "extra": {"scheme_url": _V2_URL},
            },
        ],
    }
    cache._catalog_path("pasteur").write_text(json.dumps(stale_pasteur))
    for other in ("pubmlst", "enterobase", "cgmlst"):
        cache._catalog_path(other).write_text(
            json.dumps({"provider": other, "scheme_type": "mixed", "schemes": []})
        )

    runner = CliRunner()

    list_res = runner.invoke(
        main, ["scheme", "list", "-p", "pasteur", "-t", "cgmlst", "-f", "json"]
    )
    assert list_res.exit_code == 0, list_res.output
    listed = json.loads(list_res.output)["data"]
    assert [row["scheme_name"] for row in listed] == ["lmonocytogenes_13"]

    rows = schemes_for_organism(cache, "Listeria monocytogenes", {"cgmlst"})
    assert [row["scheme_name"] for row in rows] == ["lmonocytogenes_13"]

    dl_res = runner.invoke(main, ["scheme", "download", "-s", "lmonocytogenes_2"])
    assert dl_res.exit_code != 0
    assert "is blocked for provider 'pasteur'" in dl_res.output

    show_res = runner.invoke(main, ["scheme", "show", "-s", "lmonocytogenes_2"])
    assert show_res.exit_code != 0
    assert "is blocked for provider 'pasteur'" in show_res.output

    with pytest.raises(
        ValueError, match="Scheme 'lmonocytogenes_2' is blocked for provider 'pasteur'"
    ):
        cache._download(
            "lmonocytogenes_2",
            provider="pasteur",
            scheme_type="cgmlst",
            token=None,
            download_tool="auto",
            max_connections=None,
        )


def test_bigsdb_resolve_scheme_url_skips_blocked_cgmlst1748(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    provider = BigSdbProvider("pasteur", "https://bigsdb.pasteur.fr/api/db", "Pasteur")
    seqdef_url = "https://bigsdb.pasteur.fr/api/db/pubmlst_listeria_seqdef"

    monkeypatch.setattr(
        bigsdb_mod,
        "_fetch_schemes",
        lambda *_args, **_kwargs: [
            {"scheme": _MLST_URL, "description": "MLST"},
            {"scheme": _DEPRECATED_URL, "description": "cgMLST1748"},
            {"scheme": _V2_URL, "description": "cgMLST1748_v2"},
        ],
    )

    assert _resolve_scheme_url(provider, seqdef_url, "lmonocytogenes_13", "cgmlst") == (
        _V2_URL
    )
    assert _resolve_scheme_url(provider, seqdef_url, "lmonocytogenes", "cgmlst") == (
        _V2_URL
    )

    monkeypatch.setattr(
        bigsdb_mod,
        "_fetch_schemes",
        lambda *_args, **_kwargs: [
            {"scheme": _DEPRECATED_URL, "description": "cgMLST1748"},
        ],
    )
    with pytest.raises(ValueError, match="No schemes found"):
        _resolve_scheme_url(provider, seqdef_url, "lmonocytogenes", "cgmlst")
