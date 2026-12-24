"""Tests for robust metadata.tsv parsing and sample-ID joining in visual MST."""

from __future__ import annotations

import pytest

from gmlst.visual.app import create_visual_app
from gmlst.visual.fast_mst import build_fast_mst
from gmlst.visual.mst import build_mst_from_tsv
from gmlst.visual.mst_shared import _normalize_sample_id


def test_normalize_sample_id_handles_paths_and_bio_extensions() -> None:
    assert _normalize_sample_id("/data/GCF_0001.2.fna") == "GCF_0001.2"
    assert _normalize_sample_id("GCF_0001.2.fasta.gz") == "GCF_0001.2"
    assert _normalize_sample_id("S1_R1.fastq.gz") == "S1"
    assert _normalize_sample_id("S1_2.fq.gz") == "S1"
    # Bare sample IDs ending in _1 / _2 must not be stripped without FASTQ ext.
    assert _normalize_sample_id("iso_1") == "iso_1"
    assert _normalize_sample_id("iso_2") == "iso_2"


@pytest.mark.parametrize(
    ("tsv", "meta", "expected_field"),
    [
        (
            "FILE\tSCHEME\tST\ta\tb\nS1\tdemo\t1\t1\t1\nS2\tdemo\t2\t1\t2\n",
            "FILE\tCountry\nS1.fna\tChina\nS2.fasta.gz\tJapan\n",
            "Country",
        ),
        (
            "FILE\tSCHEME\tST\ta\tb\nS1.fna\tdemo\t1\t1\t1\nS2.fna\tdemo\t2\t1\t2\n",
            "ID\tCountry\nS1\tChina\nS2\tJapan\n",
            "Country",
        ),
        (
            "FILE\tSCHEME\tST\ta\tb\nS1\tdemo\t1\t1\t1\nS2\tdemo\t2\t1\t2\n",
            "FILE\tID\tCountry\nS1\tLAB01\tChina\nS2\tLAB02\tJapan\n",
            "Country",
        ),
        (
            "FILE\tSCHEME\tST\ta\tb\nS1\tdemo\t1\t1\t1\nS2\tdemo\t2\t1\t2\n",
            "Sample \tLocation \n/tmp/S1_1.fastq.gz\tHangzhou, China\n"
            "/tmp/S2_R1.fq.gz\tTokyo, Japan\n",
            "Location",
        ),
        (
            "FILE\tSCHEME\tST\ta\tb\nSampleA\tdemo\t1\t1\t1\nSampleB\tdemo\t2\t1\t2\n",
            "ID\tCountry\nsamplea\tChina\nsampleb\tJapan\n",
            "Country",
        ),
    ],
)
def test_mst_and_fast_mst_join_metadata_across_id_conventions(
    tsv: str, meta: str, expected_field: str
) -> None:
    for builder in (build_mst_from_tsv, build_fast_mst):
        nodes, _edges, fields = builder(
            tsv,
            metadata_text=meta,
            aggregate_profiles=True,
        )
        assert expected_field in fields
        values = [node["meta"].get(expected_field) for node in nodes]
        assert all(values), f"Missing {expected_field} in {nodes}"
        assert len(set(values)) == 2


def test_api_mst_suggests_joined_meta_tsv_field_as_default_color() -> None:
    app = create_visual_app(title="test")
    client = app.test_client()
    tsv = "FILE\tSCHEME\tST\ta\tb\nGCF_001\tsent\t1\t1\t1\nGCF_002\tsent\t2\t1\t2\n"
    meta = "FILE\tID\tCountry\nGCF_001.fna\tL1\tChina\nGCF_002.fna\tL2\tJapan\n"
    resp = client.post(
        "/api/mst",
        json={"tsv": tsv, "metadata_tsv": meta, "aggregate_profiles": True},
    )
    assert resp.status_code == 200
    data = resp.get_json()
    assert data["default_color_field"] == "Country"
    assert "Country" in data["metadata_fields"]
    assert {n["meta"]["Country"] for n in data["nodes"]} == {"China", "Japan"}
