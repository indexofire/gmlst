"""Tests for pairwise allele + nucleotide sequence comparison endpoints."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from gmlst.visual.app import create_visual_app
from gmlst.visual.pair_detail import build_pair_detail_from_tsv
from gmlst.visual.sequence_diff import (
    compare_allele_sequences,
    list_available_schemes,
    parse_allele_fasta_text,
    resolve_scheme_sequences,
)


def test_parse_allele_fasta_handles_underscore_loci_and_prefixes() -> None:
    fasta = "\n".join(
        [
            ">LOC_01_1",
            "ATGAAAGCTTAA",
            ">LOC_01_2",
            "ATGAAAGTTTAA",
            ">sampleX|LOC_02-10",
            "ATGCCCTAA",
            ">arcC_4",
            "ATGGGGTAA",
        ]
    )
    parsed = parse_allele_fasta_text(fasta, known_loci={"LOC_01", "LOC_02", "arcC"})
    assert parsed[("LOC_01", "1")] == "ATGAAAGCTTAA"
    assert parsed[("LOC_01", "2")] == "ATGAAAGTTTAA"
    assert parsed[("LOC_02", "10")] == "ATGCCCTAA"
    assert parsed[("arcC", "4")] == "ATGGGGTAA"


def test_compare_allele_sequences_annotates_snps_codons_and_indels() -> None:
    # Codon 2: AAA (Lys) -> AAG (Lys, synonymous transition A->G)
    # Codon 3: GCT (Ala) -> GTT (Val, missense transition C->T)
    # Codon 4: TGC (Cys) -> TGA (*, nonsense transversion C->A)
    left = "ATGAAAGCTTGCTAA"
    right = "ATGAAGGTTTGATAA"
    res = compare_allele_sequences(left, right)
    assert res["snp_count"] == 3
    assert res["transitions"] == 2
    assert res["transversions"] == 1
    assert res["indel_events"] == 0
    assert res["in_frame"] is True
    assert [m["effect"] for m in res["mutations"]] == [
        "synonymous",
        "missense",
        "nonsense",
    ]
    assert res["mutations"][1]["aa_change"] == "Ala3Val"

    # 3-bp in-frame deletion
    indel_res = compare_allele_sequences("ATGAAAGCTTAA", "ATGGCTTAA")
    assert indel_res["snp_count"] == 0
    assert indel_res["indel_events"] == 1
    assert indel_res["indel_bases"] == 3
    assert indel_res["in_frame"] is True
    assert indel_res["mutations"][0]["kind"] == "deletion"
    assert indel_res["mutations"][0]["effect"] == "inframe_deletion"
    assert indel_res["mutations"][0]["aa_change"] == "Lys2del"
    assert indel_res["mutations"][0]["codon_left"] == "AAA"
    assert indel_res["mutations"][0]["codon_right"] == "---"
    assert indel_res["aligned_right"] == "ATG---GCTTAA"

    # Bacterial Table 11 start codons (ATG -> GTG / TTG at codon 1 = synonymous Met1=)
    start_res = compare_allele_sequences("ATGAAAGCTTAA", "GTGAAAGCTTAA")
    assert start_res["mutations"][0]["effect"] == "synonymous"
    assert start_res["mutations"][0]["aa_left"] == "Met"
    assert start_res["mutations"][0]["aa_right"] == "Met"
    assert start_res["mutations"][0]["aa_change"] == "Met1="

    # 3-bp in-frame insertion + downstream missense SNP preserves codon annotation
    ins_snp_res = compare_allele_sequences("ATGGCTTAA", "ATGAAAGTTTAA")
    assert ins_snp_res["in_frame"] is True
    assert ins_snp_res["indel_events"] == 1
    assert ins_snp_res["snp_count"] == 1
    ins_mut = next(m for m in ins_snp_res["mutations"] if m["kind"] == "insertion")
    snp_mut = next(m for m in ins_snp_res["mutations"] if m["length"] == 1)
    assert ins_mut["effect"] == "inframe_insertion"
    assert ins_mut["aa_change"] == "ins2Lys"
    assert snp_mut["effect"] == "missense"
    assert snp_mut["aa_left"] == "Ala"
    assert snp_mut["aa_right"] == "Val"


def test_list_available_schemes_is_readonly_and_resolves_local_scheme(
    tmp_path: Path,
) -> None:
    missing_root = tmp_path / "does_not_exist"
    assert list_available_schemes(cache_root=missing_root) == []
    assert not missing_root.exists()

    scheme_dir = tmp_path / "pubmlst" / "demo_scheme"
    scheme_dir.mkdir(parents=True)
    (scheme_dir / ".meta.json").write_text(
        json.dumps({"scheme_type": "mlst", "loci": ["LOC_01", "LOC_02"]})
    )
    (scheme_dir / "LOC_01.tfa").write_text(
        ">LOC_01_1\nATGAAAGCTTAA\n>LOC_01_2\nATGAAAGTTTAA\n"
    )

    schemes = list_available_schemes(cache_root=tmp_path)
    assert schemes == [
        {
            "id": "pubmlst/demo_scheme",
            "scheme": "demo_scheme",
            "provider": "pubmlst",
            "scheme_type": "mlst",
            "loci_count": 2,
        }
    ]

    seqs, resolved_id = resolve_scheme_sequences(
        {"LOC_01": {"1", "2"}},
        all_loci=["LOC_01", "LOC_02"],
        cache_root=tmp_path,
    )
    assert resolved_id == "pubmlst/demo_scheme"
    assert seqs[("LOC_01", "1")] == "ATGAAAGCTTAA"
    assert seqs[("LOC_01", "2")] == "ATGAAAGTTTAA"


def test_build_pair_detail_resolves_aggregated_labels_and_fasta() -> None:
    tsv = "\n".join(
        [
            "FILE\tLOC_01\tLOC_02\tLOC_03",
            "s1\t1\t1\t1",
            "s1_dup\t1\t1\t1",
            "s2\t2\tLNF\t1",
        ]
    )
    fasta = ">LOC_01_1\nATGAAAGCTTAA\n>LOC_01_2\nATGAAAGTTTAA\n"

    detail = build_pair_detail_from_tsv(
        tsv,
        left_label="s1 (+1)",
        right_label="s2",
        include_missing=False,
        aggregate_profiles=True,
        allele_fasta=fasta,
    )
    assert detail["left_label"] == "s1 (+1)"
    assert detail["left_members"] == ["s1", "s1_dup"]
    assert detail["summary"]["allele_difference_count"] == 1
    assert detail["summary"]["identical_loci"] == 1
    assert detail["summary"]["right_missing_count"] == 1
    assert detail["summary"]["distance"] == 1
    assert detail["sequence_summary"]["resolved_loci_count"] == 1
    assert detail["sequence_summary"]["total_snps"] == 1
    assert len(detail["differences"]) == 2
    diff_loc1 = detail["differences"][0]
    assert diff_loc1["locus"] == "LOC_01"
    assert diff_loc1["sequence_diff"]["mutations"][0]["aa_change"] == "Ala3Val"


def test_api_pair_detail_and_schemes_endpoints(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    scheme_dir = tmp_path / "pubmlst" / "saureus"
    scheme_dir.mkdir(parents=True)
    (scheme_dir / ".meta.json").write_text(
        json.dumps({"scheme_type": "mlst", "loci": ["arcC", "aroE"]})
    )
    (scheme_dir / "arcC.tfa").write_text(
        ">arcC_1\nATGAAAGCTTAA\n>arcC_2\nATGAAGGCTTAA\n"
    )
    monkeypatch.setenv("GMLST_CACHE_DIR", str(tmp_path))

    app = create_visual_app(title="pair detail test")
    client = app.test_client()

    schemes_resp = client.get("/api/schemes")
    assert schemes_resp.status_code == 200
    assert schemes_resp.get_json()["schemes"][0]["id"] == "pubmlst/saureus"

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tarcC\taroE",
            "isoA\tsaureus\t1\t1\t1",
            "isoB\tsaureus\t2\t2\t1",
        ]
    )
    resp = client.post(
        "/api/pair-detail",
        json={
            "tsv": tsv,
            "left_label": "isoA",
            "right_label": "isoB",
            "include_missing": False,
        },
    )
    assert resp.status_code == 200
    payload = resp.get_json()
    assert payload["summary"]["distance"] == 1
    assert payload["sequence_summary"]["scheme_used"] == "pubmlst/saureus"
    assert payload["sequence_summary"]["total_snps"] == 1
    assert payload["differences"][0]["sequence_diff"]["mutations"][0]["effect"] == (
        "synonymous"
    )

    bad = client.post(
        "/api/pair-detail",
        json={"tsv": tsv, "left_label": "isoA", "right_label": "missing"},
    )
    assert bad.status_code == 400
