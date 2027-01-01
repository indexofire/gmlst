"""Regression tests for WP-K (P1.3 calling, ST lookup, chew policy, typing runner)."""

from __future__ import annotations

import threading
from pathlib import Path
from types import SimpleNamespace
from typing import Any, cast

import pytest

from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.calling.allele import LocusCall, _confidence, call_all_loci, call_best_allele
from gmlst.calling.chew_codes import ChewCategory
from gmlst.calling.chew_inferred import (
    CdsIntervalIndex,
    ChewInferredAssigner,
    LazySampleContigs,
    extract_inferred_sequence,
    hash_inferred_sequence,
)
from gmlst.calling.chew_policy import _size_classification, classify_chew_style_calls
from gmlst.calling.fragment_join import join_locus_fragments
from gmlst.calling.scoring import SampleStatus
from gmlst.calling.st_lookup import STResult, lookup_st
from gmlst.commands.typing_runner import _should_use_process_pool, execute_typing_run
from gmlst.database.cache import DatabaseCache
from gmlst.database.schema import Scheme


def _revcomp(seq: str) -> str:
    table = str.maketrans(
        "ACGTRYKMSWBDHVNacgtrykmswbdhvn",
        "TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
    )
    return seq.translate(table)[::-1]


# ---------------------------------------------------------------------------
# 1. calling/allele.py
# ---------------------------------------------------------------------------


def test_divergent_full_coverage_hit_is_classified_as_novel() -> None:
    """identity < min_identity with coverage >= min_coverage yields novel (~X)."""
    match = AlleleMatch(
        locus="adk",
        allele_id="7",
        identity=92.0,
        coverage=1.0,
        score=92.0,
        alignment_length=400,
        sequence="AT-GC" * 80,
    )
    call = call_best_allele([match], min_identity=95.0, min_coverage=0.95)
    assert call.call_type == "novel"
    assert call.allele_id == "7"
    assert call.allele_ids == ["7"]
    assert call.novel_sequence == "ATGC" * 80

    res = STResult(sample_id="s1", scheme="demo", st=None, locus_calls={"adk": call})
    assert res.format_tsv_row(["adk"]) == "s1\tdemo\t-\t~7"

    # Low-depth FASTQ full-coverage hit below min_depth is gated to missing.
    low_depth = AlleleMatch(
        locus="adk",
        allele_id="7",
        identity=92.0,
        coverage=1.0,
        score=92.0,
        depth=3.0,
        sequence="ATGC" * 100,
    )
    low_call = call_best_allele(
        [low_depth], min_identity=95.0, min_coverage=0.95, min_depth=10.0
    )
    assert low_call.call_type == "missing"
    assert low_call.novel_sequence is None

    # Gap-only sequence produces novel_sequence=None rather than empty string.
    gap_only = AlleleMatch(
        locus="adk",
        allele_id="8",
        identity=90.0,
        coverage=0.96,
        score=90.0,
        sequence="----",
    )
    gap_call = call_best_allele([gap_only], min_identity=95.0, min_coverage=0.95)
    assert gap_call.call_type == "novel"
    assert gap_call.novel_sequence is None


def test_partial_fallback_ignores_micro_hits_and_low_depth_hits() -> None:
    micro_hit = AlleleMatch(
        locus="adk",
        allele_id="1",
        identity=100.0,
        coverage=0.05,
        score=10.0,
    )
    real_partial = AlleleMatch(
        locus="adk",
        allele_id="2",
        identity=92.0,
        coverage=0.80,
        score=80.0,
    )
    call = call_best_allele(
        [micro_hit, real_partial],
        min_identity=95.0,
        min_coverage=0.95,
    )
    assert call.call_type == "partial"
    assert call.allele_id == "2"

    # Low-depth FASTQ trace contamination must not win or become partial.
    low_depth = AlleleMatch(
        locus="adk",
        allele_id="9",
        identity=100.0,
        coverage=1.0,
        depth=2.0,
        score=100.0,
    )
    missing_call = call_best_allele(
        [low_depth],
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
    )
    assert missing_call.call_type == "missing"
    assert missing_call.allele_id is None

    deep_partial = AlleleMatch(
        locus="adk",
        allele_id="5",
        identity=92.0,
        coverage=0.80,
        depth=25.0,
        score=80.0,
    )
    winner = call_best_allele(
        [low_depth, deep_partial],
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
    )
    assert winner.call_type == "partial"
    assert winner.allele_id == "5"


def test_joint_disjoint_fallback_respects_min_depth() -> None:
    seq = "ACGT" * 50  # 200 bp
    frags = [
        AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=100.0,
            coverage=0.5,
            depth=2.0,
            strand="+",
            score=50.0,
            alignment_length=100,
            sequence=seq[:100],
            query_contig="cA",
            allele_length=200,
            allele_start=0,
            allele_end=100,
        ),
        AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=100.0,
            coverage=0.5,
            depth=2.0,
            strand="+",
            score=50.0,
            alignment_length=100,
            sequence=seq[100:],
            query_contig="cB",
            allele_length=200,
            allele_start=100,
            allele_end=200,
        ),
    ]
    call = call_best_allele(
        list(frags),
        fragments=frags,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
    )
    assert call.call_type == "missing"
    assert call.fragments is None


def test_synthetic_retry_does_not_attach_fragments_when_other_allele_wins() -> None:
    seq = "ACGT" * 50  # 200 bp
    # Reconstructed allele "1" spans [0, 170) -> cov 0.85 < 0.95, identity 98.0
    frags = [
        AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=98.0,
            coverage=0.55,
            strand="+",
            score=50.0,
            alignment_length=110,
            sequence=seq[:110],
            query_contig="cA",
            allele_length=200,
            allele_start=0,
            allele_end=110,
        ),
        AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=98.0,
            coverage=0.50,
            strand="+",
            score=50.0,
            alignment_length=100,
            sequence=seq[70:170],
            query_contig="cB",
            allele_length=200,
            allele_start=70,
            allele_end=170,
        ),
    ]
    # Higher-identity partial match for allele "2" wins on partial fallback
    other = AlleleMatch(
        locus="L1",
        allele_id="2",
        identity=100.0,
        coverage=0.80,
        score=80.0,
        alignment_length=160,
    )
    call = call_best_allele(
        [other],
        fragments=frags,
        min_identity=95.0,
        min_coverage=0.95,
    )
    assert call.call_type == "partial"
    assert call.allele_id == "2"
    assert call.fragments is None


def test_empty_matches_still_runs_fragment_joining() -> None:
    seq = "ACGT" * 50  # 200 bp
    overlapping = [
        AlleleMatch(
            locus="L1",
            allele_id="3",
            identity=100.0,
            coverage=0.65,
            strand="+",
            score=65.0,
            alignment_length=130,
            sequence=seq[:130],
            query_contig="cA",
            allele_length=200,
            allele_start=0,
            allele_end=130,
        ),
        AlleleMatch(
            locus="L1",
            allele_id="3",
            identity=100.0,
            coverage=0.50,
            strand="+",
            score=50.0,
            alignment_length=100,
            sequence=seq[100:],
            query_contig="cB",
            allele_length=200,
            allele_start=100,
            allele_end=200,
        ),
    ]
    call = call_best_allele(
        [],
        fragments=overlapping,
        min_identity=95.0,
        min_coverage=0.95,
    )
    assert call.locus == "L1"
    assert call.call_type == "exact"
    assert call.allele_id == "3"
    assert call.fragments is not None
    assert len(call.fragments) == 2

    disjoint = [
        AlleleMatch(
            locus="L2",
            allele_id="4",
            identity=100.0,
            coverage=0.5,
            strand="+",
            score=50.0,
            alignment_length=100,
            sequence=seq[:100],
            query_contig="cA",
            allele_length=200,
            allele_start=0,
            allele_end=100,
        ),
        AlleleMatch(
            locus="L2",
            allele_id="4",
            identity=100.0,
            coverage=0.5,
            strand="+",
            score=50.0,
            alignment_length=100,
            sequence=seq[100:],
            query_contig="cB",
            allele_length=200,
            allele_start=100,
            allele_end=200,
        ),
    ]
    joint_call = call_best_allele(
        [],
        fragments=disjoint,
        min_identity=95.0,
        min_coverage=0.95,
    )
    assert joint_call.locus == "L2"
    assert joint_call.call_type == "partial"
    assert joint_call.allele_id == "4"
    assert joint_call.best_match is not None
    assert joint_call.best_match.coverage == pytest.approx(1.0)
    assert joint_call.fragments is not None


def test_confidence_clamped_to_unit_interval_and_preserves_penalties() -> None:
    over = AlleleMatch(locus="a", allele_id="1", identity=99.5, coverage=1.02)
    assert _confidence(over) == 1.0

    over_contaminated = AlleleMatch(
        locus="a",
        allele_id="1",
        identity=100.0,
        coverage=1.2,
        depth=500.0,
    )
    assert _confidence(over_contaminated) == pytest.approx(0.9)

    half_depth = AlleleMatch(
        locus="a",
        allele_id="1",
        identity=100.0,
        coverage=1.0,
        depth=15.0,
    )
    assert _confidence(half_depth) == pytest.approx(0.5)

    negative = AlleleMatch(
        locus="a",
        allele_id="1",
        identity=-10.0,
        coverage=0.8,
        depth=-5.0,
    )
    assert _confidence(negative) == 0.0


def test_call_all_loci_multihit_and_missing_backfill() -> None:
    aln = AlignmentResult(
        sample_id="s1",
        matches=[
            AlleleMatch(locus="locA", allele_id="1", identity=100.0, coverage=1.0),
            AlleleMatch(locus="locA", allele_id="2", identity=100.0, coverage=1.0),
        ],
    )
    calls = call_all_loci(
        aln,
        ["locA", "locB"],
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        min_join_overlap=10,
    )
    assert calls["locA"].multiple_hits is True
    assert calls["locA"].allele_ids == ["1", "2"]
    assert calls["locB"].locus == "locB"
    assert calls["locB"].call_type == "missing"


# ---------------------------------------------------------------------------
# 2. calling/fragment_join.py
# ---------------------------------------------------------------------------


def test_fragment_join_rejects_gapped_and_length_mismatched_fragments() -> None:
    allele = "ACGT" * 50  # 200 bp

    def _frag(
        seq: str,
        start: int,
        end: int,
        contig: str = "c1",
    ) -> AlleleMatch:
        return AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=99.0,
            coverage=(end - start) / 200,
            strand="+",
            score=100.0,
            alignment_length=len(seq),
            sequence=seq,
            query_contig=contig,
            allele_length=200,
            allele_start=start,
            allele_end=end,
        )

    # Gap character in first fragment
    gapped_first = [
        _frag(allele[:120] + "-" + allele[121:130], 0, 130, "cA"),
        _frag(allele[100:200], 100, 200, "cB"),
    ]
    assert (
        join_locus_fragments(gapped_first, min_identity=95.0, min_coverage=0.95) is None
    )

    # Contained second fragment with trailing insertion must not append bases
    contained_insertion = [
        _frag(allele[:200], 0, 200, "cA"),
        _frag(allele[50:150] + "GGGGGG", 50, 150, "cB"),
    ]
    assert (
        join_locus_fragments(contained_insertion, min_identity=95.0, min_coverage=0.95)
        is None
    )

    # Negative start or zero allele_length ignored
    invalid_start = AlleleMatch(
        locus="L1",
        allele_id="1",
        identity=100.0,
        coverage=0.6,
        strand="+",
        sequence=allele[:120],
        query_contig="cA",
        allele_length=200,
        allele_start=-1,
        allele_end=119,
    )
    assert (
        join_locus_fragments(
            [invalid_start, _frag(allele[100:200], 100, 200, "cB")],
            min_identity=95.0,
            min_coverage=0.95,
        )
        is None
    )


def test_fragment_join_deterministic_on_equal_allele_start() -> None:
    allele = "ACGT" * 75  # 300 bp
    f_short = AlleleMatch(
        locus="L1",
        allele_id="1",
        identity=100.0,
        coverage=200 / 300,
        strand="+",
        score=200.0,
        alignment_length=200,
        sequence=allele[:200],
        query_contig="cA",
        allele_length=300,
        allele_start=0,
        allele_end=200,
    )
    f_long = AlleleMatch(
        locus="L1",
        allele_id="1",
        identity=99.6,
        coverage=260 / 300,
        strand="+",
        score=250.0,
        alignment_length=260,
        sequence=allele[:260],
        query_contig="cB",
        allele_length=300,
        allele_start=0,
        allele_end=260,
    )
    j1 = join_locus_fragments([f_short, f_long], min_identity=95.0, min_coverage=0.95)
    j2 = join_locus_fragments([f_long, f_short], min_identity=95.0, min_coverage=0.95)
    assert j1 is not None and j2 is not None
    assert j1.synthetic is not None and j2.synthetic is not None
    assert j1.synthetic.identity == j2.synthetic.identity
    assert j1.synthetic.sequence == j2.synthetic.sequence
    assert j1.fragment_coords == j2.fragment_coords
    # Longer interval sorts first
    assert j1.fragment_coords[0]["allele_end"] == 260


# ---------------------------------------------------------------------------
# 3. calling/st_lookup.py & calling/scoring.py
# ---------------------------------------------------------------------------


def test_empty_locus_calls_is_incomplete_and_skips_profile_lookup() -> None:
    lookup_called = False

    class _ExplodingScheme:
        name = "demo"

        @staticmethod
        def lookup_st(_alleles: dict[str, str]) -> int | None:
            nonlocal lookup_called
            lookup_called = True
            return 1

    res = lookup_st("s1", cast(Scheme, _ExplodingScheme()), {})
    assert res.st is None
    assert res.is_complete is False
    assert res.to_dict()["is_complete"] is False
    assert lookup_called is False


def test_st_result_unicode_digit_sorting_and_detail_tsv_formatting() -> None:
    match_exact = AlleleMatch(
        locus="l1",
        allele_id="1",
        identity=100.0,
        coverage=1.0,
        strand="+",
        query_contig="ctg1",
        query_start=10,
        query_end=110,
    )
    match_multi = AlleleMatch(
        locus="l2",
        allele_id="2",
        identity=100.0,
        coverage=1.0,
        strand="-",
        query_contig="ctg2",
        query_start=5,
        query_end=55,
    )
    result = STResult(
        sample_id="s1",
        scheme="demo",
        st=None,
        locus_calls={
            "l1": LocusCall(
                locus="l1",
                allele_id="1",
                call_type="exact",
                confidence=1.0,
                best_match=match_exact,
                copy_count=2,
            ),
            "l2": LocusCall(
                locus="l2",
                allele_id="2",
                call_type="exact",
                confidence=1.0,
                best_match=match_multi,
                multiple_hits=True,
                allele_ids=["10", "²", "2"],
            ),
            "l3": LocusCall(
                locus="l3",
                allele_id="5",
                call_type="novel",
                confidence=0.9,
                best_match=match_exact,
            ),
        },
    )

    assert result.allele_ids() == {"l1": "1", "l2": "2", "l3": "5"}
    row = result.format_tsv_row(
        ["l1", "l2", "l3", "l4"],
        include_scheme=False,
        detail=True,
    )
    assert row == ("s1\t-\t1*;ctg1:10-110:+\t2,10,²;ctg2:5-55:-\t~5;ctg1:10-110:+\t-")
    assert not hasattr(SampleStatus, "OK")


# ---------------------------------------------------------------------------
# 4. calling/chew_inferred.py & calling/chew_policy.py
# ---------------------------------------------------------------------------


def test_extract_inferred_sequence_strips_blastn_gaps_and_extends_both_strands(
    tmp_path: Path,
) -> None:
    # Gap stripping when no overhangs
    gapped_call = LocusCall(
        locus="L1",
        allele_id="1",
        call_type="closest",
        confidence=0.95,
        best_match=AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=96.0,
            coverage=1.0,
            sequence="atg--gcttaa",
            allele_length=9,
            allele_start=0,
            allele_end=9,
        ),
    )
    assert extract_inferred_sequence(gapped_call) == "ATGGCTTAA"

    # Forward + reverse strand overhang extension with 1-based BLASTN coordinates
    allele_fwd = "ATG" + "RCTGCT" + "TAC" + "GCT" + "TAA"  # 18 bp (includes IUPAC R)
    contig_fwd = "CCCCC" + allele_fwd + "GGGGG"
    contig_rev = "AAAAA" + _revcomp(allele_fwd) + "TTTTT"
    sample_fa = tmp_path / "sample.fna"
    sample_fa.write_text(f">c_fwd\n{contig_fwd}\n>c_rev\n{contig_rev}\n")
    contigs = LazySampleContigs(sample_fa)

    # BLASTN aligned allele[2:15] (13 bp) on c_fwd: 0-based [7, 20) -> 1-based [8, 20]
    blast_fwd = LocusCall(
        locus="L1",
        allele_id="1",
        call_type="closest",
        confidence=0.9,
        best_match=AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=97.0,
            coverage=13 / 18,
            strand="+",
            sequence=allele_fwd[2:15],
            query_contig="c_fwd",
            query_start=8,  # 1-based inclusive
            query_end=20,
            allele_length=18,
            allele_start=2,
            allele_end=15,
        ),
    )
    assert extract_inferred_sequence(blast_fwd, sample_contigs=contigs) == allele_fwd

    # BLASTN aligned allele[2:15] on c_rev:
    # revcomp(allele_fwd) is at 0-based [5, 23); allele[2:15] sits at 0-based [8, 21)
    # -> 1-based [9, 21]
    blast_rev = LocusCall(
        locus="L1",
        allele_id="1",
        call_type="closest",
        confidence=0.9,
        best_match=AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=97.0,
            coverage=13 / 18,
            strand="-",
            sequence=allele_fwd[2:15],
            query_contig="c_rev",
            query_start=9,  # 1-based inclusive
            query_end=21,
            allele_length=18,
            allele_start=2,
            allele_end=15,
        ),
    )
    assert extract_inferred_sequence(blast_rev, sample_contigs=contigs) == allele_fwd

    # Minimap2 0-based reverse-strand overhang extension (sequence=None)
    mm2_rev = LocusCall(
        locus="L1",
        allele_id="1",
        call_type="closest",
        confidence=0.9,
        best_match=AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=97.0,
            coverage=13 / 18,
            strand="-",
            sequence=None,
            query_contig="c_rev",
            query_start=8,  # 0-based half-open
            query_end=21,
            allele_length=18,
            allele_start=2,
            allele_end=15,
        ),
    )
    assert extract_inferred_sequence(mm2_rev, sample_contigs=contigs) == allele_fwd


def test_cds_interval_index_reverse_strand_and_blastn_1based_coords() -> None:
    seq = "ATG" + "GCT" * 10 + "TAA"  # 36 bp
    genes = [
        SimpleNamespace(
            contig_id="ctg1",
            start=11,  # 1-based -> 0-based [10, 46)
            end=46,
            strand="-",
            sequence=seq,
        )
    ]
    index = CdsIntervalIndex(genes)

    # BLASTN 1-based exact hit on minus strand
    blast_call = LocusCall(
        locus="L1",
        allele_id="1",
        call_type="exact",
        confidence=1.0,
        best_match=AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            strand="-",
            sequence=seq,
            query_contig="ctg1",
            query_start=11,
            query_end=46,
        ),
    )
    assert index.has_exact_span(blast_call) is True
    assert index.find_best_match(blast_call) == seq

    # Opposite strand must not match
    plus_call = LocusCall(
        locus="L1",
        allele_id="1",
        call_type="exact",
        confidence=1.0,
        best_match=AlleleMatch(
            locus="L1",
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            strand="+",
            sequence=seq,
            query_contig="ctg1",
            query_start=11,
            query_end=46,
        ),
    )
    assert index.has_exact_span(plus_call) is False
    assert index.find_best_match(plus_call) is None


def test_chew_policy_unhashed_inferred_emits_bare_inf_not_template_id(
    tmp_path: Path,
) -> None:
    locus = "LOC_NOSEQ"
    ref = "ATG" + "GCT" * 10 + "TAA"  # 36 bp
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n{ref}\n")

    call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="closest",
        confidence=0.95,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=97.0,
            coverage=1.0,
            allele_length=36,
            allele_start=0,
            allele_end=36,
        ),
    )
    hashes: dict[str, str] = {}
    classes = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        enforce_cds_gate=False,
        inferred_hashes_out=hashes,
    )
    assert classes[locus] == ChewCategory.INF
    assert locus not in hashes


def test_chew_policy_fallback_checks_cds_length_and_skips_non_exact_or_coord_hits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from gmlst.calling import chew_metadata

    locus = "LOC_FB"
    ref = "ATG" + "GCT" * 8 + "TAA"  # 30 bp (mode=30, +20%=36)
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n{ref}\n")

    # 1. Exact call without cds_index: the exact allele is kept, whatever the CDS length
    exact_call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="exact",
        confidence=1.0,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            allele_length=30,
            allele_start=0,
            allele_end=30,
        ),
    )
    hashes: dict[str, str] = {}
    classes = classify_chew_style_calls(
        locus_calls={locus: exact_call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_sequences=["A" * 15 + ref + "T" * 15],  # 60 bp -> ALM
        inferred_hashes_out=hashes,
    )
    assert classes[locus] == "1"
    assert locus not in hashes

    # 2. Non-exact call (closest) must NOT trigger fallback .tfa lookup / substring scan
    chew_metadata.load_chew_metadata({locus: allele_file})

    def _boom(*_args: object, **_kwargs: object) -> str | None:
        raise AssertionError("fallback disk scan must not run for closest calls")

    monkeypatch.setattr(chew_metadata, "lookup_allele_sequence", _boom)

    closest_call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="closest",
        confidence=0.95,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=98.0,
            coverage=1.0,
            query_contig="ctg1",
            query_start=100,
            query_end=130,
            allele_length=30,
            allele_start=0,
            allele_end=30,
        ),
    )
    classes2 = classify_chew_style_calls(
        locus_calls={locus: closest_call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_sequences=[f"GTG{ref}"],
        cds_genes=[],
    )
    assert classes2[locus] == "LNF"


def test_chew_policy_cds_gate_non_cds_not_asm_and_no_gate_detects_indels(
    tmp_path: Path,
) -> None:
    locus = "LOC_SIZE"
    ref_100 = "ATG" + "GCT" * 31 + "ATG" + "TAA"  # 102 bp
    ref_short = "ATG" + "GCT" * 10 + "TAA"  # 36 bp
    allele_file = tmp_path / f"{locus}.tfa"
    # Mode is 102 bp (two alleles of 102 bp vs one of 36 bp)
    allele_file.write_text(
        f">{locus}_1\n{ref_100}\n>{locus}_2\n{ref_100}\n>{locus}_3\n{ref_short}\n"
    )

    # Under CDS gate with no matching CDS, even a short template hit is LNF, not ASM
    non_cds_call = LocusCall(
        locus=locus,
        allele_id="3",
        call_type="partial",
        confidence=0.7,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="3",
            identity=98.0,
            coverage=0.8,
            allele_length=36,
            allele_start=0,
            allele_end=30,
        ),
    )
    gated = classify_chew_style_calls(
        locus_calls={locus: non_cds_call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_genes=[],
        enforce_cds_gate=True,
    )
    assert gated[locus] == "LNF"

    # Without CDS gate, a BLASTN closest hit with a >20% deletion is ASM (not INF)
    del_call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="closest",
        confidence=0.95,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=96.0,
            coverage=1.0,
            sequence=("A" * 60) + ("-" * 42),  # 60 ungapped bp < 82 -> ASM
            allele_length=102,
            allele_start=0,
            allele_end=102,
        ),
    )
    hashes_del: dict[str, str] = {}
    ungated_del = classify_chew_style_calls(
        locus_calls={locus: del_call},
        allele_files={locus: allele_file},
        enforce_cds_gate=False,
        inferred_hashes_out=hashes_del,
    )
    assert ungated_del[locus] == "ASM"
    assert locus not in hashes_del

    # Without CDS gate, a >20% insertion in novel_sequence is ALM
    ins_call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="novel",
        confidence=0.9,
        novel_sequence="A" * 140,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=92.0,
            coverage=1.0,
            allele_length=102,
        ),
    )
    assert (
        _size_classification(
            call=ins_call,
            locus=locus,
            stats={locus: (36, 102, 102)},
            size_threshold=0.2,
        )
        == "ALM"
    )


def test_chew_cds_gate_hashes_genomic_slice_in_memory_without_tfa_scan(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from gmlst.calling import chew_metadata

    locus = "LOC_MEM"
    seq = "ATG" + "GCT" * 10 + "TAA"  # 36 bp
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n{seq}\n")
    sample_fa = tmp_path / "sample.fna"
    sample_fa.write_text(f">ctg1\nAAAAA{_revcomp(seq)}TTTTT\n")

    # Prime stats cache first; forbid disk allele lookup afterwards
    chew_metadata.load_chew_metadata({locus: allele_file})

    def _boom(*_args: object, **_kwargs: object) -> str | None:
        raise AssertionError("in-memory genomic slice should bypass disk .tfa lookup")

    monkeypatch.setattr(chew_metadata, "lookup_allele_sequence", _boom)

    call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="exact",
        confidence=1.0,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            strand="-",
            sequence=None,
            query_contig="ctg1",
            query_start=5,
            query_end=41,
            allele_length=36,
            allele_start=0,
            allele_end=36,
        ),
    )
    classes = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        cds_dna_hashes={hash_inferred_sequence(seq)},
        sample_path=sample_fa,
        enforce_cds_gate=True,
    )
    assert classes[locus] == "1"


# ---------------------------------------------------------------------------
# 5. commands/typing_runner.py
# ---------------------------------------------------------------------------


def _make_cached_chew_scheme(tmp_path: Path) -> Path:
    cache_root = tmp_path / "cache"
    scheme_dir = DatabaseCache(cache_root).scheme_dir("demo_cg", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "L1.tfa").write_text(">L1_1\nATGAAATAG\n>L1_12\nATGAAGTAG\n")
    (scheme_dir / "L2.tfa").write_text(">L2_1\nATGAAATAG\n")
    (scheme_dir / ".meta.json").write_text(
        '{"scheme": "demo_cg", "provider": "pubmlst", "scheme_type": "cgmlst", '
        '"loci": ["L1", "L2"]}'
    )
    return cache_root


def _runner_kwargs(
    cache_root: Path | None,
    *,
    call_policy: str = "chewbbaca",
    minscore: float = 0.0,
    max_workers: int = 2,
    quiet: bool = True,
) -> dict[str, Any]:
    return {
        "scheme_name": "demo_cg",
        "backend": "blastn",
        "provider": "pubmlst",
        "scheme_type": "cgmlst",
        "cgmlst_mode": "fast",
        "cache_root": cache_root,
        "min_identity": 95.0,
        "min_coverage": 0.95,
        "min_depth": 10.0,
        "minscore": minscore,
        "force_reindex": False,
        "threads": 1,
        "count_same_copy": False,
        "prefilter_enabled": False,
        "prefilter_k": 31,
        "prefilter_top_n": 20,
        "prefilter_min_loci_fraction": 0.3,
        "cds_coordinates_out": None,
        "call_policy": call_policy,
        "chew_cds_gate": True,
        "max_workers": max_workers,
        "quiet": quiet,
    }


def test_parallel_custom_runner_assigns_chew_inf_in_deterministic_input_order(
    tmp_path: Path,
) -> None:
    cache_root = _make_cached_chew_scheme(tmp_path)
    s1 = tmp_path / "s1.fna"
    s2 = tmp_path / "s2.fna"
    s3 = tmp_path / "s3.fna"
    for p in (s1, s2, s3):
        p.write_text(">c\nATGC\n")

    h1 = hash_inferred_sequence("ATGACCTAG")
    h2 = hash_inferred_sequence("ATGACGTAG")
    s2_done = threading.Event()

    def _custom_run(**kwargs: object) -> list[STResult]:
        sample_path = cast(list[Path], kwargs["sample_paths"])[0]
        sid = sample_path.stem
        if sid == "s1":
            # Force s2 to finish before s1 (out-of-order future completion)
            s2_done.wait(timeout=2.0)
        seq_hash = h2 if sid == "s3" else h1
        res = STResult(
            sample_id=sid,
            scheme="demo_cg",
            st=None,
            locus_calls={
                "L1": LocusCall(
                    locus="L1", allele_id="1", call_type="closest", confidence=0.9
                ),
                "L2": LocusCall(
                    locus="L2", allele_id="1", call_type="exact", confidence=1.0
                ),
            },
            call_policy="chewbbaca",
            # Simulate each single-sample worker resetting to INF-13 independently
            chew_style_calls={"L1": "INF-13", "L2": "1"},
            chew_inferred_hashes={"L1": seq_hash},
        )
        if sid == "s2":
            s2_done.set()
        return [res]

    streamed: list[tuple[str, str]] = []
    results = execute_typing_run(
        run_typing_fn=_custom_run,
        prepared_samples=[s1, s2, s3],
        on_result=lambda r: streamed.append((r.sample_id, r.chew_style_calls["L1"])),
        **_runner_kwargs(cache_root, max_workers=3),
    )

    assert [(r.sample_id, r.chew_style_calls["L1"]) for r in results] == [
        ("s1", "INF-13"),
        ("s2", "13"),
        ("s3", "INF-14"),
    ]
    assert streamed == [("s1", "INF-13"), ("s2", "13"), ("s3", "INF-14")]


@pytest.mark.parametrize("max_workers", [1, 2])
def test_minscore_filtered_samples_do_not_consume_chew_inf_ids(
    tmp_path: Path, max_workers: int
) -> None:
    cache_root = _make_cached_chew_scheme(tmp_path)
    s_bad = tmp_path / "s_bad.fna"
    s_ok1 = tmp_path / "s_ok1.fna"
    s_ok2 = tmp_path / "s_ok2.fna"
    for p in (s_bad, s_ok1, s_ok2):
        p.write_text(">c\nATGC\n")

    h1 = hash_inferred_sequence("ATGACCTAG")

    def _make_result(sid: str) -> STResult:
        if sid == "s_bad":
            # Score = 20.0 < minscore=50.0
            calls = {
                "L1": LocusCall(
                    locus="L1", allele_id="1", call_type="closest", confidence=0.4
                ),
                "L2": LocusCall(
                    locus="L2", allele_id=None, call_type="missing", confidence=0.0
                ),
            }
        else:
            # Score = 95.0 >= minscore=50.0
            calls = {
                "L1": LocusCall(
                    locus="L1", allele_id="1", call_type="closest", confidence=0.9
                ),
                "L2": LocusCall(
                    locus="L2", allele_id="1", call_type="exact", confidence=1.0
                ),
            }
        return STResult(
            sample_id=sid,
            scheme="demo_cg",
            st=None,
            locus_calls=calls,
            call_policy="chewbbaca",
            chew_style_calls={"L1": "INF-1", "L2": "1"},
            chew_inferred_hashes={"L1": h1},
        )

    def _fake_run(**kwargs: object) -> list[STResult]:
        sample_paths = cast(list[Path], kwargs["sample_paths"])
        on_result = kwargs.get("on_result")
        # Simulate pipeline._type_all_samples pre-assigning before on_result
        assigner = ChewInferredAssigner({"L1": 12, "L2": 1})
        out: list[STResult] = []
        for path in sample_paths:
            res = _make_result(path.stem)
            assigner.assign_result(res)
            out.append(res)
            if callable(on_result):
                on_result(res)
        return out

    streamed: list[tuple[str, str]] = []
    results = execute_typing_run(
        run_typing_fn=_fake_run,
        prepared_samples=[s_bad, s_ok1, s_ok2],
        on_result=lambda r: streamed.append((r.sample_id, r.chew_style_calls["L1"])),
        **_runner_kwargs(cache_root, minscore=50.0, max_workers=max_workers),
    )

    # s_bad must be dropped without consuming INF-13;
    # s_ok1 discovers INF-13 and s_ok2 repeats 13.
    assert [(r.sample_id, r.chew_style_calls["L1"]) for r in results] == [
        ("s_ok1", "INF-13"),
        ("s_ok2", "13"),
    ]
    assert streamed == [("s_ok1", "INF-13"), ("s_ok2", "13")]


def test_default_runner_parallel_minscore_skips_chew_assigner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    import gmlst.core as core
    import gmlst.core.pipeline as pipeline

    cache_root = _make_cached_chew_scheme(tmp_path)
    scheme = DatabaseCache(cache_root).load_scheme("demo_cg", provider="pubmlst")
    s_bad = tmp_path / "s_bad.fna"
    s_ok = tmp_path / "s_ok.fna"
    s_bad.write_text(">c\nATGC\n")
    s_ok.write_text(">c\nATGC\n")

    h1 = hash_inferred_sequence("ATGACCTAG")
    shared_ctx = SimpleNamespace(
        normalized_policy="chewbbaca",
        scheme=scheme,
        use_cluster_index=False,
    )
    prepared = [
        SimpleNamespace(sample_id="s_bad", input_type="fasta"),
        SimpleNamespace(sample_id="s_ok", input_type="fasta"),
    ]

    monkeypatch.setattr(
        pipeline,
        "prepare_parallel_typing_context",
        lambda **_kwargs: (shared_ctx, prepared),
    )

    def _fake_type_single(_ctx: Any, sample: Any) -> STResult:
        if sample.sample_id == "s_bad":
            calls = {
                "L1": LocusCall(
                    locus="L1", allele_id="1", call_type="closest", confidence=0.2
                ),
                "L2": LocusCall(
                    locus="L2", allele_id=None, call_type="missing", confidence=0.0
                ),
            }
        else:
            calls = {
                "L1": LocusCall(
                    locus="L1", allele_id="1", call_type="closest", confidence=0.9
                ),
                "L2": LocusCall(
                    locus="L2", allele_id="1", call_type="exact", confidence=1.0
                ),
            }
        return STResult(
            sample_id=sample.sample_id,
            scheme="demo_cg",
            st=None,
            locus_calls=calls,
            call_policy="chewbbaca",
            chew_style_calls={"L1": "INF-1", "L2": "1"},
            chew_inferred_hashes={"L1": h1},
        )

    monkeypatch.setattr(pipeline, "type_single_prepared_sample", _fake_type_single)

    streamed: list[tuple[str, str]] = []
    kwargs = _runner_kwargs(cache_root, minscore=50.0, max_workers=2)
    kwargs["scheme_type"] = "mlst"
    results = execute_typing_run(
        run_typing_fn=core.run_typing,
        prepared_samples=[s_bad, s_ok],
        on_result=lambda r: streamed.append((r.sample_id, r.chew_style_calls["L1"])),
        **kwargs,
    )
    assert [(r.sample_id, r.chew_style_calls["L1"]) for r in results] == [
        ("s_ok", "INF-13")
    ]
    assert streamed == [("s_ok", "INF-13")]


def test_should_use_process_pool_disables_for_mixed_fasta_fastq_batches() -> None:
    fasta = SimpleNamespace(input_type="fasta")
    fastq = SimpleNamespace(input_type="fastq")

    assert (
        _should_use_process_pool(
            shared_ctx=SimpleNamespace(use_cluster_index=True),
            backend="minimap2",
            scheme_type="cgmlst",
            prepared_inputs=[fasta, fastq],
        )
        is False
    )
    assert (
        _should_use_process_pool(
            shared_ctx=SimpleNamespace(use_cluster_index=False),
            backend="minimap2",
            scheme_type="mlst",
            prepared_inputs=[fastq, fasta],
        )
        is False
    )
    # Homogeneous batches keep process pool enabled
    assert (
        _should_use_process_pool(
            shared_ctx=SimpleNamespace(use_cluster_index=True),
            backend="minimap2",
            scheme_type="cgmlst",
            prepared_inputs=[fasta, fasta],
        )
        is True
    )
    assert (
        _should_use_process_pool(
            shared_ctx=SimpleNamespace(use_cluster_index=False),
            backend="minimap2",
            scheme_type="mlst",
            prepared_inputs=[fastq, fastq],
        )
        is True
    )


@pytest.mark.parametrize(
    ("max_workers", "quiet"),
    [(2, True), (1, False)],
)
def test_execute_typing_run_handles_none_on_result(
    tmp_path: Path, max_workers: int, quiet: bool
) -> None:
    s1 = tmp_path / "s1.fna"
    s2 = tmp_path / "s2.fna"
    s1.write_text(">c\nATGC\n")
    s2.write_text(">c\nATGC\n")

    def _fake_run(**kwargs: object) -> list[SimpleNamespace]:
        paths = cast(list[Path], kwargs["sample_paths"])
        on_result = kwargs.get("on_result")
        out = [SimpleNamespace(sample_id=p.stem) for p in paths]
        if callable(on_result):
            for item in out:
                on_result(item)
        return out

    results = execute_typing_run(
        run_typing_fn=_fake_run,
        prepared_samples=[s1, s2],
        on_result=None,
        **_runner_kwargs(
            None,
            call_policy="default",
            max_workers=max_workers,
            quiet=quiet,
        ),
    )
    assert [r.sample_id for r in results] == ["s1", "s2"]


def test_cli_cgmlst_chewbbaca_minscore_forwards_to_runner_without_consuming_inf(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from click.testing import CliRunner

    import gmlst.commands.typing as typing_cmd
    from gmlst.cli import main

    cache_root = _make_cached_chew_scheme(tmp_path)
    s_bad = tmp_path / "s_bad.fna"
    s_ok = tmp_path / "s_ok.fna"
    s_bad.write_text(">c\nATGC\n")
    s_ok.write_text(">c\nATGC\n")
    h1 = hash_inferred_sequence("ATGACCTAG")

    def _fake_run_typing(**kwargs: object) -> list[STResult]:
        sample_paths = cast(list[Path], kwargs["sample_paths"])
        on_result = kwargs.get("on_result")
        assigner = ChewInferredAssigner({"L1": 12, "L2": 1})
        out: list[STResult] = []
        for path in sample_paths:
            sid = path.stem
            if sid == "s_bad":
                calls = {
                    "L1": LocusCall(
                        locus="L1", allele_id="1", call_type="closest", confidence=0.4
                    ),
                    "L2": LocusCall(
                        locus="L2", allele_id=None, call_type="missing", confidence=0.0
                    ),
                }
            else:
                calls = {
                    "L1": LocusCall(
                        locus="L1", allele_id="1", call_type="closest", confidence=0.9
                    ),
                    "L2": LocusCall(
                        locus="L2", allele_id="1", call_type="exact", confidence=1.0
                    ),
                }
            res = STResult(
                sample_id=sid,
                scheme="demo_cg",
                st=None,
                locus_calls=calls,
                call_policy="chewbbaca",
                chew_style_calls={"L1": "INF-1", "L2": "1"},
                chew_inferred_hashes={"L1": h1},
            )
            assigner.assign_result(res)
            out.append(res)
            if callable(on_result):
                on_result(res)
        return out

    monkeypatch.setattr(typing_cmd, "run_typing", _fake_run_typing)

    out_tsv = tmp_path / "out.tsv"
    runner = CliRunner()
    res = runner.invoke(
        main,
        [
            "typing",
            "cgmlst",
            "-s",
            "demo_cg",
            "--cache-dir",
            str(cache_root),
            "--call-policy",
            "chewbbaca",
            "--minscore",
            "50",
            "-o",
            str(out_tsv),
            "-q",
            str(s_bad),
            str(s_ok),
        ],
    )
    assert res.exit_code == 0, res.output
    lines = [
        ln for ln in out_tsv.read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    assert lines == ["FILE\tSCHEME\tST\tL1\tL2", "s_ok\tdemo_cg\t-\tINF-13\t1"]
