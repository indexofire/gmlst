"""Regression tests for best-allele ranking."""

from __future__ import annotations

from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import call_best_allele


def _match(
    allele_id: str,
    *,
    identity: float,
    coverage: float,
    score: float,
    alignment_length: int,
) -> AlleleMatch:
    return AlleleMatch(
        locus="gltA",
        allele_id=allele_id,
        identity=identity,
        coverage=coverage,
        score=score,
        alignment_length=alignment_length,
    )


def test_exact_match_beats_longer_imperfect_hit_with_higher_bitscore() -> None:
    """A longer, near-match allele must not outrank a full-length exact hit.

    Mirrors the Campylobacter gltA case: allele 901 is 477 bp and aligns over
    481 bp at 95.842% identity (bitscore 771), while allele 291 is a 402 bp
    full-length exact match (bitscore 743).
    """
    exact = _match(
        "291",
        identity=100.0,
        coverage=1.0,
        score=743.0,
        alignment_length=402,
    )
    longer = _match(
        "901",
        identity=95.842,
        coverage=481 / 477,
        score=771.0,
        alignment_length=481,
    )

    call = call_best_allele(
        [longer, exact],
        min_identity=95.0,
        min_coverage=0.95,
    )

    assert call.allele_id == "291"
    assert call.call_type == "exact"


def test_full_coverage_closest_beats_clipped_100pct_partial() -> None:
    """A 100%-identical truncated hit must not displace a full-length 1-SNP hit."""
    clipped_partial = _match(
        "10",
        identity=100.0,
        coverage=0.98,
        score=780.0,
        alignment_length=392,
    )
    full_closest = _match(
        "11",
        identity=99.75,
        coverage=1.0,
        score=790.0,
        alignment_length=400,
    )

    call = call_best_allele(
        [clipped_partial, full_closest],
        min_identity=95.0,
        min_coverage=0.95,
    )

    assert call.allele_id == "11"
    assert call.call_type == "closest"


def test_low_identity_noise_hit_does_not_become_novel() -> None:
    """Full-coverage hits below min_novel_identity must not be called as NOVEL."""
    noise = AlleleMatch(
        locus="gltA",
        allele_id="1",
        identity=40.0,
        coverage=1.0,
        score=40.0,
        alignment_length=400,
        sequence="ACGT" * 100,
    )

    call = call_best_allele([noise], min_identity=95.0, min_coverage=0.95)
    assert call.call_type != "novel"
    assert call.novel_sequence is None

    # A divergent hit above the default 70% floor still becomes NOVEL.
    divergent = AlleleMatch(
        locus="gltA",
        allele_id="2",
        identity=80.0,
        coverage=1.0,
        score=80.0,
        alignment_length=400,
        sequence="ACGT" * 100,
    )
    novel_call = call_best_allele([divergent], min_identity=95.0, min_coverage=0.95)
    assert novel_call.call_type == "novel"
    assert novel_call.allele_id == "2"
    assert novel_call.novel_sequence == "ACGT" * 100

    # Custom min_novel_identity override is honored.
    strict_call = call_best_allele(
        [divergent],
        min_identity=95.0,
        min_coverage=0.95,
        min_novel_identity=85.0,
    )
    assert strict_call.call_type != "novel"
    assert strict_call.novel_sequence is None
