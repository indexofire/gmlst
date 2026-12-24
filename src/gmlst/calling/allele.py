"""Best-allele selection logic per locus."""

from __future__ import annotations

from dataclasses import dataclass, field, replace

from gmlst.aligners.base import (
    AlignmentResult,
    AlleleMatch,
    CallType,
    CallTypeLike,
    classify_match,
)
from gmlst.calling.fragment_join import join_locus_fragments

# Default thresholds — match tseemann/mlst defaults
MIN_IDENTITY: float = 95.0
MIN_COVERAGE: float = 0.95
MIN_DEPTH: float = 10.0  # for FASTQ only
MIN_NOVEL_IDENTITY: float = 70.0


@dataclass
class LocusCall:
    """Result of calling one locus from alignment hits."""

    locus: str
    allele_id: str | None
    call_type: CallTypeLike
    confidence: float  # 0.0 – 1.0
    best_match: AlleleMatch | None = None
    multiple_hits: bool = False
    """True when ≥2 alleles passed thresholds (possible paralog)."""
    allele_ids: list[str] = field(default_factory=list)
    """All distinct allele IDs passing thresholds for this locus."""
    copy_count: int = 1
    novel_sequence: str | None = None
    """Extracted sequence when call_type is 'closest' or 'novel' (~X)."""
    fragments: list[dict[str, object]] | None = None
    """Per-fragment placement when joint fragment evidence informed the call."""


def call_best_allele(
    matches: list[AlleleMatch],
    *,
    min_identity: float = MIN_IDENTITY,
    min_coverage: float = MIN_COVERAGE,
    min_depth: float = MIN_DEPTH,
    min_novel_identity: float = MIN_NOVEL_IDENTITY,
    fragments: list[AlleleMatch] | None = None,
    min_join_overlap: int = 10,
) -> LocusCall:
    """Select the best allele from a list of hits for one locus.

    Parameters
    ----------
    matches:
        All :class:`AlleleMatch` objects for a single locus, any order.
    min_identity:
        Minimum percent identity threshold (default 95 %).
    min_coverage:
        Minimum allele coverage fraction threshold (default 0.95).
    min_depth:
        Minimum mean read depth for FASTQ inputs (ignored when depth is None).
    fragments:
        Raw per-HSP fragments for this locus.  When no single match passes
        thresholds, overlapping fragments may be reconstructed into one
        synthetic match that re-enters the normal selection below; disjoint
        fragments only upgrade the partial call's reported coverage.

    Returns
    -------
    LocusCall
        The best call for this locus.
    """
    if not matches and not fragments:
        return LocusCall(
            locus="",
            allele_id=None,
            call_type="missing",
            confidence=0.0,
        )

    locus = matches[0].locus if matches else (fragments[0].locus if fragments else "")

    # Filter by identity and coverage thresholds
    valid: list[AlleleMatch] = []
    for m in matches:
        if m.identity < min_identity:
            continue
        if m.coverage < min_coverage:
            continue
        if m.depth is not None and m.depth < min_depth:
            continue
        valid.append(m)

    if not valid:
        joined = (
            join_locus_fragments(
                fragments,
                min_identity=min_identity,
                min_coverage=min_coverage,
                min_join_overlap=min_join_overlap,
            )
            if fragments
            else None
        )
        if joined is not None and joined.synthetic is not None:
            retry = call_best_allele(
                [*matches, joined.synthetic],
                min_identity=min_identity,
                min_coverage=min_coverage,
                min_depth=min_depth,
                min_novel_identity=min_novel_identity,
            )
            if retry.call_type != "missing" and retry.best_match is joined.synthetic:
                retry.fragments = joined.fragment_coords
                return retry
        # Full-coverage, depth-eligible hits below min_identity (above the
        # novel identity floor) represent divergent novel alleles rather than
        # truncated partial hits or low-identity alignment noise.
        novel_candidates = [
            m
            for m in matches
            if m.coverage >= min_coverage
            and m.identity >= min_novel_identity
            and (m.depth is None or m.depth >= min_depth)
        ]
        if novel_candidates:
            best = _rank_matches(novel_candidates)[0]
            call_type = classify_match(
                best, min_identity=min_identity, min_coverage=min_coverage
            )
            novel_sequence: str | None = None
            if (
                call_type == CallType.NOVEL
                and hasattr(best, "sequence")
                and best.sequence
            ):
                cleaned = best.sequence.replace("-", "")
                novel_sequence = cleaned or None
            return LocusCall(
                locus=locus,
                allele_id=best.allele_id,
                call_type=call_type,
                confidence=_confidence(best),
                best_match=best,
                allele_ids=[best.allele_id],
                copy_count=best.copy_count,
                novel_sequence=novel_sequence,
            )
        # Check whether anything came close (partial coverage and depth-eligible)
        partial_candidates = [
            m
            for m in matches
            if m.coverage >= min_coverage * 0.5
            and (m.depth is None or m.depth >= min_depth)
        ]
        if partial_candidates:
            best = _rank_matches(partial_candidates)[0]
            best_match = best
            allele_id = best.allele_id
            allele_ids = [best.allele_id]
            copy_count = best.copy_count
            fragments_payload: list[dict[str, object]] | None = None
            if (
                joined is not None
                and joined.kind == "joint"
                and joined.template is not None
                and (
                    joined.template.depth is None or joined.template.depth >= min_depth
                )
            ):
                # The chimeric-guarded group is stronger evidence than any
                # single fragment, so the partial call follows it.
                best_match = replace(joined.template, coverage=joined.joint_coverage)
                allele_id = joined.allele_id
                allele_ids = [joined.allele_id]
                copy_count = joined.template.copy_count
                fragments_payload = joined.fragment_coords
            return LocusCall(
                locus=locus,
                allele_id=allele_id,
                call_type="partial",
                confidence=_confidence(best_match),
                best_match=best_match,
                allele_ids=allele_ids,
                copy_count=copy_count,
                fragments=fragments_payload,
            )
        if (
            joined is not None
            and joined.kind == "joint"
            and joined.template is not None
            and joined.joint_coverage >= min_coverage * 0.5
            and (joined.template.depth is None or joined.template.depth >= min_depth)
        ):
            # Joint evidence clears the 0.5 gate even when every single
            # fragment is below it (gene split three ways) — not "missing".
            joint_match = replace(joined.template, coverage=joined.joint_coverage)
            return LocusCall(
                locus=locus,
                allele_id=joined.allele_id,
                call_type="partial",
                confidence=_confidence(joint_match),
                best_match=joint_match,
                allele_ids=[joined.allele_id],
                copy_count=joined.template.copy_count,
                fragments=joined.fragment_coords,
            )
        return LocusCall(
            locus=locus,
            allele_id=None,
            call_type="missing",
            confidence=0.0,
        )

    ranked = _rank_matches(valid)
    best = ranked[0]
    exact_hits = [m for m in ranked if m.identity == 100.0 and m.coverage >= 1.0]
    unique_alleles = list(dict.fromkeys(m.allele_id for m in exact_hits))
    multiple = len(unique_alleles) > 1

    call_type = classify_match(
        best, min_identity=min_identity, min_coverage=min_coverage
    )

    # Extract sequence for non-exact full-coverage alleles (~X: closest or novel)
    novel_sequence = None
    if (
        call_type in (CallType.CLOSEST, CallType.NOVEL)
        and hasattr(best, "sequence")
        and best.sequence
    ):
        cleaned = best.sequence.replace("-", "")  # Remove gaps
        novel_sequence = cleaned or None

    return LocusCall(
        locus=locus,
        allele_id=best.allele_id,
        call_type=call_type,
        confidence=_confidence(best),
        best_match=best,
        multiple_hits=multiple,
        allele_ids=unique_alleles,
        copy_count=best.copy_count,
        novel_sequence=novel_sequence,
    )


def call_all_loci(
    result: AlignmentResult,
    loci: list[str],
    *,
    min_identity: float = MIN_IDENTITY,
    min_coverage: float = MIN_COVERAGE,
    min_depth: float = MIN_DEPTH,
    min_novel_identity: float = MIN_NOVEL_IDENTITY,
    min_join_overlap: int = 10,
) -> dict[str, LocusCall]:
    """Call every locus in *loci* from an :class:`AlignmentResult`.

    Returns
    -------
    dict[str, LocusCall]
        Mapping from locus name to its :class:`LocusCall`.
    """
    calls: dict[str, LocusCall] = {}
    for locus in loci:
        hits = result.matches_for(locus)
        locus_call = call_best_allele(
            hits,
            min_identity=min_identity,
            min_coverage=min_coverage,
            min_depth=min_depth,
            min_novel_identity=min_novel_identity,
            fragments=result.fragments_for(locus),
            min_join_overlap=min_join_overlap,
        )
        if not locus_call.locus:
            locus_call = LocusCall(
                locus=locus,
                allele_id=None,
                call_type="missing",
                confidence=0.0,
            )
        calls[locus] = locus_call
    return calls


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------


def _rank_matches(matches: list[AlleleMatch]) -> list[AlleleMatch]:
    """Sort matches best-first by exactness, full coverage, identity, coverage, score.

    Full-length exact matches lead so a longer imperfect allele with a higher
    bitscore cannot displace them; full-coverage hits precede truncated hits so
    a 100%-identical clipped hit (``coverage < 1.0``, classified as ``partial``)
    cannot displace a full-length ``closest`` hit.
    """
    return sorted(
        matches,
        key=lambda m: (
            m.identity == 100.0 and m.coverage >= 1.0,
            m.coverage >= 1.0,
            m.identity,
            m.coverage,
            m.score,
            m.depth or 0.0,
        ),
        reverse=True,
    )


_DEPTH_SATURATION = 30.0
_CONTAMINATION_DEPTH = 300
_CONTAMINATION_PENALTY = 0.9


def _confidence(match: AlleleMatch) -> float:
    """Compute a 0–1 confidence score for a single match.

    Combines identity, coverage, and (optionally) depth.
    """
    base = min(max((match.identity / 100.0) * match.coverage, 0.0), 1.0)
    if match.depth is not None:
        depth_factor = min(max(match.depth / _DEPTH_SATURATION, 0.0), 1.0)
        if match.depth > _CONTAMINATION_DEPTH:
            depth_factor *= _CONTAMINATION_PENALTY
        score = base * depth_factor
    else:
        score = base
    return min(max(score, 0.0), 1.0)
