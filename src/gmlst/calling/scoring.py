"""Quality scoring for MLST typing results.

Every sample gets a continuous 0-100 score — the mean of per-locus
scores over all scheme loci, so missing loci dilute the aggregate — plus
a tseemann/mlst-style status code (PERFECT / NOVEL / MIXED / MISSING /
BAD / NONE).

Per-locus scoring reuses the caller's existing continuous confidence
(:attr:`LocusCall.confidence`, 0-1) so the score reflects identity,
coverage, and depth evidence. Exact calls score 100; conflicting
multi-copy loci score 0; missing loci score 0.

Unlike the historical ``calling/confidence.py`` (geometric mean, never
wired into any output and removed as dead code in v0.3.1), these scores
are additive means and are emitted in the JSON payload.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import TYPE_CHECKING

from gmlst.calling.chew_codes import CHEW_MISSING_CATEGORIES, ChewCategory

if TYPE_CHECKING:
    from gmlst.calling.allele import LocusCall
    from gmlst.calling.st_lookup import STResult

#: Aggregate scores below this value yield status ``BAD``.
BAD_SCORE_THRESHOLD = 50.0

#: chewBBACA failure categories that demote a locus call to 0 / incomplete.
_CHEW_FAILURE_CATEGORIES: frozenset[str] = CHEW_MISSING_CATEGORIES | {"EXC"}
_CHEW_MULTICOPY_CATEGORIES: frozenset[str] = frozenset(
    {ChewCategory.NIPH, ChewCategory.NIPHEM}
)


def _is_chew_failure(chew_code: str | None) -> bool:
    """Return True when *chew_code* is a chewBBACA failure/missing category."""
    return bool(chew_code) and chew_code in _CHEW_FAILURE_CATEGORIES


class SampleStatus(StrEnum):
    """Canonical tseemann/mlst-style sample quality status."""

    PERFECT = "PERFECT"
    NOVEL = "NOVEL"
    MIXED = "MIXED"
    MISSING = "MISSING"
    BAD = "BAD"
    NONE = "NONE"


STATUS_PERFECT = SampleStatus.PERFECT
STATUS_NOVEL = SampleStatus.NOVEL
STATUS_MIXED = SampleStatus.MIXED
STATUS_MISSING = SampleStatus.MISSING
STATUS_BAD = SampleStatus.BAD
STATUS_NONE = SampleStatus.NONE


@dataclass(frozen=True)
class SampleScore:
    """Aggregate quality assessment for one typed sample."""

    score: float
    status: str


def locus_score(
    call: LocusCall | None,
    *,
    chew_code: str | None = None,
) -> float:
    """Score one locus call on a 0-100 scale.

    * chewBBACA failure category (e.g. ``LNF``, ``ASM``, ``PLOT5``, ``NIPH``) → 0
    * exact call → 100 (evidence-independent by definition)
    * conflicting multi-copy → 0 (profile ambiguous)
    * missing / absent → 0
    * closest / novel / partial → the caller's 0-1 confidence × 100
    """
    if _is_chew_failure(chew_code):
        return 0.0
    if call is None or call.call_type == "missing":
        return 0.0
    if call.multiple_hits:
        return 0.0
    if call.call_type == "exact":
        return 100.0
    confidence = min(max(call.confidence, 0.0), 1.0)
    return round(confidence * 100.0, 1)


def sample_score(result: STResult) -> float:
    """Return the mean per-locus score over all loci in *result*."""
    if not result.locus_calls:
        return 0.0
    chew_calls = result.chew_style_calls
    total = sum(
        locus_score(call, chew_code=chew_calls.get(locus) if chew_calls else None)
        for locus, call in result.locus_calls.items()
    )
    return round(total / len(result.locus_calls), 1)


def sample_status(result: STResult, score: float) -> SampleStatus:
    """Classify *result* into a tseemann/mlst-style status code.

    Precedence: NONE → MIXED → PERFECT → BAD → NOVEL (complete) → MISSING (incomplete).
    """
    if not result.locus_calls:
        return SampleStatus.NONE
    chew_codes = (
        [
            result.chew_style_calls[locus]
            for locus in result.locus_calls
            if locus in result.chew_style_calls
        ]
        if result.chew_style_calls
        else []
    )
    has_chew_multicopy = any(code in _CHEW_MULTICOPY_CATEGORIES for code in chew_codes)
    has_chew_failure = any(_is_chew_failure(code) for code in chew_codes)
    if result.has_conflicting_multicopy or has_chew_multicopy:
        return SampleStatus.MIXED
    if not result.is_novel and result.st is not None and not has_chew_failure:
        return SampleStatus.PERFECT
    if score < BAD_SCORE_THRESHOLD:
        return SampleStatus.BAD
    if result.is_complete and not has_chew_failure:
        return SampleStatus.NOVEL
    return SampleStatus.MISSING


def score_result(result: STResult) -> SampleScore:
    """Return the aggregate score and status for one sample."""
    score = sample_score(result)
    return SampleScore(score=score, status=sample_status(result, score))


def passes_minscore(result: STResult, minscore: float) -> bool:
    """Return True when *result*'s aggregate score is at least *minscore*."""
    return sample_score(result) >= minscore
