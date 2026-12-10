"""Shared chewBBACA category vocabulary for calling and visual parsing.

Centralizing these codes guarantees that every token emitted by
:mod:`gmlst.calling.chew_policy` is recognized consistently by
:mod:`gmlst.visual.mst_shared` when parsing cgMLST profile tables.
"""

from __future__ import annotations

from enum import StrEnum


class ChewCategory(StrEnum):
    """Canonical chewBBACA locus classification tokens."""

    LNF = "LNF"
    NIPH = "NIPH"
    NIPHEM = "NIPHEM"
    ASM = "ASM"
    ALM = "ALM"
    PLOT3 = "PLOT3"
    PLOT5 = "PLOT5"
    LOTSC = "LOTSC"
    PAMA = "PAMA"
    PLNF = "PLNF"
    INF = "INF"


#: Categories treated as missing/uncalled when computing allele distances.
CHEW_MISSING_CATEGORIES: frozenset[str] = frozenset(
    {
        ChewCategory.LNF,
        ChewCategory.NIPH,
        ChewCategory.NIPHEM,
        ChewCategory.ASM,
        ChewCategory.ALM,
        ChewCategory.PLOT3,
        ChewCategory.PLOT5,
        ChewCategory.LOTSC,
        ChewCategory.PAMA,
        ChewCategory.PLNF,
    }
)


def format_inferred_allele(allele_id: str | None) -> str:
    """Format an inferred allele call as ``INF-<id>`` or bare ``INF``."""
    return f"{ChewCategory.INF}-{allele_id}" if allele_id else str(ChewCategory.INF)


def is_chew_token(token: str) -> bool:
    """Return True if *token* is a recognized chewBBACA call/category token."""
    if token in CHEW_MISSING_CATEGORIES or token == ChewCategory.INF:
        return True
    return token.startswith(
        (
            f"{ChewCategory.INF}-",
            ChewCategory.NIPH,
            ChewCategory.NIPHEM,
            "PLOT",
            ChewCategory.ASM,
            ChewCategory.ALM,
            ChewCategory.LOTSC,
        )
    )
