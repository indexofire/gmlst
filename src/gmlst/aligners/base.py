"""Core types and Aligner Protocol shared by all backends."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from enum import StrEnum
from pathlib import Path
from typing import Literal, Protocol, runtime_checkable

# ---------------------------------------------------------------------------
# Data classes
# ---------------------------------------------------------------------------


class CallType(StrEnum):
    """Canonical classification for an allele alignment hit or locus call."""

    EXACT = "exact"
    CLOSEST = "closest"
    NOVEL = "novel"
    PARTIAL = "partial"
    MISSING = "missing"


CallTypeLike = CallType | Literal["exact", "closest", "novel", "partial", "missing"]


@dataclass
class AlleleMatch:
    """Normalised alignment hit for one allele against one locus.

    All backends must convert their native output into this structure so that
    downstream calling logic is backend-agnostic.
    """

    locus: str
    """Gene name, e.g. ``"abcZ"``."""

    allele_id: str
    """Allele number as a string, e.g. ``"42"``."""

    identity: float
    """Percent identity (0–100)."""

    coverage: float
    """Fraction of the allele sequence covered by the alignment (0.0–1.0)."""

    strand: str = "+"
    """Alignment strand: ``"+"`` or ``"-"``."""

    score: float = 0.0
    """Backend-specific score, normalised to 0–100 where possible."""

    depth: float | None = None
    """Mean read depth across the allele (FASTQ inputs only)."""

    alignment_length: int = 0
    """Length of the alignment block in bases."""

    sequence: str | None = None
    """Extracted sequence for novel alleles (optional)."""
    copy_count: int = 1
    """Approximate number of distinct genomic occurrences for this allele."""
    query_contig: str | None = None
    """Contig/chromosome identifier for FASTA assembly mappings."""
    query_contig_length: int | None = None
    """Contig/chromosome length when available."""
    query_start: int | None = None
    """0-based start coordinate on the query contig/chromosome."""
    query_end: int | None = None
    """0-based end coordinate on the query contig/chromosome."""
    allele_length: int | None = None
    """Allele/template full length when available."""
    allele_start: int | None = None
    """0-based aligned start on allele/template."""
    allele_end: int | None = None
    """0-based aligned end on allele/template."""

    @property
    def call_type(self) -> CallType:
        """Classify this match using default tseemann-compatible thresholds."""
        return classify_match(self)

    @property
    def is_exact(self) -> bool:
        """True only for a perfect, full-length allele match.

        Requires identity of exactly 100.0% and coverage of at least 1.0;
        coverage above 1.0 (alignment longer than the allele) still
        qualifies as exact.
        """
        return self.identity == 100.0 and self.coverage >= 1.0


def classify_match(
    match: AlleleMatch,
    *,
    min_identity: float = 95.0,
    min_coverage: float = 0.95,
) -> CallType:
    """Single source of truth for classifying an :class:`AlleleMatch`.

    Matches with 100% identity and full length (>= 1.0 coverage) are ``exact``.
    100%-identical truncated hits (< 1.0 coverage) are ``partial`` (matching
    tseemann/mlst convention). Hits clearing *min_identity* and *min_coverage*
    are ``closest``; hits clearing *min_coverage* below *min_identity* are
    ``novel``; any remaining positive-coverage hit is ``partial``; zero
    coverage is ``missing``.
    """
    if match.identity == 100.0 and match.coverage >= 1.0:
        return CallType.EXACT
    if match.identity == 100.0 and match.coverage > 0.0:
        return CallType.PARTIAL
    if match.identity >= min_identity and match.coverage >= min_coverage:
        return CallType.CLOSEST
    if match.coverage >= min_coverage:
        return CallType.NOVEL
    if match.coverage > 0.0:
        return CallType.PARTIAL
    return CallType.MISSING


@dataclass
class AlignmentResult:
    """All allele matches produced by one backend for one sample."""

    sample_id: str
    matches: list[AlleleMatch] = field(default_factory=list)
    failed_loci: list[str] = field(default_factory=list)
    backend: str = ""
    runtime_seconds: float = 0.0
    fragments: list[AlleleMatch] = field(default_factory=list)
    """Raw per-HSP fragment hits (before best-per-(locus, allele) collapse).

    Backends that cannot report fragments simply leave this empty; the
    ``matches`` list semantics are unaffected.
    """
    _matches_by_locus: dict[str, list[AlleleMatch]] | None = field(
        default=None,
        init=False,
        repr=False,
    )
    _fragments_by_locus: dict[str, list[AlleleMatch]] | None = field(
        default=None,
        init=False,
        repr=False,
    )

    def matches_for(self, locus: str) -> list[AlleleMatch]:
        """Return all hits for a single locus, sorted best-first."""
        if self._matches_by_locus is None:
            grouped: dict[str, list[AlleleMatch]] = defaultdict(list)
            for match in self.matches:
                grouped[match.locus].append(match)
            for hits in grouped.values():
                hits.sort(
                    key=lambda m: (m.identity, m.coverage, m.depth or 0.0),
                    reverse=True,
                )
            self._matches_by_locus = dict(grouped)
        return self._matches_by_locus.get(locus, [])

    def fragments_for(self, locus: str) -> list[AlleleMatch]:
        """Return all raw fragment HSPs for a single locus, in file order."""
        if self._fragments_by_locus is None:
            grouped: dict[str, list[AlleleMatch]] = defaultdict(list)
            for fragment in self.fragments:
                grouped[fragment.locus].append(fragment)
            self._fragments_by_locus = dict(grouped)
        return self._fragments_by_locus.get(locus, [])


# ---------------------------------------------------------------------------
# Aligner Protocol
# ---------------------------------------------------------------------------


@runtime_checkable
class Aligner(Protocol):
    """Interface every alignment backend must satisfy.

    Backends are stateless; per-run state lives in ``index_dir``.
    """

    @property
    def name(self) -> str:
        """Short identifier, e.g. ``"blastn"``."""
        ...

    @property
    def supports_fastq(self) -> bool:
        """Whether this backend can handle raw FASTQ reads."""
        ...

    def check_dependencies(self) -> None:
        """Raise ``RuntimeError`` if required external tools are missing."""
        ...

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Build a backend-specific index from allele FASTA files.

        Parameters
        ----------
        allele_fastas:
            One FASTA file per locus (e.g. ``arcC.tfa``).
        index_dir:
            Directory in which to write index artifacts.

        Returns
        -------
        Path
            The index path (file or directory) to pass back to :meth:`align`.
        """
        ...

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        """Run alignment and return normalised results.

        Parameters
        ----------
        sample:
            Path to query file, or paired FASTQ paths ``(R1, R2)``.
        index_path:
            Path returned by :meth:`index`.
        loci:
            Gene names expected in the scheme (used to detect missing loci).
        input_type:
            ``"fasta"`` for assembled genomes, ``"fastq"`` for raw reads.
        """
        ...


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------


def split_allele_header(
    header: str,
    locus: str | None = None,
    *,
    bare_as_locus: bool = False,
) -> tuple[str, str]:
    """Split an allele FASTA header into ``(locus, allele_id)``.

    Uses only the first whitespace-delimited token (dropping any FASTA
    description). Rules in priority order:

    1. When *locus* is provided, match an exact ``<locus>_<id>`` or
       ``<locus>-<id>`` prefix (case-preserving), or bare ``<locus>``
       (yielding ``(locus, "1")``).
    2. Otherwise split from the right at the rightmost ``_`` or ``-``.
    3. For bare tokens containing neither ``_`` nor ``-``:
       - if *locus* is provided, return ``(locus, token)``;
       - else if *bare_as_locus* is ``True`` (aligner merged-FASTA mode),
         return ``(token, "1")``;
       - otherwise return ``("", token)`` so the bare token is kept as
         ``allele_id`` instead of collapsing to ``""``.
    """
    parts = header.split(None, 1)
    if not parts:
        return (locus or "", "")
    token = parts[0]

    if locus:
        for sep in ("_", "-"):
            prefix = f"{locus}{sep}"
            if token.startswith(prefix):
                return locus, token[len(prefix) :]
        if token == locus:
            return locus, "1"

    sep_idx = max(token.rfind("_"), token.rfind("-"))
    if sep_idx >= 0:
        return token[:sep_idx], token[sep_idx + 1 :]

    if locus:
        return locus, token
    if bare_as_locus:
        return token, "1"
    return "", token


def split_allele_id(qseqid: str) -> tuple[str, str]:
    """Split ``arcC_1`` → ``("arcC", "1")``.

    Splits on the rightmost ``_`` or ``-`` separator via
    :func:`split_allele_header`. Bare template identifiers with no separator
    (e.g. ``arcC``) map to ``(qseqid, "1")``.
    """
    return split_allele_header(qseqid, bare_as_locus=True)


_MAX_FRAGMENTS_PER_LOCUS = 100
"""Upper bound on fragment HSPs kept per locus after parsing."""


def cap_fragments(
    fragments: list[AlleleMatch],
    limit: int = _MAX_FRAGMENTS_PER_LOCUS,
) -> list[AlleleMatch]:
    """Keep at most *limit* fragments per locus, best (identity, length) first.

    Identity leads because imperfect alleles spawn many shifted HSPs that
    are slightly longer than the exact allele's fragments.
    """
    grouped: dict[str, list[AlleleMatch]] = defaultdict(list)
    for fragment in fragments:
        grouped[fragment.locus].append(fragment)
    capped: list[AlleleMatch] = []
    for locus_frags in grouped.values():
        locus_frags.sort(key=lambda f: (f.identity, f.alignment_length), reverse=True)
        capped.extend(locus_frags[:limit])
    return capped


def select_best_matches(rows: list[AlleleMatch]) -> list[AlleleMatch]:
    """Return the best row per (locus, allele_id): identity desc, coverage desc.

    Full ties keep the first-seen row; output follows first-occurrence
    order of each (locus, allele_id) key.
    """
    best: dict[tuple[str, str], AlleleMatch] = {}
    for row in rows:
        key = (row.locus, row.allele_id)
        existing = best.get(key)
        if (
            existing is None
            or row.identity > existing.identity
            or (row.identity == existing.identity and row.coverage > existing.coverage)
        ):
            best[key] = row
    return list(best.values())


def build_alignment_result(
    sample_id: str,
    backend: str,
    matches: list[AlleleMatch],
    fragments: list[AlleleMatch],
    loci: list[str],
    runtime_seconds: float,
) -> AlignmentResult:
    """Assemble an :class:`AlignmentResult` with failed loci derived from *matches*."""
    called_loci = {m.locus for m in matches}
    failed = [loc for loc in loci if loc not in called_loci]
    return AlignmentResult(
        sample_id=sample_id,
        matches=matches,
        failed_loci=failed,
        backend=backend,
        runtime_seconds=runtime_seconds,
        fragments=fragments,
    )
