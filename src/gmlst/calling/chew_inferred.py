"""Inferred allele sequence extraction and chewBBACA-style batch numbering.

Real chewBBACA assigns each distinct novel allele sequence discovered in a run
a unique numeric ID starting at ``max_known_allele_id + 1`` for that locus:

* First genome carrying a novel sequence at a locus -> ``INF-<new_id>``
* Subsequent genomes carrying the exact same sequence -> ``<new_id>``
* Genomes carrying a different novel sequence -> ``INF-<new_id + 1>``

This module provides:
- :class:`CdsIntervalIndex`: fast per-contig coordinate overlap lookup to pair
  non-exact alignment hits with their predicted CDS sequence.
- :func:`extract_inferred_sequence` / :func:`hash_inferred_sequence`: canonical
  novel DNA sequence extraction and SHA-256 fingerprinting.
- :class:`ChewInferredAssigner`: deterministic, batch-wide sequential ID
  assigner invoked in input order across both serial and parallel typing runs.
"""

from __future__ import annotations

import bisect
import hashlib
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import LocusCall
from gmlst.calling.chew_codes import ChewCategory, format_inferred_allele
from gmlst.fasta_io import iter_fasta_records

if TYPE_CHECKING:
    from gmlst.calling.st_lookup import STResult

_COMPLEMENT = str.maketrans(
    "ACGTRYKMSWBDHVNacgtrykmswbdhvn",
    "TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
)
_MIN_OVERLAP_FRACTION = 0.5


def _revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _normalize_query_span(match: AlleleMatch) -> tuple[int, int] | None:
    """Return 0-based half-open ``(start, end)`` on the query contig.

    BLASTN stores 1-based inclusive coordinates alongside ``match.sequence``
    (``sseq``), so ``query_end - query_start + 1 == len(ungapped_seq)``.
    Minimap2 and Stage-0/1 store 0-based half-open coordinates directly.
    """
    if match.query_start is None or match.query_end is None:
        return None
    q_start = match.query_start
    q_end = match.query_end
    if q_start > q_end:
        q_start, q_end = q_end, q_start
    if match.sequence:
        ungapped_len = len(match.sequence) - match.sequence.count("-")
        if (
            ungapped_len > 0
            and q_start >= 1
            and (q_end - q_start + 1) == ungapped_len
            and (q_end - q_start) != ungapped_len
        ):
            q_start -= 1
    if q_start < 0 or q_end <= q_start:
        return None
    return q_start, q_end


def hash_inferred_sequence(sequence: str) -> str:
    """Return a deterministic SHA-256 hex digest for an uppercased DNA sequence."""
    return hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()


class CdsIntervalIndex:
    """Per-contig sorted interval index over predicted CDS genes."""

    def __init__(self, cds_genes: Sequence[Any]) -> None:
        by_contig: dict[str, list[tuple[int, int, str, str]]] = {}
        self._exact_spans: set[tuple[str, int, int, str]] = set()
        for gene in cds_genes:
            contig = getattr(gene, "contig_id", None)
            start = getattr(gene, "start", None)
            end = getattr(gene, "end", None)
            seq = getattr(gene, "sequence", None)
            if not contig or start is None or end is None or not seq:
                continue
            strand = getattr(gene, "strand", None) or "+"
            # PredictedGene uses 1-based inclusive coordinates; convert to 0-based
            # half-open to match aligner query_start / query_end coordinates.
            start0 = max(0, int(start) - 1)
            end0 = int(end)
            if end0 <= start0:
                continue
            contig_str = str(contig)
            strand_str = str(strand)
            self._exact_spans.add((contig_str, start0, end0, strand_str))
            by_contig.setdefault(contig_str, []).append(
                (start0, end0, strand_str, str(seq).upper())
            )

        self._intervals: dict[str, list[tuple[int, int, str, str]]] = {}
        self._starts: dict[str, list[int]] = {}
        self._prefix_max_end: dict[str, list[int]] = {}
        for contig, items in by_contig.items():
            items.sort(key=lambda item: (item[0], item[1]))
            self._intervals[contig] = items
            self._starts[contig] = [item[0] for item in items]
            max_ends: list[int] = []
            running = 0
            for item in items:
                if item[1] > running:
                    running = item[1]
                max_ends.append(running)
            self._prefix_max_end[contig] = max_ends

    def has_exact_span(self, call: LocusCall) -> bool:
        """Return True if *call* aligns identically to a predicted CDS span."""
        match = call.best_match
        if match is None or not match.query_contig or match.strand not in {"+", "-"}:
            return False
        span = _normalize_query_span(match)
        if span is None:
            return False
        q_start, q_end = span
        return (
            match.query_contig,
            q_start,
            q_end,
            match.strand,
        ) in self._exact_spans

    def shares_stop_codon(self, call: LocusCall) -> bool:
        """Return True if an exact allele match ends at the stop codon of a predicted
        same-strand CDS in the same reading frame, with a different start codon.

        Gene predictors disagree on start codons far more often than on stop codons.
        An exact allele sequence that ends at a real predicted stop codon and is in
        frame with that CDS is an intact ORF in the genome; the CDS gate should accept
        it instead of demoting the exact allele to an inferred one.
        """
        match = call.best_match
        if match is None or not match.query_contig or match.strand not in {"+", "-"}:
            return False
        span = _normalize_query_span(match)
        if span is None:
            return False
        q_start, q_end = span
        if q_end - q_start < 3:
            return False
        items = self._intervals.get(str(match.query_contig))
        if not items:
            return False
        for start0, end0, strand, _seq in items:
            if strand != match.strand:
                continue
            same_stop = (end0 == q_end) if match.strand == "+" else (start0 == q_start)
            if not same_stop:
                continue
            if (q_end - q_start - (end0 - start0)) % 3 == 0:
                return True
        return False

    def find_best_match(
        self,
        call: LocusCall,
        *,
        min_overlap_fraction: float = _MIN_OVERLAP_FRACTION,
    ) -> str | None:
        """Return the best overlapping same-strand CDS sequence for *call*."""
        match = call.best_match
        if match is None or not match.query_contig:
            return None

        contig = match.query_contig
        items = self._intervals.get(contig)
        if not items:
            return None

        span = _normalize_query_span(match)
        if span is None:
            return None
        q_start, q_end = span
        aligned_len = q_end - q_start
        q_strand = match.strand

        starts = self._starts[contig]
        prefix_max = self._prefix_max_end[contig]
        # Only intervals with start0 < q_end can overlap [q_start, q_end).
        hi = bisect.bisect_left(starts, q_end)
        best_seq: str | None = None
        best_score = (-1, -1.0)
        idx = hi - 1
        while idx >= 0 and prefix_max[idx] > q_start:
            g_start, g_end, g_strand, g_seq = items[idx]
            idx -= 1
            if g_end <= q_start:
                continue
            if (
                q_strand in {"+", "-"}
                and g_strand in {"+", "-"}
                and g_strand != q_strand
            ):
                continue
            overlap = min(q_end, g_end) - max(q_start, g_start)
            if overlap <= 0:
                continue
            cds_len = g_end - g_start
            if (
                overlap / aligned_len < min_overlap_fraction
                or overlap / cds_len < min_overlap_fraction
            ):
                continue
            score = (overlap, overlap / max(aligned_len, cds_len))
            if score > best_score:
                best_score = score
                best_seq = g_seq
        return best_seq


class LazySampleContigs:
    """Lazily reads sample FASTA contigs on first genomic-slice extraction."""

    def __init__(self, sample_path: Path | None) -> None:
        self._sample_path = sample_path
        self._contigs: dict[str, str] | None = None

    def get(self, contig_id: str) -> str | None:
        if self._contigs is None:
            self._contigs = {}
            if self._sample_path is not None and self._sample_path.is_file():
                for header, seq in iter_fasta_records(self._sample_path):
                    cid = header.split()[0]
                    self._contigs[cid] = seq.upper()
        return self._contigs.get(contig_id)


def extract_contig_slice(
    match: AlleleMatch,
    sample_contigs: LazySampleContigs,
    *,
    extend_overhangs: bool = True,
) -> str | None:
    """Slice and strand-orient *match* from *sample_contigs* (0-based or 1-based)."""
    if not match.query_contig:
        return None
    contig_seq = sample_contigs.get(match.query_contig)
    if not contig_seq:
        return None
    span = _normalize_query_span(match)
    if span is None:
        return None
    start, end = span
    if (
        extend_overhangs
        and match.allele_length is not None
        and match.allele_start is not None
        and match.allele_end is not None
    ):
        left_ext = max(0, match.allele_start)
        right_ext = max(0, match.allele_length - match.allele_end)
        if match.strand == "-":
            start = max(0, start - right_ext)
            end = min(len(contig_seq), end + left_ext)
        else:
            start = max(0, start - left_ext)
            end = min(len(contig_seq), end + right_ext)
    else:
        start = max(0, start)
        end = min(len(contig_seq), end)
    if end <= start:
        return None
    sliced = contig_seq[start:end]
    return _revcomp(sliced) if match.strand == "-" else sliced


def extract_inferred_sequence(
    call: LocusCall,
    *,
    matched_cds_seq: str | None = None,
    sample_contigs: LazySampleContigs | None = None,
) -> str | None:
    """Extract the canonical DNA sequence representing an inferred allele call.

    The predicted CDS supplies the natural start/stop boundaries, but it is only
    used when it is consistent with the alignment -- it must contain the genome
    sequence that was actually aligned (or be contained in it).  Otherwise the
    predicted gene is an overlapping neighbour, and using it would give the
    same inferred allele to genomes with different sequences at the locus.
    """
    aligned = (
        call.novel_sequence.replace("-", "").upper() if call.novel_sequence else ""
    )
    if not aligned:
        best = call.best_match
        match_seq = getattr(best, "sequence", None) if best is not None else None
        aligned = match_seq.replace("-", "").upper() if match_seq else ""
    if matched_cds_seq:
        cleaned = matched_cds_seq.replace("-", "").upper()
        if cleaned and (not aligned or aligned in cleaned or cleaned in aligned):
            return cleaned
    if call.novel_sequence:
        cleaned = call.novel_sequence.replace("-", "").upper()
        if cleaned:
            return cleaned
    match = call.best_match
    if match is None:
        return None

    has_overhang = (
        match.allele_length is not None
        and match.allele_start is not None
        and match.allele_end is not None
        and (match.allele_start > 0 or match.allele_end < match.allele_length)
    )
    if has_overhang and sample_contigs is not None:
        extended = extract_contig_slice(match, sample_contigs, extend_overhangs=True)
        if extended:
            return extended

    if match.sequence:
        cleaned = match.sequence.replace("-", "").upper()
        if cleaned:
            return cleaned

    if sample_contigs is None:
        return None
    return extract_contig_slice(match, sample_contigs, extend_overhangs=True)


class ChewInferredAssigner:
    """Assign chewBBACA-style unique ``INF-<id>`` / ``<id>`` labels across a run."""

    def __init__(self, max_allele_ids: Mapping[str, int]) -> None:
        self._max_ids: dict[str, int] = dict(max_allele_ids)
        self._next_id: dict[str, int] = {}
        self._seen: dict[str, dict[str, int]] = {}

    def assign_locus(self, locus: str, seq_hash: str) -> str:
        """Assign ``INF-<new_id>`` on first discovery, or ``<new_id>`` on repeat."""
        seen_for_locus = self._seen.setdefault(locus, {})
        existing = seen_for_locus.get(seq_hash)
        if existing is not None:
            return str(existing)
        next_id = self._next_id.get(locus, self._max_ids.get(locus, 0) + 1)
        self._next_id[locus] = next_id + 1
        seen_for_locus[seq_hash] = next_id
        return format_inferred_allele(str(next_id))

    def assign_result(
        self,
        result: STResult,
        *,
        force_reassign: bool = False,
    ) -> STResult:
        """Rewrite inferred calls on *result* in deterministic locus order."""
        if result.call_policy != "chewbbaca" or not result.chew_inferred_hashes:
            return result
        for locus in sorted(result.chew_inferred_hashes):
            current = result.chew_style_calls.get(locus, "")
            is_inf = current == ChewCategory.INF or current.startswith(
                f"{ChewCategory.INF}-"
            )
            is_assigned_num = force_reassign and current.isascii() and current.isdigit()
            if not (is_inf or is_assigned_num):
                continue
            seq_hash = result.chew_inferred_hashes[locus]
            result.chew_style_calls[locus] = self.assign_locus(locus, seq_hash)
        return result


__all__ = [
    "CdsIntervalIndex",
    "ChewInferredAssigner",
    "LazySampleContigs",
    "extract_contig_slice",
    "extract_inferred_sequence",
    "hash_inferred_sequence",
]
