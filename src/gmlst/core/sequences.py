"""FASTA/allele sequence loading and candidate FASTA writing for the core.

Parses scheme allele files into nested per-locus mappings (optionally
capped per locus), selects one representative allele per locus, and
materializes prefilter candidates as per-locus ``.tfa`` files for
targeted alignment.
"""

from __future__ import annotations

from collections import OrderedDict
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any

from gmlst.aligners.base import split_allele_header
from gmlst.fasta_io import iter_fasta_records, iter_fasta_sequences
from gmlst.scheme_load_cache import memoized, register_memo

SplitAlleleHeaderFn = Callable[[str], tuple[str, str]]
AlleleOrderKeyFn = Callable[[str], Any]

# Shared per-process: results are immutable after build and never mutated.
_ALLELE_SEQUENCE_MEMO: OrderedDict[tuple[Any, ...], dict[str, dict[str, str]]] = (
    OrderedDict()
)
register_memo("allele_sequences", _ALLELE_SEQUENCE_MEMO)


def split_allele_header_impl(
    header: str,
    locus: str | None = None,
) -> tuple[str, str]:
    """Split an allele FASTA header into ``(locus, allele_id)``.

    Delegates to :func:`gmlst.aligners.base.split_allele_header`, supporting
    both ``_`` and ``-`` separators (or exact ``<locus>`` prefix when *locus*
    is provided) and preserving bare tokens as ``allele_id`` instead of
    collapsing them to ``""``.
    """
    return split_allele_header(header, locus=locus)


def _extract_allele_id(
    header: str,
    locus: str,
    split_allele_header_fn: SplitAlleleHeaderFn,
) -> str:
    """Extract allele ID for *locus*, using locus-aware splitting when default."""
    if split_allele_header_fn is split_allele_header_impl:
        _, allele_id = split_allele_header(header, locus=locus)
        return allele_id
    _, allele_id = split_allele_header_fn(header)
    return allele_id


def iter_fasta_sequences_impl(path: Path) -> Iterator[str]:
    """Yield raw sequences from a FASTA file."""
    yield from iter_fasta_sequences(path)


def _allele_files_stat_key(
    allele_files: dict[str, Path],
    split_allele_header_fn: SplitAlleleHeaderFn,
    max_per_locus: int,
) -> tuple[Any, ...]:
    """Build a memo key from per-file ``(size, mtime_ns)`` identity."""
    stats = []
    for locus, path in sorted(allele_files.items()):
        stat = path.stat()
        stats.append((locus, str(path), stat.st_size, stat.st_mtime_ns))
    return (split_allele_header_fn, max_per_locus, tuple(stats))


def load_scheme_allele_sequences_impl(
    allele_files: dict[str, Path],
    *,
    split_allele_header_fn: SplitAlleleHeaderFn,
    max_per_locus: int = 0,
) -> dict[str, dict[str, str]]:
    """Load all allele FASTAs into ``locus -> allele_id -> sequence``.

    When *max_per_locus* is positive, at most that many records are read
    per locus (file order), bounding memory for very large schemes.
    Results are memoized per process keyed on allele-file stats and
    treated as immutable by all callers.
    """

    def build() -> dict[str, dict[str, str]]:
        sequences: dict[str, dict[str, str]] = {}
        for locus, path in allele_files.items():
            locus_seqs: dict[str, str] = {}
            for count, (header, sequence) in enumerate(iter_fasta_records(path)):
                allele_id = _extract_allele_id(header, locus, split_allele_header_fn)
                locus_seqs[allele_id] = sequence
                if max_per_locus > 0 and count + 1 >= max_per_locus:
                    break
            sequences[locus] = locus_seqs
        return sequences

    key = _allele_files_stat_key(allele_files, split_allele_header_fn, max_per_locus)
    return memoized(_ALLELE_SEQUENCE_MEMO, key, build)


def load_representative_allele_sequences_impl(
    allele_files: dict[str, Path],
    *,
    split_allele_header_fn: SplitAlleleHeaderFn,
    allele_order_key_fn: AlleleOrderKeyFn,
) -> dict[tuple[str, str], str]:
    """Stream allele FASTAs, keeping only the lowest-ordered allele per locus."""
    representatives: dict[tuple[str, str], str] = {}
    for locus, path in allele_files.items():
        best_allele_id: str | None = None
        best_sequence: str | None = None
        for header, sequence in iter_fasta_records(path):
            allele_id = _extract_allele_id(header, locus, split_allele_header_fn)
            if best_allele_id is None or allele_order_key_fn(
                allele_id
            ) < allele_order_key_fn(best_allele_id):
                best_allele_id = allele_id
                best_sequence = sequence
        if best_allele_id is not None and best_sequence is not None:
            representatives[(locus, best_allele_id)] = best_sequence
    return representatives


def representatives_from_nested_alleles_impl(
    allele_sequences: dict[str, dict[str, str]],
    *,
    allele_order_key_fn: AlleleOrderKeyFn,
) -> dict[tuple[str, str], str]:
    """Keep the lowest-ordered allele per locus from in-memory sequences."""
    representatives: dict[tuple[str, str], str] = {}
    for locus, alleles in allele_sequences.items():
        best_allele_id: str | None = None
        best_sequence: str | None = None
        for allele_id, sequence in alleles.items():
            if best_allele_id is None or allele_order_key_fn(
                allele_id
            ) < allele_order_key_fn(best_allele_id):
                best_allele_id = allele_id
                best_sequence = sequence
        if best_allele_id is not None and best_sequence is not None:
            representatives[(locus, best_allele_id)] = best_sequence
    return representatives


def write_candidate_fastas_impl(
    allele_sequences: dict[str, dict[str, str]],
    candidates: dict[str, list[tuple[str, float]]],
    out_dir: Path,
) -> list[Path]:
    """Write one ``<locus>.tfa`` per locus holding its ranked candidates.

    Loci with no resolvable allele sequences are skipped; returns the
    paths of the FASTA files actually written.
    """
    paths: list[Path] = []
    for locus, ranked in candidates.items():
        locus_alleles = allele_sequences.get(locus)
        if not locus_alleles:
            continue
        lines: list[str] = []
        for allele_id, _score in ranked:
            seq = locus_alleles.get(allele_id)
            if not seq:
                continue
            lines.append(f">{locus}_{allele_id}")
            lines.append(seq)
        if not lines:
            continue
        path = out_dir / f"{locus}.tfa"
        path.write_text("\n".join(lines) + "\n")
        paths.append(path)
    return paths


def write_capped_candidate_fastas_impl(
    allele_sequences: dict[str, dict[str, str]],
    candidate_loci: set[str],
    out_dir: Path,
    max_per_locus: int,
) -> list[Path]:
    """Write FASTA files with at most *max_per_locus* alleles per locus.

    Alleles are taken in insertion order (= allele ID order for cgMLST scheme
    files), so the lowest-numbered (most common/reference) alleles are kept.
    """
    paths: list[Path] = []
    for locus in sorted(candidate_loci):
        locus_alleles = allele_sequences.get(locus)
        if not locus_alleles:
            continue
        lines: list[str] = []
        for i, (allele_id, seq) in enumerate(locus_alleles.items()):
            if i >= max_per_locus:
                break
            lines.append(f">{locus}_{allele_id}")
            lines.append(seq)
        if not lines:
            continue
        path = out_dir / f"{locus}.tfa"
        path.write_text("\n".join(lines) + "\n")
        paths.append(path)
    return paths
