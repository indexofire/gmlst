"""chewBBACA-compatible classification of locus calls.

Converts per-locus :class:`~gmlst.calling.allele.LocusCall` results into
chewBBACA-style category codes so cgMLST output matches the familiar
schema-genome caller vocabulary:

* ``NIPHEM`` / ``NIPH`` — multiple exact / non-exact hits for the locus
* ``LNF`` — locus not found
* ``LOTSC`` — allele landed on a contig shorter than the allele itself
* ``PLOT5`` / ``PLOT3`` — allele truncated at a contig tip
* ``ASM`` / ``ALM`` — allele much smaller / larger than the locus mode size
* ``<allele_id>`` — exact match; ``INF-<allele_id>`` / ``INF`` — inferred

An optional CDS gate checks that the called allele is among the
pyrodigal-predicted CDSs; failing calls fall back to structural checks
(contig position, size, sequence containment) before being demoted to
``LNF``.
"""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from pathlib import Path

from gmlst.calling.allele import LocusCall
from gmlst.calling.chew_codes import ChewCategory, format_inferred_allele
from gmlst.calling.chew_metadata import (
    _CHEW_METADATA_CACHE,
    load_chew_metadata,
)
from gmlst.fasta_io import iter_fasta_records


def _load_chew_metadata(
    allele_files: dict[str, Path],
) -> tuple[
    dict[str, tuple[int, int, int]],
    Mapping[tuple[str, str], str],
    Mapping[tuple[str, str], str],
]:
    """Load per-locus length stats and lazy allele lookup maps."""
    return load_chew_metadata(allele_files, iter_records_fn=iter_fasta_records)


def classify_chew_style_calls(
    *,
    locus_calls: dict[str, LocusCall],
    allele_files: dict[str, Path],
    size_threshold: float = 0.2,
    cds_dna_hashes: set[str] | None = None,
    cds_sequences: list[str] | None = None,
    enforce_cds_gate: bool = True,
) -> dict[str, str]:
    """Classify every locus call into a chewBBACA-style category code."""
    stats, allele_hashes, allele_sequences = _load_chew_metadata(allele_files)
    classified: dict[str, str] = {}
    for locus, call in locus_calls.items():
        classified[locus] = _classify_locus(
            locus=locus,
            call=call,
            stats=stats,
            size_threshold=size_threshold,
            allele_hashes=allele_hashes,
            cds_dna_hashes=cds_dna_hashes,
            allele_sequences=allele_sequences,
            cds_sequences=cds_sequences,
            enforce_cds_gate=enforce_cds_gate,
        )
    return classified


def _classify_locus(
    *,
    locus: str,
    call: LocusCall,
    stats: dict[str, tuple[int, int, int]],
    size_threshold: float,
    allele_hashes: Mapping[tuple[str, str], str],
    cds_dna_hashes: set[str] | None,
    allele_sequences: Mapping[tuple[str, str], str],
    cds_sequences: list[str] | None,
    enforce_cds_gate: bool,
) -> str:
    if call.multiple_hits:
        return ChewCategory.NIPHEM if call.call_type == "exact" else ChewCategory.NIPH
    if call.call_type == "missing":
        return ChewCategory.LNF

    if (
        enforce_cds_gate
        and cds_dna_hashes is not None
        and not _passes_cds_gate(
            locus=locus,
            call=call,
            allele_hashes=allele_hashes,
            cds_dna_hashes=cds_dna_hashes,
        )
    ):
        pos_class = _contig_position_classification(call)
        if pos_class is not None:
            return pos_class

        size_class = _size_classification(
            call=call,
            locus=locus,
            stats=stats,
            size_threshold=size_threshold,
        )
        if size_class is not None:
            return size_class

        if _passes_cds_sequence_fallback(
            locus=locus,
            call=call,
            allele_sequences=allele_sequences,
            cds_sequences=cds_sequences,
        ):
            return format_inferred_allele(call.allele_id)

        return ChewCategory.LNF

    if call.call_type == "exact" and call.allele_id:
        return call.allele_id

    pos_class = _contig_position_classification(call)
    if pos_class is not None:
        return pos_class

    size_class = _size_classification(
        call=call,
        locus=locus,
        stats=stats,
        size_threshold=size_threshold,
    )
    if size_class is not None:
        return size_class

    if call.call_type in {"closest", "novel"}:
        return format_inferred_allele(call.allele_id)
    if call.call_type == "partial":
        return ChewCategory.LNF
    if call.allele_id:
        return call.allele_id
    return ChewCategory.LNF


def _contig_position_classification(call: LocusCall) -> str | None:
    match = call.best_match
    if match is None:
        return None

    contig_len = match.query_contig_length
    contig_start = match.query_start
    contig_end = match.query_end
    allele_len = match.allele_length
    allele_start = match.allele_start
    allele_end = match.allele_end

    if (
        contig_len is None
        or contig_start is None
        or contig_end is None
        or allele_len is None
        or allele_start is None
        or allele_end is None
    ):
        return None

    if contig_len < allele_len:
        return "LOTSC"

    contig_left_rest = contig_start
    contig_right_rest = contig_len - contig_end
    allele_left_rest = allele_start
    allele_right_rest = allele_len - allele_end

    if match.strand == "+":
        if contig_left_rest < allele_left_rest:
            return "PLOT5"
        if contig_right_rest < allele_right_rest:
            return "PLOT3"
    else:
        if contig_right_rest < allele_left_rest:
            return "PLOT5"
        if contig_left_rest < allele_right_rest:
            return "PLOT3"
    return None


def _size_classification(
    *,
    call: LocusCall,
    locus: str,
    stats: dict[str, tuple[int, int, int]],
    size_threshold: float,
) -> str | None:
    if locus not in stats:
        return None

    seq_len: int | None = None
    match = call.best_match
    if match is not None and isinstance(match.allele_length, int):
        seq_len = match.allele_length
    elif call.novel_sequence:
        seq_len = len(call.novel_sequence)
    if seq_len is None:
        return None

    mode_len = stats[locus][1]
    low = mode_len - int(mode_len * size_threshold)
    high = mode_len + int(mode_len * size_threshold)
    if seq_len < low:
        return "ASM"
    if seq_len > high:
        return "ALM"
    return None


def _passes_cds_gate(
    *,
    locus: str,
    call: LocusCall,
    allele_hashes: Mapping[tuple[str, str], str],
    cds_dna_hashes: set[str],
) -> bool:
    if call.allele_id is None:
        return False
    match = call.best_match
    if call.call_type == "exact" and match is not None and match.sequence:
        seq_hash = hashlib.sha256(match.sequence.upper().encode("ascii")).hexdigest()
        return seq_hash in cds_dna_hashes
    allele_hash = allele_hashes.get((locus, call.allele_id))
    if allele_hash is None:
        return False
    return allele_hash in cds_dna_hashes


def _passes_cds_sequence_fallback(
    *,
    locus: str,
    call: LocusCall,
    allele_sequences: Mapping[tuple[str, str], str],
    cds_sequences: list[str] | None,
) -> bool:
    if cds_sequences is None or call.allele_id is None:
        return False
    match = call.best_match
    if call.call_type == "exact" and match is not None and match.sequence:
        allele_seq = match.sequence.upper()
    else:
        allele_seq = allele_sequences.get((locus, call.allele_id))
    if not allele_seq:
        return False
    for cds_seq in cds_sequences:
        if allele_seq in cds_seq or cds_seq in allele_seq:
            return True
    return False


__all__ = [
    "_CHEW_METADATA_CACHE",
    "_load_chew_metadata",
    "classify_chew_style_calls",
]
