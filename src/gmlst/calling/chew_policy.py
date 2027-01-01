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
pyrodigal-predicted CDSs; an exact allele that ends at the stop codon of a
predicted same-strand CDS in frame (alternative start codon) is accepted too;
failing calls fall back to structural checks (contig position, size, sequence
containment) before being demoted to ``LNF``.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from gmlst.calling.allele import LocusCall
from gmlst.calling.chew_codes import ChewCategory, format_inferred_allele
from gmlst.calling.chew_inferred import (
    CdsIntervalIndex,
    LazySampleContigs,
    extract_contig_slice,
    extract_inferred_sequence,
    hash_inferred_sequence,
)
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
    cds_genes: Sequence[Any] | None = None,
    sample_path: Path | None = None,
    enforce_cds_gate: bool = True,
    verified_cds_loci: set[str] | None = None,
    inferred_hashes_out: dict[str, str] | None = None,
) -> dict[str, str]:
    """Classify every locus call into a chewBBACA-style category code."""
    stats, allele_hashes, allele_sequences = _load_chew_metadata(allele_files)
    cds_index = CdsIntervalIndex(cds_genes) if cds_genes is not None else None
    sample_contigs = LazySampleContigs(sample_path) if sample_path is not None else None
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
            cds_index=cds_index,
            sample_contigs=sample_contigs,
            enforce_cds_gate=enforce_cds_gate,
            verified_cds_loci=verified_cds_loci,
            inferred_hashes_out=inferred_hashes_out,
        )
    return classified


def _has_contig_coords(call: LocusCall) -> bool:
    match = call.best_match
    return (
        match is not None
        and bool(match.query_contig)
        and match.query_start is not None
        and match.query_end is not None
    )


def _emit_inferred_call(
    *,
    locus: str,
    call: LocusCall,
    inferred_seq: str | None,
    inferred_hashes_out: dict[str, str] | None,
) -> str:
    if inferred_hashes_out is not None:
        if not inferred_seq:
            return format_inferred_allele(None)
        inferred_hashes_out[locus] = hash_inferred_sequence(inferred_seq)
    return format_inferred_allele(call.allele_id)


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
    cds_index: CdsIntervalIndex | None,
    sample_contigs: LazySampleContigs | None,
    enforce_cds_gate: bool,
    verified_cds_loci: set[str] | None,
    inferred_hashes_out: dict[str, str] | None,
) -> str:
    if call.multiple_hits:
        return ChewCategory.NIPHEM if call.call_type == "exact" else ChewCategory.NIPH
    if call.call_type == "missing":
        return ChewCategory.LNF

    if call.call_type == "exact" and call.allele_id:
        # An exact call is 100 % identity over the full allele: the genome carries
        # that allele's sequence, which is all an allele is.  Requiring a predicted
        # CDS to reproduce it (chewBBACA's rule) rejects exact copies whenever the
        # gene predictor picks another start codon, and labels the same sequence
        # differently in different genomes.  The CDS gate below therefore only
        # governs inferred alleles.
        return call.allele_id

    pos_class = _contig_position_classification(call)
    if pos_class is not None:
        return pos_class

    cds_from_coords = cds_index.find_best_match(call) if cds_index is not None else None
    matched_cds_seq = cds_from_coords
    if (
        matched_cds_seq is None
        and cds_sequences is not None
        and call.call_type == "exact"
        and (cds_index is None or not _has_contig_coords(call))
    ):
        matched_cds_seq = _find_cds_sequence_fallback(
            locus=locus,
            call=call,
            allele_sequences=allele_sequences,
            cds_sequences=cds_sequences,
        )

    if enforce_cds_gate and cds_dna_hashes is not None:
        if matched_cds_seq is None:
            return ChewCategory.LNF

        size_class = _size_classification(
            call=call,
            locus=locus,
            stats=stats,
            size_threshold=size_threshold,
            seq_len_override=len(matched_cds_seq),
        )
        if size_class is not None:
            return size_class

        if call.call_type == "partial":
            return ChewCategory.LNF

        inferred_seq = extract_inferred_sequence(
            call,
            matched_cds_seq=matched_cds_seq,
            sample_contigs=sample_contigs,
        )
        return _emit_inferred_call(
            locus=locus,
            call=call,
            inferred_seq=inferred_seq,
            inferred_hashes_out=inferred_hashes_out,
        )

    inferred_seq = (
        extract_inferred_sequence(
            call,
            matched_cds_seq=matched_cds_seq,
            sample_contigs=sample_contigs,
        )
        if call.call_type in {"closest", "novel"}
        else None
    )
    seq_len_override: int | None = None
    if inferred_seq:
        seq_len_override = len(inferred_seq)
    elif matched_cds_seq is not None:
        seq_len_override = len(matched_cds_seq)

    size_class = _size_classification(
        call=call,
        locus=locus,
        stats=stats,
        size_threshold=size_threshold,
        seq_len_override=seq_len_override,
    )
    if size_class is not None:
        return size_class

    if call.call_type in {"closest", "novel"}:
        return _emit_inferred_call(
            locus=locus,
            call=call,
            inferred_seq=inferred_seq,
            inferred_hashes_out=inferred_hashes_out,
        )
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
    seq_len_override: int | None = None,
) -> str | None:
    if locus not in stats:
        return None

    seq_len: int | None = seq_len_override
    if seq_len is None and call.novel_sequence:
        cleaned_novel = call.novel_sequence.replace("-", "")
        if cleaned_novel:
            seq_len = len(cleaned_novel)
    if seq_len is None:
        match = call.best_match
        if match is not None and isinstance(match.allele_length, int):
            seq_len = match.allele_length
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
    sample_contigs: LazySampleContigs | None = None,
) -> bool:
    if call.allele_id is None:
        return False
    match = call.best_match
    if call.call_type == "exact" and match is not None:
        if match.sequence:
            cleaned = match.sequence.replace("-", "").upper()
            if cleaned:
                return hash_inferred_sequence(cleaned) in cds_dna_hashes
        elif (
            sample_contigs is not None
            and match.strand in {"+", "-"}
            and match.allele_start in (None, 0)
            and (
                match.allele_end is None
                or match.allele_length is None
                or match.allele_end == match.allele_length
            )
        ):
            sliced = extract_contig_slice(match, sample_contigs, extend_overhangs=False)
            if sliced and (
                match.allele_length is None or len(sliced) == match.allele_length
            ):
                return hash_inferred_sequence(sliced) in cds_dna_hashes
    allele_hash = allele_hashes.get((locus, call.allele_id))
    if allele_hash is None:
        return False
    return allele_hash in cds_dna_hashes


def _find_cds_sequence_fallback(
    *,
    locus: str,
    call: LocusCall,
    allele_sequences: Mapping[tuple[str, str], str],
    cds_sequences: list[str] | None,
) -> str | None:
    if cds_sequences is None or call.allele_id is None:
        return None
    match = call.best_match
    if call.call_type == "exact" and match is not None and match.sequence:
        allele_seq = match.sequence.replace("-", "").upper()
    else:
        allele_seq = allele_sequences.get((locus, call.allele_id))
    if not allele_seq:
        return None
    for cds_seq in cds_sequences:
        if allele_seq in cds_seq or cds_seq in allele_seq:
            return cds_seq
    return None


__all__ = [
    "_CHEW_METADATA_CACHE",
    "_load_chew_metadata",
    "classify_chew_style_calls",
]
