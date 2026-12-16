"""Stage-0 Pyrodigal CDS exact-hash fast path for clustered cgMLST typing."""

from __future__ import annotations

import logging
from collections import defaultdict
from pathlib import Path
from typing import Any

import xxhash

from gmlst.aligners.base import AlleleMatch
from gmlst.core.cluster_index import ClusteredSchemeIndex

logger = logging.getLogger(__name__)

_CDS_PREFILTER_MIN_LOCI = 50
_LENGTH_TO_LOCI_CACHE: dict[int, dict[int, tuple[str, ...]]] = {}

_COMPLEMENT = str.maketrans(
    "ACGTRYKMSWBDHVNacgtrykmswbdhvn",
    "TGCAYRMKSWVHDBNtgcayrmkswvhdbn",
)


def revcomp_iupac(seq: str) -> str:
    """Reverse-complement an IUPAC nucleotide string."""
    return seq.translate(_COMPLEMENT)[::-1]


def make_exact_match(
    *,
    locus: str,
    allele_id: str,
    strand: str,
    qlen: int,
    backend: str,
    seq_oriented: str,
    contig: str,
    contig_len: int | None,
    slice_start: int,
    slice_end: int,
) -> AlleleMatch:
    """Build a canonical 100%-identity/coverage :class:`AlleleMatch`."""
    return AlleleMatch(
        locus=locus,
        allele_id=allele_id,
        identity=100.0,
        coverage=1.0,
        strand=strand,
        alignment_length=qlen,
        score=100.0,
        sequence=seq_oriented if backend == "blastn" else None,
        copy_count=1,
        query_contig=contig,
        query_contig_length=contig_len,
        query_start=(slice_start + 1) if backend == "blastn" else slice_start,
        query_end=slice_end,
        allele_length=qlen,
        allele_start=0,
        allele_end=qlen,
    )


def length_to_loci(cluster_index: ClusteredSchemeIndex) -> dict[int, tuple[str, ...]]:
    """Invert ``cluster_index.locus_lengths`` into ``length -> (locus, ...)``."""
    key = id(cluster_index)
    cached = _LENGTH_TO_LOCI_CACHE.get(key)
    if cached is not None:
        return cached
    buckets: dict[int, list[str]] = defaultdict(list)
    for locus, lengths in cluster_index.locus_lengths.items():
        for length in lengths:
            buckets[length].append(locus)
    result = {length: tuple(loci_list) for length, loci_list in buckets.items()}
    if len(_LENGTH_TO_LOCI_CACHE) >= 8:
        _LENGTH_TO_LOCI_CACHE.clear()
    _LENGTH_TO_LOCI_CACHE[key] = result
    return result


def resolve_cds_exact_matches(
    *,
    ctx: Any,
    sample_path: Path,
    cluster_index: ClusteredSchemeIndex,
    loci: list[str],
    backend: str,
    extra_matches_out: list[AlleleMatch] | None = None,
) -> dict[str, AlleleMatch]:
    """Stage-0 Pyrodigal CDS exact-hash fast path using ``cluster_index`` xxh3_128.

    When a single predicted CDS matches multiple identical-sequence allele IDs
    at one locus and *extra_matches_out* is provided, the first ID is stored in
    the returned dict and the remaining sibling :class:`AlleleMatch` records are
    appended to *extra_matches_out* so downstream calling emits the full
    multi-hit exact call without falling through to Stage 2.
    """
    core_mod = getattr(ctx, "core", None)
    if core_mod is None:
        return {}
    eh_flag = core_mod._exact_hash_prefilter_flag()
    if eh_flag is False:
        return {}
    if getattr(ctx, "count_same_copy", False):
        return {}

    try:
        genes = core_mod._predict_cds_genes(
            sample_path,
            cds_prediction_mode=getattr(ctx, "cds_prediction_mode", "single"),
            cds_training_file=getattr(ctx, "cds_training_file", None),
            cds_closed_ends=getattr(ctx, "cds_closed_ends", False),
        )
    except Exception as exc:  # noqa: BLE001  # fall back cleanly to Stage 1 alignment
        logger.debug(
            "Clustered Stage-0 CDS prediction skipped for %s: %s", sample_path, exc
        )
        return {}

    if not genes:
        return {}

    len_to_loci = length_to_loci(cluster_index)
    loci_set = set(loci)
    hits_by_locus: dict[str, list[tuple[Any, tuple[str, ...], str]]] = defaultdict(list)

    for gene in genes:
        seq = gene.sequence.upper()
        cand_loci = len_to_loci.get(len(seq))
        if not cand_loci:
            continue
        digest = xxhash.xxh3_128_digest(seq.encode("ascii"))
        for loc in cand_loci:
            if loc not in loci_set:
                continue
            hit_ids = cluster_index.locus_hashes.get(loc, {}).get(digest)
            if hit_ids:
                hits_by_locus[loc].append((gene, hit_ids, seq))

    exact_matches: dict[str, AlleleMatch] = {}
    for loc, entries in hits_by_locus.items():
        if len(entries) != 1:
            continue
        gene, hit_ids, seq = entries[0]
        if len(hit_ids) != 1 and extra_matches_out is None:
            continue
        strand = gene.strand or "+"
        contig = gene.contig_id or ""
        slice_start = gene.start if gene.start is not None else 0
        slice_end = gene.end if gene.end is not None else len(seq)
        exact_matches[loc] = make_exact_match(
            locus=loc,
            allele_id=hit_ids[0],
            strand=strand,
            qlen=len(seq),
            backend=backend,
            seq_oriented=seq,
            contig=contig,
            contig_len=None,
            slice_start=slice_start,
            slice_end=slice_end,
        )
        if len(hit_ids) > 1 and extra_matches_out is not None:
            for extra_aid in hit_ids[1:]:
                extra_matches_out.append(
                    make_exact_match(
                        locus=loc,
                        allele_id=extra_aid,
                        strand=strand,
                        qlen=len(seq),
                        backend=backend,
                        seq_oriented=seq,
                        contig=contig,
                        contig_len=None,
                        slice_start=slice_start,
                        slice_end=slice_end,
                    )
                )
    return exact_matches
