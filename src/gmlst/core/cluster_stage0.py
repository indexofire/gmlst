"""Stage-0 Pyrodigal CDS exact-hash fast path for clustered cgMLST typing."""

from __future__ import annotations

import logging
import weakref
from collections import OrderedDict, defaultdict
from dataclasses import replace
from pathlib import Path
from typing import Any

import xxhash

from gmlst.aligners.base import AlleleMatch
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.scheme_load_cache import _MEMO_LOCK, register_memo

logger = logging.getLogger(__name__)

_CDS_PREFILTER_MIN_LOCI = 50
_LENGTH_TO_LOCI_CACHE_MAX = 8
# ClusteredSchemeIndex is unhashable (contains dict locus_lengths), so store
# (weakref, result) entries under _MEMO_LOCK and verify referent identity on hit
# so GC address reuse can never serve stale mappings.
_LENGTH_TO_LOCI_CACHE: OrderedDict[
    int, tuple[weakref.ref[ClusteredSchemeIndex], dict[int, tuple[str, ...]]]
] = OrderedDict()
register_memo("length_to_loci", _LENGTH_TO_LOCI_CACHE)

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
    with _MEMO_LOCK:
        entry = _LENGTH_TO_LOCI_CACHE.get(key)
        if entry is not None and entry[0]() is cluster_index:
            _LENGTH_TO_LOCI_CACHE.move_to_end(key)
            return entry[1]

    buckets: dict[int, list[str]] = defaultdict(list)
    for locus, lengths in cluster_index.locus_lengths.items():
        for length in lengths:
            buckets[length].append(locus)
    result = {length: tuple(loci_list) for length, loci_list in buckets.items()}

    cache = _LENGTH_TO_LOCI_CACHE
    lock = _MEMO_LOCK

    def _evict(dead_ref: weakref.ref[ClusteredSchemeIndex]) -> None:
        with lock:
            current = cache.get(key)
            if current is not None and current[0] is dead_ref:
                cache.pop(key, None)

    try:
        ref = weakref.ref(cluster_index, _evict)
    except TypeError:
        return result

    with _MEMO_LOCK:
        cache[key] = (ref, result)
        cache.move_to_end(key)
        while len(cache) > _LENGTH_TO_LOCI_CACHE_MAX:
            cache.popitem(last=False)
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

    When several predicted CDS of one locus are scheme alleles (paralogous
    copies, or overlapping genes the scheme files under one name) every copy
    is an exact match -- one per allele, with ``copy_count`` for an allele
    that recurs -- appended to *extra_matches_out*; the locus itself is left
    to the alignment stages, which may see a copy the gene predictor did not.
    Without *extra_matches_out* a locus with several CDS or several allele
    IDs is left to the alignment stages as well.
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
            cds_min_gene_len=getattr(ctx, "cds_min_gene_len", 100),
        )
    except Exception as exc:  # noqa: BLE001  # fall back cleanly to Stage 1 alignment
        logger.debug(
            "Clustered Stage-0 CDS prediction skipped for %s: %s", sample_path, exc
        )
        return {}

    if not genes:
        return {}

    loci_set = set(loci)
    hits_by_locus: dict[str, list[tuple[Any, tuple[str, ...], str]]] = defaultdict(list)

    use_global = bool(getattr(cluster_index, "has_global_digest_index", False))
    if use_global and callable(getattr(cluster_index, "lookup_global_digest", None)):
        for gene in genes:
            seq = gene.sequence.upper()
            if not seq:
                continue
            digest = xxhash.xxh3_128_digest(seq.encode("ascii"))
            for loc, hit_ids in cluster_index.lookup_global_digest(digest):
                if loc in loci_set and hit_ids:
                    hits_by_locus[loc].append((gene, hit_ids, seq))
    else:
        len_to_loci = length_to_loci(cluster_index)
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
        copies: list[tuple[Any, tuple[str, ...], str]] = []
        seen_placements: set[tuple[object, ...]] = set()
        for gene, hit_ids, seq in entries:
            placement = (gene.contig_id, gene.start, gene.end, gene.strand)
            if placement in seen_placements:
                continue
            seen_placements.add(placement)
            copies.append((gene, hit_ids, seq))
        gene, hit_ids, seq = copies[0]
        if extra_matches_out is None and (len(hit_ids) != 1 or len(copies) > 1):
            continue
        # how many distinct copies carry each allele (for ``copy_count``)
        per_allele: dict[str, int] = {}
        for _gene, ids, _seq in copies:
            for aid in ids:
                per_allele[aid] = per_allele.get(aid, 0) + 1

        def _match(
            gene_: Any, aid: str, seq_: str, _loc=loc, _counts=per_allele
        ) -> AlleleMatch:
            return _copy_match(
                _cds_exact_match(_loc, gene_, aid, seq_, backend), _counts.get(aid, 1)
            )

        if len(copies) > 1:
            # several copies of the locus (paralogous copies, or overlapping
            # genes filed under one name): every copy is an exact match, and
            # the locus still goes through the alignment stages, which may
            # see a copy the gene predictor did not (the back-ends that
            # align every representative do)
            assert extra_matches_out is not None
            reported: set[str] = set()
            for gene_i, ids, seq_i in copies:
                for aid in ids:
                    if aid not in reported:
                        reported.add(aid)
                        extra_matches_out.append(_match(gene_i, aid, seq_i))
            continue

        exact_matches[loc] = _match(gene, hit_ids[0], seq)
        if extra_matches_out is None:
            continue
        # identical-sequence sibling alleles
        for aid in hit_ids[1:]:
            extra_matches_out.append(_match(gene, aid, seq))
    return exact_matches


def _copy_match(match: AlleleMatch, count: int) -> AlleleMatch:
    return replace(match, copy_count=count) if count > 1 else match


def _cds_exact_match(
    locus: str, gene: Any, allele_id: str, seq: str, backend: str
) -> AlleleMatch:
    strand = gene.strand or "+"
    contig = gene.contig_id or ""
    # PredictedGene uses 1-based inclusive coordinates; convert start to
    # 0-based half-open to match make_exact_match and CdsIntervalIndex.
    slice_start = max(0, gene.start - 1) if gene.start is not None else 0
    slice_end = gene.end if gene.end is not None else len(seq)
    return make_exact_match(
        locus=locus,
        allele_id=allele_id,
        strand=strand,
        qlen=len(seq),
        backend=backend,
        seq_oriented=seq,
        contig=contig,
        contig_len=None,
        slice_start=slice_start,
        slice_end=slice_end,
    )
