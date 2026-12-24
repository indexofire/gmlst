"""Hash-based k-mer prefilter for candidate allele selection.

Before running expensive alignments, cgMLST modes use this module to
rank, per locus, the alleles most likely present in an assembly. Allele
and contig sequences are reduced to sets of strand-neutral canonical
k-mer codes (2-bit encoded, both strands collapsed to one value) and
scored by shared k-mers.
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence
from heapq import nsmallest

_BASE_BITS = {ord("A"): 0, ord("C"): 1, ord("G"): 2, ord("T"): 3}


def build_kmer_index(
    allele_sequences: Mapping[tuple[str, str], str],
    k: int = 15,
    *,
    stride: int = 1,
) -> dict[int, list[tuple[str, str]]]:
    """Build a reusable canonical k-mer inverted index over *allele_sequences*.

    Parameters
    ----------
    allele_sequences
        Mapping of ``(locus, allele_id) -> sequence``.
    k
        K-mer length (must be positive).
    stride
        Sampling stride across each allele sequence (must be positive).

    Returns
    -------
    dict[int, list[tuple[str, str]]]
        Mapping from canonical 2-bit k-mer code to the list of
        ``(locus, allele_id)`` targets containing it.

    Raises
    ------
    ValueError
        If *k* or *stride* is not positive.
    """
    if k <= 0:
        raise ValueError("k must be positive")
    if stride <= 0:
        raise ValueError("stride must be positive")

    kmer_index: dict[int, list[tuple[str, str]]] = defaultdict(list)
    for key, sequence in allele_sequences.items():
        unique_kmers = set(
            _iter_canonical_kmer_codes(sequence.upper(), k, stride=stride)
        )
        if not unique_kmers:
            continue
        for kmer in unique_kmers:
            kmer_index[kmer].append(key)
    return dict(kmer_index)


def prefilter_assembly_candidates(
    *,
    allele_sequences: Mapping[tuple[str, str], str] | None = None,
    assembly_sequences: Iterable[str],
    k: int,
    top_n: int,
    stride: int = 1,
    prebuilt_index: Mapping[int, Sequence[tuple[str, str]]] | None = None,
    allowed_loci: set[str] | frozenset[str] | None = None,
) -> dict[str, list[tuple[str, float]]]:
    """Rank up to *top_n* candidate alleles per locus by shared k-mers.

    Each distinct canonical k-mer observed in an assembly contig casts a
    ``1 / (number of alleles containing it)`` weighted vote for every
    allele that shares it; k-mers are deduplicated per contig (and per
    allele when building the index) so repeated sequence does not
    inflate scores. Loci sharing no k-mers with the assembly are omitted
    from the result.

    When *prebuilt_index* is supplied (from :func:`build_kmer_index`),
    index construction is skipped so multi-sample batches can amortize
    the scheme k-mer index across samples. Pass *allowed_loci* to
    restrict scoring and vote normalization to a locus subset with
    exact parity against a subset-built index.

    Returns
    -------
    dict[str, list[tuple[str, float]]]
        ``{locus: [(allele_id, score), ...]}`` sorted by descending
        score, numeric allele ids first.

    Raises
    ------
    ValueError
        If *k*, *top_n*, or *stride* is not positive.
    """
    if k <= 0:
        raise ValueError("k must be positive")
    if top_n <= 0:
        raise ValueError("top_n must be positive")
    if stride <= 0:
        raise ValueError("stride must be positive")

    if allowed_loci is not None and not allowed_loci:
        return {}

    kmer_index: Mapping[int, Sequence[tuple[str, str]]]
    filter_loci: set[str] | frozenset[str] | None = None
    if prebuilt_index is not None:
        kmer_index = prebuilt_index
        filter_loci = allowed_loci
    else:
        source_alleles = allele_sequences or {}
        if allowed_loci is not None:
            source_alleles = {
                key: seq
                for key, seq in source_alleles.items()
                if key[0] in allowed_loci
            }
        kmer_index = build_kmer_index(source_alleles, k=k, stride=stride)

    if not kmer_index:
        return {}

    per_locus_scores: dict[str, dict[str, float]] = defaultdict(dict)
    kmer_index_get = kmer_index.get

    for sequence in assembly_sequences:
        seen_per_contig: set[int] = set()
        # Query assembly at stride=1 while allele indexing uses *stride* so
        # exact alleles at shifted offsets or on the reverse complement never
        # fall into a disjoint modulo phase.
        for kmer in _iter_canonical_kmer_codes(sequence.upper(), k, stride=1):
            if kmer in seen_per_contig:
                continue
            seen_per_contig.add(kmer)
            targets = kmer_index_get(kmer)
            if not targets:
                continue
            if filter_loci is not None:
                filtered_targets = [
                    target for target in targets if target[0] in filter_loci
                ]
                if not filtered_targets:
                    continue
                weight = 1.0 / float(len(filtered_targets))
                for locus, allele_id in filtered_targets:
                    locus_scores = per_locus_scores[locus]
                    locus_scores[allele_id] = locus_scores.get(allele_id, 0.0) + weight
            else:
                weight = 1.0 / float(len(targets))
                for locus, allele_id in targets:
                    locus_scores = per_locus_scores[locus]
                    locus_scores[allele_id] = locus_scores.get(allele_id, 0.0) + weight

    results: dict[str, list[tuple[str, float]]] = {}
    for locus, allele_scores in per_locus_scores.items():
        ranked = nsmallest(
            top_n,
            allele_scores.items(),
            key=lambda item: (-item[1], _allele_sort_key(item[0])),
        )
        results[locus] = ranked
    return results


def _iter_canonical_kmer_codes(seq: str, k: int, stride: int = 1) -> Iterable[int]:
    if len(seq) < k:
        return
    seq_bytes = seq.encode("ascii", errors="replace")
    mask = (1 << (2 * k)) - 1
    rc_shift = 2 * (k - 1)
    fwd_code = 0
    rc_code = 0
    valid = 0

    for base in seq_bytes:
        bits = _BASE_BITS.get(base)
        if bits is None:
            fwd_code = 0
            rc_code = 0
            valid = 0
            continue

        fwd_code = ((fwd_code << 2) | bits) & mask
        rc_code = (rc_code >> 2) | ((bits ^ 0b11) << rc_shift)
        valid += 1
        if valid >= k and (valid - k) % stride == 0:
            yield fwd_code if fwd_code <= rc_code else rc_code


def _allele_sort_key(allele_id: str) -> tuple[int, int | str]:
    if allele_id.isdigit():
        return (0, int(allele_id))
    return (1, allele_id)
