"""Scheme anchoring, exact-allele resolution, and locus filtering helpers."""

from __future__ import annotations

import hashlib
from collections.abc import Callable

from gmlst.core.gene_predictor import PredictedGene

# Sentinel sample_id for scheme anchor pseudo-genes; anchors are excluded
# from profiles and stats, so this ID never reaches output.
SCHEME_ANCHOR_SAMPLE_ID = "__scheme_anchor__"


def trailing_int(identifier: str) -> int:
    """Trailing integer of a ``..._N`` ID; 0 when non-numeric."""
    try:
        return int(identifier.rsplit("_", 1)[1])
    except (IndexError, ValueError):
        return 0


def locus_sort_key(locus_id: str) -> tuple[int, str]:
    """Deterministic locus order: number first, ID as tiebreak."""
    return (trailing_int(locus_id), locus_id)


def compute_sequence_hash(
    sequence: str,
    cache: dict[str, str] | None = None,
) -> str:
    """Compute normalized MD5 hash for a nucleotide sequence."""
    if cache is not None:
        cached = cache.get(sequence)
        if cached is not None:
            return cached
    if "-" in sequence or " " in sequence:
        clean_seq = sequence.upper().replace("-", "").replace(" ", "")
    else:
        clean_seq = sequence.upper()
    digest = hashlib.md5(clean_seq.encode()).hexdigest()
    if cache is not None:
        cache[sequence] = digest
    return digest


def build_anchor_genes(locus_representatives: dict[str, str]) -> list[PredictedGene]:
    """Create pseudo-genes carrying each scheme locus representative."""
    if not locus_representatives:
        return []
    return [
        PredictedGene(
            sample_id=SCHEME_ANCHOR_SAMPLE_ID,
            gene_id=locus_id,
            sequence=sequence,
        )
        for locus_id, sequence in sorted(
            locus_representatives.items(),
            key=lambda item: locus_sort_key(item[0]),
        )
    ]


def resolve_exact_scheme_genes(
    genes: list[PredictedGene],
    scheme_hash_to_allele: dict[str, str],
    locus_alleles: dict[str, dict[str, str]],
    *,
    seq_hash_cache: dict[str, str] | None = None,
) -> tuple[dict[str, str], list[PredictedGene]]:
    """Pre-resolve genes matching loaded scheme alleles before clustering."""
    if not scheme_hash_to_allele:
        return {}, genes
    exact_assignments: dict[str, str] = {}
    unmatched: list[PredictedGene] = []
    for gene in genes:
        allele_id = scheme_hash_to_allele.get(
            compute_sequence_hash(gene.sequence, cache=seq_hash_cache)
        )
        if allele_id is not None:
            locus_id = allele_id.rsplit("_", 1)[0]
            if locus_id in locus_alleles:
                exact_assignments[gene.key] = locus_id
                continue
        unmatched.append(gene)
    return exact_assignments, unmatched


def remap_anchor_clusters(
    assignments: dict[str, str],
    anchor_loci: dict[str, str],
    scheme_max_locus_number: int,
    *,
    freeze_loci: bool = False,
) -> dict[str, str]:
    """Resolve raw cluster IDs to final locus IDs against scheme anchors.

    A cluster adopts the locus of its lowest-numbered anchor; an anchorless
    cluster gets a novel ID continuing after ``scheme_max_locus_number`` in
    canonical order (sorted by smallest real-gene key), unless *freeze_loci*
    is True, in which case anchorless clusters are dropped.
    """
    clusters: dict[str, list[str]] = {}
    for gene_key, cluster_id in assignments.items():
        clusters.setdefault(cluster_id, []).append(gene_key)

    def canonical_key(cluster_id: str) -> str:
        members = clusters[cluster_id]
        real_keys = [key for key in members if key not in anchor_loci]
        return min(real_keys) if real_keys else min(members)

    final: dict[str, str] = {}
    novel_counter = scheme_max_locus_number
    for cluster_id in sorted(clusters, key=canonical_key):
        members = clusters[cluster_id]
        real_keys = [key for key in members if key not in anchor_loci]
        if not real_keys:
            continue
        anchored = sorted(
            (anchor_loci[key] for key in members if key in anchor_loci),
            key=locus_sort_key,
        )
        if anchored:
            locus_id = anchored[0]
        else:
            if freeze_loci:
                continue
            novel_counter += 1
            locus_id = f"locus_{novel_counter}"
        for gene_key in real_keys:
            final[gene_key] = locus_id
    return final


def override_locus_for_exact_alleles(
    genes: list[PredictedGene],
    assignments: dict[str, str],
    scheme_hash_to_allele: dict[str, str],
    locus_alleles: dict[str, dict[str, str]],
    *,
    seq_hash_cache: dict[str, str] | None = None,
) -> None:
    """Pin exact scheme-allele matches to their allele's own locus."""
    if not scheme_hash_to_allele:
        return
    for gene in genes:
        allele_id = scheme_hash_to_allele.get(
            compute_sequence_hash(gene.sequence, cache=seq_hash_cache)
        )
        if allele_id is None:
            continue
        locus_id = allele_id.rsplit("_", 1)[0]
        if locus_id in locus_alleles:
            assignments[gene.key] = locus_id


def cluster_with_scheme_anchors(
    all_genes: list[PredictedGene],
    *,
    cluster_fn: Callable[[list[PredictedGene]], dict[str, str]],
    locus_representatives: dict[str, str],
    scheme_hash_to_allele: dict[str, str],
    locus_alleles: dict[str, dict[str, str]],
    scheme_max_locus_number: int,
    freeze_loci: bool = False,
    seq_hash_cache: dict[str, str] | None = None,
) -> tuple[dict[str, str], set[str]]:
    """Run Stage-0 exact scheme shortcut, anchored clustering, and exact override."""
    anchor_genes = build_anchor_genes(locus_representatives)
    exact_assignments, unmatched_genes = resolve_exact_scheme_genes(
        all_genes,
        scheme_hash_to_allele,
        locus_alleles,
        seq_hash_cache=seq_hash_cache,
    )
    if unmatched_genes:
        clustered = cluster_fn(unmatched_genes + anchor_genes)
        if anchor_genes or scheme_max_locus_number > 0 or freeze_loci:
            clustered = remap_anchor_clusters(
                clustered,
                {gene.key: gene.gene_id for gene in anchor_genes},
                scheme_max_locus_number,
                freeze_loci=freeze_loci,
            )
        assignments = {**clustered, **exact_assignments}
    else:
        assignments = exact_assignments
    return assignments, {gene.gene_id for gene in anchor_genes}


def group_genes_by_sample_locus(
    sample_ids: list[str],
    genes: list[PredictedGene],
    assignments: dict[str, str],
) -> dict[str, dict[str, list[str]]]:
    """Group predicted gene sequences by ``sample_id -> locus_id -> [seqs]``."""
    sample_loci_seqs: dict[str, dict[str, list[str]]] = {
        sample_id: {} for sample_id in sample_ids
    }
    for gene in genes:
        locus_id = assignments.get(gene.key)
        if locus_id is not None:
            sample_loci_seqs[gene.sample_id].setdefault(locus_id, []).append(
                gene.sequence
            )
    return sample_loci_seqs


def filter_loci_by_min_presence(
    sample_loci_seqs: dict[str, dict[str, list[str]]],
    successful_sample_ids: list[str],
    *,
    min_presence: float,
    has_loaded_scheme: bool,
) -> tuple[bool, set[str] | None]:
    """Filter per-sample locus maps in place by minimum presence ratio."""
    applied = (
        min_presence > 0.0 and len(successful_sample_ids) >= 3 and not has_loaded_scheme
    )
    if not applied:
        return False, None

    n_ok = len(successful_sample_ids)
    presence_counts: dict[str, int] = {}
    for sample_id in successful_sample_ids:
        for locus_id in sample_loci_seqs[sample_id]:
            presence_counts[locus_id] = presence_counts.get(locus_id, 0) + 1
    retained_loci = {
        locus_id
        for locus_id, count in presence_counts.items()
        if (count / n_ok) >= (min_presence - 1e-12)
    }
    for sample_id in successful_sample_ids:
        sample_loci_seqs[sample_id] = {
            locus_id: seqs
            for locus_id, seqs in sample_loci_seqs[sample_id].items()
            if locus_id in retained_loci
        }
    return True, retained_loci


def max_locus_number(locus_alleles: dict[str, dict[str, str]]) -> int:
    """Return highest numeric suffix among loaded/discovered loci."""
    return max((trailing_int(locus_id) for locus_id in locus_alleles), default=0)
