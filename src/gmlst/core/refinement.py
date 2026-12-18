"""Post-alignment refinement orchestrator that rescues low-confidence calls.

Delegates targeted-alignment primitives to :mod:`gmlst.core.refinement_helpers`
and individual refinement stages to :mod:`gmlst.core.refinement_passes`, while
preserving the full internal symbol surface consumed by
:mod:`gmlst.core.adapters_refinement`.
"""

from __future__ import annotations

from collections.abc import Callable
from logging import Logger
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult
from gmlst.calling.allele import LocusCall
from gmlst.core.refinement_helpers import (
    _align_evidence_fallback_loci_impl,
    _align_targeted_loci_impl,
    _confirm_loci_with_tuned_aligner_impl,
    _merge_calls_from_alignment_impl,
    _recompute_all_loci_with_additional_alignment_impl,
    _write_merged_fasta_impl,
)
from gmlst.core.refinement_passes import (
    refine_bsr_minimap2_confirmation,
    refine_capped_non_exact_loci,
    refine_evidence_fallback,
    refine_kma_fastq_mem_strict,
    refine_minimap2_hash_prefilter,
    refine_ultrafast_second_pass,
)
from gmlst.core.types import CgmlstModeOverrides
from gmlst.database.cache import DatabaseCache
from gmlst.readers.sample import SampleInput


def _apply_post_alignment_refinements_impl(
    *,
    locus_calls: dict[str, LocusCall],
    aln: AlignmentResult,
    aligner: Any,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    mode_overrides: CgmlstModeOverrides,
    use_minimap2_hash_prefilter: bool,
    scheme_type: str,
    backend: str,
    kma_fastq_mem_mode: bool,
    threads: int,
    count_same_copy: bool,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    minimap2_representative_main_alignment: bool,
    ultrafast_second_pass_max_loci: int | None,
    cache: DatabaseCache,
    scheme_name: str,
    provider: str,
    allele_fastas: list[Path],
    force_reindex: bool,
    align_targeted_loci_fn: Callable[..., tuple[AlignmentResult, float]],
    recompute_all_loci_with_additional_alignment_fn: Callable[
        ..., dict[str, LocusCall]
    ],
    confirm_loci_with_tuned_aligner_fn: Callable[..., None],
    align_evidence_fallback_loci_fn: Callable[
        ..., tuple[AlignmentResult, float] | None
    ],
    merge_calls_from_alignment_fn: Callable[..., None],
    select_candidate_locus_fastas_fn: Callable[[dict[str, Path], set[str]], list[Path]],
    get_aligner_fn: Callable[..., Any],
    low_confidence_loci_fn: Callable[[dict[str, LocusCall]], set[str]],
    call_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    ultrafast_confirmation_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    ultrafast_second_pass_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    adaptive_ultrafast_second_pass_budget_fn: Callable[[dict[str, LocusCall]], int],
    minimap2_hash_refine_max_loci_fn: Callable[[], int],
    kma_fastq_mem_confirm_max_loci_fn: Callable[[], int],
    minimap2_bsr_confirm_max_loci_fn: Callable[[], int],
    cgmlst_evidence_fallback_backend_fn: Callable[[], str],
    cgmlst_evidence_fallback_max_loci_fn: Callable[[], int],
    logger: Logger,
    min_join_overlap: int = 10,
    use_cluster_index: bool = False,
    cluster_index: object | None = None,
    cgmlst_mode: str = "fast",
) -> dict[str, LocusCall]:
    locus_calls = refine_minimap2_hash_prefilter(
        locus_calls=locus_calls,
        aln=aln,
        aligner=aligner,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        mode_overrides=mode_overrides,
        use_minimap2_hash_prefilter=use_minimap2_hash_prefilter,
        backend=backend,
        min_identity=min_identity,
        min_coverage=min_coverage,
        effective_min_depth=effective_min_depth,
        align_targeted_loci_fn=align_targeted_loci_fn,
        recompute_all_loci_with_additional_alignment_fn=(
            recompute_all_loci_with_additional_alignment_fn
        ),
        select_candidate_locus_fastas_fn=select_candidate_locus_fastas_fn,
        minimap2_hash_refine_max_loci_fn=minimap2_hash_refine_max_loci_fn,
        logger=logger,
        min_join_overlap=min_join_overlap,
    )

    refine_kma_fastq_mem_strict(
        locus_calls=locus_calls,
        scheme_type=scheme_type,
        backend=backend,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        kma_fastq_mem_mode=kma_fastq_mem_mode,
        threads=threads,
        count_same_copy=count_same_copy,
        min_identity=min_identity,
        min_coverage=min_coverage,
        effective_min_depth=effective_min_depth,
        kma_fastq_mem_confirm_max_loci_fn=kma_fastq_mem_confirm_max_loci_fn,
        call_rank_fn=call_rank_fn,
        confirm_loci_with_tuned_aligner_fn=confirm_loci_with_tuned_aligner_fn,
        logger=logger,
        min_join_overlap=min_join_overlap,
    )

    bsr_confirmed_loci: set[str] = set()
    if not use_cluster_index:
        bsr_confirmed_loci = refine_bsr_minimap2_confirmation(
            locus_calls=locus_calls,
            scheme_type=scheme_type,
            backend=backend,
            sample=sample,
            sample_source=sample_source,
            scheme=scheme,
            mode_overrides=mode_overrides,
            minimap2_representative_main_alignment=minimap2_representative_main_alignment,
            threads=threads,
            count_same_copy=count_same_copy,
            min_identity=min_identity,
            min_coverage=min_coverage,
            effective_min_depth=effective_min_depth,
            minimap2_bsr_confirm_max_loci_fn=minimap2_bsr_confirm_max_loci_fn,
            low_confidence_loci_fn=low_confidence_loci_fn,
            ultrafast_confirmation_rank_fn=ultrafast_confirmation_rank_fn,
            call_rank_fn=call_rank_fn,
            confirm_loci_with_tuned_aligner_fn=confirm_loci_with_tuned_aligner_fn,
            logger=logger,
            min_join_overlap=min_join_overlap,
        )

    refine_ultrafast_second_pass(
        locus_calls=locus_calls,
        scheme_type=scheme_type,
        backend=backend,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        minimap2_representative_main_alignment=minimap2_representative_main_alignment,
        ultrafast_second_pass_max_loci=ultrafast_second_pass_max_loci,
        threads=threads,
        count_same_copy=count_same_copy,
        min_identity=min_identity,
        min_coverage=min_coverage,
        effective_min_depth=effective_min_depth,
        adaptive_ultrafast_second_pass_budget_fn=(
            adaptive_ultrafast_second_pass_budget_fn
        ),
        ultrafast_second_pass_rank_fn=ultrafast_second_pass_rank_fn,
        confirm_loci_with_tuned_aligner_fn=confirm_loci_with_tuned_aligner_fn,
        logger=logger,
        min_join_overlap=min_join_overlap,
        already_confirmed_loci=bsr_confirmed_loci,
    )

    refine_evidence_fallback(
        locus_calls=locus_calls,
        scheme_type=scheme_type,
        backend=backend,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        mode_overrides=mode_overrides,
        threads=threads,
        count_same_copy=count_same_copy,
        min_identity=min_identity,
        min_coverage=min_coverage,
        effective_min_depth=effective_min_depth,
        cache=cache,
        scheme_name=scheme_name,
        provider=provider,
        allele_fastas=allele_fastas,
        force_reindex=force_reindex,
        cgmlst_evidence_fallback_backend_fn=cgmlst_evidence_fallback_backend_fn,
        cgmlst_evidence_fallback_max_loci_fn=cgmlst_evidence_fallback_max_loci_fn,
        low_confidence_loci_fn=low_confidence_loci_fn,
        get_aligner_fn=get_aligner_fn,
        align_evidence_fallback_loci_fn=align_evidence_fallback_loci_fn,
        merge_calls_from_alignment_fn=merge_calls_from_alignment_fn,
        logger=logger,
        min_join_overlap=min_join_overlap,
        use_cluster_index=use_cluster_index,
        cluster_index=cluster_index,
        cgmlst_mode=cgmlst_mode,
    )

    refine_capped_non_exact_loci(
        locus_calls=locus_calls,
        aln=aln,
        aligner=aligner,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        backend=backend,
        min_identity=min_identity,
        min_coverage=min_coverage,
        effective_min_depth=effective_min_depth,
        align_targeted_loci_fn=align_targeted_loci_fn,
        merge_calls_from_alignment_fn=merge_calls_from_alignment_fn,
        select_candidate_locus_fastas_fn=select_candidate_locus_fastas_fn,
        logger=logger,
        min_join_overlap=min_join_overlap,
        confirm_loci_with_tuned_aligner_fn=confirm_loci_with_tuned_aligner_fn,
        threads=threads,
        count_same_copy=count_same_copy,
    )

    return locus_calls


__all__ = [
    "_align_evidence_fallback_loci_impl",
    "_align_targeted_loci_impl",
    "_apply_post_alignment_refinements_impl",
    "_confirm_loci_with_tuned_aligner_impl",
    "_merge_calls_from_alignment_impl",
    "_recompute_all_loci_with_additional_alignment_impl",
    "_write_merged_fasta_impl",
]
