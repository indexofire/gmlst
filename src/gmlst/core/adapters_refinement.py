"""Refinement adapter layer binding ``refinement.py`` to core collaborators.

Thin wrappers that re-export the dependency-injected refinement
implementations with the core calling/ranking helpers and config lookups
wired in, breaking the import cycle between :mod:`gmlst.core` and
:mod:`gmlst.core.refinement` for post-alignment rescue passes.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

from gmlst import core as _core
from gmlst.aligners.base import AlignmentResult
from gmlst.calling.allele import LocusCall
from gmlst.core.types import CgmlstModeOverrides
from gmlst.database.cache import DatabaseCache
from gmlst.readers.sample import SampleInput

from . import config as _config
from . import prefilter as _prefilter
from . import ranking as _ranking
from . import refinement as _refinement

logger = logging.getLogger(__name__)


def write_merged_fasta_impl(fasta_paths: list[Path], out_path: Path) -> None:
    """Concatenate FASTA files into *out_path* for index-free alignment."""
    _refinement._write_merged_fasta_impl(fasta_paths, out_path)


def align_targeted_loci_impl(
    *,
    aligner: Any,
    sample_source: Path | tuple[Path, Path],
    sample_id: str,
    sample_input_type: str,
    loci: list[str],
    targeted_fastas: list[Path],
    temp_prefix: str,
    merge_fasta_for_fasta: bool = True,
    force_build_index: bool = False,
) -> tuple[AlignmentResult, float]:
    """Align only *targeted_fastas* in a temp dir; return (result, seconds).

    FASTA samples reuse a merged FASTA in place of building a backend
    index unless *force_build_index* is set (used by blastn fallback).
    """
    return _refinement._align_targeted_loci_impl(
        aligner=aligner,
        sample_source=sample_source,
        sample_id=sample_id,
        sample_input_type=sample_input_type,
        loci=loci,
        targeted_fastas=targeted_fastas,
        temp_prefix=temp_prefix,
        write_merged_fasta_fn=write_merged_fasta_impl,
        merge_fasta_for_fasta=merge_fasta_for_fasta,
        force_build_index=force_build_index,
    )


def merge_calls_from_alignment_impl(
    *,
    base_calls: dict[str, LocusCall],
    alignment: AlignmentResult,
    loci: list[str],
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    min_join_overlap: int = 10,
) -> None:
    """Call *loci* from *alignment* and rank-merge into *base_calls* in place."""
    _refinement._merge_calls_from_alignment_impl(
        base_calls=base_calls,
        alignment=alignment,
        loci=loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        call_all_loci_fn=_core.call_all_loci,
        merge_fallback_calls_fn=merge_fallback_calls_impl,
    )


def recompute_all_loci_with_additional_alignment_impl(
    *,
    base_alignment: AlignmentResult,
    additional_alignment: AlignmentResult,
    all_loci: list[str],
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    min_join_overlap: int = 10,
) -> dict[str, LocusCall]:
    """Re-call all loci from the merged base + additional alignments."""
    return _refinement._recompute_all_loci_with_additional_alignment_impl(
        base_alignment=base_alignment,
        additional_alignment=additional_alignment,
        all_loci=all_loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        call_all_loci_fn=_core.call_all_loci,
    )


def confirm_loci_with_tuned_aligner_impl(
    *,
    base_calls: dict[str, LocusCall],
    backend: str,
    aligner_kwargs: dict[str, object],
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    candidate_loci: list[str],
    allele_files: dict[str, Path],
    temp_prefix: str,
    log_template: str,
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    min_join_overlap: int = 10,
) -> None:
    """Re-align *candidate_loci* with a tuned aligner; merge better calls.

    Builds a fresh aligner via ``get_aligner(backend, **aligner_kwargs)``,
    aligns only the candidate loci's allele FASTAs, and rank-merges the
    resulting calls into *base_calls* in place.
    """
    _refinement._confirm_loci_with_tuned_aligner_impl(
        base_calls=base_calls,
        backend=backend,
        aligner_kwargs=aligner_kwargs,
        sample=sample,
        sample_source=sample_source,
        candidate_loci=candidate_loci,
        allele_files=allele_files,
        temp_prefix=temp_prefix,
        log_template=log_template,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        get_aligner_fn=_core.get_aligner,
        align_targeted_loci_fn=_core._align_targeted_loci,
        merge_calls_from_alignment_fn=_core._merge_calls_from_alignment,
        select_candidate_locus_fastas_fn=_prefilter.select_candidate_locus_fastas_impl,
        logger=logger,
    )


def align_evidence_fallback_loci_impl(
    *,
    fallback_aligner: Any,
    fallback_backend: str,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    loci: list[str],
    scheme_allele_files: dict[str, Path],
    cache: DatabaseCache,
    scheme_name: str,
    provider: str,
    allele_fastas: list[Path],
    force_reindex: bool,
) -> tuple[AlignmentResult, float] | None:
    """Align low-confidence loci with a fallback backend for more evidence.

    blastn aligns a targeted temp index; other backends reuse a persistent
    full index from the cache. Returns ``None`` when nothing to align.
    """
    return _refinement._align_evidence_fallback_loci_impl(
        fallback_aligner=fallback_aligner,
        fallback_backend=fallback_backend,
        sample=sample,
        sample_source=sample_source,
        loci=loci,
        scheme_allele_files=scheme_allele_files,
        cache=cache,
        scheme_name=scheme_name,
        provider=provider,
        allele_fastas=allele_fastas,
        force_reindex=force_reindex,
        select_candidate_locus_fastas_fn=_prefilter.select_candidate_locus_fastas_impl,
        align_targeted_loci_fn=_core._align_targeted_loci,
        ensure_full_index_fn=_core._ensure_full_index,
    )


def apply_post_alignment_refinements_impl(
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
    min_join_overlap: int = 10,
    use_cluster_index: bool = False,
    cluster_index: object | None = None,
    cgmlst_mode: str = "fast",
) -> dict[str, LocusCall]:
    """Run all post-alignment refinement passes and return updated calls.

    Chains hash-prefilter rescue, KMA FASTQ strict confirmation, BSR-like
    minimap2 confirmation, ultrafast second pass, evidence fallback, and
    capped non-exact re-alignment, gated by cgMLST mode overrides and
    environment configuration.
    """
    return _refinement._apply_post_alignment_refinements_impl(
        locus_calls=locus_calls,
        aln=aln,
        aligner=aligner,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        mode_overrides=mode_overrides,
        use_minimap2_hash_prefilter=use_minimap2_hash_prefilter,
        scheme_type=scheme_type,
        backend=backend,
        kma_fastq_mem_mode=kma_fastq_mem_mode,
        threads=threads,
        count_same_copy=count_same_copy,
        min_identity=min_identity,
        min_coverage=min_coverage,
        effective_min_depth=effective_min_depth,
        minimap2_representative_main_alignment=minimap2_representative_main_alignment,
        ultrafast_second_pass_max_loci=ultrafast_second_pass_max_loci,
        cache=cache,
        scheme_name=scheme_name,
        provider=provider,
        allele_fastas=allele_fastas,
        force_reindex=force_reindex,
        min_join_overlap=min_join_overlap,
        use_cluster_index=use_cluster_index,
        cluster_index=cluster_index,
        cgmlst_mode=cgmlst_mode,
        align_targeted_loci_fn=_core._align_targeted_loci,
        recompute_all_loci_with_additional_alignment_fn=(
            recompute_all_loci_with_additional_alignment_impl
        ),
        confirm_loci_with_tuned_aligner_fn=confirm_loci_with_tuned_aligner_impl,
        align_evidence_fallback_loci_fn=align_evidence_fallback_loci_impl,
        merge_calls_from_alignment_fn=_core._merge_calls_from_alignment,
        select_candidate_locus_fastas_fn=_prefilter.select_candidate_locus_fastas_impl,
        get_aligner_fn=_core.get_aligner,
        low_confidence_loci_fn=_ranking._low_confidence_loci,
        call_rank_fn=_ranking._call_rank,
        ultrafast_confirmation_rank_fn=_ranking._ultrafast_confirmation_rank,
        ultrafast_second_pass_rank_fn=_ranking._ultrafast_second_pass_rank,
        adaptive_ultrafast_second_pass_budget_fn=(
            _ranking._adaptive_ultrafast_second_pass_budget
        ),
        minimap2_hash_refine_max_loci_fn=_config._minimap2_hash_refine_max_loci,
        kma_fastq_mem_confirm_max_loci_fn=_config._kma_fastq_mem_confirm_max_loci,
        minimap2_bsr_confirm_max_loci_fn=_config._minimap2_bsr_confirm_max_loci,
        cgmlst_evidence_fallback_backend_fn=_config._cgmlst_evidence_fallback_backend,
        cgmlst_evidence_fallback_max_loci_fn=_config._cgmlst_evidence_fallback_max_loci,
        logger=logger,
    )


def _exact_allele_id_set(call: LocusCall) -> set[str]:
    ids = set(call.allele_ids)
    if call.allele_id is not None:
        ids.add(call.allele_id)
    return ids


def merge_fallback_calls_impl(
    base_calls: dict[str, LocusCall],
    fallback_calls: dict[str, LocusCall],
) -> None:
    """Overwrite *base_calls* entries where the fallback call ranks higher.

    Preserves multi-copy exact paralog calls when a fallback/confirmation
    aligner reports only a subset of the same exact allele IDs.
    """
    for locus, fallback_call in fallback_calls.items():
        base_call = base_calls.get(locus)
        if base_call is None:
            base_calls[locus] = fallback_call
            continue
        if (
            base_call.call_type == "exact"
            and fallback_call.call_type == "exact"
            and base_call.multiple_hits
            and _exact_allele_id_set(fallback_call) <= _exact_allele_id_set(base_call)
        ):
            continue
        if _ranking._call_rank(fallback_call) > _ranking._call_rank(base_call):
            base_calls[locus] = fallback_call
