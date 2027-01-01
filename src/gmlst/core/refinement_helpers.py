"""Shared targeted-alignment and call-merging primitives for refinement passes."""

from __future__ import annotations

import time
from collections.abc import Callable
from logging import Logger
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult
from gmlst.calling.allele import LocusCall, compact_alignment_matches
from gmlst.core.chunked_align import align_targeted_fastas_chunked
from gmlst.database.cache import DatabaseCache
from gmlst.fasta_io import merge_fasta_files
from gmlst.readers.sample import SampleInput


def _write_merged_fasta_impl(fasta_paths: list[Path], out_path: Path) -> None:
    """Merge *fasta_paths* atomically into *out_path* with ``.gz``/newline handling."""
    merge_fasta_files(fasta_paths, out_path)


def _align_targeted_loci_impl(
    *,
    aligner: Any,
    sample_source: Path | tuple[Path, Path],
    sample_id: str,
    sample_input_type: str,
    loci: list[str],
    targeted_fastas: list[Path],
    temp_prefix: str,
    write_merged_fasta_fn: Callable[[list[Path], Path], None],
    merge_fasta_for_fasta: bool = True,
    force_build_index: bool = False,
    locus_fastas: list[tuple[str, Path]] | None = None,
) -> tuple[AlignmentResult, float]:
    backend = str(getattr(aligner, "name", "minimap2"))
    if not loci or not targeted_fastas:
        return (
            AlignmentResult(
                sample_id=sample_id,
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=0.0,
            ),
            0.0,
        )

    return align_targeted_fastas_chunked(
        aligner=aligner,
        backend=backend,
        sample_source=sample_source,
        sample_id=sample_id,
        sample_input_type=sample_input_type,
        loci=loci,
        targeted_fastas=targeted_fastas,
        temp_prefix=temp_prefix,
        write_merged_fasta_fn=write_merged_fasta_fn,
        merge_fasta_for_fasta=merge_fasta_for_fasta,
        force_build_index=force_build_index,
        locus_fastas=locus_fastas,
    )


def _merge_calls_from_alignment_impl(
    *,
    base_calls: dict[str, LocusCall],
    alignment: AlignmentResult,
    loci: list[str],
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    call_all_loci_fn,
    merge_fallback_calls_fn,
    min_join_overlap: int = 10,
) -> None:
    extra_calls = call_all_loci_fn(
        alignment,
        loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
    )
    merge_fallback_calls_fn(base_calls, extra_calls)


def _recompute_all_loci_with_additional_alignment_impl(
    *,
    base_alignment: AlignmentResult,
    additional_alignment: AlignmentResult,
    all_loci: list[str],
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    call_all_loci_fn,
    min_join_overlap: int = 10,
) -> dict[str, LocusCall]:
    merged_aln = AlignmentResult(
        sample_id=base_alignment.sample_id,
        matches=[*base_alignment.matches, *additional_alignment.matches],
        failed_loci=[],
        backend=base_alignment.backend,
        runtime_seconds=(
            base_alignment.runtime_seconds + additional_alignment.runtime_seconds
        ),
        fragments=[*base_alignment.fragments, *additional_alignment.fragments],
    )
    return call_all_loci_fn(
        merged_aln,
        all_loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
    )


def _confirm_loci_with_tuned_aligner_impl(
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
    get_aligner_fn,
    align_targeted_loci_fn,
    merge_calls_from_alignment_fn,
    select_candidate_locus_fastas_fn,
    logger: Logger,
    min_join_overlap: int = 10,
) -> None:
    if not candidate_loci:
        return

    targeted_fastas = select_candidate_locus_fastas_fn(
        allele_files,
        set(candidate_loci),
    )
    if not targeted_fastas:
        return

    confirm_aligner = get_aligner_fn(backend, **aligner_kwargs)
    confirm_aligner.check_dependencies()
    confirm_aln, confirm_elapsed = align_targeted_loci_fn(
        aligner=confirm_aligner,
        sample_source=sample_source,
        sample_id=sample.sample_id,
        sample_input_type=sample.input_type,
        loci=candidate_loci,
        targeted_fastas=targeted_fastas,
        temp_prefix=temp_prefix,
    )
    logger.info(
        log_template,
        confirm_elapsed,
        sample.path.name,
        len(candidate_loci),
    )
    merge_calls_from_alignment_fn(
        base_calls=base_calls,
        alignment=confirm_aln,
        loci=candidate_loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
    )


def _align_evidence_fallback_loci_impl(
    *,
    fallback_aligner,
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
    select_candidate_locus_fastas_fn,
    align_targeted_loci_fn,
    ensure_full_index_fn,
) -> tuple[AlignmentResult, float] | None:
    if fallback_backend == "blastn":
        targeted_fastas = select_candidate_locus_fastas_fn(
            scheme_allele_files,
            set(loci),
        )
        if not targeted_fastas:
            return None
        fallback_aln = align_targeted_loci_fn(
            aligner=fallback_aligner,
            sample_source=sample_source,
            sample_id=sample.sample_id,
            sample_input_type=sample.input_type,
            loci=sorted(loci),
            targeted_fastas=targeted_fastas,
            temp_prefix="gmlst_fallback_blastn_",
            force_build_index=True,
        )
        if fallback_aln is None:
            return None
        aln, elapsed = fallback_aln
        return compact_alignment_matches(aln), elapsed

    fallback_index_dir = cache.index_dir(
        scheme_name,
        fallback_backend,
        provider=provider,
    )
    fallback_index_path = ensure_full_index_fn(
        aligner=fallback_aligner,
        backend=fallback_backend,
        scheme_name=scheme_name,
        allele_fastas=allele_fastas,
        index_dir=fallback_index_dir,
        force_reindex=force_reindex,
    )
    fallback_start = time.perf_counter()
    fallback_aln = fallback_aligner.align(
        sample_source,
        fallback_index_path,
        sorted(loci),
        sample.input_type,
    )
    fallback_elapsed = time.perf_counter() - fallback_start
    return fallback_aln, fallback_elapsed
