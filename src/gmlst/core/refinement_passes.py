"""Individual post-alignment refinement passes (hash, KMA, BSR, ultrafast, fallback)."""

from __future__ import annotations

import os
from collections.abc import Callable
from logging import Logger
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult
from gmlst.calling.allele import LocusCall
from gmlst.core.types import CgmlstModeOverrides
from gmlst.core_config import candidate_max_alleles_per_locus
from gmlst.database.cache import DatabaseCache
from gmlst.readers.sample import SampleInput

# Only KMA -mem_mode strict confirmation extends to wgMLST (matching
# pipeline_setup.py where kma_fastq_mem_mode already includes wgMLST).
_KMA_MEM_CONFIRM_SCHEME_TYPES = frozenset({"cgmlst", "wgmlst"})
_VALID_FALLBACK_BACKENDS = frozenset({"none", "blastn", "kma", "nucmer"})


def _resolve_env_int_override(
    env_var: str,
    mode_value: int | None,
    env_fn: Callable[[], int],
) -> int:
    """Resolve an int setting where an explicitly set valid env var wins.

    Precedence: explicit valid env var (including ``"0"``) > *mode_value*
    preset > default returned by *env_fn*.
    """
    raw = os.getenv(env_var)
    if raw is not None and raw.strip():
        try:
            int(raw.strip())
        except ValueError:
            # Invoke env_fn so its standard warning is emitted, then preserve
            # the mode preset when available.
            fallback_default = env_fn()
            return mode_value if mode_value is not None else fallback_default
        return env_fn()
    if mode_value is not None:
        return mode_value
    return env_fn()


def _resolve_env_backend_override(
    env_var: str,
    mode_value: str | None,
    env_fn: Callable[[], str],
) -> str:
    """Resolve a fallback-backend setting where an explicit valid env var wins.

    Precedence: explicit valid env var (including ``"none"``) > *mode_value*
    preset > default returned by *env_fn*.
    """
    raw = os.getenv(env_var)
    if raw is not None and raw.strip():
        if raw.strip().lower() in _VALID_FALLBACK_BACKENDS:
            return env_fn()
        fallback_default = env_fn()
        return mode_value if mode_value is not None else fallback_default
    if mode_value is not None:
        return mode_value
    return env_fn()


def refine_minimap2_hash_prefilter(
    *,
    locus_calls: dict[str, LocusCall],
    aln: AlignmentResult,
    aligner: Any,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    mode_overrides: CgmlstModeOverrides,
    use_minimap2_hash_prefilter: bool,
    backend: str,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    align_targeted_loci_fn: Callable[..., tuple[AlignmentResult, float]],
    recompute_all_loci_with_additional_alignment_fn: Callable[
        ..., dict[str, LocusCall]
    ],
    select_candidate_locus_fastas_fn: Callable[[dict[str, Path], set[str]], list[Path]],
    minimap2_hash_refine_max_loci_fn: Callable[[], int],
    logger: Logger,
    min_join_overlap: int = 10,
) -> dict[str, LocusCall]:
    if (
        use_minimap2_hash_prefilter
        and backend == "minimap2"
        and sample.input_type == "fasta"
    ):
        unresolved_loci = [
            locus for locus, call in locus_calls.items() if call.call_type == "missing"
        ]
        refine_limit = _resolve_env_int_override(
            "GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI",
            mode_overrides.minimap2_hash_refine_max_loci,
            minimap2_hash_refine_max_loci_fn,
        )
        if (
            refine_limit > 0
            and unresolved_loci
            and len(unresolved_loci) <= refine_limit
        ):
            refine_fastas = select_candidate_locus_fastas_fn(
                scheme.allele_files,
                set(unresolved_loci),
            )
            refine_aln, refine_elapsed = align_targeted_loci_fn(
                aligner=aligner,
                sample_source=sample_source,
                sample_id=aln.sample_id,
                sample_input_type=sample.input_type,
                loci=unresolved_loci,
                targeted_fastas=refine_fastas,
                temp_prefix="gmlst_refine_",
            )
            logger.info(
                "Refinement alignment completed in %.3fs for %s (%d loci)",
                refine_elapsed,
                sample.path.name,
                len(unresolved_loci),
            )
            locus_calls = recompute_all_loci_with_additional_alignment_fn(
                base_alignment=aln,
                additional_alignment=refine_aln,
                all_loci=scheme.loci,
                min_identity=min_identity,
                min_coverage=min_coverage,
                min_depth=effective_min_depth,
                min_join_overlap=min_join_overlap,
            )
    return locus_calls


def refine_kma_fastq_mem_strict(
    *,
    locus_calls: dict[str, LocusCall],
    scheme_type: str,
    backend: str,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    kma_fastq_mem_mode: bool,
    threads: int,
    count_same_copy: bool,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    kma_fastq_mem_confirm_max_loci_fn: Callable[[], int],
    call_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    confirm_loci_with_tuned_aligner_fn: Callable[..., None],
    logger: Logger,
    min_join_overlap: int = 10,
) -> None:
    if (
        scheme_type in _KMA_MEM_CONFIRM_SCHEME_TYPES
        and backend == "kma"
        and sample.input_type == "fastq"
        and kma_fastq_mem_mode
    ):
        confirm_max_loci = kma_fastq_mem_confirm_max_loci_fn()
        if confirm_max_loci > 0:
            # Prioritize multi-hit and lowest-confidence closest calls (e.g.
            # depth-penalized near-exact hits in KMA mem_mode) rather than
            # lowest-identity divergent alleles, so strict confirmation spends
            # its budget where exact alleles are most recoverable.
            confirm_loci = sorted(
                (
                    locus
                    for locus, call in locus_calls.items()
                    if call.call_type == "closest"
                ),
                key=lambda locus: (
                    0 if locus_calls[locus].multiple_hits else 1,
                    locus_calls[locus].confidence,
                    locus,
                ),
            )[:confirm_max_loci]
            if confirm_loci:
                logger.info(
                    "KMA FASTQ mem_mode strict confirmation selecting %d loci for %s",
                    len(confirm_loci),
                    sample.path.name,
                )
                confirm_loci_with_tuned_aligner_fn(
                    base_calls=locus_calls,
                    backend="kma",
                    aligner_kwargs={
                        "threads": threads,
                        "count_same_copy": count_same_copy,
                        "fastq_mem_mode": False,
                    },
                    sample=sample,
                    sample_source=sample_source,
                    candidate_loci=confirm_loci,
                    allele_files=scheme.allele_files,
                    temp_prefix="gmlst_kma_fastq_confirm_",
                    log_template=(
                        "KMA FASTQ mem_mode strict confirmation completed "
                        "in %.3fs for %s (%d loci)"
                    ),
                    min_identity=min_identity,
                    min_coverage=min_coverage,
                    min_depth=effective_min_depth,
                    min_join_overlap=min_join_overlap,
                )


def refine_bsr_minimap2_confirmation(
    *,
    locus_calls: dict[str, LocusCall],
    scheme_type: str,
    backend: str,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    mode_overrides: CgmlstModeOverrides,
    minimap2_representative_main_alignment: bool,
    threads: int,
    count_same_copy: bool,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    minimap2_bsr_confirm_max_loci_fn: Callable[[], int],
    low_confidence_loci_fn: Callable[[dict[str, LocusCall]], set[str]],
    ultrafast_confirmation_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    call_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    confirm_loci_with_tuned_aligner_fn: Callable[..., None],
    logger: Logger,
    min_join_overlap: int = 10,
) -> set[str]:
    bsr_confirm_max_loci = _resolve_env_int_override(
        "GMLST_CGMLST_MINIMAP2_BSR_CONFIRM_MAX_LOCI",
        mode_overrides.minimap2_bsr_confirm_max_loci,
        minimap2_bsr_confirm_max_loci_fn,
    )
    confirmed_loci: set[str] = set()
    if (
        scheme_type == "cgmlst"
        and backend == "minimap2"
        and sample.input_type == "fasta"
        and bsr_confirm_max_loci > 0
    ):
        low_conf_loci = low_confidence_loci_fn(locus_calls)
        if low_conf_loci:
            if minimap2_representative_main_alignment:
                confirm_loci = sorted(
                    low_conf_loci,
                    key=lambda locus: ultrafast_confirmation_rank_fn(
                        locus_calls[locus]
                    ),
                )[:bsr_confirm_max_loci]
            else:
                confirm_loci = sorted(
                    low_conf_loci,
                    key=lambda locus: call_rank_fn(locus_calls[locus]),
                )[:bsr_confirm_max_loci]
            if len(confirm_loci) < len(low_conf_loci):
                logger.info(
                    "BSR-like minimap2 confirmation selecting %d/%d "
                    "low-confidence loci for %s",
                    len(confirm_loci),
                    len(low_conf_loci),
                    sample.path.name,
                )
            confirm_loci_with_tuned_aligner_fn(
                base_calls=locus_calls,
                backend="minimap2",
                aligner_kwargs={
                    "threads": threads,
                    "count_same_copy": count_same_copy,
                    "fasta_emit_cigar": True,
                    "fasta_speed_profile": "fast",
                },
                sample=sample,
                sample_source=sample_source,
                candidate_loci=sorted(confirm_loci),
                allele_files=scheme.allele_files,
                temp_prefix="gmlst_bsr_confirm_",
                log_template=(
                    "BSR-like minimap2 confirmation completed in %.3fs for %s (%d loci)"
                ),
                min_identity=min_identity,
                min_coverage=min_coverage,
                min_depth=effective_min_depth,
                min_join_overlap=min_join_overlap,
            )
            confirmed_loci = set(confirm_loci)
        else:
            logger.info(
                "Skipping BSR-like minimap2 confirmation for %s: "
                "no low-confidence loci",
                sample.path.name,
            )
    return confirmed_loci


def refine_ultrafast_second_pass(
    *,
    locus_calls: dict[str, LocusCall],
    scheme_type: str,
    backend: str,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    minimap2_representative_main_alignment: bool,
    ultrafast_second_pass_max_loci: int | None,
    threads: int,
    count_same_copy: bool,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    adaptive_ultrafast_second_pass_budget_fn: Callable[[dict[str, LocusCall]], int],
    ultrafast_second_pass_rank_fn: Callable[[LocusCall], tuple[Any, ...]],
    confirm_loci_with_tuned_aligner_fn: Callable[..., None],
    logger: Logger,
    min_join_overlap: int = 10,
    already_confirmed_loci: set[str] | frozenset[str] | None = None,
) -> None:
    if (
        scheme_type == "cgmlst"
        and backend == "minimap2"
        and sample.input_type == "fasta"
        and minimap2_representative_main_alignment
        and ultrafast_second_pass_max_loci != 0
    ):
        excluded = already_confirmed_loci or frozenset()
        eligible_calls = {
            locus: call for locus, call in locus_calls.items() if locus not in excluded
        }
        second_pass_budget = ultrafast_second_pass_max_loci
        if second_pass_budget is None:
            second_pass_budget = adaptive_ultrafast_second_pass_budget_fn(
                eligible_calls
            )
        second_pass_loci = sorted(
            (
                locus
                for locus, call in eligible_calls.items()
                if call.call_type in {"partial", "closest"}
            ),
            key=lambda locus: ultrafast_second_pass_rank_fn(locus_calls[locus]),
        )[:second_pass_budget]
        if second_pass_loci:
            logger.info(
                "Ultrafast second-pass selecting %d loci (budget=%d) for %s",
                len(second_pass_loci),
                second_pass_budget,
                sample.path.name,
            )
            confirm_loci_with_tuned_aligner_fn(
                base_calls=locus_calls,
                backend="minimap2",
                aligner_kwargs={
                    "threads": threads,
                    "count_same_copy": count_same_copy,
                    "fasta_emit_cigar": True,
                    "fasta_speed_profile": "default",
                },
                sample=sample,
                sample_source=sample_source,
                candidate_loci=second_pass_loci,
                allele_files=scheme.allele_files,
                temp_prefix="gmlst_ultra_second_pass_",
                log_template=(
                    "Ultrafast second-pass minimap2 confirmation completed "
                    "in %.3fs for %s (%d loci)"
                ),
                min_identity=min_identity,
                min_coverage=min_coverage,
                min_depth=effective_min_depth,
                min_join_overlap=min_join_overlap,
            )


def _align_blastn_clustered_reps(
    *,
    fallback_aligner: Any,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    loci: list[str],
    cluster_index: Any,
    count_same_copy: bool,
) -> tuple[AlignmentResult, float] | None:
    """Align *loci* via BLASTN on clustered reps with exact-hash promotion."""
    import time

    from gmlst.aligners.base import AlleleMatch
    from gmlst.core.cluster_stage1 import (
        load_or_build_rep_offsets,
        resolve_stage1_exact_matches,
        write_subset_representatives,
    )
    from gmlst.utils import temp_dir

    reps_fasta = cluster_index.index_dir / "alleles.fasta"
    if not reps_fasta.is_file():
        return None
    offsets = load_or_build_rep_offsets(
        reps_fasta, known_loci=getattr(cluster_index, "locus_lengths", None)
    )
    if not offsets:
        return None

    started = time.perf_counter()
    with temp_dir("gmlst_fallback_blastn_reps_") as tmp:
        rep_fa = tmp / "reps.fasta"
        if write_subset_representatives(reps_fasta, offsets, loci, rep_fa) <= 0:
            return None
        idx_dir = tmp / "idx"
        idx_dir.mkdir(parents=True, exist_ok=True)
        index_path = fallback_aligner.index([rep_fa], idx_dir)
        aln = fallback_aligner.align(sample_source, index_path, loci, sample.input_type)

    extra_exact: list[AlleleMatch] = []
    exact_map, _ = resolve_stage1_exact_matches(
        stage1_aln=aln,
        cluster_index=cluster_index,
        sample_path=sample.path,
        loci=loci,
        backend="blastn",
        scheme_type="cgmlst",
        extra_matches_out=extra_exact,
        count_same_copy=count_same_copy,
    )
    if exact_map or extra_exact:
        aln = AlignmentResult(
            sample_id=aln.sample_id,
            matches=[*exact_map.values(), *extra_exact, *aln.matches],
            failed_loci=[loc for loc in aln.failed_loci if loc not in exact_map],
            backend=aln.backend,
            runtime_seconds=aln.runtime_seconds,
            fragments=aln.fragments,
        )
    return aln, time.perf_counter() - started


def refine_evidence_fallback(
    *,
    locus_calls: dict[str, LocusCall],
    scheme_type: str,
    backend: str,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    mode_overrides: CgmlstModeOverrides,
    threads: int,
    count_same_copy: bool,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    cache: DatabaseCache,
    scheme_name: str,
    provider: str,
    allele_fastas: list[Path],
    force_reindex: bool,
    cgmlst_evidence_fallback_backend_fn: Callable[[], str],
    cgmlst_evidence_fallback_max_loci_fn: Callable[[], int],
    low_confidence_loci_fn: Callable[[dict[str, LocusCall]], set[str]],
    get_aligner_fn: Callable[..., Any],
    align_evidence_fallback_loci_fn: Callable[
        ..., tuple[AlignmentResult, float] | None
    ],
    merge_calls_from_alignment_fn: Callable[..., None],
    logger: Logger,
    min_join_overlap: int = 10,
    use_cluster_index: bool = False,
    cluster_index: object | None = None,
    cgmlst_mode: str = "fast",
) -> None:
    fallback_backend = _resolve_env_backend_override(
        "GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND",
        mode_overrides.evidence_fallback_backend,
        cgmlst_evidence_fallback_backend_fn,
    )
    if (
        scheme_type == "cgmlst"
        and backend == "minimap2"
        and fallback_backend != "none"
        and fallback_backend != backend
    ):
        low_conf_loci: set[str] | list[str] = low_confidence_loci_fn(locus_calls)
        if use_cluster_index:
            # Stage 2 already ran CIGAR minimap2 on unresolved loci;
            # only rescue genuinely missing/partial loci with BLASTN fallback.
            low_conf_loci = [
                loc
                for loc in low_conf_loci
                if locus_calls[loc].call_type in {"missing", "partial"}
            ]
        max_loci = _resolve_env_int_override(
            "GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI",
            mode_overrides.evidence_fallback_max_loci,
            cgmlst_evidence_fallback_max_loci_fn,
        )
        if low_conf_loci and (max_loci <= 0 or len(low_conf_loci) <= max_loci):
            fallback_aligner = get_aligner_fn(
                fallback_backend,
                threads=threads,
                count_same_copy=count_same_copy,
            )
            if fallback_aligner.supports_fastq or sample.input_type == "fasta":
                fallback_aligner.check_dependencies()
                sorted_loci = sorted(low_conf_loci)
                fallback_result = None
                if (
                    use_cluster_index
                    and cluster_index is not None
                    and cgmlst_mode == "fast"
                    and fallback_backend == "blastn"
                    and sample.input_type == "fasta"
                    and not count_same_copy
                ):
                    fallback_result = _align_blastn_clustered_reps(
                        fallback_aligner=fallback_aligner,
                        sample=sample,
                        sample_source=sample_source,
                        loci=sorted_loci,
                        cluster_index=cluster_index,
                        count_same_copy=count_same_copy,
                    )
                if fallback_result is None:
                    fallback_result = align_evidence_fallback_loci_fn(
                        fallback_aligner=fallback_aligner,
                        fallback_backend=fallback_backend,
                        sample=sample,
                        sample_source=sample_source,
                        loci=sorted_loci,
                        scheme_allele_files=scheme.allele_files,
                        cache=cache,
                        scheme_name=scheme_name,
                        provider=provider,
                        allele_fastas=allele_fastas,
                        force_reindex=force_reindex,
                    )
                if fallback_result is not None:
                    fallback_aln, fallback_elapsed = fallback_result
                    logger.info(
                        "Evidence fallback alignment (%s) completed in %.3fs "
                        "for %s (%d loci)",
                        fallback_backend,
                        fallback_elapsed,
                        sample.path.name,
                        len(low_conf_loci),
                    )
                    merge_calls_from_alignment_fn(
                        base_calls=locus_calls,
                        alignment=fallback_aln,
                        loci=sorted_loci,
                        min_identity=min_identity,
                        min_coverage=min_coverage,
                        min_depth=effective_min_depth,
                        min_join_overlap=min_join_overlap,
                    )


def refine_capped_non_exact_loci(
    *,
    locus_calls: dict[str, LocusCall],
    aln: AlignmentResult,
    aligner: Any,
    sample: SampleInput,
    sample_source: Path | tuple[Path, Path],
    scheme: Any,
    backend: str,
    min_identity: float,
    min_coverage: float,
    effective_min_depth: float,
    align_targeted_loci_fn: Callable[..., tuple[AlignmentResult, float]],
    merge_calls_from_alignment_fn: Callable[..., None],
    select_candidate_locus_fastas_fn: Callable[[dict[str, Path], set[str]], list[Path]],
    logger: Logger,
    min_join_overlap: int = 10,
    confirm_loci_with_tuned_aligner_fn: Callable[..., None] | None = None,
    threads: int | None = None,
    count_same_copy: bool | None = None,
) -> None:
    """Re-align non-exact loci with FULL alleles when candidate cap is enabled."""
    candidate_max = candidate_max_alleles_per_locus()
    if candidate_max <= 0 or backend != "minimap2" or sample.input_type != "fasta":
        return

    non_exact_loci = sorted(
        locus
        for locus, call in locus_calls.items()
        if call.call_type in ("closest", "partial", "novel")
    )
    if not non_exact_loci:
        return

    if not getattr(aligner, "fasta_emit_cigar", True):
        effective_threads = (
            threads if threads is not None else int(getattr(aligner, "threads", 1))
        )
        effective_count_same_copy = (
            count_same_copy
            if count_same_copy is not None
            else bool(getattr(aligner, "count_same_copy", False))
        )
        if confirm_loci_with_tuned_aligner_fn is not None:
            confirm_loci_with_tuned_aligner_fn(
                base_calls=locus_calls,
                backend="minimap2",
                aligner_kwargs={
                    "threads": effective_threads,
                    "count_same_copy": effective_count_same_copy,
                    "fasta_emit_cigar": True,
                    "fasta_speed_profile": "fast",
                },
                sample=sample,
                sample_source=sample_source,
                candidate_loci=non_exact_loci,
                allele_files=scheme.allele_files,
                temp_prefix="gmlst_stage2_",
                log_template=(
                    "Stage 2 refinement (full alleles, CIGAR) completed in %.3fs "
                    "for %s (%d non-exact loci)"
                ),
                min_identity=min_identity,
                min_coverage=min_coverage,
                min_depth=effective_min_depth,
                min_join_overlap=min_join_overlap,
            )
            return
        from gmlst.aligners import get_aligner

        aligner = get_aligner(
            "minimap2",
            threads=effective_threads,
            count_same_copy=effective_count_same_copy,
            fasta_emit_cigar=True,
            fasta_speed_profile="fast",
        )

    refine_fastas = select_candidate_locus_fastas_fn(
        scheme.allele_files,
        set(non_exact_loci),
    )
    refine_aln, refine_elapsed = align_targeted_loci_fn(
        aligner=aligner,
        sample_source=sample_source,
        sample_id=aln.sample_id,
        sample_input_type=sample.input_type,
        loci=non_exact_loci,
        targeted_fastas=refine_fastas,
        temp_prefix="gmlst_stage2_",
    )
    logger.info(
        "Stage 2 refinement (full alleles) completed in %.3fs for %s "
        "(%d non-exact loci)",
        refine_elapsed,
        sample.path.name,
        len(non_exact_loci),
    )
    merge_calls_from_alignment_fn(
        base_calls=locus_calls,
        alignment=refine_aln,
        loci=non_exact_loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=effective_min_depth,
        min_join_overlap=min_join_overlap,
    )
