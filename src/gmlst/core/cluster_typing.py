"""Clustered FASTA typing orchestrator (Stage-0 CDS + Stage-1 reps + Stage-2 fallback).

Which Stage-2 a back-end runs in ``fast`` mode:

* ``_LADDER_BACKENDS`` (minimap2, the BWT/FM-index mappers minibwa and
  strobealign, blastn and nucmer) run one mode ladder: ``ultrafast`` reuses
  the Stage-1 hits, ``fast`` aligns the representatives of the unresolved
  loci and resolves the exact allele by hashing the contig slice (including a
  gene split across contigs, whose representative pieces are joined and
  hash-verified against the scheme); ``balanced`` adds selective full-``.tfa``
  rescue on boundary and partial loci (the allele's own pieces).
* every other back-end (KMA) keeps the lossless chunked full-``.tfa`` Stage 2.


Coordinates a clear 3-tier speed/accuracy ladder for cgMLST minimap2 FASTA:
- ``ultrafast``: single-pass Stage 0/1 (exact hash + direct Stage-1 rep reuse,
  no Stage 2, no BLASTN fallback)
- ``fast`` (default): Stage 0/1 + CIGAR Stage-2 on byte-sliced clustered reps
  (+ rep-based BLASTN fallback in Stage 3)
- ``balanced``: Stage 0/1 + Stage-2a clustered reps + Stage-2b selective
  full-``.tfa`` rescue on boundary/partial/missing loci (+ full-``.tfa`` BLASTN
  fallback in Stage 3)
- ``blastn`` / ``mlst`` / ``count_same_copy``: lossless chunked full-``.tfa``
  Stage 2 (:mod:`gmlst.core.chunked_align`)
"""

from __future__ import annotations

import dataclasses
import logging
from collections.abc import Callable
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.calling.allele import call_all_loci, compact_alignment_matches
from gmlst.core.chunked_align import align_targeted_fastas_chunked
from gmlst.core.cluster_index import ClusteredSchemeIndex
from gmlst.core.cluster_stage0 import (
    _CDS_PREFILTER_MIN_LOCI,
)
from gmlst.core.cluster_stage0 import (
    length_to_loci as _length_to_loci,
)
from gmlst.core.cluster_stage0 import (
    make_exact_match as _make_exact_match,
)
from gmlst.core.cluster_stage0 import (
    resolve_cds_exact_matches as _resolve_cds_exact_matches,
)
from gmlst.core.cluster_stage0 import (
    revcomp_iupac as _revcomp,
)
from gmlst.core.cluster_stage1 import (
    load_or_build_rep_offsets as _load_or_build_rep_offsets,
)
from gmlst.core.cluster_stage1 import (
    resolve_stage1_exact_matches,
)
from gmlst.core.cluster_stage1 import (
    write_subset_representatives as _write_subset_representatives,
)
from gmlst.core.types import CGMLST_SCHEME_TYPES
from gmlst.utils import temp_dir

logger = logging.getLogger(__name__)

# Below 16 MiB of clustered representatives (e.g. saureus_2 = 8 MiB), direct
# Stage-1 minimap2 alignment is faster than Pyrodigal CDS prediction in
# ultrafast mode.
_ULTRAFAST_CDS_MIN_REPS_BYTES = 16 * 1024 * 1024

# Maximum boundary loci sent to full-.tfa rescue in balanced Stage-2b so even
# highly divergent or fragmented assemblies stay bounded in time and memory.
_BALANCED_FULL_TFA_MAX_LOCI = 40
_BALANCED_RESCUE_IDENTITY_THRESHOLD = 98.5


def _resolve_stage2_aligner(
    *,
    ctx: Any,
    aligner: Any,
    backend: str,
    count_same_copy: bool,
) -> Any:
    """Return a CIGAR-emitting Stage-2 aligner for cgMLST minimap2, or *aligner*."""
    aligner_emit_cigar = bool(getattr(aligner, "fasta_emit_cigar", True))
    aligner_min_dp = getattr(aligner, "min_dp_score", None)
    core_mod = getattr(ctx, "core", None)
    get_aligner_fn = getattr(core_mod, "get_aligner", None)
    if (
        backend == "minimap2"
        and ctx.scheme_type in CGMLST_SCHEME_TYPES
        and callable(get_aligner_fn)
        and not aligner_emit_cigar
    ):
        stage2_kwargs: dict[str, Any] = {
            "threads": ctx.threads,
            "count_same_copy": count_same_copy,
            "fasta_emit_cigar": True,
            "fasta_speed_profile": "fast",
        }
        if aligner_min_dp is not None:
            stage2_kwargs["min_dp_score"] = aligner_min_dp
        return get_aligner_fn("minimap2", **stage2_kwargs)
    return aligner


# Back-ends that run the cgMLST mode ladder (module docstring).
_LADDER_BACKENDS = frozenset({"minimap2", "minibwa", "strobealign", "blastn", "nucmer"})


def _should_run_stage0_cds(
    *,
    scheme_type: str,
    n_loci: int,
    cgmlst_mode: str,
    reps_fasta: Path,
    backend: str = "minimap2",
) -> bool:
    if scheme_type not in CGMLST_SCHEME_TYPES or n_loci < _CDS_PREFILTER_MIN_LOCI:
        return False
    # Only minimap2's ultrafast preset trades the CDS hash pass for a single
    # alignment of all representatives: the other back-ends align the full
    # representative set more slowly than pyrodigal hashes it, so skipping
    # Stage 0 makes them slower and less exact.
    if cgmlst_mode == "ultrafast" and backend == "minimap2" and reps_fasta.is_file():
        try:
            if reps_fasta.stat().st_size < _ULTRAFAST_CDS_MIN_REPS_BYTES:
                return False
        except OSError:
            pass
    return True


def _reuse_stage1_for_ultrafast(
    *,
    stage1_aln: AlignmentResult,
    stage2_loci: list[str],
    stage1_emitted_cigar: bool,
) -> AlignmentResult:
    """Project Stage-1 hits onto *stage2_loci* for zero-Stage-2 ultrafast mode."""
    target_set = set(stage2_loci)

    def _adjust(match: AlleleMatch) -> AlleleMatch:
        if stage1_emitted_cigar or match.identity < 100.0:
            return match
        # Stage 0+1 already proved no exact allele exists in the hash index;
        # cap non-CIGAR dv-estimated identity below 100% to prevent false exacts.
        capped_id = 99.9
        return dataclasses.replace(
            match,
            identity=capped_id,
            score=capped_id * match.coverage,
        )

    matches = [_adjust(m) for m in stage1_aln.matches if m.locus in target_set]
    fragments = [_adjust(f) for f in stage1_aln.fragments if f.locus in target_set]
    matched_loci = {m.locus for m in matches}
    return AlignmentResult(
        sample_id=stage1_aln.sample_id,
        matches=matches,
        failed_loci=[loc for loc in stage2_loci if loc not in matched_loci],
        backend=stage1_aln.backend,
        runtime_seconds=0.0,
        fragments=fragments,
    )


def _align_stage2_reps(
    *,
    aligner: Any,
    sample_path: Path,
    sample_id: str,
    backend: str,
    reps_fasta: Path,
    offsets: dict[str, tuple[int, int]],
    stage2_loci: list[str],
) -> AlignmentResult | None:
    """Align *stage2_loci* against byte-sliced clustered representatives."""
    if not offsets:
        return None
    with temp_dir("gmlst_cstage2rep_") as s2_tmp:
        s2_idx_dir = s2_tmp / "idx"
        s2_idx_dir.mkdir(parents=True, exist_ok=True)
        s2_fa = s2_idx_dir / "alleles.fasta"
        n_written = _write_subset_representatives(
            reps_fasta, offsets, stage2_loci, s2_fa
        )
        if n_written <= 0:
            return AlignmentResult(
                sample_id=sample_id,
                matches=[],
                failed_loci=list(stage2_loci),
                backend=backend,
                runtime_seconds=0.0,
            )
        return aligner.align(sample_path, s2_idx_dir, stage2_loci, "fasta")


def _select_balanced_rescue_loci(
    *,
    rep_aln: AlignmentResult,
    stage2_loci: list[str],
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    min_join_overlap: int,
) -> list[str]:
    """Select boundary/complex loci needing full-.tfa precision rescue in balanced."""
    calls = call_all_loci(
        rep_aln,
        stage2_loci,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
    )
    scored: list[tuple[tuple[int, float, float], str]] = []
    for loc in stage2_loci:
        call = calls[loc]
        bm = call.best_match
        if call.call_type == "missing":
            scored.append(((0, 0.0, 0.0), loc))
        elif call.call_type == "partial":
            cov = bm.coverage if bm is not None else 0.0
            ident = bm.identity if bm is not None else 0.0
            scored.append(((1, cov, ident), loc))
        elif bm is not None and (
            bm.coverage < 1.0 or bm.identity < _BALANCED_RESCUE_IDENTITY_THRESHOLD
        ):
            scored.append(((2, bm.coverage, bm.identity), loc))
    scored.sort(key=lambda item: item[0])
    return [loc for _, loc in scored[:_BALANCED_FULL_TFA_MAX_LOCI]]


def _merge_selective_rescue(
    base_aln: AlignmentResult,
    rescue_aln: AlignmentResult,
    rescue_loci: list[str],
) -> AlignmentResult:
    """Replace *rescue_loci* hits in *base_aln* with full-.tfa *rescue_aln* hits."""
    rescue_set = set(rescue_loci)
    rescue_aln = compact_alignment_matches(rescue_aln)
    kept_matches = [m for m in base_aln.matches if m.locus not in rescue_set]
    kept_frags = [f for f in base_aln.fragments if f.locus not in rescue_set]
    kept_failed = [loc for loc in base_aln.failed_loci if loc not in rescue_set]
    return AlignmentResult(
        sample_id=base_aln.sample_id,
        matches=[*kept_matches, *rescue_aln.matches],
        failed_loci=[*kept_failed, *rescue_aln.failed_loci],
        backend=base_aln.backend,
        runtime_seconds=base_aln.runtime_seconds + rescue_aln.runtime_seconds,
        fragments=[*kept_frags, *rescue_aln.fragments],
    )


def run_clustered_alignment_phase_impl(
    *,
    ctx: Any,
    sample: Any,
    scheme: Any,
    aligner: Any,
    backend: str,
    sample_source: Path | tuple[Path, Path],
    write_merged_fasta_fn: Callable[[list[Path], Path], None],
    cgmlst_refine_missing_cap: int = 0,
) -> tuple[dict[str, AlleleMatch], AlignmentResult]:
    """Execute Stage-0 CDS hash + Stage-1 clustered reps + tiered Stage-2 fallback."""
    cluster_index: ClusteredSchemeIndex = ctx.cluster_index
    stage1_aligner = ctx.cluster_stage1_aligner or aligner
    cgmlst_mode = str(getattr(ctx, "cgmlst_mode", "fast")).strip().lower()
    count_same_copy = bool(getattr(ctx, "count_same_copy", False))
    uses_ladder = (
        backend in _LADDER_BACKENDS
        and ctx.scheme_type in CGMLST_SCHEME_TYPES
        and not count_same_copy
    )
    reps_fasta = cluster_index.index_dir / "alleles.fasta"
    extra_exact_matches: list[AlleleMatch] = []

    # Stage 0: Pyrodigal CDS exact-hash fast path (~85-97% of large cgMLST loci)
    cds_exact_matches: dict[str, AlleleMatch] = {}
    if _should_run_stage0_cds(
        scheme_type=ctx.scheme_type,
        n_loci=len(scheme.loci),
        cgmlst_mode=cgmlst_mode,
        reps_fasta=reps_fasta,
        backend=backend,
    ):
        cds_exact_matches = _resolve_cds_exact_matches(
            ctx=ctx,
            sample_path=sample.path,
            cluster_index=cluster_index,
            loci=scheme.loci,
            backend=backend,
            extra_matches_out=extra_exact_matches,
        )

    remaining_loci = [loc for loc in scheme.loci if loc not in cds_exact_matches]
    if not remaining_loci:
        logger.info(
            "Clustered Stage 0 (CDS exact hash) resolved %d/%d loci for %s",
            len(cds_exact_matches),
            len(scheme.loci),
            sample.path.name,
        )
        return (
            cds_exact_matches,
            AlignmentResult(
                sample_id=sample.sample_id,
                matches=extra_exact_matches,
                failed_loci=[],
                backend=backend,
                runtime_seconds=0.0,
            ),
        )

    # Stage 1: align clustered reps (subset-sliced when Stage 0 resolved >=50%)
    rep_offsets: dict[str, tuple[int, int]] | None = None
    use_subset_reps = (
        bool(cds_exact_matches)
        and len(remaining_loci) * 2 <= len(scheme.loci)
        and reps_fasta.is_file()
    )
    stage1_emitted_cigar = bool(getattr(stage1_aligner, "fasta_emit_cigar", False))
    stage1_aln: AlignmentResult | None = None
    if use_subset_reps:
        rep_offsets = _load_or_build_rep_offsets(
            reps_fasta,
            known_loci=cluster_index.locus_lengths,
        )
        if rep_offsets:
            with temp_dir("gmlst_cstage1_") as s1_tmp:
                s1_idx_dir = s1_tmp / "idx"
                s1_idx_dir.mkdir(parents=True, exist_ok=True)
                s1_fa = s1_idx_dir / "alleles.fasta"
                n_written = _write_subset_representatives(
                    reps_fasta, rep_offsets, remaining_loci, s1_fa
                )
                if n_written > 0:
                    s1_index_path = (
                        s1_idx_dir
                        if backend in {"minimap2", "nucmer", "kma"}
                        else (s1_idx_dir / "alleles")
                    )
                    stage1_aln = stage1_aligner.align(
                        sample.path,
                        s1_index_path,
                        remaining_loci,
                        "fasta",
                    )

    if stage1_aln is None:
        stage1_index_path = (
            cluster_index.index_dir
            if backend in {"minimap2", "nucmer", "kma"}
            else (cluster_index.index_dir / "alleles")
        )
        stage1_aln = stage1_aligner.align(
            sample.path,
            stage1_index_path,
            remaining_loci,
            "fasta",
        )
    # Aligner.align always returns AlignmentResult; stage1_aligner is Any so
    # pyright cannot narrow stage1_aln from AlignmentResult | None on its own.
    assert stage1_aln is not None

    sample_contigs: dict[str, str] = {}
    stage1_exact, stage2_loci = resolve_stage1_exact_matches(
        stage1_aln=stage1_aln,
        cluster_index=cluster_index,
        sample_path=sample.path,
        loci=remaining_loci,
        backend=backend,
        scheme_type=ctx.scheme_type,
        cgmlst_refine_missing_cap=cgmlst_refine_missing_cap,
        extra_matches_out=extra_exact_matches,
        count_same_copy=count_same_copy,
        sample_contigs=sample_contigs,
    )
    exact_matches = {**cds_exact_matches, **stage1_exact}

    if not stage2_loci:
        logger.info(
            "Clustered Stage 0/1 resolved %d/%d exact loci (%d CDS, %d Stage 1) "
            "for %s (Stage 2 skipped)",
            len(exact_matches),
            len(scheme.loci),
            len(cds_exact_matches),
            len(stage1_exact),
            sample.path.name,
        )
        return (
            exact_matches,
            AlignmentResult(
                sample_id=sample.sample_id,
                matches=extra_exact_matches,
                failed_loci=[],
                backend=backend,
                runtime_seconds=stage1_aln.runtime_seconds,
            ),
        )

    # Tier 1 — ultrafast: single-pass Stage-1 reuse (zero Stage-2 minimap2 call)
    if uses_ladder and cgmlst_mode == "ultrafast":
        stage2_aln = _reuse_stage1_for_ultrafast(
            stage1_aln=stage1_aln,
            stage2_loci=stage2_loci,
            stage1_emitted_cigar=stage1_emitted_cigar,
        )
        logger.info(
            "Clustered Stage 0/1 resolved %d exact loci (%d CDS, %d Stage 1); "
            "ultrafast reused Stage 1 for %d loci on %s",
            len(exact_matches),
            len(cds_exact_matches),
            len(stage1_exact),
            len(stage2_loci),
            sample.path.name,
        )
        return (
            exact_matches,
            AlignmentResult(
                sample_id=stage2_aln.sample_id,
                matches=[*extra_exact_matches, *stage2_aln.matches],
                failed_loci=stage2_aln.failed_loci,
                backend=stage2_aln.backend,
                runtime_seconds=stage1_aln.runtime_seconds,
                fragments=stage2_aln.fragments,
            ),
        )

    # Tier 2 & 3 — fast (reps only) / balanced (reps + selective full-.tfa rescue)
    stage2_aligner = _resolve_stage2_aligner(
        ctx=ctx,
        aligner=aligner,
        backend=backend,
        count_same_copy=count_same_copy,
    )

    stage2_mode_label = "full-tfa"
    stage2_input_count = len(stage2_loci)
    stage2_promoted = 0
    stage2_aln: AlignmentResult | None = None
    if (uses_ladder and cgmlst_mode in {"fast", "balanced"}) and reps_fasta.is_file():
        if rep_offsets is None:
            rep_offsets = _load_or_build_rep_offsets(
                reps_fasta,
                known_loci=cluster_index.locus_lengths,
            )
        stage2_aln = _align_stage2_reps(
            aligner=stage2_aligner,
            sample_path=sample.path,
            sample_id=sample.sample_id,
            backend=backend,
            reps_fasta=reps_fasta,
            offsets=rep_offsets,
            stage2_loci=stage2_loci,
        )
        if stage2_aln is not None:
            stage2_mode_label = "reps"
            stage2_exact, _ = resolve_stage1_exact_matches(
                stage1_aln=stage2_aln,
                cluster_index=cluster_index,
                sample_path=sample.path,
                loci=stage2_loci,
                backend=backend,
                scheme_type=ctx.scheme_type,
                extra_matches_out=extra_exact_matches,
                count_same_copy=count_same_copy,
                sample_contigs=sample_contigs,
            )
            if stage2_exact:
                stage2_promoted = len(stage2_exact)
                exact_matches.update(stage2_exact)
                promoted_set = set(stage2_exact)
                stage2_aln = AlignmentResult(
                    sample_id=stage2_aln.sample_id,
                    matches=[
                        m for m in stage2_aln.matches if m.locus not in promoted_set
                    ],
                    failed_loci=[
                        loc for loc in stage2_aln.failed_loci if loc not in promoted_set
                    ],
                    backend=stage2_aln.backend,
                    runtime_seconds=stage2_aln.runtime_seconds,
                    fragments=[
                        f for f in stage2_aln.fragments if f.locus not in promoted_set
                    ],
                )
                stage2_loci = [loc for loc in stage2_loci if loc not in promoted_set]
            if cgmlst_mode == "balanced" and stage2_loci:
                rescue_loci = _select_balanced_rescue_loci(
                    rep_aln=stage2_aln,
                    stage2_loci=stage2_loci,
                    min_identity=float(getattr(ctx, "min_identity", 95.0)),
                    min_coverage=float(getattr(ctx, "min_coverage", 0.95)),
                    min_depth=float(getattr(ctx, "min_depth", 10.0)),
                    min_join_overlap=int(getattr(ctx, "min_join_overlap", 10)),
                )
                rescue_pairs = [
                    (loc, scheme.allele_files[loc])
                    for loc in rescue_loci
                    if loc in scheme.allele_files
                ]
                if rescue_pairs:
                    rescue_aln, _ = align_targeted_fastas_chunked(
                        aligner=stage2_aligner,
                        backend=backend,
                        sample_source=sample_source,
                        sample_id=sample.sample_id,
                        sample_input_type="fasta",
                        loci=[loc for loc, _ in rescue_pairs],
                        targeted_fastas=[path for _, path in rescue_pairs],
                        locus_fastas=rescue_pairs,
                        temp_prefix="gmlst_cstage2_bal_",
                        write_merged_fasta_fn=write_merged_fasta_fn,
                        merge_fasta_for_fasta=True,
                        force_build_index=False,
                    )
                    stage2_aln = _merge_selective_rescue(
                        stage2_aln, rescue_aln, [loc for loc, _ in rescue_pairs]
                    )
                    stage2_mode_label = f"{stage2_mode_label}+tfa({len(rescue_pairs)})"
    if stage2_aln is None:
        stage2_pairs = [
            (loc, scheme.allele_files[loc])
            for loc in stage2_loci
            if loc in scheme.allele_files
        ]
        if not stage2_pairs:
            return (
                exact_matches,
                AlignmentResult(
                    sample_id=sample.sample_id,
                    matches=extra_exact_matches,
                    failed_loci=stage2_loci,
                    backend=backend,
                    runtime_seconds=stage1_aln.runtime_seconds,
                ),
            )
        stage2_aln, _ = align_targeted_fastas_chunked(
            aligner=stage2_aligner,
            backend=backend,
            sample_source=sample_source,
            sample_id=sample.sample_id,
            sample_input_type="fasta",
            loci=[loc for loc, _ in stage2_pairs],
            targeted_fastas=[path for _, path in stage2_pairs],
            locus_fastas=stage2_pairs,
            temp_prefix="gmlst_cstage2_",
            write_merged_fasta_fn=write_merged_fasta_fn,
            merge_fasta_for_fasta=True,
            force_build_index=False,
        )

    logger.info(
        "Clustered Stage 0/1/2 resolved %d exact loci "
        "(%d CDS, %d Stage 1, %d Stage 2); "
        "Stage 2 (%s) aligned %d loci for %s",
        len(exact_matches),
        len(cds_exact_matches),
        len(stage1_exact),
        stage2_promoted,
        stage2_mode_label,
        stage2_input_count,
        sample.path.name,
    )
    return (
        exact_matches,
        AlignmentResult(
            sample_id=stage2_aln.sample_id,
            matches=[*extra_exact_matches, *stage2_aln.matches],
            failed_loci=stage2_aln.failed_loci,
            backend=stage2_aln.backend,
            runtime_seconds=stage1_aln.runtime_seconds + stage2_aln.runtime_seconds,
            fragments=stage2_aln.fragments,
        ),
    )


__all__ = [
    "_length_to_loci",
    "_load_or_build_rep_offsets",
    "_make_exact_match",
    "_resolve_cds_exact_matches",
    "_revcomp",
    "_write_subset_representatives",
    "resolve_stage1_exact_matches",
    "run_clustered_alignment_phase_impl",
]
