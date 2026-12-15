"""Clustered FASTA typing orchestrator (Stage-0 CDS + Stage-1 reps + Stage-2 fallback).

Coordinates:
- Stage 0 (:mod:`gmlst.core.cluster_stage0`): Pyrodigal CDS ``xxh3_128`` fast path
- Stage 1 (:mod:`gmlst.core.cluster_stage1`): byte-sliced representative alignment
  and exact genomic-slice verification
- Stage 2 (:mod:`gmlst.core.chunked_align`): byte-budgeted chunked full-``.tfa``
  alignment for remaining novel/partial/multi-copy loci
"""

from __future__ import annotations

import logging
from collections.abc import Callable
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult, AlleleMatch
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
from gmlst.utils import temp_dir

logger = logging.getLogger(__name__)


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
    """Execute Stage-0 CDS hash + Stage-1 clustered reps + Stage-2 lossless fallback."""
    cluster_index: ClusteredSchemeIndex = ctx.cluster_index
    stage1_aligner = ctx.cluster_stage1_aligner or aligner

    # Stage 0: Pyrodigal CDS exact-hash fast path (~90-97% of cgMLST loci)
    cds_exact_matches: dict[str, AlleleMatch] = {}
    if ctx.scheme_type == "cgmlst" and len(scheme.loci) >= _CDS_PREFILTER_MIN_LOCI:
        cds_exact_matches = _resolve_cds_exact_matches(
            ctx=ctx,
            sample_path=sample.path,
            cluster_index=cluster_index,
            loci=scheme.loci,
            backend=backend,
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
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=0.0,
            ),
        )

    # Stage 1: align clustered reps (subset-sliced when Stage 0 resolved >=50%)
    reps_fasta = cluster_index.index_dir / "alleles.fasta"
    use_subset_reps = (
        bool(cds_exact_matches)
        and len(remaining_loci) * 2 <= len(scheme.loci)
        and reps_fasta.is_file()
    )
    stage1_aln: AlignmentResult | None = None
    if use_subset_reps:
        offsets = _load_or_build_rep_offsets(reps_fasta)
        if offsets:
            with temp_dir("gmlst_cstage1_") as s1_tmp:
                s1_idx_dir = s1_tmp / "idx"
                s1_idx_dir.mkdir(parents=True, exist_ok=True)
                s1_fa = s1_idx_dir / "alleles.fasta"
                n_written = _write_subset_representatives(
                    reps_fasta, offsets, remaining_loci, s1_fa
                )
                if n_written > 0:
                    s1_index_path = (
                        s1_idx_dir
                        if backend == "minimap2"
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
            if backend == "minimap2"
            else (cluster_index.index_dir / "alleles")
        )
        stage1_aln = stage1_aligner.align(
            sample.path,
            stage1_index_path,
            remaining_loci,
            "fasta",
        )

    stage1_exact, stage2_loci = resolve_stage1_exact_matches(
        stage1_aln=stage1_aln,
        cluster_index=cluster_index,
        sample_path=sample.path,
        loci=remaining_loci,
        backend=backend,
        scheme_type=ctx.scheme_type,
        cgmlst_refine_missing_cap=cgmlst_refine_missing_cap,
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
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=stage1_aln.runtime_seconds,
            ),
        )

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
                matches=[],
                failed_loci=stage2_loci,
                backend=backend,
                runtime_seconds=stage1_aln.runtime_seconds,
            ),
        )

    # Ensure Stage-2 minimap2 emits CIGAR to avoid redundant Stage-3 BSR pass
    stage2_aligner = aligner
    if (
        backend == "minimap2"
        and ctx.scheme_type == "cgmlst"
        and not getattr(aligner, "fasta_emit_cigar", True)
        and getattr(ctx, "core", None) is not None
    ):
        stage2_aligner = ctx.core.get_aligner(
            "minimap2",
            threads=ctx.threads,
            count_same_copy=ctx.count_same_copy,
            fasta_emit_cigar=True,
            fasta_speed_profile="fast",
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
        "Clustered Stage 0/1 resolved %d exact loci (%d CDS, %d Stage 1); "
        "Stage 2 aligned %d loci for %s",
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
            matches=stage2_aln.matches,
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
