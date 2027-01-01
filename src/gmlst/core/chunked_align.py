"""Byte-budgeted chunked targeted alignment for large cgMLST schemes.

Prevents single-shot multi-GB temporary FASTA merges during Stage-2 or
evidence-fallback alignment on divergent/incomplete genomes (e.g. hundreds
of unresolved loci in EnteroBase ``senterica_2``), keeping peak aligner RAM
strictly bounded with zero loss of alignment sensitivity or accuracy.
"""

from __future__ import annotations

import time
from collections.abc import Callable
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult
from gmlst.calling.allele import compact_alignment_matches
from gmlst.utils import temp_dir

DEFAULT_MINIMAP2_CHUNK_BYTES = 64 * 1024 * 1024  # 64 MiB (index build ~0.5 GB RAM)
DEFAULT_BLASTN_CHUNK_BYTES = 24 * 1024 * 1024  # 24 MiB (blastn RAM ~0.7 GB)
DEFAULT_KMA_CHUNK_BYTES = 48 * 1024 * 1024  # 48 MiB (~260 MiB KMA index RAM)
DEFAULT_OTHER_CHUNK_BYTES = 128 * 1024 * 1024


def chunk_budget_for_backend(backend: str) -> int:
    """Return the per-chunk FASTA byte budget for *backend*."""
    if backend == "blastn":
        return DEFAULT_BLASTN_CHUNK_BYTES
    if backend == "kma":
        return DEFAULT_KMA_CHUNK_BYTES
    if backend == "minimap2":
        return DEFAULT_MINIMAP2_CHUNK_BYTES
    return DEFAULT_OTHER_CHUNK_BYTES


def _file_size_bytes(path: Path) -> int:
    try:
        return path.stat().st_size
    except OSError:
        return 0


def partition_locus_fastas(
    locus_fastas: list[tuple[str, Path]],
    max_chunk_bytes: int,
) -> list[tuple[list[str], list[Path]]]:
    """Group ``(locus, fasta)`` pairs into chunks bounded by *max_chunk_bytes*.

    Always places at least one file in each chunk even if a single locus FASTA
    exceeds *max_chunk_bytes*. When total size fits within *max_chunk_bytes*
    returns a single chunk preserving original ordering.
    """
    if not locus_fastas:
        return []
    if max_chunk_bytes <= 0:
        return [([loc for loc, _ in locus_fastas], [p for _, p in locus_fastas])]

    chunks: list[tuple[list[str], list[Path]]] = []
    cur_loci: list[str] = []
    cur_paths: list[Path] = []
    cur_bytes = 0

    for locus, path in locus_fastas:
        size = _file_size_bytes(path)
        if cur_paths and cur_bytes + size > max_chunk_bytes:
            chunks.append((cur_loci, cur_paths))
            cur_loci = [locus]
            cur_paths = [path]
            cur_bytes = size
        else:
            cur_loci.append(locus)
            cur_paths.append(path)
            cur_bytes += size

    if cur_paths:
        chunks.append((cur_loci, cur_paths))
    return chunks


def align_targeted_fastas_chunked(
    *,
    aligner: Any,
    backend: str,
    sample_source: Path | tuple[Path, Path],
    sample_id: str,
    sample_input_type: str,
    loci: list[str],
    targeted_fastas: list[Path],
    temp_prefix: str,
    write_merged_fasta_fn: Callable[[list[Path], Path], None],
    merge_fasta_for_fasta: bool = True,
    force_build_index: bool = False,
    max_chunk_bytes: int | None = None,
    locus_fastas: list[tuple[str, Path]] | None = None,
) -> tuple[AlignmentResult, float]:
    """Align *targeted_fastas* in byte-bounded chunks and merge results losslessly."""
    if not targeted_fastas and not locus_fastas:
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

    budget = (
        max_chunk_bytes
        if max_chunk_bytes is not None
        else chunk_budget_for_backend(backend)
    )

    if locus_fastas is not None:
        chunks = partition_locus_fastas(locus_fastas, budget)
    else:
        dummy_pairs = [(f"__f{i}", p) for i, p in enumerate(targeted_fastas)]
        chunks = [
            (loci, paths) for _, paths in partition_locus_fastas(dummy_pairs, budget)
        ]

    all_matches = []
    all_fragments = []
    all_failed: list[str] = []
    total_runtime = 0.0
    total_elapsed = 0.0
    result_backend = backend

    for chunk_loci, chunk_fastas in chunks:
        with temp_dir(temp_prefix) as tmp:
            index_dir = tmp / "idx"
            index_dir.mkdir(parents=True, exist_ok=True)
            if (
                sample_input_type == "fasta"
                and backend in {"minimap2", "blastn"}
                and merge_fasta_for_fasta
                and not force_build_index
            ):
                write_merged_fasta_fn(chunk_fastas, index_dir / "alleles.fasta")
                index_path = (
                    (index_dir / "alleles") if backend == "blastn" else index_dir
                )
            else:
                index_path = aligner.index(chunk_fastas, index_dir)

            t0 = time.perf_counter()
            aln: AlignmentResult = aligner.align(
                sample_source,
                index_path,
                chunk_loci,
                sample_input_type,
            )
            elapsed = time.perf_counter() - t0
            if len(chunks) == 1:
                return aln, elapsed
            total_elapsed += elapsed
            result_backend = getattr(aln, "backend", backend)
            total_runtime += float(getattr(aln, "runtime_seconds", 0.0))
            # a full-.tfa chunk yields thousands of near-identical hits per
            # locus; only the best few can be used, so drop the rest before
            # the chunks accumulate
            all_matches.extend(compact_alignment_matches(aln).matches)
            all_fragments.extend(getattr(aln, "fragments", ()))
            all_failed.extend(getattr(aln, "failed_loci", ()))

    if len(chunks) > 1:
        matched_loci = {m.locus for m in all_matches} | {f.locus for f in all_fragments}
        seen_failed: set[str] = set()
        dedup_failed: list[str] = []
        for loc in all_failed:
            if loc not in matched_loci and loc not in seen_failed:
                seen_failed.add(loc)
                dedup_failed.append(loc)
        all_failed = dedup_failed

    merged = AlignmentResult(
        sample_id=sample_id,
        matches=all_matches,
        failed_loci=all_failed,
        backend=result_backend,
        runtime_seconds=total_runtime,
        fragments=all_fragments,
    )
    return merged, total_elapsed
