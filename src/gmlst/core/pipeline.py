"""Single-sample and batch orchestration of the typing pipeline.

``run_typing_impl`` is the engine behind ``gmlst typing``: it delegates context
and index preparation to :mod:`gmlst.core.pipeline_setup`, then per sample runs
clustered alignment, prefilter alignment (:mod:`gmlst.core.pipeline_prefilter`),
or direct full-index alignment, followed by calling, post-alignment refinement,
and ST lookup. All collaborators are reached through the ``core`` module facade
so adapter wiring stays lazy and cycle-free.
"""

from __future__ import annotations

import logging
from collections import OrderedDict
from collections.abc import Callable
from pathlib import Path
from typing import Any, Protocol, runtime_checkable

import xxhash

from gmlst.aligners.base import AlignmentResult, AlleleMatch, split_allele_header
from gmlst.calling.chew_inferred import ChewInferredAssigner, hash_inferred_sequence
from gmlst.calling.chew_metadata import load_chew_max_allele_ids
from gmlst.calling.fragment_join import AlleleTable, LocusAlleles
from gmlst.calling.st_lookup import STResult
from gmlst.core.pipeline_prefilter import (
    _ensure_full_index_locked,
    _resolve_exact_matches,
    _run_prefilter_phase,
)
from gmlst.core.pipeline_setup import _setup_typing_config
from gmlst.core.types import CGMLST_SCHEME_TYPES, TypingContext
from gmlst.fasta_io import iter_fasta_records
from gmlst.readers.sample import SampleInput

logger = logging.getLogger(__name__)


@runtime_checkable
class _HasAlleleFiles(Protocol):
    allele_files: dict[str, Path]


__all__ = [
    "_finalize_sample_result",
    "_resolve_exact_matches",
    "_resolve_sample_source",
    "_run_direct_alignment_phase",
    "_run_prefilter_phase",
    "_setup_typing_config",
    "_type_all_samples",
    "_type_single_sample",
    "prepare_parallel_typing_context",
    "run_typing_impl",
    "type_single_prepared_sample",
]


def _contig_lengths_for_joins(
    aln: AlignmentResult, sample: Any
) -> dict[str, int] | None:
    """Contig lengths for the fragment-join placement rules, when needed.

    Only assemblies can have split genes, and only aligners that do not report
    ``query_contig_length`` on their fragments (blastn, nucmer) need this: the
    assembly is read once per sample, and only when such fragments exist.
    """
    fragments = getattr(aln, "fragments", None) or []
    if not fragments or getattr(sample, "input_type", None) != "fasta":
        return None
    if not any(f.query_contig_length is None and f.query_contig for f in fragments):
        return None
    path = getattr(sample, "path", None)
    if path is None:
        return None
    try:
        return {name: len(seq) for name, seq in iter_fasta_records(Path(path))}
    except OSError:
        return None


# per-locus scheme alleles read for the fragment join, kept per process so
# that the many samples of a batch do not re-read the same locus files
_LOCUS_ALLELE_CACHE: OrderedDict[str, AlleleTable] = OrderedDict()
_LOCUS_ALLELE_CACHE_SIZE = 6


def _locus_allele_sequences(scheme: Any) -> LocusAlleles | None:
    """``(locus) -> [(allele_id, sequence), ...]`` of the scheme's alleles.

    Used by the fragment join to settle a cross-contig gene split against
    every allele of the locus (the alleles consistent with the pieces), from
    the per-locus ``.tfa`` files; ``None`` when the scheme has none.
    """
    allele_files = getattr(scheme, "allele_files", None)
    if not allele_files:
        return None

    def load(locus: str) -> AlleleTable | None:
        path = allele_files.get(locus)
        if path is None:
            return None
        key = str(path)
        cached = _LOCUS_ALLELE_CACHE.get(key)
        if cached is not None:
            _LOCUS_ALLELE_CACHE.move_to_end(key)
            return cached
        records: list[tuple[str, str]] = []
        try:
            for header, sequence in iter_fasta_records(Path(path)):
                _, allele_id = split_allele_header(header, locus=locus)
                records.append((allele_id, sequence.upper()))
        except OSError:
            return None
        alleles = AlleleTable(tuple(records))
        _LOCUS_ALLELE_CACHE[key] = alleles
        while len(_LOCUS_ALLELE_CACHE) > _LOCUS_ALLELE_CACHE_SIZE:
            _LOCUS_ALLELE_CACHE.popitem(last=False)
        return alleles

    return load


def _contig_sequence_provider(
    aln: AlignmentResult, sample: Any
) -> Callable[[str, int, int], str] | None:
    """``(contig, start, end) -> forward-strand slice`` of the assembly, read
    on first use for the contig flanks of a cross-contig fragment join."""
    fragments = getattr(aln, "fragments", None) or []
    if not fragments or getattr(sample, "input_type", None) != "fasta":
        return None
    if not any(
        f.query_contig and f.query_start is not None and f.query_end is not None
        for f in fragments
    ):
        return None
    path = getattr(sample, "path", None)
    if path is None:
        return None
    contigs: dict[str, str] | None = None

    def slice_contig(contig: str, start: int, end: int) -> str:
        nonlocal contigs
        if contigs is None:
            try:
                contigs = {
                    name: seq.upper() for name, seq in iter_fasta_records(Path(path))
                }
            except OSError:
                contigs = {}
        seq = contigs.get(contig, "")
        return seq[max(start, 0) : max(end, 0)]

    return slice_contig


def _allele_hash_lookup(
    cluster_index: Any,
) -> Callable[[str, str], tuple[str, ...] | None] | None:
    """``(locus, sequence) -> allele ids`` from the clustered index, or ``None``.

    Used by the fragment-join step to verify a reconstructed allele sequence
    against the scheme (xxh3_128 over the allele-oriented sequence, as in
    ``cluster_stage1.resolve_stage1_exact_matches``).
    """
    locus_hashes = getattr(cluster_index, "locus_hashes", None)
    if not locus_hashes:
        return None

    def lookup(locus: str, sequence: str) -> tuple[str, ...] | None:
        table = locus_hashes.get(locus)
        if not table:
            return None
        return table.get(xxhash.xxh3_128_digest(sequence.encode("ascii")))

    return lookup


def _finalize_sample_result(
    ctx: TypingContext,
    core_mod: Any,
    sample: SampleInput,
    scheme: Any,
    backend: str,
    sample_source: Path | tuple[Path, Path],
    aln: AlignmentResult,
    exact_matches: dict[str, AlleleMatch],
    index_path: Path | None,
) -> tuple[STResult, Path | None]:
    """Merge exact matches, call loci, apply refinements, and resolve the ST."""
    if exact_matches:
        aln = AlignmentResult(
            sample_id=aln.sample_id,
            matches=[*exact_matches.values(), *aln.matches],
            failed_loci=[
                locus
                for locus in getattr(aln, "failed_loci", [])
                if locus not in exact_matches
            ],
            backend=aln.backend,
            runtime_seconds=aln.runtime_seconds,
            fragments=aln.fragments,
        )
    effective_min_depth = ctx.min_depth
    locus_calls = core_mod.call_all_loci(
        aln,
        scheme.loci,
        min_identity=ctx.min_identity,
        min_coverage=ctx.min_coverage,
        min_depth=effective_min_depth,
        min_join_overlap=ctx.min_join_overlap,
        allele_hash_lookup=_allele_hash_lookup(getattr(ctx, "cluster_index", None)),
        contig_lengths=_contig_lengths_for_joins(aln, sample),
        locus_alleles=(
            _locus_allele_sequences(scheme) if getattr(aln, "fragments", None) else None
        ),
        contig_sequence=_contig_sequence_provider(aln, sample),
    )
    locus_calls = core_mod._apply_post_alignment_refinements(
        locus_calls=locus_calls,
        aln=aln,
        aligner=ctx.aligner,
        sample=sample,
        sample_source=sample_source,
        scheme=scheme,
        mode_overrides=ctx.mode_overrides,
        use_minimap2_hash_prefilter=ctx.use_minimap2_hash_prefilter,
        scheme_type=ctx.scheme_type,
        backend=backend,
        kma_fastq_mem_mode=ctx.kma_fastq_mem_mode,
        threads=ctx.threads,
        count_same_copy=ctx.count_same_copy,
        min_identity=ctx.min_identity,
        min_coverage=ctx.min_coverage,
        effective_min_depth=effective_min_depth,
        minimap2_representative_main_alignment=ctx.minimap2_representative_main_alignment,
        ultrafast_second_pass_max_loci=ctx.ultrafast_second_pass_max_loci,
        cache=ctx.cache,
        scheme_name=ctx.scheme_name,
        provider=ctx.provider,
        allele_fastas=ctx.allele_fastas,
        force_reindex=ctx.force_reindex,
        min_join_overlap=ctx.min_join_overlap,
        use_cluster_index=ctx.use_cluster_index,
        cluster_index=ctx.cluster_index,
        cgmlst_mode=ctx.cgmlst_mode,
    )
    chew_cds_hashes: set[str] | None = None
    chew_cds_sequences: list[str] | None = None
    chew_cds_genes: list[Any] | None = None
    if (
        ctx.normalized_policy == "chewbbaca"
        and ctx.chew_cds_gate
        and sample.input_type == "fasta"
        and sample.mate_path is None
    ):
        predicted_genes: list[Any] = core_mod._predict_cds_genes(
            sample.path,
            cds_prediction_mode=ctx.cds_prediction_mode,
            cds_training_file=ctx.cds_training_file,
            cds_closed_ends=ctx.cds_closed_ends,
            cds_min_gene_len=getattr(ctx, "cds_min_gene_len", 100),
        )
        chew_cds_genes = predicted_genes
        chew_cds_sequences = [gene.sequence.upper() for gene in predicted_genes]
        chew_cds_hashes = {
            hash_inferred_sequence(seq) for seq in chew_cds_sequences if seq
        }

    chew_verified_cds_loci: set[str] | None = None
    if ctx.normalized_policy == "chewbbaca" and exact_matches:
        # Only non-clustered resolve_exact_cds_matches_impl produces exact
        # matches without query_contig/sequence (already proved to be CDS hits);
        # clustered Stage-0/1 matches check via CdsIntervalIndex.has_exact_span
        # (minimap2) or match.sequence (blastn) in memory.
        chew_verified_cds_loci = {
            locus
            for locus, em in exact_matches.items()
            if em.query_contig is None
            and em.sequence is None
            and (lc := locus_calls.get(locus)) is not None
            and lc.call_type == "exact"
            and not lc.multiple_hits
            and lc.allele_id == em.allele_id
        }

    chew_inferred_hashes: dict[str, str] | None = (
        {} if ctx.normalized_policy == "chewbbaca" else None
    )
    chew_style_calls = (
        core_mod.classify_chew_style_calls(
            locus_calls=locus_calls,
            allele_files=scheme.allele_files,
            cds_dna_hashes=chew_cds_hashes,
            cds_sequences=chew_cds_sequences,
            cds_genes=chew_cds_genes,
            sample_path=(
                sample.path
                if sample.input_type == "fasta" and sample.mate_path is None
                else None
            ),
            enforce_cds_gate=ctx.chew_cds_gate,
            verified_cds_loci=chew_verified_cds_loci,
            inferred_hashes_out=chew_inferred_hashes,
        )
        if ctx.normalized_policy == "chewbbaca"
        else None
    )

    st_result = core_mod.lookup_st(
        sample.sample_id,
        scheme,
        locus_calls,
        backend=backend,
        runtime_seconds=aln.runtime_seconds,
        call_policy=ctx.normalized_policy,
        chew_style_calls=chew_style_calls,
        chew_inferred_hashes=chew_inferred_hashes,
    )
    return st_result, index_path


def _resolve_sample_source(
    sample: SampleInput,
    aligner: Any,
    backend: str,
) -> Path | tuple[Path, Path]:
    """Validate backend FASTQ support and return single or paired sample path."""
    if not aligner.supports_fastq and sample.input_type == "fastq":
        raise ValueError(
            f"Backend '{backend}' does not support FASTQ input. "
            "Use 'kma', 'minibwa', 'minimap2', or 'strobealign'."
        )
    if sample.mate_path is not None:
        return (sample.path, sample.mate_path)
    return sample.path


def _run_direct_alignment_phase(
    core_mod: Any,
    sample: SampleInput,
    scheme: Any,
    aligner: Any,
    backend: str,
    sample_source: Path | tuple[Path, Path],
    exact_matches: dict[str, AlleleMatch],
    index_path: Path | None,
) -> AlignmentResult:
    """Align residual loci directly against the persistent full scheme index."""
    if index_path is None:
        raise RuntimeError("missing aligner index path")
    align_start = core_mod.time.perf_counter()
    residual_loci = [locus for locus in scheme.loci if locus not in exact_matches]
    if residual_loci:
        aln = aligner.align(
            sample_source,
            index_path,
            residual_loci,
            sample.input_type,
        )
    else:
        aln = core_mod.AlignmentResult(
            sample_id=sample.sample_id,
            matches=[],
            failed_loci=[],
            backend=backend,
            runtime_seconds=0.0,
        )
    align_elapsed = core_mod.time.perf_counter() - align_start
    core_mod.logger.info(
        "Alignment completed in %.3fs for %s",
        align_elapsed,
        sample.path.name,
    )
    return aln


def _type_single_sample(ctx: TypingContext) -> tuple[STResult, Path | None]:
    """Run the full alignment, calling, and ST lookup flow for one sample."""
    core_mod: Any = ctx.core
    sample = ctx.sample
    scheme: Any = ctx.scheme
    backend = ctx.backend
    aligner: Any = ctx.aligner
    cache: Any = ctx.cache
    index_path = ctx.index_path

    assert sample is not None
    core_mod.logger.info("Typing %s with %s …", sample.path.name, backend)

    sample_source = _resolve_sample_source(sample, aligner, backend)
    is_single_fasta = sample.input_type == "fasta" and sample.mate_path is None
    if not is_single_fasta and (
        ctx.use_cluster_index
        or ctx.use_prefilter
        or ctx.use_minimap2_hash_prefilter
        or ctx.use_exact_hash_prefilter
        or ctx.minimap2_representative_main_alignment
    ):
        ctx = ctx.evolve(
            use_cluster_index=False,
            use_prefilter=False,
            use_minimap2_hash_prefilter=False,
            use_exact_hash_prefilter=False,
            minimap2_representative_main_alignment=False,
        )

    if is_single_fasta and ctx.use_cluster_index and ctx.cluster_index is not None:
        exact_matches, aln = core_mod._run_clustered_alignment_phase(
            ctx=ctx,
            sample=sample,
            scheme=scheme,
            aligner=aligner,
            backend=backend,
            sample_source=sample_source,
            write_merged_fasta_fn=core_mod._write_merged_fasta,
            cgmlst_refine_missing_cap=core_mod._minimap2_hash_refine_max_loci(),
        )
    elif (
        sample.input_type == "fastq"
        and backend == "kma"
        and ctx.scheme_type in CGMLST_SCHEME_TYPES
        and getattr(aligner, "supports_clustered_fastq", False)
        and core_mod._cluster_index_mode() != "off"
    ):
        exact_matches = {}
        cluster_index = ctx.cluster_index
        if cluster_index is None:
            cluster_index = core_mod._load_or_build_cluster_index(
                allele_files=scheme.allele_files,
                index_dir=cache.index_dir(
                    ctx.scheme_name, "clustered", provider=ctx.provider
                ),
                force_reindex=ctx.force_reindex,
            )
        kma_fastq_index = index_path
        if (
            kma_fastq_index is None
            or not (kma_fastq_index / "modal_reps.fasta").is_file()
        ):
            from gmlst.aligners._kma_fastq_clustered import (
                ensure_kma_cgmlst_fastq_index,
            )

            kma_fastq_index = ensure_kma_cgmlst_fastq_index(
                allele_files=scheme.allele_files,
                index_dir=cache.index_dir(
                    ctx.scheme_name, "kma_cgmlst", provider=ctx.provider
                ),
                aligner=aligner,
                force_reindex=ctx.force_reindex,
            )
        aln = aligner.align_fastq_clustered(
            sample_source,
            kma_fastq_index,
            cluster_index,
            scheme.loci,
        )
        # Clustered KMA FASTQ runs on the compact modal DB without mem_mode and
        # already performs Pass-2 clustered-rep rescue; skip full-.tfa confirm.
        if ctx.kma_fastq_mem_mode:
            ctx = ctx.evolve(kma_fastq_mem_mode=False)
    else:
        exact_matches = (
            _resolve_exact_matches(ctx, core_mod, sample) if is_single_fasta else {}
        )
        if is_single_fasta and ctx.use_prefilter:
            aln, index_path = _run_prefilter_phase(
                ctx,
                core_mod,
                sample,
                scheme,
                aligner,
                backend,
                sample_source,
                exact_matches,
                index_path,
            )
        else:
            if (
                index_path is None
                and ctx.index_dir is not None
                and ctx.allele_fastas is not None
            ):
                index_path = _ensure_full_index_locked(
                    core_mod=core_mod,
                    aligner=aligner,
                    backend=backend,
                    scheme_name=ctx.scheme_name,
                    allele_fastas=ctx.allele_fastas,
                    index_dir=ctx.index_dir,
                    force_reindex=ctx.force_reindex,
                )
            aln = _run_direct_alignment_phase(
                core_mod,
                sample,
                scheme,
                aligner,
                backend,
                sample_source,
                exact_matches,
                index_path,
            )

    return _finalize_sample_result(
        ctx,
        core_mod,
        sample,
        scheme,
        backend,
        sample_source,
        aln,
        exact_matches,
        index_path,
    )


def _type_all_samples(
    base_ctx: TypingContext,
    samples: list[SampleInput],
    on_result: Callable[[STResult], None] | None,
) -> list[STResult]:
    """Type all *samples* sequentially, threading the persistent index path."""
    results: list[STResult] = []
    index_path = base_ctx.index_path
    chew_assigner: ChewInferredAssigner | None = None
    if base_ctx.normalized_policy == "chewbbaca":
        scheme = base_ctx.scheme
        if not isinstance(scheme, _HasAlleleFiles):
            raise AttributeError("chewbbaca policy requires a scheme with allele_files")
        chew_assigner = ChewInferredAssigner(
            load_chew_max_allele_ids(scheme.allele_files)
        )
    for sample in samples:
        ctx = base_ctx.evolve(sample=sample, index_path=index_path)
        st_result, index_path = _type_single_sample(ctx)
        if chew_assigner is not None:
            chew_assigner.assign_result(st_result)
        results.append(st_result)
        if on_result is not None:
            on_result(st_result)
    return results


def run_typing_impl(
    sample_paths: list[Path | SampleInput],
    scheme_name: str,
    backend: str,
    *,
    provider: str = "pubmlst",
    scheme_type: str = "mlst",
    cgmlst_mode: str = "fast",
    cache_root: Path | None = None,
    min_identity: float = 95.0,
    min_coverage: float = 0.95,
    min_depth: float = 10.0,
    min_join_overlap: int = 10,
    force_reindex: bool = False,
    threads: int = 1,
    count_same_copy: bool = False,
    prefilter_enabled: bool = True,
    prefilter_k: int = 31,
    prefilter_top_n: int = 20,
    prefilter_min_loci_fraction: float = 0.3,
    cds_coordinates_out: Path | None = None,
    call_policy: str = "default",
    chew_cds_gate: bool = True,
    on_result: Callable[[STResult], None] | None = None,
) -> list[STResult]:
    """Type all *sample_paths* against a scheme and return their ST results.

    Sets up the shared :class:`TypingContext` (scheme, indexes, prefilters,
    CDS settings, mode overrides) once, then types each sample in order,
    threading the persistent index path between samples. *on_result* fires
    per finished sample for streaming output.
    """
    import gmlst.core as core

    backend = core.canonical_backend(backend)
    base_ctx, samples = _setup_typing_config(
        core,
        sample_paths,
        scheme_name,
        backend,
        provider=provider,
        scheme_type=scheme_type,
        cgmlst_mode=cgmlst_mode,
        cache_root=cache_root,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        force_reindex=force_reindex,
        threads=threads,
        count_same_copy=count_same_copy,
        prefilter_enabled=prefilter_enabled,
        prefilter_k=prefilter_k,
        prefilter_top_n=prefilter_top_n,
        prefilter_min_loci_fraction=prefilter_min_loci_fraction,
        cds_coordinates_out=cds_coordinates_out,
        call_policy=call_policy,
        chew_cds_gate=chew_cds_gate,
    )
    return _type_all_samples(base_ctx, samples, on_result)


def prepare_parallel_typing_context(
    sample_paths: list[Path | SampleInput],
    scheme_name: str,
    backend: str,
    *,
    provider: str = "pubmlst",
    scheme_type: str = "mlst",
    cgmlst_mode: str = "fast",
    cache_root: Path | None = None,
    min_identity: float = 95.0,
    min_coverage: float = 0.95,
    min_depth: float = 10.0,
    min_join_overlap: int = 10,
    force_reindex: bool = False,
    threads: int = 1,
    count_same_copy: bool = False,
    prefilter_enabled: bool = True,
    prefilter_k: int = 31,
    prefilter_top_n: int = 20,
    prefilter_min_loci_fraction: float = 0.3,
    cds_coordinates_out: Path | None = None,
    call_policy: str = "default",
    chew_cds_gate: bool = True,
    write_cds_coordinates: bool = True,
    preload_profiles: bool = True,
) -> tuple[TypingContext, list[SampleInput]]:
    """Build and pre-warm a shared :class:`TypingContext` for parallel workers."""
    import gmlst.core as core

    backend = core.canonical_backend(backend)
    base_ctx, samples = _setup_typing_config(
        core,
        sample_paths,
        scheme_name,
        backend,
        provider=provider,
        scheme_type=scheme_type,
        cgmlst_mode=cgmlst_mode,
        cache_root=cache_root,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        force_reindex=force_reindex,
        threads=threads,
        count_same_copy=count_same_copy,
        prefilter_enabled=prefilter_enabled,
        prefilter_k=prefilter_k,
        prefilter_top_n=prefilter_top_n,
        prefilter_min_loci_fraction=prefilter_min_loci_fraction,
        cds_coordinates_out=cds_coordinates_out,
        call_policy=call_policy,
        chew_cds_gate=chew_cds_gate,
        write_cds_coordinates=write_cds_coordinates,
    )
    if preload_profiles:
        load_profiles = getattr(base_ctx.scheme, "_load_profiles", None)
        if callable(load_profiles):
            load_profiles()
    return base_ctx.evolve(force_reindex=False), samples


def type_single_prepared_sample(
    base_ctx: TypingContext,
    sample: SampleInput,
) -> STResult:
    """Type one sample using a pre-warmed shared :class:`TypingContext`."""
    st_result, _ = _type_single_sample(base_ctx.evolve(sample=sample))
    return st_result
