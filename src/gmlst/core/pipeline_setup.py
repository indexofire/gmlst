"""Configuration and index preparation for :mod:`gmlst.core.pipeline`.

Resolves call policies, cgMLST mode presets, aligner initialization, clustered
vs. prefilter vs. FASTQ index setup, and CDS prediction metadata into an
immutable :class:`~gmlst.core.types.TypingContext`.
"""

from __future__ import annotations

import logging
import os
from contextlib import suppress
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gmlst.core.types import CGMLST_SCHEME_TYPES, TypingContext
from gmlst.readers.sample import SampleInput

logger = logging.getLogger(__name__)


@dataclass(slots=True)
class _IndexSetupState:
    """Resolved index and prefilter artifacts shared across samples."""

    use_prefilter: bool = False
    use_minimap2_hash_prefilter: bool = False
    use_exact_hash_prefilter: bool = False
    index_path: Path | None = None
    cluster_index: Any | None = None
    cluster_stage1_aligner: Any | None = None
    allele_sequence_cache: dict[str, dict[str, str]] | None = None
    prefilter_alleles: dict[tuple[str, str], str] | None = None
    minimap2_prefilter_representatives: dict[tuple[str, str], str] | None = None
    exact_hash_index: dict[str, list[tuple[str, str]]] | None = None
    minimap2_prefilter_index_path: Path | None = None


def _normalize_call_policy(
    call_policy: str,
    chew_cds_gate: bool,
) -> tuple[str, bool, bool]:
    """Validate and normalize *call_policy* into ``(policy, cds_gate, exact)``."""
    normalized_policy = call_policy.strip().lower()
    if normalized_policy not in {"default", "chewbbaca", "chew-exact"}:
        raise ValueError(f"Unknown call policy '{call_policy}'.")

    chew_exact_mode = normalized_policy == "chew-exact"
    if chew_exact_mode:
        normalized_policy = "chewbbaca"
        chew_cds_gate = True
    return normalized_policy, chew_cds_gate, chew_exact_mode


def _init_aligner_and_mode(
    core: Any,
    *,
    backend: str,
    scheme_type: str,
    cgmlst_mode: str,
    threads: int,
    count_same_copy: bool,
) -> tuple[Any, Any, bool, bool, int | None, str]:
    """Resolve mode overrides, instantiate the aligner, and verify dependencies."""
    mode_overrides = core._cgmlst_mode_overrides(
        cgmlst_mode=cgmlst_mode,
        scheme_type=scheme_type,
        backend=backend,
    )
    minimap2_fasta_emit_cigar = (
        mode_overrides.minimap2_fasta_emit_cigar
        if mode_overrides.minimap2_fasta_emit_cigar is not None
        else core._minimap2_fasta_emit_cigar_enabled()
    )
    minimap2_fasta_speed_profile = (
        mode_overrides.minimap2_fasta_speed_profile
        if mode_overrides.minimap2_fasta_speed_profile is not None
        else core._minimap2_fasta_speed_profile()
    )
    kma_fastq_mem_mode = (
        backend == "kma"
        and scheme_type in CGMLST_SCHEME_TYPES
        and core._kma_fastq_mem_mode_enabled()
    )
    minimap2_representative_main_alignment = (
        mode_overrides.minimap2_representative_main_alignment
        if mode_overrides.minimap2_representative_main_alignment is not None
        else core._minimap2_representative_main_alignment()
    )
    ultrafast_second_pass_max_loci = core._minimap2_ultrafast_second_pass_max_loci()
    if ultrafast_second_pass_max_loci is None:
        ultrafast_second_pass_max_loci = (
            mode_overrides.minimap2_ultrafast_second_pass_max_loci
        )

    aligner = core.get_aligner(
        backend,
        threads=threads,
        count_same_copy=count_same_copy,
        fasta_emit_cigar=minimap2_fasta_emit_cigar,
        fasta_speed_profile=minimap2_fasta_speed_profile,
        fastq_mem_mode=kma_fastq_mem_mode,
        read_length=(getattr(core, "_strobealign_read_length", lambda: 0)() or None),
    )
    aligner.check_dependencies()
    return (
        mode_overrides,
        aligner,
        kma_fastq_mem_mode,
        minimap2_representative_main_alignment,
        ultrafast_second_pass_max_loci,
        minimap2_fasta_speed_profile,
    )


def _setup_clustered_state(
    core: Any,
    *,
    scheme: Any,
    scheme_name: str,
    provider: str,
    backend: str,
    aligner: Any,
    cache: Any,
    force_reindex: bool,
    threads: int,
    count_same_copy: bool,
    minimap2_fasta_speed_profile: str,
) -> _IndexSetupState:
    """Build or load the clustered scheme index and Stage-1 aligner."""
    cluster_index = core._load_or_build_cluster_index(
        allele_files=scheme.allele_files,
        index_dir=cache.index_dir(scheme_name, "clustered", provider=provider),
        force_reindex=force_reindex,
    )
    if backend == "minimap2":
        stage1_profile = (
            "fast"
            if minimap2_fasta_speed_profile == "default"
            else minimap2_fasta_speed_profile
        )
        cluster_stage1_aligner = core.get_aligner(
            "minimap2",
            threads=threads,
            count_same_copy=count_same_copy,
            # Stage 1 only projects coordinates onto contigs for xxh3_128 check.
            fasta_emit_cigar=False,
            fasta_speed_profile=stage1_profile,
            secondary=True,
            max_secondary=20,
            secondary_min_ratio=0.8,
            min_dp_score=40,
        )
    else:
        cluster_stage1_aligner = aligner

    return _IndexSetupState(
        cluster_index=cluster_index,
        cluster_stage1_aligner=cluster_stage1_aligner,
    )


_SHARED_FASTQ_ARTIFACTS = (
    "fastq_reps.fasta",
    "fastq_exact_hashes.sqlite",
    ".fastq_reps.meta.json",
)


def _shared_fastq_index_dir(index_dir: Path) -> Path:
    """Return the backend-independent FASTQ representative/hash cache dir."""
    return index_dir.parent.parent / "fastq_shared" / index_dir.name


def _adopt_legacy_fastq_artifact(shared_dir: Path, name: str, index_dir: Path) -> None:
    """Move an existing backend-local artifact into the shared cache dirtree."""
    target = shared_dir / name
    if target.exists() or target.is_symlink():
        return
    candidates = [index_dir / name]
    provider_index_root = index_dir.parent.parent
    for sibling in sorted(provider_index_root.glob(f"*/{index_dir.name}")):
        candidate = sibling / name
        if candidate != index_dir / name:
            candidates.append(candidate)
    for candidate in candidates:
        if candidate.is_symlink() or not candidate.is_file():
            continue
        try:
            os.replace(candidate, target)
        except OSError:
            continue
        return


def _link_shared_fastq_artifact(link_path: Path, target: Path) -> None:
    """Atomically point *link_path* at *target* (idempotent)."""
    if link_path.is_symlink():
        with suppress(OSError):
            if link_path.resolve() == target.resolve():
                return
    tmp_link = link_path.with_name(f".{link_path.name}.link.{os.getpid()}")
    with suppress(FileNotFoundError):
        tmp_link.unlink()
    os.symlink(os.path.relpath(target, link_path.parent), tmp_link)
    try:
        os.replace(tmp_link, link_path)
    except BaseException:
        tmp_link.unlink(missing_ok=True)
        raise


def _setup_fastq_minimap2_index(
    allele_fastas: list[Path],
    loci: list[str],
    index_dir: Path,
    *,
    force_reindex: bool,
) -> Path:
    """Ensure shared representative FASTA and exact-hash SQLite index for FASTQ.

    ``minimap2``, ``minibwa`` and ``strobealign`` all consume the same
    ``fastq_reps.fasta`` + ``fastq_exact_hashes.sqlite`` artifacts.  Build them
    once in a provider-level ``fastq_shared/<scheme>`` directory and expose
    them through per-backend symlinks so switching backends does not repeat
    the expensive 13 GB allele scan / 400 MB SQLite build.
    """
    from gmlst.aligners._minimap2_fastq import (
        ensure_fastq_exact_hash_db,
        ensure_fastq_rep_fasta,
    )

    shared_dir = _shared_fastq_index_dir(index_dir)
    shared_dir.mkdir(parents=True, exist_ok=True)
    if force_reindex:
        for name in (
            *_SHARED_FASTQ_ARTIFACTS,
            "fastq_reps.mbw",
            "fastq_reps.l2b",
        ):
            (index_dir / name).unlink(missing_ok=True)
            (shared_dir / name).unlink(missing_ok=True)
        for sti_path in index_dir.glob("fastq_reps.fasta.r*.sti"):
            sti_path.unlink(missing_ok=True)
    else:
        for name in _SHARED_FASTQ_ARTIFACTS:
            _adopt_legacy_fastq_artifact(shared_dir, name, index_dir)
    ensure_fastq_rep_fasta(allele_fastas, loci, index_dir=shared_dir)
    ensure_fastq_exact_hash_db(allele_fastas, index_dir=shared_dir)
    for name in ("fastq_reps.fasta", "fastq_exact_hashes.sqlite"):
        _link_shared_fastq_artifact(index_dir / name, shared_dir / name)
    return index_dir


def _setup_standard_state(
    core: Any,
    *,
    scheme: Any,
    scheme_name: str,
    provider: str,
    scheme_type: str,
    backend: str,
    aligner: Any,
    cache: Any,
    samples: list[SampleInput],
    allele_fastas: list[Path],
    index_dir: Path,
    force_reindex: bool,
    prefilter_enabled: bool,
    minimap2_hash_prefilter_enabled: bool,
    exact_hash_prefilter_enabled: bool,
    cluster_mode: str = "auto",
) -> _IndexSetupState:
    """Configure legacy prefilter, exact-hash, or full-index alignment state."""
    all_fasta_single = bool(samples) and all(
        sample.input_type == "fasta" and sample.mate_path is None for sample in samples
    )
    use_prefilter = (
        prefilter_enabled
        and scheme_type in CGMLST_SCHEME_TYPES
        and (
            backend in {"blastn", "nucmer"}
            or (backend == "minimap2" and minimap2_hash_prefilter_enabled)
        )
        and all_fasta_single
    )
    if (
        prefilter_enabled
        and scheme_type in CGMLST_SCHEME_TYPES
        and (
            backend == "kma"
            or (backend == "minimap2" and not minimap2_hash_prefilter_enabled)
        )
    ):
        core.logger.info(
            "Skipping cgMLST prefilter for backend '%s' and using "
            "persistent full index",
            backend,
        )

    prefilter_max_loci = core._cgmlst_prefilter_max_loci()
    if (
        use_prefilter
        and prefilter_max_loci > 0
        and len(scheme.loci) > prefilter_max_loci
        # The cap bounds the k-mer prefilter (blastn/nucmer), which loads
        # every allele sequence into memory. The minimap2 representative
        # prefilter keeps only one representative per locus, so gating it
        # here pushed the largest schemes — which need the prefilter most —
        # onto the slow full-database scan path.
        and backend != "minimap2"
    ):
        core.logger.info(
            "Skipping cgMLST prefilter for scheme '%s': %d loci exceed limit %d",
            scheme_name,
            len(scheme.loci),
            prefilter_max_loci,
        )
        use_prefilter = False

    index_path: Path | None = None
    cluster_index: Any | None = None
    all_fastq = bool(samples) and all(
        sample.input_type == "fastq" for sample in samples
    )
    if not use_prefilter:
        if (
            backend in {"minibwa", "minimap2", "strobealign"}
            and all_fastq
            and scheme_type in CGMLST_SCHEME_TYPES
        ):
            index_path = _setup_fastq_minimap2_index(
                allele_fastas,
                scheme.loci,
                index_dir,
                force_reindex=force_reindex,
            )
        elif (
            backend == "kma"
            and all_fastq
            and scheme_type in CGMLST_SCHEME_TYPES
            and cluster_mode != "off"
            and bool(scheme.allele_files)
        ):
            from gmlst.aligners._kma_fastq_clustered import (
                ensure_kma_cgmlst_fastq_index,
            )

            cluster_index = core._load_or_build_cluster_index(
                allele_files=scheme.allele_files,
                index_dir=cache.index_dir(scheme_name, "clustered", provider=provider),
                force_reindex=force_reindex,
            )
            index_path = ensure_kma_cgmlst_fastq_index(
                allele_files=scheme.allele_files,
                index_dir=cache.index_dir(scheme_name, "kma_cgmlst", provider=provider),
                aligner=aligner,
                force_reindex=force_reindex,
            )
        else:
            index_path = core._ensure_full_index(
                aligner=aligner,
                backend=backend,
                scheme_name=scheme_name,
                allele_fastas=allele_fastas,
                index_dir=index_dir,
                force_reindex=force_reindex,
            )

    use_minimap2_hash_prefilter = (
        use_prefilter and backend == "minimap2" and minimap2_hash_prefilter_enabled
    )
    use_exact_hash_prefilter = (
        scheme_type in CGMLST_SCHEME_TYPES
        and exact_hash_prefilter_enabled
        and all_fasta_single
    )
    candidate_max_alleles = 0
    if use_prefilter and use_minimap2_hash_prefilter and not use_exact_hash_prefilter:
        prefilter_alleles = core._load_representative_allele_sequences(
            scheme.allele_files
        )
        allele_sequence_cache = None
    else:
        if use_prefilter or use_exact_hash_prefilter:
            candidate_max_alleles = core._candidate_max_alleles_per_locus()
            allele_sequence_cache = core._load_scheme_allele_sequences(
                scheme.allele_files,
                max_per_locus=candidate_max_alleles,
            )
        else:
            allele_sequence_cache = None
        prefilter_alleles = (
            core._flatten_allele_sequences(allele_sequence_cache)
            if allele_sequence_cache is not None
            else None
        )

    allele_cache_capped = candidate_max_alleles > 0
    minimap2_prefilter_representatives: dict[tuple[str, str], str] | None = None
    if backend == "minimap2" and not all_fastq:
        minimap2_prefilter_representatives = (
            core._representatives_from_nested_alleles(allele_sequence_cache)
            if allele_sequence_cache is not None and not allele_cache_capped
            else core._load_representative_allele_sequences(scheme.allele_files)
        )
    exact_hash_index: dict[str, list[tuple[str, str]]] | None = None
    if use_exact_hash_prefilter and allele_sequence_cache is not None:
        if allele_cache_capped:
            # Never persist a max_per_locus-truncated allele cache under the
            # full-scheme on-disk fingerprint; keep it strictly in memory.
            logger.debug(
                "Building exact-hash index in memory only because allele cache "
                "is capped at %d alleles per locus",
                candidate_max_alleles,
            )
            exact_hash_index = core._build_allele_hash_index(allele_sequence_cache)
        else:
            exact_hash_index = core._load_or_build_exact_hash_indexes(
                allele_files=scheme.allele_files,
                allele_sequences=allele_sequence_cache,
            )
    minimap2_prefilter_index_path: Path | None = None
    if use_prefilter and use_minimap2_hash_prefilter:
        minimap2_prefilter_index_path = (
            core._load_or_build_minimap2_representative_index(
                aligner=aligner,
                index_dir=cache.index_dir(
                    scheme_name,
                    "minimap2_representatives",
                    provider=provider,
                ),
                representatives=minimap2_prefilter_representatives,
                force_reindex=force_reindex,
            )
        )

    return _IndexSetupState(
        use_prefilter=use_prefilter,
        use_minimap2_hash_prefilter=use_minimap2_hash_prefilter,
        use_exact_hash_prefilter=use_exact_hash_prefilter,
        index_path=index_path,
        cluster_index=cluster_index,
        allele_sequence_cache=allele_sequence_cache,
        prefilter_alleles=prefilter_alleles,
        minimap2_prefilter_representatives=minimap2_prefilter_representatives,
        exact_hash_index=exact_hash_index,
        minimap2_prefilter_index_path=minimap2_prefilter_index_path,
    )


def _resolve_cds_setup(
    core: Any,
    *,
    scheme: Any,
    samples: list[SampleInput],
    scheme_type: str,
    normalized_policy: str,
    chew_cds_gate: bool,
    chew_exact_mode: bool,
    all_single_fasta: bool,
    use_exact_hash_prefilter: bool,
    use_cluster_index: bool,
    cluster_index: Any | None,
    cgmlst_mode: str,
    cds_coordinates_out: Path | None,
    write_cds_coordinates: bool = True,
) -> tuple[str, Path | None, bool, int]:
    """Resolve Pyrodigal CDS prediction settings and optionally dump coordinates."""
    from gmlst.core.cluster_typing import _ULTRAFAST_CDS_MIN_REPS_BYTES

    cds_prediction_mode = core._cgmlst_cds_prediction_mode()
    cds_closed_ends = core._cgmlst_cds_closed_ends()
    if chew_exact_mode:
        cds_prediction_mode = "single"
        logger.info("chew-exact policy: forcing CDS prediction to single mode")

    effective_cds_coordinates_out = (
        (cds_coordinates_out or core._cgmlst_cds_coordinates_out())
        if write_cds_coordinates
        else None
    )
    fasta_samples = [
        sample
        for sample in samples
        if sample.input_type == "fasta" and sample.mate_path is None
    ]
    cluster_needs_cds = (
        use_cluster_index
        and scheme_type in CGMLST_SCHEME_TYPES
        and len(scheme.loci) >= 50
    )
    if cluster_needs_cds and cgmlst_mode == "ultrafast" and cluster_index is not None:
        reps_fa = cluster_index.index_dir / "alleles.fasta"
        if reps_fa.is_file() and reps_fa.stat().st_size < _ULTRAFAST_CDS_MIN_REPS_BYTES:
            cluster_needs_cds = False
    needs_cds = (
        use_exact_hash_prefilter
        or cluster_needs_cds
        or (normalized_policy == "chewbbaca" and chew_cds_gate and all_single_fasta)
        or effective_cds_coordinates_out is not None
    )
    cds_training_file = (
        core._resolve_cgmlst_cds_training_file(
            allele_files=scheme.allele_files,
            sample_paths=[sample.path for sample in fasta_samples],
            mode=cds_prediction_mode,
        )
        if needs_cds and fasta_samples
        else None
    )
    # Pyrodigal's minimum gene length: chewBBACA uses the library default (90); gmlst
    # uses 100 elsewhere.  The constraint changes the start codon chosen at some loci.
    cds_min_gene_len = (
        90
        if fasta_samples
        and (chew_exact_mode or (normalized_policy == "chewbbaca" and chew_cds_gate))
        else 100
    )
    if effective_cds_coordinates_out is not None:
        core._write_cds_coordinates(
            samples=fasta_samples,
            output_path=effective_cds_coordinates_out,
            prediction_mode=cds_prediction_mode,
            training_file=cds_training_file,
            closed_ends=cds_closed_ends,
            cds_min_gene_len=cds_min_gene_len,
        )
    return cds_prediction_mode, cds_training_file, cds_closed_ends, cds_min_gene_len


def _setup_typing_config(
    core: Any,
    sample_paths: list[Path | SampleInput],
    scheme_name: str,
    backend: str,
    *,
    provider: str,
    scheme_type: str,
    cgmlst_mode: str,
    cache_root: Path | None,
    min_identity: float,
    min_coverage: float,
    min_depth: float,
    min_join_overlap: int = 10,
    force_reindex: bool = False,
    threads: int,
    count_same_copy: bool,
    prefilter_enabled: bool,
    prefilter_k: int,
    prefilter_top_n: int,
    prefilter_min_loci_fraction: float,
    cds_coordinates_out: Path | None,
    call_policy: str,
    chew_cds_gate: bool,
    write_cds_coordinates: bool = True,
) -> tuple[TypingContext, list[SampleInput]]:
    """Build the immutable shared :class:`TypingContext` and detected samples."""
    from gmlst.aligners import canonical_backend

    backend = canonical_backend(backend)
    cache = core.DatabaseCache(cache_root)
    normalized_policy, chew_cds_gate, chew_exact_mode = _normalize_call_policy(
        call_policy, chew_cds_gate
    )
    scheme = cache.ensure_scheme(
        scheme_name,
        provider=provider,
        scheme_type=scheme_type,
    )
    (
        mode_overrides,
        aligner,
        kma_fastq_mem_mode,
        minimap2_representative_main_alignment,
        ultrafast_second_pass_max_loci,
        minimap2_fasta_speed_profile,
    ) = _init_aligner_and_mode(
        core,
        backend=backend,
        scheme_type=scheme_type,
        cgmlst_mode=cgmlst_mode,
        threads=threads,
        count_same_copy=count_same_copy,
    )

    samples = [
        sample_path
        if isinstance(sample_path, SampleInput)
        else core.detect_sample(sample_path)
        for sample_path in sample_paths
    ]

    index_dir = cache.index_dir(scheme_name, backend, provider=provider)
    allele_fastas = list(scheme.allele_files.values())
    has_single_fasta = any(
        sample.input_type == "fasta" and sample.mate_path is None for sample in samples
    )
    # Explicitly set environment flags override the --cgmlst-mode preset so
    # users can force a faster (or stricter) prefilter combination than the
    # mode default; unset flags fall back to the mode preset.
    mm2_flag = core._minimap2_hash_prefilter_flag()
    minimap2_hash_prefilter_enabled = (
        mm2_flag if mm2_flag is not None else mode_overrides.minimap2_hash_prefilter
    )
    eh_flag = core._exact_hash_prefilter_flag()
    exact_hash_prefilter_enabled = (
        eh_flag if eh_flag is not None else mode_overrides.exact_hash_prefilter
    )
    legacy_cgmlst_forced = scheme_type in CGMLST_SCHEME_TYPES and (
        mm2_flag is True or eh_flag is True
    )
    cluster_mode = core._cluster_index_mode()
    cluster_min_alleles = core._cluster_index_min_alleles()
    use_cluster_index = (
        prefilter_enabled
        and (
            backend in {"minimap2", "blastn", "nucmer", "minibwa", "strobealign"}
            or (backend == "kma" and scheme_type in CGMLST_SCHEME_TYPES)
        )
        and has_single_fasta
        and cluster_mode != "off"
        and not legacy_cgmlst_forced
        and bool(scheme.allele_files)
        and (
            cluster_mode == "on"
            or core._scheme_exceeds_allele_threshold(
                scheme.allele_files,
                cluster_min_alleles,
            )
        )
    )

    effective_prefilter_top_n = (
        max(prefilter_top_n, 80) if backend == "minimap2" else prefilter_top_n
    )
    effective_prefilter_stride = 1

    if use_cluster_index:
        idx_state = _setup_clustered_state(
            core,
            scheme=scheme,
            scheme_name=scheme_name,
            provider=provider,
            backend=backend,
            aligner=aligner,
            cache=cache,
            force_reindex=force_reindex,
            threads=threads,
            count_same_copy=count_same_copy,
            minimap2_fasta_speed_profile=minimap2_fasta_speed_profile,
        )
    else:
        idx_state = _setup_standard_state(
            core,
            scheme=scheme,
            scheme_name=scheme_name,
            provider=provider,
            scheme_type=scheme_type,
            backend=backend,
            aligner=aligner,
            cache=cache,
            samples=samples,
            allele_fastas=allele_fastas,
            index_dir=index_dir,
            force_reindex=force_reindex,
            prefilter_enabled=prefilter_enabled,
            minimap2_hash_prefilter_enabled=minimap2_hash_prefilter_enabled,
            exact_hash_prefilter_enabled=exact_hash_prefilter_enabled,
            cluster_mode=cluster_mode,
        )
    if not idx_state.use_minimap2_hash_prefilter:
        minimap2_representative_main_alignment = False

    normalized_cgmlst_mode = cgmlst_mode.strip().lower()
    (
        cds_prediction_mode,
        cds_training_file,
        cds_closed_ends,
        cds_min_gene_len,
    ) = _resolve_cds_setup(
        core,
        scheme=scheme,
        samples=samples,
        scheme_type=scheme_type,
        normalized_policy=normalized_policy,
        chew_cds_gate=chew_cds_gate,
        chew_exact_mode=chew_exact_mode,
        all_single_fasta=has_single_fasta,
        use_exact_hash_prefilter=idx_state.use_exact_hash_prefilter,
        use_cluster_index=use_cluster_index,
        cluster_index=idx_state.cluster_index,
        cgmlst_mode=normalized_cgmlst_mode,
        cds_coordinates_out=cds_coordinates_out,
        write_cds_coordinates=write_cds_coordinates,
    )

    base_ctx = TypingContext(
        core=core,
        sample=None,
        scheme=scheme,
        backend=backend,
        aligner=aligner,
        cache=cache,
        cache_root=cache_root,
        scheme_name=scheme_name,
        provider=provider,
        mode_overrides=mode_overrides,
        cgmlst_mode=normalized_cgmlst_mode,
        scheme_type=scheme_type,
        use_prefilter=idx_state.use_prefilter,
        use_minimap2_hash_prefilter=idx_state.use_minimap2_hash_prefilter,
        use_exact_hash_prefilter=idx_state.use_exact_hash_prefilter,
        exact_hash_index=idx_state.exact_hash_index,
        allele_sequence_cache=idx_state.allele_sequence_cache,
        prefilter_alleles=idx_state.prefilter_alleles,
        minimap2_prefilter_representatives=idx_state.minimap2_prefilter_representatives,
        minimap2_prefilter_index_path=idx_state.minimap2_prefilter_index_path,
        prefilter_k=prefilter_k,
        effective_prefilter_top_n=effective_prefilter_top_n,
        effective_prefilter_stride=effective_prefilter_stride,
        prefilter_min_loci_fraction=prefilter_min_loci_fraction,
        index_dir=index_dir,
        index_path=idx_state.index_path,
        allele_fastas=allele_fastas,
        force_reindex=force_reindex,
        min_identity=min_identity,
        min_coverage=min_coverage,
        min_depth=min_depth,
        min_join_overlap=min_join_overlap,
        threads=threads,
        count_same_copy=count_same_copy,
        kma_fastq_mem_mode=kma_fastq_mem_mode,
        minimap2_representative_main_alignment=minimap2_representative_main_alignment,
        ultrafast_second_pass_max_loci=ultrafast_second_pass_max_loci,
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
        cds_min_gene_len=cds_min_gene_len,
        normalized_policy=normalized_policy,
        chew_cds_gate=chew_cds_gate,
        use_cluster_index=use_cluster_index,
        cluster_index=idx_state.cluster_index,
        cluster_stage1_aligner=idx_state.cluster_stage1_aligner,
    )
    return base_ctx, samples
