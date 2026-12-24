"""Exact-hash pre-resolution and legacy/representative prefilter alignment phases.

Separated from :mod:`gmlst.core.pipeline` so the main typing orchestrator stays
focused on sample dispatch and result assembly while candidate narrowing,
per-sample temporary index preparation, and representative-only alignment live
in one cohesive module.
"""

from __future__ import annotations

import contextlib
import dataclasses
import fcntl
import inspect
import threading
from collections import OrderedDict
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import Any

from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.core.types import TypingContext
from gmlst.kmer_prefilter import build_kmer_index
from gmlst.readers.sample import SampleInput
from gmlst.scheme_load_cache import _MEMO_LOCK, memo_store, register_memo

_KmerIndex = dict[int, list[tuple[str, str]]]
_PREBUILT_KMER_INDEX_MEMO: OrderedDict[
    tuple[int, int, int],
    tuple[object, _KmerIndex],
] = OrderedDict()
register_memo("prebuilt_kmer_index", _PREBUILT_KMER_INDEX_MEMO)
_PREBUILT_KMER_BUILD_LOCK = threading.RLock()


def _callable_accepts_kwargs(fn: Any, names: tuple[str, ...]) -> bool:
    """Return True if *fn* accepts every keyword argument in *names*."""
    try:
        params = inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False
    if any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values()):
        return True
    return all(
        name in params
        and params[name].kind
        in (
            inspect.Parameter.POSITIONAL_OR_KEYWORD,
            inspect.Parameter.KEYWORD_ONLY,
        )
        for name in names
    )


def _attach_ctx_kmer_index(
    ctx: TypingContext,
    key: tuple[int, int],
    index: _KmerIndex,
) -> None:
    existing = getattr(ctx, "_prebuilt_kmer_indexes", None)
    if isinstance(existing, dict):
        existing[key] = index
        return
    with contextlib.suppress(AttributeError, TypeError):
        # Frozen dataclass TypingContext supports object.__setattr__; ignore
        # slot-only test stubs that disallow ad-hoc attributes.
        object.__setattr__(ctx, "_prebuilt_kmer_indexes", {key: index})


def _get_or_build_prebuilt_kmer_index(
    ctx: TypingContext,
    *,
    alleles_source: Mapping[tuple[str, str], str] | None,
    nested_cache: Mapping[str, Mapping[str, str]] | None,
    k: int,
    stride: int,
) -> _KmerIndex | None:
    """Lazily build and cache a reusable full-scheme k-mer index.

    Caches on ``ctx._prebuilt_kmer_indexes`` (keyed by ``(k, stride)``) and
    in a bounded process memo keyed by the shared immutable allele mapping's
    object identity so evolved per-sample :class:`TypingContext` copies
    reuse the exact same prebuilt index across an entire batch.
    """
    cache_owner: object | None = (
        alleles_source if alleles_source is not None else nested_cache
    )
    if cache_owner is None:
        return None

    ctx_key = (k, stride)
    ctx_cache = getattr(ctx, "_prebuilt_kmer_indexes", None)
    if isinstance(ctx_cache, dict) and ctx_key in ctx_cache:
        return ctx_cache[ctx_key]

    memo_key = (id(cache_owner), k, stride)
    with _MEMO_LOCK:
        cached = _PREBUILT_KMER_INDEX_MEMO.get(memo_key)
        if cached is not None and cached[0] is cache_owner:
            _PREBUILT_KMER_INDEX_MEMO.move_to_end(memo_key)
            _attach_ctx_kmer_index(ctx, ctx_key, cached[1])
            return cached[1]

    with _PREBUILT_KMER_BUILD_LOCK:
        with _MEMO_LOCK:
            cached = _PREBUILT_KMER_INDEX_MEMO.get(memo_key)
            if cached is not None and cached[0] is cache_owner:
                _PREBUILT_KMER_INDEX_MEMO.move_to_end(memo_key)
                _attach_ctx_kmer_index(ctx, ctx_key, cached[1])
                return cached[1]

        flat_alleles: Mapping[tuple[str, str], str]
        if alleles_source is not None:
            flat_alleles = alleles_source
        else:
            assert nested_cache is not None
            flat_alleles = {
                (locus, allele_id): sequence
                for locus, alleles in nested_cache.items()
                for allele_id, sequence in alleles.items()
            }
        index = build_kmer_index(flat_alleles, k=k, stride=stride)
        with _MEMO_LOCK:
            memo_store(_PREBUILT_KMER_INDEX_MEMO, memo_key, (cache_owner, index))
            _PREBUILT_KMER_INDEX_MEMO.move_to_end(memo_key)
        _attach_ctx_kmer_index(ctx, ctx_key, index)
        return index


@contextlib.contextmanager
def _locked_index_dir(index_dir: Path | None) -> Iterator[None]:
    """Serialize full-index builds on *index_dir* across threads and processes.

    Places the lockfile in ``index_dir.parent`` so ``index_dir`` itself stays
    empty prior to index creation (preserving ``index_is_empty_impl``).
    Degrades gracefully to unlocked execution when the parent directory is
    read-only so prebuilt read-only caches remain usable.
    """
    if not isinstance(index_dir, Path):
        yield
        return
    lock_file = None
    try:
        index_dir.parent.mkdir(parents=True, exist_ok=True)
        lock_name = f".{index_dir.name or 'root'}.index.lock"
        lock_file = (index_dir.parent / lock_name).open("a+", encoding="utf-8")
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
    except OSError:
        if lock_file is not None:
            lock_file.close()
        yield
        return
    try:
        yield
    finally:
        try:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
        finally:
            lock_file.close()


def _ensure_full_index_locked(
    *,
    core_mod: Any,
    aligner: Any,
    backend: str,
    scheme_name: str,
    allele_fastas: list[Path] | None,
    index_dir: Path | None,
    force_reindex: bool,
) -> Path:
    """Invoke ``core_mod._ensure_full_index`` under a per-``index_dir`` file lock."""
    with _locked_index_dir(index_dir):
        return core_mod._ensure_full_index(
            aligner=aligner,
            backend=backend,
            scheme_name=scheme_name,
            allele_fastas=allele_fastas,
            index_dir=index_dir,
            force_reindex=force_reindex,
        )


def _cap_non_cigar_match(match: AlleleMatch, *, emitted_cigar: bool) -> AlleleMatch:
    """Cap non-CIGAR ``dv``-estimated 100% identities below 100%."""
    if emitted_cigar or match.identity < 100.0:
        return match
    capped_id = 99.9
    return dataclasses.replace(
        match,
        identity=capped_id,
        score=capped_id * match.coverage,
    )


def _resolve_exact_matches(
    ctx: TypingContext,
    core_mod: Any,
    sample: SampleInput,
) -> dict[str, AlleleMatch]:
    """Match sample CDS sequences against the exact-hash index when enabled."""
    exact_matches: dict[str, AlleleMatch] = {}
    if (
        sample.input_type == "fasta"
        and sample.mate_path is None
        and ctx.use_exact_hash_prefilter
        and ctx.exact_hash_index
    ):
        exact_matches = core_mod._resolve_exact_cds_matches(
            sample.path,
            ctx.exact_hash_index,
            sample_cache_root=getattr(ctx.cache, "root", ctx.cache_root),
            cds_prediction_mode=ctx.cds_prediction_mode,
            cds_training_file=ctx.cds_training_file,
            cds_closed_ends=ctx.cds_closed_ends,
        )
        if exact_matches:
            core_mod.logger.info(
                "Exact-hash pre-resolution matched %d loci for %s",
                len(exact_matches),
                sample.path.name,
            )
    return exact_matches


def _select_minimap2_candidate_fastas(
    ctx: TypingContext,
    core_mod: Any,
    sample: SampleInput,
    scheme: Any,
    candidates: dict[str, Any],
    exact_matches: dict[str, AlleleMatch],
    tmp: Path,
) -> list[Path]:
    """Select or materialize candidate FASTA files for minimap2 hash prefilter."""
    if (
        ctx.minimap2_representative_main_alignment
        and sample.input_type == "fasta"
        and bool(candidates)
    ):
        core_mod.logger.info(
            "Representative-only minimap2 main alignment enabled for %s",
            sample.path.name,
        )
        return []

    candidate_loci = set(candidates.keys()) - set(exact_matches.keys())
    overrides = ctx.mode_overrides
    candidate_top_n = (
        overrides.minimap2_hash_locus_top_n
        if overrides is not None and overrides.minimap2_hash_locus_top_n is not None
        else core_mod._minimap2_hash_locus_top_n()
    )
    if candidate_top_n > 0 and ctx.allele_sequence_cache is not None and candidate_loci:
        prefilter_fn = core_mod.prefilter_assembly_candidates
        if _callable_accepts_kwargs(prefilter_fn, ("prebuilt_index", "allowed_loci")):
            prebuilt_index = _get_or_build_prebuilt_kmer_index(
                ctx,
                alleles_source=None,
                nested_cache=ctx.allele_sequence_cache,
                k=ctx.prefilter_k,
                stride=ctx.effective_prefilter_stride,
            )
            ranked_candidates = prefilter_fn(
                allele_sequences={},
                assembly_sequences=core_mod._iter_fasta_sequences(sample.path),
                k=ctx.prefilter_k,
                top_n=candidate_top_n,
                stride=ctx.effective_prefilter_stride,
                prebuilt_index=prebuilt_index,
                allowed_loci=candidate_loci,
            )
        else:
            candidate_alleles = {
                (locus, allele_id): sequence
                for locus in candidate_loci
                for allele_id, sequence in ctx.allele_sequence_cache.get(
                    locus, {}
                ).items()
            }
            ranked_candidates = prefilter_fn(
                allele_sequences=candidate_alleles,
                assembly_sequences=core_mod._iter_fasta_sequences(sample.path),
                k=ctx.prefilter_k,
                top_n=candidate_top_n,
                stride=ctx.effective_prefilter_stride,
            )
        candidate_fastas = core_mod._write_candidate_fastas(
            ctx.allele_sequence_cache,
            ranked_candidates,
            tmp,
        )
        unresolved_candidate_loci = candidate_loci - set(ranked_candidates.keys())
        if unresolved_candidate_loci:
            candidate_fastas.extend(
                core_mod._select_candidate_locus_fastas(
                    scheme.allele_files,
                    unresolved_candidate_loci,
                )
            )
        core_mod.logger.info(
            "Minimap2 hash candidate narrowing retained %d/%d loci at top_n=%d",
            len(candidate_loci) - len(unresolved_candidate_loci),
            len(candidate_loci),
            candidate_top_n,
        )
        return candidate_fastas

    max_alleles = core_mod._candidate_max_alleles_per_locus()
    if max_alleles > 0 and ctx.allele_sequence_cache is not None:
        cap_dir = tmp / "capped"
        cap_dir.mkdir(parents=True, exist_ok=True)
        return core_mod._write_capped_candidate_fastas(
            ctx.allele_sequence_cache,
            candidate_loci,
            cap_dir,
            max_alleles,
        )
    return core_mod._select_candidate_locus_fastas(
        scheme.allele_files,
        candidate_loci,
    )


def _prepare_prefilter_index(
    ctx: TypingContext,
    core_mod: Any,
    sample: SampleInput,
    aligner: Any,
    backend: str,
    candidate_fastas: list[Path],
    representative_aln: AlignmentResult | None,
    index_path: Path | None,
    tmp: Path,
    *,
    use_representative_main: bool = False,
) -> tuple[Path | None, Path | None]:
    """Build a per-sample candidate index or fall back to the persistent full index."""
    if candidate_fastas:
        sample_index_dir = tmp / "idx"
        sample_index_dir.mkdir(parents=True, exist_ok=True)
        if backend == "minimap2" and sample.input_type == "fasta":
            core_mod._write_merged_fasta(
                candidate_fastas,
                sample_index_dir / "alleles.fasta",
            )
            core_mod.logger.info(
                "Prepared minimap2 FASTA candidate database for %s "
                "without building .mmi index (%d files)",
                sample.path.name,
                len(candidate_fastas),
            )
            return sample_index_dir, index_path

        index_start = core_mod.time.perf_counter()
        sample_index_path = aligner.index(candidate_fastas, sample_index_dir)
        index_elapsed = core_mod.time.perf_counter() - index_start
        core_mod.logger.info(
            "Candidate index build completed in %.3fs for %s (%d files)",
            index_elapsed,
            sample.path.name,
            len(candidate_fastas),
        )
        return sample_index_path, index_path

    if use_representative_main and representative_aln is not None:
        sample_index_path = (
            ctx.minimap2_prefilter_index_path
            if ctx.minimap2_prefilter_index_path is not None
            else ctx.index_dir
        )
        return sample_index_path, index_path

    if index_path is None:
        index_path = _ensure_full_index_locked(
            core_mod=core_mod,
            aligner=aligner,
            backend=backend,
            scheme_name=ctx.scheme_name,
            allele_fastas=ctx.allele_fastas,
            index_dir=ctx.index_dir,
            force_reindex=ctx.force_reindex,
        )
    core_mod.logger.info(
        "Using persistent full index for %s after prefilter fallback",
        sample.path.name,
    )
    return index_path, index_path


def _run_prefilter_phase(
    ctx: TypingContext,
    core_mod: Any,
    sample: SampleInput,
    scheme: Any,
    aligner: Any,
    backend: str,
    sample_source: Path | tuple[Path, Path],
    exact_matches: dict[str, AlleleMatch],
    index_path: Path | None,
) -> tuple[AlignmentResult, Path | None]:
    """Run candidate prefiltering and alignment for loci not yet exact-matched."""
    residual_loci = [locus for locus in scheme.loci if locus not in exact_matches]
    if not residual_loci:
        return (
            core_mod.AlignmentResult(
                sample_id=sample.sample_id,
                matches=[],
                failed_loci=[],
                backend=backend,
                runtime_seconds=0.0,
            ),
            index_path,
        )
    residual_set = set(residual_loci)

    with core_mod.temp_dir("gmlst_cgpf_") as tmp:
        prefilter_start = core_mod.time.perf_counter()
        representative_aln: AlignmentResult | None = None
        if ctx.use_minimap2_hash_prefilter:
            candidates, representative_aln = (
                core_mod._minimap2_representative_prefilter_candidates(
                    aligner=aligner,
                    sample_path=sample.path,
                    loci=scheme.loci,
                    representatives=ctx.minimap2_prefilter_representatives,
                    representative_index_path=ctx.minimap2_prefilter_index_path,
                    min_identity=ctx.min_identity,
                    min_coverage=0.8,
                )
            )
        else:
            prefilter_fn = core_mod.prefilter_assembly_candidates
            prefilter_alleles = ctx.prefilter_alleles or {}
            if _callable_accepts_kwargs(prefilter_fn, ("prebuilt_index",)) and (
                ctx.prefilter_alleles is not None
                or ctx.allele_sequence_cache is not None
            ):
                prebuilt_index = _get_or_build_prebuilt_kmer_index(
                    ctx,
                    alleles_source=ctx.prefilter_alleles,
                    nested_cache=ctx.allele_sequence_cache,
                    k=ctx.prefilter_k,
                    stride=ctx.effective_prefilter_stride,
                )
                candidates = prefilter_fn(
                    allele_sequences=prefilter_alleles,
                    assembly_sequences=core_mod._iter_fasta_sequences(sample.path),
                    k=ctx.prefilter_k,
                    top_n=ctx.effective_prefilter_top_n,
                    stride=ctx.effective_prefilter_stride,
                    prebuilt_index=prebuilt_index,
                )
            else:
                candidates = prefilter_fn(
                    allele_sequences=prefilter_alleles,
                    assembly_sequences=core_mod._iter_fasta_sequences(sample.path),
                    k=ctx.prefilter_k,
                    top_n=ctx.effective_prefilter_top_n,
                    stride=ctx.effective_prefilter_stride,
                )
        prefilter_elapsed = core_mod.time.perf_counter() - prefilter_start
        core_mod.logger.info(
            "Prefilter completed in %.3fs for %s (%d loci candidates)",
            prefilter_elapsed,
            sample.path.name,
            len(candidates),
        )
        if not core_mod._prefilter_is_confident(
            candidates,
            total_loci=len(scheme.loci),
            min_loci_fraction=ctx.prefilter_min_loci_fraction,
        ):
            candidates = {}

        use_representative_main = (
            bool(candidates)
            and ctx.use_minimap2_hash_prefilter
            and backend == "minimap2"
            and sample.input_type == "fasta"
            and ctx.minimap2_representative_main_alignment
            and representative_aln is not None
        )

        if ctx.use_minimap2_hash_prefilter:
            candidate_fastas = _select_minimap2_candidate_fastas(
                ctx, core_mod, sample, scheme, candidates, exact_matches, tmp
            )
        else:
            if exact_matches:
                candidates = {
                    locus: ranked
                    for locus, ranked in candidates.items()
                    if locus not in exact_matches
                }
            candidate_fastas = core_mod._write_candidate_fastas(
                ctx.allele_sequence_cache,
                candidates,
                tmp,
            )

        sample_index_path, index_path = _prepare_prefilter_index(
            ctx,
            core_mod,
            sample,
            aligner,
            backend,
            candidate_fastas,
            representative_aln,
            index_path,
            tmp,
            use_representative_main=use_representative_main,
        )

        align_start = core_mod.time.perf_counter()
        if residual_loci and use_representative_main and representative_aln is not None:
            emitted_cigar = bool(getattr(aligner, "fasta_emit_cigar", True))
            representative_matches = [
                _cap_non_cigar_match(match, emitted_cigar=emitted_cigar)
                for match in representative_aln.matches
                if match.locus in residual_set
            ]
            representative_fragments = [
                _cap_non_cigar_match(frag, emitted_cigar=emitted_cigar)
                for frag in getattr(representative_aln, "fragments", ())
                if frag.locus in residual_set
            ]
            matched_loci = {match.locus for match in representative_matches}
            aln = core_mod.AlignmentResult(
                sample_id=representative_aln.sample_id,
                matches=representative_matches,
                failed_loci=[
                    locus for locus in residual_loci if locus not in matched_loci
                ],
                backend=representative_aln.backend,
                runtime_seconds=representative_aln.runtime_seconds,
                fragments=representative_fragments,
            )
            core_mod.logger.info(
                "Using representative-only minimap2 main alignment for %s",
                sample.path.name,
            )
        elif residual_loci:
            aln = aligner.align(
                sample_source,
                sample_index_path,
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
    return aln, index_path
