"""Alignment engine switch for gmlst backends.

``GMLST_ENGINE`` selects the implementation:

- ``gseek`` (default): gseek plans/parses the alignment;
- ``legacy``: the original aligner classes in :mod:`gmlst.aligners`;
- ``shadow``: run both, compare, log, and return legacy.

The switch uses :mod:`gseek.compat`. When gseek is not installed and the mode
was not requested explicitly, gmlst logs a warning and falls back to legacy so
that existing installations keep working.
"""

from __future__ import annotations

import functools
import importlib
import logging
import os
import time
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any, Literal, TypeVar

from gmlst.aligners.base import (
    Aligner,
    AlignmentResult,
    AlleleMatch,
    build_alignment_result,
    cap_fragments,
    select_best_matches,
    split_allele_id,
)
from gmlst.fasta_io import iter_fasta_records

logger = logging.getLogger(__name__)
_ENGINE_ENV = "GMLST_ENGINE"
_VALID_MODES = frozenset({"legacy", "gseek", "shadow"})
_DEFAULT_MODE = "gseek"
T = TypeVar("T")


@functools.lru_cache(maxsize=1)
def _resolver() -> Any:
    """Cache tool probes for one gmlst process."""
    execution = importlib.import_module("gseek.execution")
    return execution.ToolResolver()


class _LegacyMode:
    value = "legacy"


class _LegacyEngine:
    mode = _LegacyMode()

    def run(
        self,
        legacy: Callable[[], T],
        gseek: Callable[[], T],
        *,
        compare: Callable[[T, T], bool] | None = None,
    ) -> T:
        return legacy()


_LEGACY_ENGINE = _LegacyEngine()


@functools.lru_cache(maxsize=4)
def _compat_engine(mode: str) -> Any:
    """Cache ``gseek.compat.Engine`` per validated mode to avoid import locks."""
    compat = importlib.import_module("gseek.compat")
    return compat.Engine(mode, env_var=_ENGINE_ENV, logger=logger)


def engine() -> Any:
    """Return the engine switch, importing gseek for gseek/shadow modes."""
    raw = os.environ.get(_ENGINE_ENV, "").strip().lower()
    mode = raw or _DEFAULT_MODE
    if mode not in _VALID_MODES:
        raise RuntimeError(
            f"unknown GMLST_ENGINE={mode!r}; expected one of {sorted(_VALID_MODES)}"
        )
    if mode == "legacy":
        return _LEGACY_ENGINE
    try:
        return _compat_engine(mode)
    except ImportError as exc:
        if raw:
            raise RuntimeError(
                f"GMLST_ENGINE={raw} requires the gseek package "
                "(install it with `pip install gseek`)"
            ) from exc
        logger.warning(
            "gseek is not installed; falling back to the legacy alignment "
            "engine. Install it with `pip install gseek` to use the default "
            "gseek engine."
        )
        return _LEGACY_ENGINE


def engine_mode() -> str:
    return engine().mode.value


def _cached_split(cache: dict[str, tuple[str, str]], raw_id: str) -> tuple[str, str]:
    pair = cache.get(raw_id)
    if pair is None:
        pair = split_allele_id(raw_id)
        cache[raw_id] = pair
    return pair


class GseekAligner:
    """Aligner facade that dispatches legacy/gseek/shadow per call."""

    def __init__(self, name: str, legacy: Aligner) -> None:
        self._name = name
        self._legacy = legacy

    @property
    def name(self) -> str:
        return self._legacy.name

    @property
    def supports_fastq(self) -> bool:
        return self._legacy.supports_fastq

    def check_dependencies(self) -> None:
        self._legacy.check_dependencies()

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        # The legacy index is the allele FASTA materialization used by both
        # paths; gseek BLASTN is run in subject mode against the sample.
        return self._legacy.index(allele_fastas, index_dir)

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        def legacy() -> AlignmentResult:
            return self._legacy.align(sample, index_path, loci, input_type)

        def gseek() -> AlignmentResult:
            return _gseek_align(
                self._name,
                sample,
                index_path,
                loci,
                input_type,
                self._legacy,
                threads=getattr(self._legacy, "threads", 1),
            )

        return engine().run(legacy, gseek, compare=_same_alignment)


def _same_alignment(left: AlignmentResult, right: AlignmentResult) -> bool:
    def keys(result: AlignmentResult) -> list[tuple[Any, ...]]:
        return sorted(
            (
                match.locus,
                match.allele_id,
                round(match.identity, 3),
                round(match.coverage, 4),
                match.alignment_length,
                match.strand,
                match.query_contig,
                match.query_start,
                match.query_end,
            )
            for match in result.matches
        )

    return keys(left) == keys(right) and sorted(left.failed_loci) == sorted(
        right.failed_loci
    )


def _gseek_align(
    backend: str,
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
    legacy: Aligner,
    *,
    threads: int = 1,
) -> AlignmentResult:
    if backend == "blastn":
        return _gseek_blastn(
            sample, index_path, loci, input_type, legacy, threads=threads
        )
    if backend == "minimap2":
        return _gseek_minimap2(
            sample, index_path, loci, input_type, legacy, threads=threads
        )
    if backend == "nucmer":
        return _gseek_nucmer(sample, index_path, loci, input_type, threads=threads)
    if backend == "kma":
        return _gseek_kma(sample, index_path, loci, input_type, legacy, threads=threads)
    raise RuntimeError(f"unknown gmlst backend {backend!r}")


def _gseek_blastn(
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
    legacy: Aligner,
    *,
    threads: int = 1,
) -> AlignmentResult:
    if isinstance(sample, tuple):
        raise ValueError("BlastnAligner does not support paired input")
    if input_type != "fasta":
        raise ValueError("BlastnAligner does not support FASTQ input. Use kma backend.")

    gseek = importlib.import_module("gseek")
    sample_id = sample.stem.split(".")[0]
    alleles_fasta = index_path.parent / "alleles.fasta"
    blast_params: dict[str, Any] = {
        "task": "megablast",
        "evalue": 10.0,
        "dust": False,
        "min_identity": 80.0,
        "sseq": True,
    }
    count_same_copy = bool(getattr(legacy, "count_same_copy", False))
    started = time.perf_counter()
    iter_align = getattr(gseek, "iter_align", None)
    if iter_align is not None:
        from gseek.adapter import AlignRequest
        from gseek.index import IndexPolicy

        from gmlst._gseek_adapters import fast_blast_adapter, run_adapter_plan
        from gmlst._gseek_parsers import parse_blast_tsv_fast

        request = AlignRequest(
            query=(alleles_fasta,),
            target=(sample,),
            params=blast_params,
            threads=threads,
            index_policy=IndexPolicy.NONE,
        )
        with run_adapter_plan(fast_blast_adapter(), request, _resolver()) as tsv_path:
            best, capped = parse_blast_tsv_fast(
                tsv_path, loci, count_same_copy=count_same_copy
            )
        return build_alignment_result(
            sample_id=sample_id,
            backend="blastn",
            matches=best,
            fragments=capped,
            loci=loci,
            runtime_seconds=time.perf_counter() - started,
        )

    records: Iterable[Any] = gseek.align(
        backend="blast",
        query=alleles_fasta,
        target=sample,
        params=blast_params,
        index="none",
        resolver=_resolver(),
        record_manifest=False,
        threads=threads,
    ).records

    fragments = _blast_fragments(records, loci)
    copies: dict[tuple[str, str], set[tuple[str | None, int | None, int | None]]] = {}
    if count_same_copy:
        for frag in fragments:
            copies.setdefault((frag.locus, frag.allele_id), set()).add(
                (frag.query_contig, frag.query_start, frag.query_end)
            )
    best = [
        AlleleMatch(
            locus=frag.locus,
            allele_id=frag.allele_id,
            identity=frag.identity,
            coverage=frag.coverage,
            alignment_length=frag.alignment_length,
            score=frag.score,
            sequence=frag.sequence,
            strand=frag.strand,
            query_contig=frag.query_contig,
            query_start=frag.query_start,
            query_end=frag.query_end,
            copy_count=(
                max(1, len(copies.get((frag.locus, frag.allele_id), ())))
                if count_same_copy
                else 1
            ),
        )
        for frag in select_best_matches(fragments)
    ]
    return build_alignment_result(
        sample_id=sample_id,
        backend="blastn",
        matches=best,
        fragments=cap_fragments(fragments),
        loci=loci,
        runtime_seconds=time.perf_counter() - started,
    )


def _blast_fragments(records: Iterable[Any], loci: list[str]) -> list[AlleleMatch]:
    loci_set = set(loci)
    allele_id_cache: dict[str, tuple[str, str]] = {}
    fragments: list[AlleleMatch] = []
    for record in records:
        locus, allele_id = _cached_split(allele_id_cache, record.query_id)
        if locus not in loci_set:
            continue
        qlen = record.query_length or 0
        aln_len = record.aligned_length or 0
        coverage = aln_len / qlen if qlen else 0.0
        tstart = record.target_start or 0
        tend = record.target_end or 0
        fragments.append(
            AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=record.identity or 0.0,
                coverage=coverage,
                alignment_length=aln_len,
                score=record.bit_score or 0.0,
                sequence=getattr(record, "target_aligned", None),
                strand="-" if record.is_reverse else "+",
                query_contig=record.target_id,
                query_start=tstart + 1,
                query_end=tend,
                allele_length=qlen,
                allele_start=record.query_start or 0,
                allele_end=record.query_end or 0,
            )
        )
    return fragments


def _gseek_minimap2(
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
    legacy: Aligner,
    *,
    threads: int = 1,
) -> AlignmentResult:
    if input_type == "fastq":
        from gmlst.aligners._minimap2_fastq import align_fastq_minimap2

        resolved = _resolver().resolve("minimap2")
        mm2_bin = str(resolved) if resolved is not None else "minimap2"
        return align_fastq_minimap2(
            sample,
            index_path,
            loci,
            threads=threads,
            minimap2_bin=mm2_bin,
        )
    if isinstance(sample, tuple):
        raise ValueError("Minimap2Aligner does not support paired FASTA input")
    from gmlst.aligners.minimap2 import (
        _FASTA_PRESET,
        _FASTA_SPEED_PROFILES,
        _revcomp,
    )
    from gmlst.readers.sample import SampleInput

    gseek = importlib.import_module("gseek")
    alleles = index_path / "alleles.fasta"
    secondary_enabled = bool(getattr(legacy, "secondary", False))
    params: dict[str, Any] = {
        "preset": _FASTA_PRESET,
        "secondary": "all" if secondary_enabled else "no",
        "cigar": bool(getattr(legacy, "fasta_emit_cigar", False)),
    }
    if secondary_enabled:
        params["N"] = int(getattr(legacy, "max_secondary", 20))
        params["p"] = float(getattr(legacy, "secondary_min_ratio", 0.8))
    min_dp_score = getattr(legacy, "min_dp_score", None)
    if min_dp_score is not None:
        params["s"] = int(min_dp_score)
    profile = getattr(legacy, "fasta_speed_profile", "default")
    speed = _FASTA_SPEED_PROFILES.get(profile, [])
    for flag, value in zip(speed[::2], speed[1::2], strict=True):
        params[flag.lstrip("-")] = value

    started = time.perf_counter()
    iter_align = getattr(gseek, "iter_align", None)
    if iter_align is not None:
        from gseek.adapter import AlignRequest
        from gseek.index import IndexPolicy

        from gmlst._gseek_adapters import fast_minimap2_adapter, run_adapter_plan
        from gmlst._gseek_parsers import parse_minimap2_paf_fast

        request = AlignRequest(
            query=(alleles,),
            target=(sample,),
            params=params,
            threads=threads,
            index_policy=IndexPolicy.NONE,
        )
        with run_adapter_plan(
            fast_minimap2_adapter(), request, _resolver()
        ) as paf_path:
            best, capped = parse_minimap2_paf_fast(paf_path, loci, sample)
        return build_alignment_result(
            sample_id=SampleInput.from_path(sample).sample_id,
            backend="minimap2",
            matches=best,
            fragments=capped,
            loci=loci,
            runtime_seconds=time.perf_counter() - started,
        )

    records: Iterable[Any] = gseek.align(
        backend="minimap2",
        query=alleles,
        target=sample,
        params=params,
        index="none",
        resolver=_resolver(),
        record_manifest=False,
        threads=threads,
    ).records

    loci_set = set(loci)
    allele_id_cache: dict[str, tuple[str, str]] = {}
    fragments: list[AlleleMatch] = []
    for record in records:
        locus, allele_id = _cached_split(allele_id_cache, record.query_id)
        if locus not in loci_set:
            continue
        qlen = record.query_length or 0
        qstart = record.query_start or 0
        qend = record.query_end or 0
        raw_nm = record.tags.get("NM")
        nm = int(raw_nm) if raw_nm is not None else 0
        nmatch = record.matches or 0
        total = nmatch + nm
        identity = nmatch / total * 100.0 if total else 0.0
        coverage = (qend - qstart) / qlen if qlen else 0.0
        tstart = record.target_start or 0
        tend = record.target_end or 0
        fragments.append(
            AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=identity,
                coverage=coverage,
                strand="-" if record.is_reverse else "+",
                alignment_length=record.aligned_length or 0,
                score=identity * coverage,
                query_contig=record.target_id,
                query_contig_length=record.target_length,
                query_start=min(tstart, tend),
                query_end=max(tstart, tend),
                allele_length=qlen,
                allele_start=min(qstart, qend),
                allele_end=max(qstart, qend),
            )
        )
    best = [
        AlleleMatch(
            locus=frag.locus,
            allele_id=frag.allele_id,
            identity=frag.identity,
            coverage=frag.coverage,
            strand=frag.strand,
            alignment_length=frag.alignment_length,
            score=frag.score,
            query_contig=frag.query_contig,
            query_contig_length=frag.query_contig_length,
            query_start=min(frag.query_start or 0, frag.query_end or 0),
            query_end=max(frag.query_start or 0, frag.query_end or 0),
            allele_length=frag.allele_length,
            allele_start=min(frag.allele_start or 0, frag.allele_end or 0),
            allele_end=max(frag.allele_start or 0, frag.allele_end or 0),
        )
        for frag in select_best_matches(fragments)
    ]
    capped = cap_fragments(fragments)
    if capped:
        contigs = dict(iter_fasta_records(sample))
        for frag in capped:
            block = contigs.get(frag.query_contig or "")
            if (
                block is not None
                and frag.query_start is not None
                and frag.query_end is not None
            ):
                frag.sequence = block[frag.query_start : frag.query_end]
                if frag.strand == "-":
                    frag.sequence = _revcomp(frag.sequence)
    return build_alignment_result(
        sample_id=SampleInput.from_path(sample).sample_id,
        backend="minimap2",
        matches=best,
        fragments=capped,
        loci=loci,
        runtime_seconds=time.perf_counter() - started,
    )


def _gseek_nucmer(
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
    *,
    threads: int = 1,
) -> AlignmentResult:
    if isinstance(sample, tuple):
        raise ValueError("NucmerAligner does not support paired input")
    if input_type != "fasta":
        raise ValueError("NucmerAligner does not support FASTQ input. Use kma backend.")
    gseek = importlib.import_module("gseek")
    nucmer_params = {"maxmatch": True, "min_cluster": 20, "min_match": 20}
    started = time.perf_counter()
    iter_align = getattr(gseek, "iter_align", None)
    if iter_align is not None:
        from gmlst._gseek_adapters import disabled_index_store, shared_executor

        records: Iterable[Any] = iter_align(
            backend="mummer",
            query=index_path,
            target=sample,
            params=nucmer_params,
            index="none",
            resolver=_resolver(),
            executor=shared_executor(),
            store=disabled_index_store(),
            prepare_refs=False,
            threads=threads,
        )
    else:
        records = gseek.align(
            backend="mummer",
            query=index_path,
            target=sample,
            params=nucmer_params,
            index="none",
            resolver=_resolver(),
            record_manifest=False,
            threads=threads,
        ).records

    loci_set = set(loci)
    allele_id_cache: dict[str, tuple[str, str]] = {}
    best: dict[tuple[str, str], AlleleMatch] = {}
    for record in records:
        locus, allele_id = _cached_split(allele_id_cache, record.query_id)
        if locus not in loci_set:
            continue
        coverage = record.query_coverage or 0.0
        identity = record.identity or 0.0
        key = (locus, allele_id)
        existing = best.get(key)
        if (
            existing is None
            or identity > existing.identity
            or (identity == existing.identity and coverage > existing.coverage)
        ):
            best[key] = AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=identity,
                coverage=coverage,
                alignment_length=record.aligned_length or 0,
                score=identity * coverage / 100.0,
            )
    matches = list(best.values())
    called = {match.locus for match in matches}
    return AlignmentResult(
        sample_id=sample.stem.split(".")[0],
        matches=matches,
        failed_loci=[locus for locus in loci if locus not in called],
        backend="nucmer",
        runtime_seconds=time.perf_counter() - started,
    )


def _gseek_kma(
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
    legacy: Aligner,
    *,
    threads: int = 1,
) -> AlignmentResult:
    from gmlst.readers.sample import SampleInput

    gseek = importlib.import_module("gseek")
    sample_path = sample[0] if isinstance(sample, tuple) else sample
    base_params: dict[str, Any] = (
        {"mem_mode": True}
        if input_type == "fastq" and getattr(legacy, "fastq_mem_mode", False)
        else {}
    )
    has_prebuilt_db = (index_path / "kma_db.name").is_file()
    started = time.perf_counter()
    iter_align = getattr(gseek, "iter_align", None)
    if iter_align is not None:
        if has_prebuilt_db:
            from gseek.adapter import AlignRequest
            from gseek.index import IndexPolicy
            from gseek.types import InputKind

            from gmlst._gseek_adapters import fast_kma_adapter, run_adapter_plan
            from gmlst._gseek_parsers import parse_kma_res_fast
            from gmlst.aligners._kma_consensus import refine_kma_matches

            query_paths = sample if isinstance(sample, tuple) else (sample,)
            query_kind = InputKind.FASTA if input_type == "fasta" else InputKind.FASTQ
            request = AlignRequest(
                query=query_paths,
                target=(index_path / "alleles.fasta",),
                query_kind=query_kind,
                paired=isinstance(sample, tuple),
                params={**base_params, "external_db": str(index_path / "kma_db")},
                threads=threads,
                index_policy=IndexPolicy.NONE,
            )
            with run_adapter_plan(fast_kma_adapter(), request, _resolver()) as res_path:
                matches = parse_kma_res_fast(res_path, loci, input_type)
                matches = refine_kma_matches(
                    matches,
                    res_path=res_path,
                    alleles_fasta=index_path / "alleles.fasta",
                    loci=loci,
                    input_type=input_type,
                )
            called = {match.locus for match in matches}
            return AlignmentResult(
                sample_id=SampleInput.from_path(sample_path).sample_id,
                matches=matches,
                failed_loci=[locus for locus in loci if locus not in called],
                backend="kma",
                runtime_seconds=time.perf_counter() - started,
            )

        from gmlst._gseek_adapters import fast_kma_adapter, shared_executor

        records: Iterable[Any] = iter_align(
            adapter=fast_kma_adapter(),
            query=sample,
            target=index_path / "alleles.fasta",
            query_kind=input_type,
            paired=isinstance(sample, tuple),
            params=base_params,
            index="auto",
            resolver=_resolver(),
            executor=shared_executor(),
            prepare_refs=False,
            threads=threads,
        )
    else:
        records = gseek.align(
            backend="kma",
            query=sample,
            target=index_path / "alleles.fasta",
            query_kind=input_type,
            paired=isinstance(sample, tuple),
            params=base_params,
            index="auto",
            resolver=_resolver(),
            record_manifest=False,
            threads=threads,
        ).records

    loci_set = set(loci)
    allele_id_cache: dict[str, tuple[str, str]] = {}
    matches: list[AlleleMatch] = []
    for record in records:
        locus, allele_id = _cached_split(allele_id_cache, record.target_id)
        if locus not in loci_set:
            continue
        matches.append(
            AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=record.identity or 0.0,
                coverage=record.target_coverage or 0.0,
                score=record.score or 0.0,
                depth=record.depth if input_type == "fastq" else None,
                alignment_length=record.target_length or 0,
            )
        )
    called = {match.locus for match in matches}
    return AlignmentResult(
        sample_id=SampleInput.from_path(sample_path).sample_id,
        matches=matches,
        failed_loci=[locus for locus in loci if locus not in called],
        backend="kma",
        runtime_seconds=time.perf_counter() - started,
    )


__all__ = ["GseekAligner", "engine", "engine_mode"]
