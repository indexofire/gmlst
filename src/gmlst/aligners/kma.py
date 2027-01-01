"""KMA alignment backend powered by gseek.

Supports raw FASTQ reads (single-end and paired-end) as well as assemblies:
* ``index`` — enforces a host-RAM pre-flight guard, merges allele FASTAs,
  and runs ``kma index`` once per scheme.
* ``align`` — executes KMA via gseek's fast adapter, parses ``.res`` hits
  with :func:`gmlst._gseek_parsers.parse_kma_res_fast`, and refines calls
  using :func:`gmlst.aligners._kma_consensus.refine_kma_matches`.
"""

from __future__ import annotations

import contextlib
import dataclasses
import logging
import os
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any, Literal

import gseek
from gseek.adapter import AlignRequest
from gseek.errors import ExecutionError
from gseek.index import IndexPolicy
from gseek.types import InputKind

from gmlst._gseek_adapters import (
    fast_kma_adapter,
    run_adapter_plan,
    shared_executor,
    tool_resolver,
)
from gmlst._gseek_parsers import parse_kma_res_fast, split_cached
from gmlst.aligners._fasta_shred import max_allele_length_cached, shred_fasta_if_needed
from gmlst.aligners._kma_consensus import (
    _filter_low_ratio_secondary_hits,
    _lookup_fsa_for_match,
    _read_fsa_sequences,
    refine_kma_matches,
)
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.fasta_io import merge_fasta_files
from gmlst.readers.sample import SampleInput

# Empirically, ``kma index`` dense 16-mer hash tables consume ~5.5x-6x the raw
# uncompressed allele FASTA bytes (e.g. 1.5 GB -> 9.4 GB; 13.4 GB -> >55 GB).
_KMA_INDEX_RAM_MULTIPLIER = 5.5
_KMA_MIN_GUARD_INPUT_BYTES = 512 * 1024 * 1024  # Only guard >= 512 MiB schemes
_KMA_HOST_RAM_SAFETY_FRACTION = 0.80
_KMA_DB_REQUIRED_FILES = (
    "kma_db.name",
    "kma_db.length.b",
    "kma_db.seq.b",
    "kma_db.comp.b",
)
_KMA_FASTA_MIN_WINDOW = 50_000
_KMA_FASTA_MIN_OVERLAP = 1_500
_KMA_FASTA_MAX_OVERLAP = 12_000

# Re-exported for parser unit tests.
_parse_kma_res = parse_kma_res_fast

logger = logging.getLogger(__name__)


def _kma_fasta_window_size(default: int) -> int:
    """Initial shred window; ``GMLST_KMA_FASTA_WINDOW`` (bp) overrides the default.

    Users on KMA 1.7.x, whose ``-asm`` mode segfaults on some 50 kb windows, can
    start at a smaller window (e.g. 25000) to avoid the crash-then-retry cycle.
    """
    raw = os.getenv("GMLST_KMA_FASTA_WINDOW", "").strip()
    if not raw:
        return default
    try:
        override = int(raw)
    except ValueError:
        logger.warning("Ignoring invalid GMLST_KMA_FASTA_WINDOW=%r", raw)
        return default
    return override if override >= 1_000 else default


def _kma_fasta_window_plans(
    window_size: int, overlap: int, max_allele: int
) -> list[tuple[int, int]]:
    """Window/overlap fallbacks tried when KMA crashes on a shredded assembly.

    KMA 1.7.x can segfault inside ``-asm`` on one particular 50 kb window (the
    crash depends on the window's exact content and on the template DB, and
    disappears when the same sequence is cut differently). Each plan must stay
    wider than the longest allele plus two overlaps so intact alleles remain
    detectable inside a window.
    """
    floor = max(10_000, max_allele + 2 * overlap + 1_000)
    plans: list[tuple[int, int]] = [(window_size, overlap)]
    half = max(floor, window_size // 2)
    wider = min(_KMA_FASTA_MAX_OVERLAP, overlap * 2)
    if half < window_size:
        plans.append((half, overlap))
    if half < window_size and wider > overlap:
        plans.append((half, wider))
    quarter = max(floor, window_size // 4)
    if quarter < half:
        plans.append((quarter, wider))
    return plans


def _is_crashed_kma(exc: ExecutionError) -> bool:
    """True when the KMA child was killed by a signal (negative return code)."""
    return exc.returncode is not None and exc.returncode < 0


def _has_complete_kma_db(index_path: Path) -> bool:
    """Return True when all four required KMA DB files exist and are non-empty."""
    if not index_path.is_dir():
        return False
    for name in _KMA_DB_REQUIRED_FILES:
        artifact = index_path / name
        try:
            if not artifact.is_file() or artifact.stat().st_size == 0:
                return False
        except OSError:
            return False
    return True


def _host_available_ram_bytes() -> int | None:
    """Return host available (or total) RAM in bytes, or ``None`` if unknown."""
    meminfo = Path("/proc/meminfo")
    if meminfo.is_file():
        vals: dict[str, int] = {}
        try:
            for line in meminfo.read_text(encoding="utf-8").splitlines():
                parts = line.split()
                if len(parts) >= 2 and parts[0].endswith(":"):
                    vals[parts[0][:-1]] = int(parts[1]) * 1024
            avail = vals.get("MemAvailable") or vals.get("MemTotal")
            if avail and avail > 0:
                return avail
        except (OSError, ValueError):
            pass
    try:
        pages = os.sysconf("SC_PHYS_PAGES")
        page_size = os.sysconf("SC_PAGE_SIZE")
        if pages > 0 and page_size > 0:
            return int(pages * page_size)
    except (AttributeError, OSError, ValueError):
        pass
    return None


def _check_kma_index_memory_guard(allele_fastas: list[Path]) -> None:
    """Fail fast before ``kma index`` when estimated RAM exceeds host capacity."""
    if os.environ.get("GMLST_KMA_ALLOW_LARGE_INDEX", "").strip() == "1":
        return
    raw_bytes = 0
    for path in allele_fastas:
        try:
            size = path.stat().st_size
            raw_bytes += int(size * 3.5) if path.name.endswith(".gz") else size
        except OSError:
            continue
    if raw_bytes < _KMA_MIN_GUARD_INPUT_BYTES:
        return
    host_ram = _host_available_ram_bytes()
    if host_ram is None:
        return
    estimated = raw_bytes * _KMA_INDEX_RAM_MULTIPLIER
    safe_budget = host_ram * _KMA_HOST_RAM_SAFETY_FRACTION
    if estimated > safe_budget:
        gb = 1024.0**3
        raise MemoryError(
            f"kma index on {raw_bytes / gb:.1f} GB allele FASTA requires "
            f"~{estimated / gb:.1f} GB RAM, exceeding safe host budget "
            f"({safe_budget / gb:.1f} GB of {host_ram / gb:.1f} GB available). "
            "Use '--backend minimap2' (low-RAM clustered/SQLite index) or set "
            "GMLST_KMA_ALLOW_LARGE_INDEX=1 to override."
        )


def _attach_fasta_fsa_sequences(
    matches: list[AlleleMatch], res_path: Path | None
) -> list[AlleleMatch]:
    """Attach gap-stripped uppercase ``.fsa`` consensus sequences to FASTA hits."""
    if not matches or res_path is None:
        return matches
    fsa_path = res_path.with_suffix(".fsa")
    if not fsa_path.is_file():
        return matches
    needed_headers = {
        f"{m.locus}{sep}{m.allele_id}" for m in matches for sep in ("_", "-")
    }
    fsa_seqs = _read_fsa_sequences(fsa_path, needed_headers=needed_headers)
    if not fsa_seqs:
        return matches
    updated: list[AlleleMatch] = []
    for match in matches:
        raw = _lookup_fsa_for_match(fsa_seqs, match.locus, match.allele_id)
        if raw and raw.isupper():
            updated.append(dataclasses.replace(match, sequence=raw))
        else:
            updated.append(match)
    return updated


class KmaAligner:
    """MLST/cgMLST aligner using KMA via gseek (raw FASTQ reads and assemblies)."""

    supports_clustered_fastq: bool = True

    _MEMO_LIMIT = 4096

    def __init__(self, threads: int = 1, **kwargs: Any) -> None:
        self.threads = threads
        self.fastq_mem_mode = bool(kwargs.get("fastq_mem_mode", False))
        # sample path -> index of the shred window plan that last aligned it without
        # a KMA crash; cgMLST Stage-2 rescue re-aligns the same sample many times and
        # starts from the plan Stage-1 succeeded with instead of crashing again.
        self._window_plan_memo: dict[Path, int] = {}

    def align_fastq_clustered(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        cluster_index: Any,
        loci: list[str],
    ) -> AlignmentResult:
        """Align cgMLST/wgMLST FASTQ reads via modal + clustered KMA reps."""
        from gmlst.aligners._kma_fastq_clustered import align_fastq_kma_clustered

        return align_fastq_kma_clustered(
            sample=sample,
            index_dir=index_path,
            cluster_index=cluster_index,
            loci=loci,
            aligner=self,
            threads=self.threads,
        )

    @property
    def name(self) -> str:
        return "kma"

    @property
    def supports_fastq(self) -> bool:
        return True

    def check_dependencies(self) -> None:
        """Raise ``RuntimeError`` with build instructions if ``kma`` is missing."""
        if shutil.which("kma") is None:
            raise RuntimeError(
                "kma backend requires KMA binary. Install by source build: "
                "git clone https://github.com/genomicepidemiology/kma.git "
                "&& cd kma && make"
            )

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Merge allele FASTAs and build a KMA template database."""
        _check_kma_index_memory_guard(allele_fastas)
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta_files(allele_fastas, index_dir / "alleles.fasta")
        db_prefix = index_dir / "kma_db"

        subprocess.run(
            [
                "kma",
                "index",
                "-i",
                str(merged),
                "-o",
                str(db_prefix),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        return index_dir

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        """Map reads or an assembly against the KMA template database."""
        sample_path = sample[0] if isinstance(sample, tuple) else sample
        sample_id = SampleInput.from_path(sample_path).sample_id
        if not loci:
            return AlignmentResult(
                sample_id=sample_id,
                matches=[],
                failed_loci=[],
                backend=self.name,
                runtime_seconds=0.0,
            )
        base_params: dict[str, Any] = (
            {"mem_mode": True} if input_type == "fastq" and self.fastq_mem_mode else {}
        )
        alleles_fasta = (
            (index_path / "alleles.fasta") if index_path.is_dir() else index_path
        )
        has_prebuilt_db = _has_complete_kma_db(index_path)
        started = time.perf_counter()
        # KMA's -asm path enters a mutex-heavy multi-threaded queue for -t >= 2
        # that makes FASTA typing 1.7x-2.3x slower than lock-free -t 1.
        effective_threads = 1 if input_type == "fasta" else self.threads

        plans: list[tuple[int | None, int | None]] = [(None, None)]
        if input_type == "fasta" and isinstance(sample, Path) and sample.is_file():
            max_allele = (
                max_allele_length_cached(alleles_fasta)
                if alleles_fasta.is_file()
                else 2_000
            )
            overlap = max(
                _KMA_FASTA_MIN_OVERLAP,
                min(max_allele + 500, _KMA_FASTA_MAX_OVERLAP),
            )
            window_size = _kma_fasta_window_size(
                max(_KMA_FASTA_MIN_WINDOW, overlap * 4)
            )
            plans.clear()
            plans.extend(_kma_fasta_window_plans(window_size, overlap, max_allele))

        matches: list[AlleleMatch] = []
        first = 0
        if plans[0][0] is not None:
            first = min(self._window_plan_memo.get(sample_path, 0), len(plans) - 1)
        for attempt in range(first, len(plans)):
            window_size, overlap = plans[attempt]
            try:
                matches = self._align_once(
                    sample,
                    index_path,
                    loci,
                    input_type,
                    base_params,
                    alleles_fasta,
                    has_prebuilt_db,
                    effective_threads,
                    window_size,
                    overlap,
                )
                if plans[0][0] is not None:
                    if len(self._window_plan_memo) >= self._MEMO_LIMIT:
                        self._window_plan_memo.clear()
                    self._window_plan_memo[sample_path] = attempt
                break
            except ExecutionError as exc:
                # A signal-killed KMA (e.g. the 1.7.x -asm segfault on one
                # specific window) is retried with a different shred grid instead
                # of aborting the whole batch; any other failure propagates.
                if (
                    window_size is None
                    or not _is_crashed_kma(exc)
                    or attempt == len(plans) - 1
                ):
                    self._window_plan_memo.pop(sample_path, None)
                    raise
                next_window, next_overlap = plans[attempt + 1]
                logger.warning(
                    "kma crashed on %s (exit code %s); retrying with %d bp windows "
                    "and %d bp overlap",
                    sample_path.name,
                    exc.returncode,
                    next_window,
                    next_overlap,
                )

        called = {match.locus for match in matches}
        return AlignmentResult(
            sample_id=sample_id,
            matches=matches,
            failed_loci=[locus for locus in loci if locus not in called],
            backend=self.name,
            runtime_seconds=time.perf_counter() - started,
        )

    def _align_once(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
        base_params: dict[str, Any],
        alleles_fasta: Path,
        has_prebuilt_db: bool,
        effective_threads: int,
        window_size: int | None,
        overlap: int | None,
    ) -> list[AlleleMatch]:
        """One KMA alignment attempt under a given shred window plan."""
        with contextlib.ExitStack() as stack:
            effective_sample: Path | tuple[Path, Path] = sample
            if input_type == "fasta" and isinstance(sample, Path) and sample.is_file():
                assert window_size is not None and overlap is not None
                tmp_root = os.getenv("GMLST_TMPDIR") or None
                if tmp_root is not None:
                    Path(tmp_root).mkdir(parents=True, exist_ok=True)
                shred_dir = Path(
                    stack.enter_context(
                        tempfile.TemporaryDirectory(
                            prefix="gmlst-kma-shred-", dir=tmp_root
                        )
                    )
                )
                effective_sample, _ = shred_fasta_if_needed(
                    sample,
                    shred_dir / "shred.fna",
                    max_contig_len=window_size,
                    window_size=window_size,
                    overlap=overlap,
                )

            if has_prebuilt_db:
                query_paths = (
                    effective_sample
                    if isinstance(effective_sample, tuple)
                    else (effective_sample,)
                )
                query_kind = (
                    InputKind.FASTA if input_type == "fasta" else InputKind.FASTQ
                )
                request = AlignRequest(
                    query=query_paths,
                    target=(alleles_fasta,),
                    query_kind=query_kind,
                    paired=isinstance(effective_sample, tuple),
                    params={**base_params, "external_db": str(index_path / "kma_db")},
                    threads=effective_threads,
                    index_policy=IndexPolicy.NONE,
                )
                with run_adapter_plan(
                    fast_kma_adapter(), request, tool_resolver()
                ) as res_path:
                    matches = parse_kma_res_fast(res_path, loci, input_type)
                    if input_type == "fasta":
                        matches = _attach_fasta_fsa_sequences(matches, res_path)
                    matches = refine_kma_matches(
                        matches,
                        res_path=res_path,
                        alleles_fasta=alleles_fasta,
                        loci=loci,
                        input_type=input_type,
                    )
            else:
                _check_kma_index_memory_guard([alleles_fasta])
                tmp_root = os.getenv("GMLST_TMPDIR") or None
                if tmp_root is not None:
                    Path(tmp_root).mkdir(parents=True, exist_ok=True)
                with tempfile.TemporaryDirectory(
                    prefix="gmlst-kma-fallback-", dir=tmp_root
                ) as fallback_tmp:
                    records = gseek.iter_align(
                        adapter=fast_kma_adapter(),
                        query=effective_sample,
                        target=alleles_fasta,
                        query_kind=input_type,
                        paired=isinstance(effective_sample, tuple),
                        params=base_params,
                        index="auto",
                        work_dir=fallback_tmp,
                        keep_work=True,
                        resolver=tool_resolver(),
                        executor=shared_executor(),
                        prepare_refs=False,
                        threads=effective_threads,
                    )
                    loci_set = set(loci)
                    matches = []
                    for record in records:
                        locus, allele_id = split_cached(record.target_id)
                        if locus not in loci_set:
                            continue
                        t_id = record.identity if record.identity is not None else 0.0
                        q_id_raw = (
                            record.tags.get("query_identity") if record.tags else None
                        )
                        identity = t_id
                        if q_id_raw is not None:
                            try:
                                identity = min(t_id, float(q_id_raw))
                            except ValueError:
                                identity = t_id
                        t_cov = (
                            record.target_coverage
                            if record.target_coverage is not None
                            else 0.0
                        )
                        coverage = (
                            min(t_cov, record.query_coverage)
                            if record.query_coverage is not None
                            else t_cov
                        )
                        matches.append(
                            AlleleMatch(
                                locus=locus,
                                allele_id=allele_id,
                                identity=identity,
                                coverage=coverage,
                                score=record.score or 0.0,
                                depth=record.depth if input_type == "fastq" else None,
                                alignment_length=record.target_length or 0,
                            )
                        )
                    res_path = next(Path(fallback_tmp).rglob("*.res"), None)
                    if res_path is not None:
                        if input_type == "fasta":
                            matches = _attach_fasta_fsa_sequences(matches, res_path)
                        matches = refine_kma_matches(
                            matches,
                            res_path=res_path,
                            alleles_fasta=alleles_fasta,
                            loci=loci,
                            input_type=input_type,
                        )
                    else:
                        if input_type == "fastq":
                            matches = _filter_low_ratio_secondary_hits(matches)
                        matches = refine_kma_matches(
                            matches,
                            res_path=Path(fallback_tmp) / "out.res",
                            alleles_fasta=alleles_fasta,
                            loci=loci,
                            input_type=input_type,
                        )

        return matches
