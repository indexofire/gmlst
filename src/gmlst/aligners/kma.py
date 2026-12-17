"""KMA alignment backend powered by gseek.

Supports raw FASTQ reads (single-end and paired-end) as well as assemblies:
* ``index`` — enforces a host-RAM pre-flight guard, merges allele FASTAs,
  and runs ``kma index`` once per scheme.
* ``align`` — executes KMA via gseek's fast adapter, parses ``.res`` hits
  with :func:`gmlst._gseek_parsers.parse_kma_res_fast`, and refines calls
  using :func:`gmlst.aligners._kma_consensus.refine_kma_matches`.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any, Literal

import gseek
from gseek.adapter import AlignRequest
from gseek.index import IndexPolicy
from gseek.types import InputKind

from gmlst._gseek_adapters import (
    fast_kma_adapter,
    run_adapter_plan,
    shared_executor,
    tool_resolver,
)
from gmlst._gseek_parsers import parse_kma_res_fast, split_cached
from gmlst.aligners._kma_consensus import refine_kma_matches
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.fasta_io import merge_fasta_files
from gmlst.readers.sample import SampleInput

# Empirically, ``kma index`` dense 16-mer hash tables consume ~5.5x-6x the raw
# uncompressed allele FASTA bytes (e.g. 1.5 GB -> 9.4 GB; 13.4 GB -> >55 GB).
_KMA_INDEX_RAM_MULTIPLIER = 5.5
_KMA_MIN_GUARD_INPUT_BYTES = 512 * 1024 * 1024  # Only guard >= 512 MiB schemes
_KMA_HOST_RAM_SAFETY_FRACTION = 0.80

# Re-exported for parser unit tests.
_parse_kma_res = parse_kma_res_fast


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


class KmaAligner:
    """MLST/cgMLST aligner using KMA via gseek (raw FASTQ reads and assemblies)."""

    def __init__(self, threads: int = 1, **kwargs) -> None:
        self.threads = threads
        self.fastq_mem_mode = bool(kwargs.get("fastq_mem_mode", False))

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
        has_prebuilt_db = (index_path / "kma_db.name").is_file()
        started = time.perf_counter()

        if has_prebuilt_db:
            query_paths = sample if isinstance(sample, tuple) else (sample,)
            query_kind = InputKind.FASTA if input_type == "fasta" else InputKind.FASTQ
            request = AlignRequest(
                query=query_paths,
                target=(index_path / "alleles.fasta",),
                query_kind=query_kind,
                paired=isinstance(sample, tuple),
                params={**base_params, "external_db": str(index_path / "kma_db")},
                threads=self.threads,
                index_policy=IndexPolicy.NONE,
            )
            with run_adapter_plan(
                fast_kma_adapter(), request, tool_resolver()
            ) as res_path:
                matches = parse_kma_res_fast(res_path, loci, input_type)
                matches = refine_kma_matches(
                    matches,
                    res_path=res_path,
                    alleles_fasta=index_path / "alleles.fasta",
                    loci=loci,
                    input_type=input_type,
                )
        else:
            records = gseek.iter_align(
                adapter=fast_kma_adapter(),
                query=sample,
                target=index_path / "alleles.fasta",
                query_kind=input_type,
                paired=isinstance(sample, tuple),
                params=base_params,
                index="auto",
                resolver=tool_resolver(),
                executor=shared_executor(),
                prepare_refs=False,
                threads=self.threads,
            )
            loci_set = set(loci)
            matches = []
            for record in records:
                locus, allele_id = split_cached(record.target_id)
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
            sample_id=sample_id,
            matches=matches,
            failed_loci=[locus for locus in loci if locus not in called],
            backend=self.name,
            runtime_seconds=time.perf_counter() - started,
        )
