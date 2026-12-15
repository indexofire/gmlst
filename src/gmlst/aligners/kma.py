"""KMA alignment backend.

Strategy
--------
The only backend that supports raw FASTQ reads as well as assemblies:

* ``index`` — merge all allele FASTAs and run ``kma index`` once per scheme.
* ``align`` — map single-end, paired-end (``-ipe``), or assembly (``-asm``)
  input against the shared template database; KMA reports the best
  consensus template per locus.

Output parsing
--------------
Results come from KMA's tabular ``.res`` file (the ``#`` header line
defines column names). Template identity and coverage arrive as
percentages and are normalised; read depth is kept only for FASTQ input.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import time
from pathlib import Path
from typing import Literal

from gmlst.aligners._kma_consensus import refine_kma_matches
from gmlst.aligners.base import AlignmentResult, AlleleMatch
from gmlst.fasta_io import merge_fasta_files
from gmlst.readers.sample import SampleInput
from gmlst.utils import temp_dir

# Empirically, ``kma index`` dense 16-mer hash tables consume ~5.5x-6x the raw
# uncompressed allele FASTA bytes (e.g. 1.5 GB -> 9.4 GB; 13.4 GB -> >55 GB).
_KMA_INDEX_RAM_MULTIPLIER = 5.5
_KMA_MIN_GUARD_INPUT_BYTES = 512 * 1024 * 1024  # Only guard >= 512 MiB schemes
_KMA_HOST_RAM_SAFETY_FRACTION = 0.80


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
            # Gzipped FASTAs expand roughly 3.5x on disk/merge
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
    """MLST aligner using KMA (raw FASTQ reads and assemblies)."""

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
        """Merge allele FASTAs and build a KMA template database.

        Runs ``kma index`` as a subprocess, writing ``alleles.fasta`` and
        the ``kma_db.*`` files into *index_dir*.

        Returns
        -------
        Path
            The index **directory** (the database prefix used by
            :meth:`align` is ``index_dir / "kma_db"``).
        """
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
        """Map reads or an assembly against the KMA template database.

        Paired FASTQ input uses ``-ipe``, single files ``-i``; assemblies
        add ``-asm``, FASTQ adds ``-ill`` (plus ``-mem_mode`` when
        enabled). KMA runs in a temporary directory (cleaned up
        afterwards) and the resulting ``.res`` file is parsed into
        :class:`AlleleMatch` entries — one per template hit.
        """
        sample_path = sample[0] if isinstance(sample, tuple) else sample
        sample_id = SampleInput.from_path(sample_path).sample_id
        t0 = time.perf_counter()

        db_prefix = index_path / "kma_db"
        with temp_dir("gmlst_kma_") as tmp_dir:
            out_prefix = tmp_dir / "kma_out"
            cmd = [
                "kma",
                "-o",
                str(out_prefix),
                "-tmp",
                f"{tmp_dir}/",
                "-t_db",
                str(db_prefix),
                "-t",
                str(max(1, self.threads)),
            ]
            if isinstance(sample, tuple):
                cmd.extend(["-ipe", str(sample[0]), str(sample[1])])
            else:
                cmd.extend(["-i", str(sample)])
            if input_type == "fasta":
                cmd.append("-asm")
            else:
                cmd.append("-ill")
                if self.fastq_mem_mode:
                    cmd.append("-mem_mode")
            subprocess.run(cmd, check=True, capture_output=True, text=True)

            res_file = out_prefix.with_suffix(".res")
            matches = _parse_kma_res(res_file, loci, input_type)
            matches = refine_kma_matches(
                matches,
                res_path=res_file,
                alleles_fasta=index_path / "alleles.fasta",
                loci=loci,
                input_type=input_type,
            )

        runtime = time.perf_counter() - t0
        called_loci = {m.locus for m in matches}
        failed = [loc for loc in loci if loc not in called_loci]
        return AlignmentResult(
            sample_id=sample_id,
            matches=matches,
            failed_loci=failed,
            backend=self.name,
            runtime_seconds=runtime,
        )


def _parse_kma_res(
    path: Path,
    loci: list[str],
    input_type: Literal["fasta", "fastq"],
) -> list[AlleleMatch]:
    loci_set = set(loci)
    results: list[AlleleMatch] = []
    with path.open() as fh:
        header: dict[str, int] | None = None
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#"):
                cols = line.lstrip("#").split("\t")
                header = {name: idx for idx, name in enumerate(cols)}
                continue
            if header is None:
                continue

            cols = line.split("\t")
            template = cols[header.get("Template", 0)]
            locus, allele_id = _split_template(template)
            if locus not in loci_set:
                continue

            template_id = float(cols[header.get("Template_Identity", 4)])
            template_cov = float(cols[header.get("Template_Coverage", 5)])
            q_id_idx = header.get("Query_Identity")
            q_cov_idx = header.get("Query_Coverage")
            if q_id_idx is not None and q_id_idx < len(cols):
                identity = min(template_id, float(cols[q_id_idx]))
            else:
                identity = template_id
            if q_cov_idx is not None and q_cov_idx < len(cols):
                coverage = min(template_cov, float(cols[q_cov_idx])) / 100.0
            else:
                coverage = template_cov / 100.0
            score = float(cols[header.get("Score", 1)])
            raw_depth = float(cols[header.get("Depth", 8)])
            depth = raw_depth if input_type == "fastq" else None
            template_len = int(float(cols[header.get("Template_length", 3)]))

            results.append(
                AlleleMatch(
                    locus=locus,
                    allele_id=allele_id,
                    identity=identity,
                    coverage=coverage,
                    score=score,
                    depth=depth,
                    alignment_length=template_len,
                )
            )

    return results


def _split_template(template: str) -> tuple[str, str]:
    if "_" in template:
        return tuple(template.rsplit("_", 1))  # type: ignore[return-value]  # rsplit(sep, 1) always yields exactly 2 elements when sep is present
    if "-" in template:
        return tuple(template.rsplit("-", 1))  # type: ignore[return-value]  # rsplit(sep, 1) always yields exactly 2 elements when sep is present
    return (template, "")
