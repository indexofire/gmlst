"""Read assembly for scheme-free typing — megahit wrapper with FASTA fallback."""

from __future__ import annotations

import logging
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from gmlst.readers.fastq import FastqReader

logger = logging.getLogger(__name__)
_FALLBACK_CHUNK_SIZE = 1000


class MegahitAssembler:
    """Assemble FASTQ reads into contigs for tgMLST, with optional fallback."""

    def __init__(
        self,
        min_contig_len: int = 500,
        preset: str = "meta-sensitive",
        megahit_bin: str = "megahit",
        allow_fallback: bool = False,
        retries: int = 1,
        timeout_sec: float | None = 600.0,
        *,
        enable_fallback: bool | None = None,
    ) -> None:
        self.min_contig_len = min_contig_len
        self.preset = preset
        self.megahit_bin = megahit_bin
        self.allow_fallback = (
            enable_fallback if enable_fallback is not None else allow_fallback
        )
        self.retries = max(1, retries)
        self.timeout_sec = timeout_sec

    @property
    def enable_fallback(self) -> bool:
        """Backwards-compatible alias for :attr:`allow_fallback`."""
        return self.allow_fallback

    @enable_fallback.setter
    def enable_fallback(self, value: bool) -> None:
        self.allow_fallback = value

    def assemble(
        self,
        sample_path: Path,
        sample_id: str,
        output_dir: Path,
        *,
        mate_path: Path | None = None,
        threads: int = 1,
    ) -> Path:
        """Assemble one sample (single-end or paired-end), returning contigs FASTA.

        Runs megahit (with retries and a timeout). Raises ``RuntimeError`` (or
        the underlying subprocess error) when megahit is missing, fails, or
        produces empty output unless ``allow_fallback=True`` is explicitly set.
        """
        output_dir.mkdir(parents=True, exist_ok=True)

        if shutil.which(self.megahit_bin) is None:
            if self.allow_fallback:
                return self._fallback_assemble(sample_path, sample_id, output_dir)
            raise RuntimeError(
                f"megahit executable '{self.megahit_bin}' not found in PATH; "
                "install megahit for schemefree FASTQ assembly"
            )

        sample_tmp = Path(tempfile.mkdtemp(prefix="megahit_", dir=output_dir))
        # MEGAHIT refuses to run when its -o directory already exists.
        run_dir = sample_tmp / "megahit"
        cmd = [self.megahit_bin]
        if mate_path is not None:
            cmd.extend(["-1", str(sample_path), "-2", str(mate_path)])
        else:
            cmd.extend(["-r", str(sample_path)])
        cmd.extend(
            [
                "-o",
                str(run_dir),
                "--min-contig-len",
                str(self.min_contig_len),
                "-t",
                str(max(1, threads)),
            ]
        )

        keep_tmp = False
        last_error: Exception | None = None
        try:
            for _ in range(self.retries):
                if run_dir.exists():
                    shutil.rmtree(run_dir, ignore_errors=True)
                try:
                    subprocess.run(
                        cmd,
                        check=True,
                        capture_output=True,
                        text=True,
                        timeout=self.timeout_sec,
                    )
                    contigs = run_dir / "final.contigs.fa"
                    if contigs.exists() and contigs.stat().st_size > 0:
                        keep_tmp = True
                        return contigs
                    last_error = RuntimeError(
                        f"megahit produced empty contigs for sample {sample_id}"
                    )
                except (
                    subprocess.CalledProcessError,
                    subprocess.TimeoutExpired,
                ) as err:
                    last_error = err
                    continue

            if not self.allow_fallback:
                if last_error is not None:
                    raise last_error
                raise RuntimeError(f"megahit failed for sample {sample_id}")

            logger.warning(
                "megahit failed for %s (%s); using heuristic fallback assembly.",
                sample_id,
                last_error,
            )
            return self._fallback_assemble(sample_path, sample_id, output_dir)
        finally:
            if not keep_tmp:
                shutil.rmtree(sample_tmp, ignore_errors=True)

    def _fallback_assemble(
        self, sample_path: Path, sample_id: str, output_dir: Path
    ) -> Path:
        output_dir.mkdir(parents=True, exist_ok=True)
        sample_tmp = Path(tempfile.mkdtemp(prefix="fallback_", dir=output_dir))
        out_fasta = sample_tmp / "assembly.fallback.contigs.fasta"
        keep_tmp = False
        try:
            reads = [r.sequence for r in FastqReader(sample_path).records()]
            contigs = [seq for seq in reads if len(seq) >= self.min_contig_len]

            if not contigs:
                merged = "".join(reads)
                if len(merged) >= self.min_contig_len:
                    chunk = max(self.min_contig_len, _FALLBACK_CHUNK_SIZE)
                    contigs = [
                        merged[i : i + chunk]
                        for i in range(0, len(merged), chunk)
                        if len(merged[i : i + chunk]) >= self.min_contig_len
                    ]

            if not contigs:
                contigs = ["A" * self.min_contig_len]

            header_prefix = re.sub(r"\s+", "_", sample_id).strip() or "sample"
            lines: list[str] = []
            for i, seq in enumerate(contigs, start=1):
                lines.append(f">{header_prefix}_contig_{i}")
                lines.append(seq)
            out_fasta.write_text("\n".join(lines) + "\n")
            keep_tmp = True
            return out_fasta
        finally:
            if not keep_tmp:
                shutil.rmtree(sample_tmp, ignore_errors=True)
