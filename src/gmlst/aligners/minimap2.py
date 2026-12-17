"""minimap2 alignment backend powered by gseek (FASTA) and pileup consensus (FASTQ).

Strategy
--------
FASTA input (assembled genome):
    Preset ``asm5`` via gseek's direct minimap2 PAF adapter and single-pass
    :func:`gmlst._gseek_parsers.parse_minimap2_paf_fast` parser.

FASTQ input (raw short reads):
    Preset ``sr`` with ``-k 15 -w 5 --end-bonus 20 --sam-hit-only`` against
    one modal representative allele per locus, followed by soft-clip-aware
    pileup consensus reconstruction and exact-hash allele resolution.
"""

from __future__ import annotations

import logging
import os
import sys
import time
from pathlib import Path
from typing import Any, Literal

from gseek.adapter import AlignRequest
from gseek.errors import ToolNotFoundError
from gseek.index import IndexPolicy

from gmlst._gseek_adapters import (
    fast_minimap2_adapter,
    run_adapter_plan,
    tool_resolver,
)
from gmlst._gseek_parsers import parse_minimap2_paf_fast
from gmlst.aligners._minimap2_fastq import align_fastq_minimap2
from gmlst.aligners.base import AlignmentResult, build_alignment_result
from gmlst.fasta_io import merge_fasta_files
from gmlst.readers.sample import SampleInput
from gmlst.utils import require_tool, run_cmd

logger = logging.getLogger(__name__)

_COMPLEMENT = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")


def _revcomp(seq: str) -> str:
    """Reverse-complement a nucleotide string."""
    return seq.translate(_COMPLEMENT)[::-1]


_FASTA_PRESET = os.getenv("GMLST_MINIMAP2_FASTA_PRESET", "asm5")
_FASTA_SPEED_PROFILES: dict[str, list[str]] = {
    "default": [],
    "fast": ["-w", "15", "-e", "1000", "-K", "1G"],
    "ultrafast": [
        "-w",
        "15",
        "-e",
        "1000",
        "-f",
        "0.001",
        "-U",
        "50,1000",
        "-K",
        "1G",
    ],
}

# Re-exported for parser golden tests.
_parse_paf = parse_minimap2_paf_fast


class Minimap2Aligner:
    """MLST/cgMLST aligner using minimap2 (FASTA assemblies and FASTQ reads)."""

    def __init__(self, threads: int = 1, **kwargs) -> None:
        self.threads = threads
        raw_fasta_emit_cigar = kwargs.get(
            "fasta_emit_cigar",
            os.getenv("GMLST_MINIMAP2_FASTA_EMIT_CIGAR", "1"),
        )
        if isinstance(raw_fasta_emit_cigar, bool):
            self.fasta_emit_cigar = raw_fasta_emit_cigar
        else:
            self.fasta_emit_cigar = str(raw_fasta_emit_cigar).strip().lower() in {
                "1",
                "true",
                "yes",
                "on",
            }
        requested_speed_profile = (
            str(
                kwargs.get(
                    "fasta_speed_profile",
                    os.getenv("GMLST_MINIMAP2_FASTA_SPEED_PROFILE", "default"),
                )
            )
            .strip()
            .lower()
        )
        if requested_speed_profile not in _FASTA_SPEED_PROFILES:
            logger.warning(
                "Unknown minimap2 FASTA speed profile '%s', falling back to 'default'.",
                requested_speed_profile,
            )
            requested_speed_profile = "default"
        self.fasta_speed_profile = requested_speed_profile
        self.secondary = bool(kwargs.get("secondary", False))
        self.max_secondary = int(kwargs.get("max_secondary", 20))
        self.secondary_min_ratio = float(kwargs.get("secondary_min_ratio", 0.8))
        raw_min_dp = kwargs.get("min_dp_score")
        self.min_dp_score: int | None = (
            int(raw_min_dp) if raw_min_dp is not None else None
        )

    @property
    def name(self) -> str:
        return "minimap2"

    @property
    def supports_fastq(self) -> bool:
        return True

    def check_dependencies(self) -> None:
        require_tool("minimap2")

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Merge allele FASTAs and build a minimap2 index."""
        require_tool("minimap2")
        index_dir.mkdir(parents=True, exist_ok=True)

        merged = index_dir / "alleles.fasta"
        if not merged.exists():
            merge_fasta_files(allele_fastas, merged)

        mmi = index_dir / "alleles.asm5.mmi"
        if not mmi.exists():
            logger.info("Building minimap2 index (%s) at %s …", _FASTA_PRESET, mmi)
            run_cmd(
                [
                    "minimap2",
                    "-x",
                    _FASTA_PRESET,
                    "-d",
                    str(mmi),
                    str(merged),
                ]
            )
        return index_dir

    def _build_fasta_params(self) -> dict[str, Any]:
        params: dict[str, Any] = {
            "preset": _FASTA_PRESET,
            "secondary": "all" if self.secondary else "no",
            "cigar": bool(self.fasta_emit_cigar),
        }
        if self.secondary:
            params["N"] = int(self.max_secondary)
            params["p"] = float(self.secondary_min_ratio)
        if self.min_dp_score is not None:
            params["s"] = int(self.min_dp_score)
        speed = _FASTA_SPEED_PROFILES.get(self.fasta_speed_profile, [])
        for flag, value in zip(speed[::2], speed[1::2], strict=True):
            params[flag.lstrip("-")] = value
        return params

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        """Align an assembly or FASTQ reads against the prebuilt allele index."""
        if not loci:
            sample_path = sample[0] if isinstance(sample, tuple) else sample
            return build_alignment_result(
                sample_id=SampleInput.from_path(sample_path).sample_id,
                backend=self.name,
                matches=[],
                fragments=[],
                loci=[],
                runtime_seconds=0.0,
            )

        if input_type == "fastq":
            mm2_bin = "minimap2"
            try:
                resolved = tool_resolver().resolve("minimap2")
                if resolved is not None:
                    mm2_bin = str(resolved)
            except ToolNotFoundError:
                candidate = Path(sys.executable).parent / "minimap2"
                if candidate.is_file():
                    mm2_bin = str(candidate)
            return align_fastq_minimap2(
                sample,
                index_path,
                loci,
                threads=self.threads,
                minimap2_bin=mm2_bin,
            )

        if isinstance(sample, tuple):
            raise ValueError("Minimap2Aligner does not support paired FASTA input")

        alleles = index_path / "alleles.fasta"
        started = time.perf_counter()
        request = AlignRequest(
            query=(alleles,),
            target=(sample,),
            params=self._build_fasta_params(),
            threads=self.threads,
            index_policy=IndexPolicy.NONE,
        )
        with run_adapter_plan(
            fast_minimap2_adapter(), request, tool_resolver()
        ) as paf_path:
            best, capped = parse_minimap2_paf_fast(paf_path, loci, sample)

        return build_alignment_result(
            sample_id=SampleInput.from_path(sample).sample_id,
            backend=self.name,
            matches=best,
            fragments=capped,
            loci=loci,
            runtime_seconds=time.perf_counter() - started,
        )
