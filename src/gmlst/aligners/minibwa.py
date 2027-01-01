"""Minibwa alignment backend with reusable FM-index and streaming SAM parsing.

FASTQ input uses the low-memory streaming SAM pileup path shared with the
minimap2 and strobealign backends: one modal representative per locus,
SQLite exact-hash lookup, bounded numpy pileup buffers, and a cached
``.mbw``/``.l2b`` FM-index built from the compact representative FASTA.

FASTA input builds a temporary FM-index for the sample assembly and maps
merged scheme alleles against it, streaming SAM rows directly into normalized
allele matches.
"""

from __future__ import annotations

import atexit
import dataclasses
import fcntl
import logging
import shutil
import subprocess
import tempfile
import threading
import time
from contextlib import suppress
from pathlib import Path
from typing import Any, Literal

from gmlst._gseek_parsers import extract_contig_match_sequence
from gmlst.aligners._fastq_pileup import align_fastq_pileup
from gmlst.aligners._minimap2_fastq_pileup import stream_minibwa_pileup
from gmlst.aligners._strobealign_sam import (
    cap_and_select_fragments,
    iter_sam_command,
    parse_strobealign_sam,
)
from gmlst.aligners.base import AlignmentResult, build_alignment_result
from gmlst.fasta_io import iter_fasta_records, merge_fasta_files
from gmlst.readers.sample import SampleInput
from gmlst.utils import get_temp_root, require_tool, temp_dir

logger = logging.getLogger(__name__)

# Assemblies whose FM-index is kept between Stage-1/Stage-2 calls.
_MAX_CACHED_SAMPLES = 16

_PRESETS = frozenset({"adap", "sr", "lr"})
_DEFAULT_PRESET = "adap"
_DEFAULT_SEED = 11
_DEFAULT_SAMPLE_RATE = 4
_FASTA_PATH_SUFFIXES = frozenset({".fasta", ".fa", ".fna", ".tfa", ".gz"})


def _resolve_alleles_fasta(index_path: Path) -> Path:
    if index_path.is_dir():
        return index_path / "alleles.fasta"
    if index_path.is_file() or index_path.suffix.lower() in _FASTA_PATH_SUFFIXES:
        return index_path
    return index_path.parent / "alleles.fasta"


def _resolve_sample_id(sample: Path) -> str:
    try:
        return SampleInput.from_path(sample).sample_id
    except ValueError:
        stripped = (
            sample.with_suffix("")
            if sample.suffix.lower() in {".gz", ".bz2", ".xz"}
            else sample
        )
        return stripped.stem if stripped.suffix else stripped.name


def _parse_int(value: Any, name: str) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer")
    try:
        return int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer") from exc


def _index_prefix(rep_fasta: Path) -> Path:
    return rep_fasta.with_suffix("") if rep_fasta.suffix else rep_fasta


def _index_artifacts(prefix: Path) -> tuple[Path, Path]:
    return Path(f"{prefix}.mbw"), Path(f"{prefix}.l2b")


def _ensure_minibwa_index(
    rep_fasta: Path,
    *,
    threads: int,
    seed: int,
    sample_rate: int,
) -> Path:
    """Build or reuse ``<prefix>.mbw`` + ``<prefix>.l2b``; return index prefix."""
    prefix = _index_prefix(rep_fasta)
    mbw, l2b = _index_artifacts(prefix)
    alleles_source = rep_fasta.parent / "alleles.fasta"
    source = alleles_source if alleles_source.is_file() else rep_fasta

    def _is_fresh() -> bool:
        try:
            source_mtime = source.stat().st_mtime_ns
            return all(
                p.is_file()
                and p.stat().st_size > 0
                and p.stat().st_mtime_ns >= source_mtime
                for p in (mbw, l2b)
            )
        except OSError:
            return False

    if _is_fresh():
        return prefix
    if shutil.which("minibwa") is None:
        return prefix
    lock_path = rep_fasta.parent / f".{prefix.name}.minibwa_index.lock"
    lock_file = None
    try:
        rep_fasta.parent.mkdir(parents=True, exist_ok=True)
        lock_file = lock_path.open("a+", encoding="utf-8")
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
    except OSError:
        if lock_file is not None:
            lock_file.close()
        lock_file = None
    try:
        if _is_fresh():
            return prefix
        for path in (mbw, l2b):
            with suppress(OSError):
                path.unlink(missing_ok=True)
        try:
            result = subprocess.run(
                [
                    "minibwa",
                    "index",
                    "-t",
                    str(max(1, threads)),
                    "-s",
                    str(seed),
                    "-u",
                    str(sample_rate),
                    str(rep_fasta.resolve()),
                    str(prefix.resolve()),
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                check=False,
            )
        except OSError:
            return prefix
        if result.returncode != 0:
            logger.warning(
                "minibwa index build failed (exit %d): %s",
                result.returncode,
                (result.stderr or "").strip(),
            )
        return prefix
    finally:
        if lock_file is not None:
            try:
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
            finally:
                lock_file.close()


class MinibwaAligner:
    """MLST/cgMLST aligner using minibwa FM-indexes and streaming SAM output."""

    def __init__(self, threads: int = 1, **kwargs: Any) -> None:
        self.threads = max(1, int(threads))
        raw_preset = kwargs.get("preset")
        if raw_preset is None:
            self.preset = _DEFAULT_PRESET
        else:
            preset = str(raw_preset).strip().lower()
            if preset not in _PRESETS:
                raise ValueError(
                    f"minibwa preset must be one of {sorted(_PRESETS)}, "
                    f"got {raw_preset!r}"
                )
            self.preset = preset
        raw_seed = kwargs.get("seed")
        seed = _parse_int(raw_seed, "seed") if raw_seed is not None else _DEFAULT_SEED
        if seed is None or seed < 0:
            raise ValueError("minibwa seed must be >= 0")
        self.seed = seed
        raw_sample_rate = kwargs.get("sample_rate")
        sample_rate = (
            _parse_int(raw_sample_rate, "sample_rate")
            if raw_sample_rate is not None
            else _DEFAULT_SAMPLE_RATE
        )
        if sample_rate is None or not 0 <= sample_rate <= 30:
            raise ValueError("minibwa sample_rate must be between 0 and 30")
        self.sample_rate = sample_rate
        self.secondary = bool(kwargs.get("secondary", False))
        self.max_secondary = max(1, int(kwargs.get("max_secondary", 5)))
        self.eqx = bool(kwargs.get("eqx", False))
        # FM-indexes of the assemblies, built once per sample and reused by the
        # Stage-1 and Stage-2 alignments of the same sample (minibwa maps the
        # alleles against the assembly, so the index is the sample's, not the
        # scheme's).
        self._sample_index_lock = threading.Lock()
        self._sample_indexes: dict[str, Path] = {}
        atexit.register(self._discard_sample_indexes)

    def _sample_index_prefix(self, sample: Path) -> Path | None:
        """FM-index prefix for *sample*, building it on first use.

        Returns ``None`` when the index build fails.  At most
        ``_MAX_CACHED_SAMPLES`` assemblies stay indexed; older ones are
        deleted from disk.
        """
        if shutil.which("minibwa") is None:
            return None
        key = str(sample.resolve())
        with self._sample_index_lock:
            cached = self._sample_indexes.get(key)
        if cached is not None and any(cached.parent.glob(f"{cached.name}.*")):
            return cached
        # not new_temp_dir(): its per-directory atexit handler would race the
        # cache's own cleanup below and retry for a second on every directory
        root = get_temp_root()
        index_dir = Path(
            tempfile.mkdtemp(
                prefix="gmlst_minibwa_idx_", dir=str(root) if root is not None else None
            )
        )
        prefix = index_dir / "targets"
        result = subprocess.run(
            [
                "minibwa",
                "index",
                "-t",
                str(self.threads),
                "-s",
                str(self.seed),
                "-u",
                str(self.sample_rate),
                str(sample.resolve()),
                str(prefix.resolve()),
            ],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            check=False,
        )
        if result.returncode != 0:
            logger.warning(
                "minibwa sample index build failed (exit %d): %s",
                result.returncode,
                (result.stderr or "").strip(),
            )
            shutil.rmtree(index_dir, ignore_errors=True)
            return None
        with self._sample_index_lock:
            self._sample_indexes[key] = prefix
            for other_key, other in list(self._sample_indexes.items()):
                if len(self._sample_indexes) <= _MAX_CACHED_SAMPLES:
                    break
                if other_key != key:
                    del self._sample_indexes[other_key]
                    shutil.rmtree(other.parent, ignore_errors=True)
        return prefix

    def _discard_sample_indexes(self) -> None:
        """Remove every cached index (at exit; idempotent)."""
        with self._sample_index_lock:
            prefixes = list(self._sample_indexes.values())
            self._sample_indexes.clear()
        for prefix in prefixes:
            shutil.rmtree(prefix.parent, ignore_errors=True)

    @property
    def name(self) -> str:
        return "minibwa"

    @property
    def supports_fastq(self) -> bool:
        return True

    def check_dependencies(self) -> None:
        require_tool("minibwa")

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Merge allele FASTAs into one query target FASTA."""
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = index_dir / "alleles.fasta"
        merge_fasta_files(allele_fastas, merged)
        return index_dir

    def _align_fastq(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
    ) -> AlignmentResult:
        base_dir = index_path.parent if index_path.is_file() else index_path

        def _stream(rep_fasta: Path, rep_seqs: dict[str, str]) -> Any:
            prefix = _ensure_minibwa_index(
                rep_fasta,
                threads=self.threads,
                seed=self.seed,
                sample_rate=self.sample_rate,
            )
            return stream_minibwa_pileup(
                sample=sample,
                index_prefix=prefix,
                rep_seqs=rep_seqs,
                threads=self.threads,
                minibwa_bin="minibwa",
                preset=self.preset,
                secondary_max=self.max_secondary if self.secondary else None,
                eqx=self.eqx,
                popen_fn=subprocess.Popen,
            )

        return align_fastq_pileup(
            sample=sample,
            index_path=base_dir,
            loci=loci,
            backend=self.name,
            stream_pileup_fn=_stream,
        )

    def _map_command(
        self,
        index_prefix: Path,
        query_path: Path,
    ) -> list[str]:
        argv = [
            "minibwa",
            "map",
            "-t",
            str(self.threads),
            "-u",
            "-x",
            self.preset,
        ]
        if self.secondary:
            argv.append(f"--outn={self.max_secondary}")
        if self.eqx:
            argv.append("--eqx")
        argv.extend([str(index_prefix.resolve()), str(query_path.resolve())])
        return argv

    def _align_fasta(
        self,
        sample: Path,
        index_path: Path,
        loci: list[str],
    ) -> AlignmentResult:
        sample_id = _resolve_sample_id(sample)
        alleles_fasta = _resolve_alleles_fasta(index_path)
        if not alleles_fasta.is_file():
            raise FileNotFoundError(f"Allele FASTA not found: {alleles_fasta}")
        started = time.perf_counter()
        with temp_dir("gmlst_minibwa_") as tmp:
            prefix = self._sample_index_prefix(sample) or (tmp / "targets")
            cmd = self._map_command(prefix, alleles_fasta)
            target_lengths: dict[str, int] = {}
            raw_frags = parse_strobealign_sam(
                iter_sam_command(
                    cmd,
                    popen_fn=subprocess.Popen,
                    tool_name="minibwa",
                ),
                loci,
                secondary_mode="all" if self.secondary else "no",
                target_lengths=target_lengths,
            )
        best, raw_capped = cap_and_select_fragments(raw_frags)
        del raw_frags
        if best or raw_capped:
            contigs = dict(iter_fasta_records(sample))

            def _attach(match: Any, *, extend: bool) -> Any:
                updates: dict[str, Any] = {}
                if match.sequence is None:
                    seq = extract_contig_match_sequence(
                        contigs, match, extend_clips=extend
                    )
                    if seq is not None:
                        updates["sequence"] = seq
                contig_seq = contigs.get(match.query_contig or "")
                if contig_seq is not None and match.query_contig_length is None:
                    updates["query_contig_length"] = len(contig_seq)
                query_len = target_lengths.get(match.query_contig or "")
                if query_len is not None and match.query_contig_length != query_len:
                    updates["query_contig_length"] = query_len
                return dataclasses.replace(match, **updates) if updates else match

            best = [_attach(m, extend=True) for m in best]
            capped = [_attach(f, extend=False) for f in raw_capped]
        else:
            capped = raw_capped
        return build_alignment_result(
            sample_id=sample_id,
            backend=self.name,
            matches=best,
            fragments=capped,
            loci=loci,
            runtime_seconds=time.perf_counter() - started,
        )

    def align(
        self,
        sample: Path | tuple[Path, Path],
        index_path: Path,
        loci: list[str],
        input_type: Literal["fasta", "fastq"],
    ) -> AlignmentResult:
        """Align FASTQ reads or a FASTA assembly against the scheme alleles."""
        if input_type not in ("fasta", "fastq"):
            raise ValueError(f"Unsupported input type: {input_type!r}")
        if not loci:
            sample_path = sample[0] if isinstance(sample, tuple) else sample
            return build_alignment_result(
                sample_id=_resolve_sample_id(sample_path),
                backend=self.name,
                matches=[],
                fragments=[],
                loci=[],
                runtime_seconds=0.0,
            )
        if isinstance(sample, tuple):
            if input_type != "fastq":
                raise ValueError("MinibwaAligner paired input requires FASTQ")
            return self._align_fastq(sample, index_path, loci)
        if input_type == "fastq":
            return self._align_fastq(sample, index_path, loci)
        return self._align_fasta(sample, index_path, loci)


__all__ = ["MinibwaAligner"]
