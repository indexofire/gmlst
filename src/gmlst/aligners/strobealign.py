"""Strobealign short-read / assembly alignment backend powered by gseek.

FASTQ input uses the low-memory streaming SAM pileup path shared with the
minimap2 backend: one modal representative per locus plus an on-disk SQLite
exact-hash index, optional cached ``.sti`` target index per read length, and
bounded numpy pileup buffers.

FASTA input maps merged allele sequences against the assembled genome with
strobealign's streaming SAM output parsed directly into normalized hits.
strobealign reports one alignment per read, so a long soft-clipped piece of an
allele read (the other piece of a gene split across contigs) is re-aligned as
its own query and returned as a fragment on the full allele.
"""

from __future__ import annotations

import dataclasses
import fcntl
import json
import logging
import shutil
import subprocess
import time
from collections import Counter
from contextlib import suppress
from pathlib import Path
from typing import Any, Literal

from gmlst._gseek_parsers import extract_contig_match_sequence
from gmlst.aligners._fastq_pileup import align_fastq_pileup
from gmlst.aligners._minimap2_fastq_pileup import stream_strobealign_pileup
from gmlst.aligners._strobealign_sam import (
    _summarize_cigar,
    cap_and_select_fragments,
    clipped_segments,
    iter_sam_command,
    parse_rescue_name,
    parse_strobealign_sam,
    rescue_read_name,
)
from gmlst.aligners.base import (
    AlignmentResult,
    AlleleMatch,
    build_alignment_result,
)
from gmlst.fasta_io import iter_fasta_records, merge_fasta_files
from gmlst.readers.sample import SampleInput
from gmlst.utils import open_text, require_tool, temp_dir

logger = logging.getLogger(__name__)

_FASTA_PATH_SUFFIXES = frozenset({".fasta", ".fa", ".fna", ".tfa", ".gz"})
_READ_LENGTH_PEEK_READS = 64
_READ_LENGTH_DOMINANT_FRACTION = 0.9
_STROBEALIGN_PROFILES = frozenset({"noisy"})
_STROBEALIGN_MCS = frozenset({"always", "rescue", "off", "first-strobe"})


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


def _parse_positive_int(value: Any, name: str) -> int | None:
    if value is None:
        return None
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a positive integer")
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a positive integer") from exc
    if parsed < 1:
        raise ValueError(f"{name} must be >= 1")
    return parsed


def _peek_fastq_read_length(sample: Path | tuple[Path, Path]) -> int | None:
    """Return a stable FASTQ read length from the first reads, or ``None``."""
    check_path = sample[0] if isinstance(sample, tuple) else sample
    lengths: Counter[int] = Counter()
    total = 0
    try:
        with open_text(check_path) as handle:
            while total < _READ_LENGTH_PEEK_READS:
                header = handle.readline()
                if not header:
                    break
                seq = handle.readline()
                plus = handle.readline()
                qual = handle.readline()
                if not seq or not plus or not qual:
                    break
                length = len(seq.rstrip("\r\n"))
                if length > 0:
                    lengths[length] += 1
                    total += 1
    except (OSError, UnicodeDecodeError):
        return None
    if not lengths:
        return None
    modal_length, count = lengths.most_common(1)[0]
    if count / total >= _READ_LENGTH_DOMINANT_FRACTION:
        return modal_length
    return None


def _sti_path(rep_fasta: Path, read_length: int) -> Path:
    return rep_fasta.parent / f"{rep_fasta.name}.r{read_length}.sti"


def _sti_mapping_path(rep_fasta: Path) -> Path:
    return rep_fasta.parent / f".{rep_fasta.name}.strobealign_index.json"


def _load_sti_mapping(rep_fasta: Path) -> dict[str, str]:
    path = _sti_mapping_path(rep_fasta)
    if not path.is_file():
        return {}
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return {}
    if not isinstance(payload, dict):
        return {}
    return {
        str(key): str(value)
        for key, value in payload.items()
        if isinstance(key, str) and isinstance(value, str)
    }


def _store_sti_mapping(rep_fasta: Path, mapping: dict[str, str]) -> None:
    path = _sti_mapping_path(rep_fasta)
    with suppress(OSError):
        path.write_text(json.dumps(mapping, sort_keys=True), encoding="utf-8")


def _ensure_strobealign_sti(
    rep_fasta: Path,
    read_length: int,
    threads: int,
) -> bool:
    """Build or reuse a strobealign ``.sti`` index for *read_length*."""
    alleles_source = rep_fasta.parent / "alleles.fasta"
    source = alleles_source if alleles_source.is_file() else rep_fasta

    def _is_fresh(path: Path) -> bool:
        if not path.is_file() or path.stat().st_size <= 0:
            return False
        try:
            return path.stat().st_mtime_ns >= source.stat().st_mtime_ns
        except OSError:
            return False

    direct_sti = _sti_path(rep_fasta, read_length)
    if _is_fresh(direct_sti):
        return True
    mapping = _load_sti_mapping(rep_fasta)
    mapped_name = mapping.get(str(read_length))
    mapped_sti = rep_fasta.parent / mapped_name if mapped_name else None
    if mapped_sti is not None and _is_fresh(mapped_sti):
        return True
    if shutil.which("strobealign") is None:
        return False
    lock_path = rep_fasta.parent / f".{rep_fasta.name}.r{read_length}.sti.lock"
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
        mapping = _load_sti_mapping(rep_fasta)
        mapped_name = mapping.get(str(read_length))
        mapped_sti = rep_fasta.parent / mapped_name if mapped_name else None
        if _is_fresh(direct_sti):
            return True
        if mapped_sti is not None and _is_fresh(mapped_sti):
            return True
        for stale in (direct_sti, mapped_sti):
            if stale is not None:
                with suppress(OSError):
                    stale.unlink(missing_ok=True)
        existing_stis = {
            p.name: p.stat().st_mtime_ns
            for p in rep_fasta.parent.glob(f"{rep_fasta.name}.r*.sti")
            if p.is_file()
        }
        try:
            result = subprocess.run(
                [
                    "strobealign",
                    "--create-index",
                    "-t",
                    str(max(1, threads)),
                    "-r",
                    str(read_length),
                    str(rep_fasta),
                ],
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                check=False,
            )
        except OSError:
            return False
        if result.returncode != 0:
            logger.warning(
                "strobealign index build failed (exit %d): %s",
                result.returncode,
                (result.stderr or "").strip(),
            )
            return False
        candidates = [
            p
            for p in rep_fasta.parent.glob(f"{rep_fasta.name}.r*.sti")
            if p.is_file()
            and p.stat().st_size > 0
            and (
                p.name not in existing_stis
                or p.stat().st_mtime_ns > existing_stis[p.name]
            )
        ]
        if not candidates:
            # Some strobealign versions write the .sti into cwd.
            cwd_candidates = [
                p
                for p in Path.cwd().glob(f"{rep_fasta.name}.r*.sti")
                if p.is_file() and p.stat().st_size > 0
            ]
            if cwd_candidates:
                target = rep_fasta.parent / cwd_candidates[0].name
                try:
                    shutil.move(str(cwd_candidates[0]), str(target))
                    candidates = [target]
                except OSError:
                    return False
        if not candidates:
            return False
        built = max(candidates, key=lambda p: p.stat().st_mtime_ns)
        mapping[str(read_length)] = built.name
        _store_sti_mapping(rep_fasta, mapping)
        return True
    finally:
        if lock_file is not None:
            try:
                fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
            finally:
                lock_file.close()


class StrobealignAligner:
    """MLST/cgMLST aligner using strobealign (FASTQ reads and FASTA assemblies)."""

    def __init__(self, threads: int = 1, **kwargs: Any) -> None:
        self.threads = max(1, int(threads))
        raw_read_length = kwargs.get(
            "strobealign_read_length",
            kwargs.get("read_length"),
        )
        self.read_length = _parse_positive_int(raw_read_length, "read_length")
        raw_profile = kwargs.get("profile")
        if raw_profile is not None:
            profile = str(raw_profile).strip().lower()
            if profile not in _STROBEALIGN_PROFILES:
                raise ValueError(
                    f"strobealign profile must be one of "
                    f"{sorted(_STROBEALIGN_PROFILES)}, got {raw_profile!r}"
                )
            self.profile: str | None = profile
        else:
            self.profile = None
        if self.read_length is not None and self.profile is not None:
            raise ValueError(
                "strobealign read_length and profile are mutually exclusive"
            )
        self.secondary = bool(kwargs.get("secondary", False))
        self.max_secondary = max(1, int(kwargs.get("max_secondary", 5)))
        raw_mcs = kwargs.get("mcs")
        if raw_mcs is not None:
            mcs = str(raw_mcs).strip().lower()
            if mcs not in _STROBEALIGN_MCS:
                raise ValueError(
                    f"strobealign mcs must be one of {sorted(_STROBEALIGN_MCS)}, "
                    f"got {raw_mcs!r}"
                )
            self.mcs: str | None = mcs
        else:
            self.mcs = None
        self.eqx = bool(kwargs.get("eqx", False))

    @property
    def name(self) -> str:
        return "strobealign"

    @property
    def supports_fastq(self) -> bool:
        return True

    def check_dependencies(self) -> None:
        require_tool("strobealign")

    def index(self, allele_fastas: list[Path], index_dir: Path) -> Path:
        """Merge allele FASTAs into one reference target for alignment."""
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
        resolved_index = base_dir.resolve()
        read_length_cache: dict[str, int | bool | None] = {
            "resolved": False,
            "length": self.read_length,
            "use_index": False,
        }

        def _stream(rep_fasta: Path, rep_seqs: dict[str, str]) -> Any:
            if not read_length_cache["resolved"]:
                read_length_cache["resolved"] = True
                if (
                    self.profile is None
                    and read_length_cache["length"] is None
                    and rep_fasta.parent.resolve() == resolved_index
                ):
                    # Only auto-detect for the persistent representative target;
                    # Pass-2 temp references are tiny and aligned immediately.
                    read_length_cache["length"] = _peek_fastq_read_length(sample)
                read_length = read_length_cache["length"]
                if (
                    self.profile is None
                    and isinstance(read_length, int)
                    and rep_fasta.parent.resolve() == resolved_index
                ):
                    read_length_cache["use_index"] = _ensure_strobealign_sti(
                        rep_fasta, read_length, self.threads
                    )
            read_length = read_length_cache["length"]
            use_index = bool(read_length_cache["use_index"]) and (
                rep_fasta.parent.resolve() == resolved_index
            )
            return stream_strobealign_pileup(
                sample=sample,
                rep_fasta=rep_fasta,
                rep_seqs=rep_seqs,
                threads=self.threads,
                strobealign_bin="strobealign",
                read_length=read_length if isinstance(read_length, int) else None,
                use_index=use_index,
                secondary_max=self.max_secondary if self.secondary else None,
                mcs=self.mcs,
                eqx=self.eqx,
                profile=self.profile,
                popen_fn=subprocess.Popen,
            )

        return align_fastq_pileup(
            sample=sample,
            index_path=base_dir,
            loci=loci,
            backend=self.name,
            stream_pileup_fn=_stream,
        )

    def _build_fasta_command(
        self,
        sample: Path,
        alleles_fasta: Path,
    ) -> list[str]:
        argv = ["strobealign", "-t", str(self.threads), "-U"]
        if self.profile is not None:
            argv.extend(["-P", self.profile])
        if self.read_length is not None:
            argv.extend(["-r", str(self.read_length)])
        if self.mcs is not None:
            argv.extend(["--mcs", self.mcs])
        if self.secondary:
            argv.extend(["-N", str(self.max_secondary)])
        if self.eqx:
            argv.append("--eqx")
        argv.extend([str(sample.resolve()), str(alleles_fasta.resolve())])
        return argv

    @staticmethod
    def _with_clips(lines, clips, allele_lengths):
        """Pass SAM lines through, collecting long soft-clipped allele pieces.

        ``clips`` receives ``(locus, allele_id, allele_start, allele_end, seq)``
        in allele orientation and ``allele_lengths`` the full read length per
        ``(locus, allele_id)``.
        """
        cigar_cache: dict[bytes, Any] = {}

        def consume(cols: list[bytes]) -> None:
            try:
                flag = int(cols[1])
            except ValueError:
                return
            if flag & 0x4:
                return
            query_id = cols[0].decode("utf-8", errors="replace")
            locus, allele_id = query_id.rsplit("_", 1)
            try:
                summary = cigar_cache.get(cols[5]) or _summarize_cigar(cols[5])
            except ValueError:
                return
            if len(cigar_cache) < 4096:
                cigar_cache[cols[5]] = summary
            allele_lengths[(locus, allele_id)] = len(cols[9]) + summary[5] + summary[6]
            for clip in clipped_segments(cols, cigar_cache):
                clips.append(clip)

        for raw in lines:
            line = raw.rstrip(b"\r\n")
            if line and line[0] != 64:  # not '@'
                cols = line.split(b"\t", 10)
                if len(cols) >= 11:
                    consume(cols)
            yield raw

    def _align_clipped_segments(
        self,
        sample: Path,
        clips: list[tuple[str, str, int, int, bytes]],
        allele_lengths: dict[tuple[str, str], int],
        loci: list[str],
    ) -> list[AlleleMatch]:
        """Re-align long soft-clipped pieces of the allele reads as own queries.

        strobealign reports a single alignment per read, so the other piece of
        a gene split across contigs only ever appears as a soft clip.  The
        pieces are written as reads (``<locus>_<allele>#c<start>``), aligned
        against the same assembly and returned as fragments with coordinates on
        the full allele.
        """
        with temp_dir("gmlst_strobealign_clips_") as tmp:
            queries = Path(tmp) / "clips.fasta"
            with queries.open("wb") as fh:
                for locus, allele_id, start, _end, seq in clips:
                    fh.write(f">{rescue_read_name(locus, allele_id, start)}\n".encode())
                    fh.write(seq.upper())
                    fh.write(b"\n")
            cmd = self._build_fasta_command(sample, queries)
            frags = parse_strobealign_sam(
                iter_sam_command(cmd, popen_fn=subprocess.Popen),
                [locus for locus, _allele, *_ in clips],
                secondary_mode="all" if self.secondary else "no",
            )
        rescued: list[AlleleMatch] = []
        for frag in frags:
            parsed = parse_rescue_name(frag.allele_id)
            if parsed is None:
                continue
            allele_id, start = parsed
            full_length = allele_lengths.get((frag.locus, allele_id))
            if not full_length or frag.allele_start is None or frag.allele_end is None:
                continue
            offset_start = frag.allele_start
            offset_end = frag.allele_end
            end = start + offset_end
            rescued.append(
                dataclasses.replace(
                    frag,
                    allele_id=allele_id,
                    allele_length=full_length,
                    allele_start=start + offset_start,
                    allele_end=min(end, full_length),
                    coverage=(min(end, full_length) - (start + offset_start))
                    / full_length,
                )
            )
        return rescued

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
        cmd = self._build_fasta_command(sample, alleles_fasta)
        target_lengths: dict[str, int] = {}
        clips: list[tuple[str, str, int, int, bytes]] = []
        allele_lengths: dict[tuple[str, str], int] = {}
        raw_frags = parse_strobealign_sam(
            self._with_clips(
                iter_sam_command(cmd, popen_fn=subprocess.Popen), clips, allele_lengths
            ),
            loci,
            secondary_mode="all" if self.secondary else "no",
            target_lengths=target_lengths,
        )
        if clips:
            raw_frags = [
                *raw_frags,
                *self._align_clipped_segments(sample, clips, allele_lengths, loci),
            ]
        best, raw_capped = cap_and_select_fragments(raw_frags)
        del raw_frags
        if best or raw_capped:
            contigs = dict(iter_fasta_records(sample))

            def _attach(match: Any, *, extend: bool) -> Any:
                contig_seq = contigs.get(match.query_contig or "")
                updates: dict[str, Any] = {}
                if match.sequence is None:
                    seq = extract_contig_match_sequence(
                        contigs, match, extend_clips=extend
                    )
                    if seq is not None:
                        updates["sequence"] = seq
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
                raise ValueError("StrobealignAligner paired input requires FASTQ")
            return self._align_fastq(sample, index_path, loci)
        if input_type == "fastq":
            return self._align_fastq(sample, index_path, loci)
        return self._align_fasta(sample, index_path, loci)


__all__ = ["StrobealignAligner"]
