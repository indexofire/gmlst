"""FASTQ sample preparation utilities for typing commands."""

from __future__ import annotations

import gzip
import os
import zlib
from collections.abc import Generator
from contextlib import contextmanager
from itertools import islice
from pathlib import Path

from gmlst.commands.common import status_console
from gmlst.config_registry import registry_default
from gmlst.readers.sample import SampleInput, prepare_sample_inputs

_DEFAULT_GENOME_SIZE = 5_000_000
_DEFAULT_READ_LEN = 150
_FASTQ_BYTES_PER_READ = 250
_PEEK_READS = 200
_GZIP_PEEK_CHUNK_BYTES = 4096
_MAX_PEEK_UNCOMPRESSED_BYTES = 2 * 1024 * 1024
_GZIP_FALLBACK_RATIO = 3.5


def prepare_sample_paths_for_pairing(
    samples: tuple[Path, ...],
) -> list[Path | SampleInput]:
    """Normalize raw CLI paths into plain paths or paired ``SampleInput`` entries.

    Common mate naming patterns (``_R1/_R2``, ``_1/_2``, ``.1/.2``) are merged
    into a single paired sample so each pair is typed once.
    """
    return prepare_sample_inputs(list(samples))


def _is_fastq_path(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz"))


def contains_fastq_samples(samples: list[Path | SampleInput]) -> bool:
    """Return True if any sample is FASTQ input (by type or file extension)."""
    for sample in samples:
        if isinstance(sample, SampleInput):
            if sample.input_type == "fastq":
                return True
            continue
        if _is_fastq_path(sample):
            return True
    return False


def fastq_kma_auto_threads() -> int:
    """Resolve the KMA thread count for FASTQ typing.

    Reads ``GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS`` (default 8; invalid values
    fall back to 8). Values <= 1 disable threading (return 1); larger values
    are clamped to the CPU count with a floor of 2.
    """
    default_threads = int(registry_default("GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS"))
    raw = os.getenv("GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS", str(default_threads)).strip()
    try:
        configured = int(raw)
    except ValueError:
        configured = default_threads
    if configured <= 1:
        return 1
    cpu_total = os.cpu_count() or configured
    return max(2, min(configured, cpu_total))


@contextmanager
def temp_root_from_output(output: Path | None) -> Generator[None, None, None]:
    """Point ``GMLST_TMPDIR`` at the output file's parent for the duration.

    Keeps intermediate artifacts next to the final output. No-op when
    *output* is None; the previous environment value is restored (or
    removed) on exit.
    """
    if output is None:
        yield
        return

    output_parent = output.resolve().parent
    previous = os.environ.get("GMLST_TMPDIR")
    os.environ["GMLST_TMPDIR"] = str(output_parent)
    try:
        yield
    finally:
        if previous is None:
            os.environ.pop("GMLST_TMPDIR", None)
        else:
            os.environ["GMLST_TMPDIR"] = previous


def _is_gzip_file(path: Path) -> bool:
    """Return True when *path* begins with the two-byte gzip magic header."""
    try:
        with path.open("rb") as fh:
            return fh.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def _parse_fastq_peek_lines(
    raw_bytes: bytes,
    max_reads: int | None = None,
) -> tuple[int, int, int]:
    """Parse complete 4-line FASTQ records from *raw_bytes*.

    Returns ``(read_count, total_bases, complete_bytes)``.
    """
    lines = raw_bytes.splitlines(keepends=True)
    n_records = len(lines) // 4
    if max_reads is not None:
        n_records = min(n_records, max_reads)
    if n_records == 0:
        return 0, 0, 0
    total_bases = 0
    complete_bytes = 0
    for rec_idx in range(n_records):
        base = rec_idx * 4
        l1 = lines[base]
        l2 = lines[base + 1]
        l3 = lines[base + 2]
        l4 = lines[base + 3]
        total_bases += len(l2.rstrip(b"\r\n"))
        complete_bytes += len(l1) + len(l2) + len(l3) + len(l4)
    return n_records, total_bases, complete_bytes


def _estimate_fastq_file_stats(
    path: Path,
    max_peek_reads: int = _PEEK_READS,
) -> tuple[float, float]:
    """Estimate ``(total_reads, mean_read_len)`` for a plain or gzipped FASTQ.

    Peeks up to *max_peek_reads* records to measure actual mean read length and
    bytes-per-read. For gzipped streams, tracks compressed vs decompressed bytes
    via incremental ``zlib`` chunks (supporting multi-member gzip/BGZF) and
    falls back to a conservative 3.5x expansion ratio if the compression ratio
    cannot be measured reliably.
    """
    file_size = path.stat().st_size
    if file_size == 0:
        return 0.0, float(_DEFAULT_READ_LEN)

    is_gz = _is_gzip_file(path)
    target_lines = max_peek_reads * 4

    if not is_gz:
        chunks = bytearray()
        line_count = 0
        eof_reached = False
        with path.open("rb") as fh:
            while line_count < target_lines:
                line = fh.readline()
                if not line:
                    eof_reached = True
                    break
                chunks.extend(line)
                line_count += 1
                if (
                    line_count >= 4
                    and line_count % 4 == 0
                    and len(chunks) >= _MAX_PEEK_UNCOMPRESSED_BYTES
                ):
                    break
        n_reads, total_bases, complete_bytes = _parse_fastq_peek_lines(
            bytes(chunks), max_peek_reads
        )
        if n_reads == 0 or complete_bytes == 0:
            if eof_reached:
                return 0.0, float(_DEFAULT_READ_LEN)
            return (
                max(file_size / _FASTQ_BYTES_PER_READ, 1.0),
                float(_DEFAULT_READ_LEN),
            )
        mean_len = max(total_bases / n_reads, 1.0)
        if eof_reached or len(chunks) >= file_size:
            return float(n_reads), mean_len
        bytes_per_read = complete_bytes / n_reads
        est_reads = max(file_size / bytes_per_read, float(n_reads))
        return est_reads, mean_len

    chunks_out = bytearray()
    comp_consumed = 0
    eof_reached = False
    try:
        dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
        with path.open("rb") as fh:
            while True:
                chunk = fh.read(_GZIP_PEEK_CHUNK_BYTES)
                if not chunk:
                    eof_reached = True
                    chunks_out.extend(dec.flush())
                    break
                comp_consumed += len(chunk)
                data_in = chunk
                while data_in:
                    if dec.eof:
                        dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
                    chunks_out.extend(dec.decompress(data_in))
                    data_in = dec.unused_data if dec.eof else b""
                nl_count = chunks_out.count(b"\n")
                if nl_count >= target_lines or (
                    nl_count >= 4 and len(chunks_out) >= _MAX_PEEK_UNCOMPRESSED_BYTES
                ):
                    if comp_consumed >= file_size:
                        chunks_out.extend(dec.flush())
                    break
    except (zlib.error, OSError):
        est_uncomp = file_size * _GZIP_FALLBACK_RATIO
        return (
            max(est_uncomp / _FASTQ_BYTES_PER_READ, 1.0),
            float(_DEFAULT_READ_LEN),
        )

    if eof_reached or comp_consumed >= file_size:
        if not chunks_out:
            return 0.0, float(_DEFAULT_READ_LEN)
        n_reads, total_bases, _complete_bytes = _parse_fastq_peek_lines(
            bytes(chunks_out), max_reads=None
        )
        if n_reads == 0:
            if eof_reached:
                return 0.0, float(_DEFAULT_READ_LEN)
            est_uncomp = file_size * _GZIP_FALLBACK_RATIO
            return (
                max(est_uncomp / _FASTQ_BYTES_PER_READ, 1.0),
                float(_DEFAULT_READ_LEN),
            )
        return float(n_reads), max(total_bases / n_reads, 1.0)

    n_reads, total_bases, complete_bytes = _parse_fastq_peek_lines(
        bytes(chunks_out), max_reads=None
    )
    if n_reads == 0 or complete_bytes == 0:
        est_uncomp = file_size * _GZIP_FALLBACK_RATIO
        return (
            max(est_uncomp / _FASTQ_BYTES_PER_READ, 1.0),
            float(_DEFAULT_READ_LEN),
        )
    mean_len = max(total_bases / n_reads, 1.0)
    bytes_per_read = complete_bytes / n_reads
    ratio = (
        max(len(chunks_out) / comp_consumed, 1.0)
        if comp_consumed > 0 and len(chunks_out) > 0
        else _GZIP_FALLBACK_RATIO
    )
    est_uncomp = file_size * ratio
    est_reads = max(est_uncomp / bytes_per_read, float(n_reads))
    return est_reads, mean_len


def _subsampled_fastq_name(path: Path) -> str:
    """Return an uncompressed ``.fastq`` filename that preserves ``sample_id``."""
    stripped = path.with_suffix("") if path.suffix.lower() == ".gz" else path
    return stripped.with_suffix(".fastq").name


def maybe_subsample_fastq(
    samples: list[Path | SampleInput],
    max_depth: float,
) -> list[Path | SampleInput]:
    """Subsample FASTQ samples whose estimated depth exceeds *max_depth*.

    Depth is estimated by peeking up to 200 reads per file to measure actual
    mean read length and bytes-per-read (accounting for gzip compression on
    ``.gz`` inputs) against a 5 Mb nominal genome size. Over-depth samples are
    truncated to ``max_depth * 5 Mb / mean_read_len`` reads into uncompressed
    FASTQ copies in a temp dir; other samples pass through unchanged.
    """
    if max_depth <= 0:
        return list(samples)
    result: list[Path | SampleInput] = []
    for sample in samples:
        is_fastq = False
        paths: list[Path] = []
        if isinstance(sample, SampleInput):
            if sample.input_type == "fastq":
                is_fastq = True
                paths = [sample.path]
                if sample.mate_path:
                    paths.append(sample.mate_path)
        elif _is_fastq_path(Path(str(sample))):
            is_fastq = True
            paths = [Path(str(sample))]

        if not is_fastq:
            result.append(sample)
            continue

        file_stats = [_estimate_fastq_file_stats(p) for p in paths]
        total_reads = sum(reads for reads, _mean_len in file_stats)
        total_bases = sum(reads * mean_len for reads, mean_len in file_stats)
        est_depth = total_bases / _DEFAULT_GENOME_SIZE
        if est_depth <= max_depth:
            result.append(sample)
            continue

        mean_read_len = (
            total_bases / total_reads if total_reads > 0 else float(_DEFAULT_READ_LEN)
        )
        target_reads = max(int(max_depth * _DEFAULT_GENOME_SIZE / mean_read_len), 1)
        status_console.print(
            f"[yellow]Subsample:[/yellow] "
            f"{sample if isinstance(sample, Path) else sample.sample_id} "
            f"~{est_depth:.0f}x depth → {max_depth:.0f}x "
            f"(target {target_reads} reads)"
        )

        from gmlst.utils import new_temp_dir

        # The subsampled files are consumed by the typing run after this
        # function returns, so the directory must outlive this scope
        # (cleanup happens at process exit).
        tmp = new_temp_dir("gmlst_sub_")
        per_file_reads = max(target_reads // len(paths), 1)
        new_paths: list[Path] = []
        for i, p in enumerate(paths):
            out = (
                tmp / f"sub_{i}.fastq"
                if isinstance(sample, SampleInput)
                else tmp / _subsampled_fastq_name(p)
            )
            _subsample_fastq_file(p, out, per_file_reads)
            new_paths.append(out)

        if isinstance(sample, SampleInput):
            result.append(
                SampleInput(
                    path=new_paths[0],
                    mate_path=new_paths[1] if len(new_paths) > 1 else None,
                    sample_id=sample.sample_id,
                    input_type=sample.input_type,
                )
            )
        else:
            result.append(new_paths[0])

    return result


def _subsample_fastq_file(
    input_path: Path, output_path: Path, target_reads: int
) -> None:
    """Truncate *input_path* to the first *target_reads* records as plain FASTQ.

    Writing uncompressed temporary FASTQ avoids Python's slow gzip compression
    (which previously added ~500s on high-depth Illumina runs) and lets KMA
    and minimap2 stream the truncated reads directly without re-decompression.
    """
    opener = gzip.open if _is_gzip_file(input_path) else open
    lines_needed = target_reads * 4
    with (
        opener(input_path, "rb") as fin,
        output_path.open("wb", buffering=1 << 20) as fout,
    ):
        fout.writelines(islice(fin, lines_needed))
