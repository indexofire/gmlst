"""Tests for FASTQ depth subsampling (typing_fastq.maybe_subsample_fastq)."""

from __future__ import annotations

import gzip
from pathlib import Path

from gmlst.commands.typing_fastq import maybe_subsample_fastq
from gmlst.readers.sample import SampleInput


def _write_fastq(path: Path, reads: int, read_len: int = 150) -> Path:
    # Plain (uncompressed) FASTA bytes keep the depth estimate deterministic:
    # ~330 bytes/read -> 1000 reads ≈ 0.038x with the 250 B/read model.
    seq = "ACGTACGTAC" * (read_len // 10)
    with path.open("w") as handle:
        for i in range(reads):
            handle.write(f"@r{i}\n{seq}\n+\n{'I' * read_len}\n")
    return path


def _count_reads(path: Path) -> int:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return sum(1 for i, _ in enumerate(handle) if i % 4 == 0)


def test_under_depth_sample_passes_through(tmp_path: Path) -> None:
    fq = _write_fastq(tmp_path / "shallow.fastq.gz", reads=10)

    out = maybe_subsample_fastq([fq], max_depth=100)

    assert out == [fq]


def test_subsample_output_survives_the_call(tmp_path: Path) -> None:
    fq = _write_fastq(tmp_path / "deep.fastq", reads=1000)

    out = maybe_subsample_fastq([fq], max_depth=0.01)

    assert out != [fq]
    subsampled = out[0]
    # The returned path must still exist once the function has returned —
    # the typing run consumes it later.
    assert isinstance(subsampled, Path)
    assert subsampled.exists(), "subsampled FASTQ deleted before use"
    assert _count_reads(subsampled) > 0


def test_subsample_truncates_to_target_reads(tmp_path: Path) -> None:
    fq = _write_fastq(tmp_path / "deep.fastq", reads=1000)

    out = maybe_subsample_fastq([fq], max_depth=0.01)

    subsampled = out[0]
    assert isinstance(subsampled, Path)
    # target = 0.01 * 5 Mb / 150 ≈ 333 reads
    assert 300 <= _count_reads(subsampled) <= 340


def test_subsample_paired_sample_input_keeps_metadata(tmp_path: Path) -> None:
    r1 = _write_fastq(tmp_path / "deep_R1.fastq", reads=1000)
    r2 = _write_fastq(tmp_path / "deep_R2.fastq", reads=1000)
    sample = SampleInput(sample_id="deep", path=r1, mate_path=r2, input_type="fastq")

    out = maybe_subsample_fastq([sample], max_depth=0.01)

    assert len(out) == 1
    result = out[0]
    assert isinstance(result, SampleInput)
    assert result.sample_id == "deep"
    assert result.path.exists()
    assert result.mate_path is not None
    assert result.mate_path.exists()


def test_cli_mlst_max_depth_option_reaches_typing_run(
    tmp_path: Path, monkeypatch
) -> None:
    """`typing mlst --max-depth` must reach the typing run (regression)."""
    from click.testing import CliRunner

    from gmlst.cli import main

    captured: dict[str, object] = {}

    def fake_run_mlst_like_typing(**kwargs):
        captured.update(kwargs)
        return None

    monkeypatch.setattr(
        "gmlst.commands.typing._run_mlst_like_typing",
        fake_run_mlst_like_typing,
    )
    monkeypatch.setattr(
        "gmlst.commands.typing.resolve_scheme_for_typing",
        lambda **_kwargs: "ecoli_1",
    )

    sample = tmp_path / "sample.fna"
    sample.write_text(">c1\nATGC\n")

    result = CliRunner().invoke(
        main,
        ["typing", "mlst", "-s", "ecoli_1", "--max-depth", "25", str(sample)],
    )

    assert result.exit_code == 0, result.output
    assert captured["max_fastq_depth"] == 25


def test_subsample_gzipped_fastq_estimates_uncompressed_depth_and_read_len(
    tmp_path: Path,
) -> None:
    import random

    rng = random.Random(7)
    fq_gz = tmp_path / "deep_300bp.fastq.gz"
    read_len = 300
    n_reads = 2000  # 600,000 bp -> 0.12x real depth
    with gzip.open(fq_gz, "wt") as handle:
        for i in range(n_reads):
            seq = "".join(rng.choice("ACGT") for _ in range(read_len))
            handle.write(f"@r{i}\n{seq}\n+\n{'I' * read_len}\n")

    # Under the old naive st_size / 250 * 150 / 5Mb model, this compressed file
    # looked far below 0.05x and was skipped; peeking must detect ~0.12x depth
    # and target 0.05 * 5 Mb / 300 ≈ 833 reads (not 1666 from hardcoded 150 bp).
    out = maybe_subsample_fastq([fq_gz], max_depth=0.05)

    assert len(out) == 1
    subsampled = out[0]
    assert isinstance(subsampled, Path)
    assert subsampled != fq_gz
    assert 780 <= _count_reads(subsampled) <= 880


def test_subsample_long_reads_uses_measured_read_length(tmp_path: Path) -> None:
    fq = _write_fastq(tmp_path / "long_reads.fastq", reads=500, read_len=1000)

    # 500 * 1000 bp = 500 kb = 0.10x; target at 0.04x is 200 kb / 1000 bp = 200 reads.
    out = maybe_subsample_fastq([fq], max_depth=0.04)

    subsampled = out[0]
    assert isinstance(subsampled, Path)
    assert subsampled != fq
    assert 190 <= _count_reads(subsampled) <= 210


def test_estimate_fastq_file_stats_multi_member_gzip_and_corrupt_fallback(
    tmp_path: Path,
) -> None:
    from gmlst.commands.typing_fastq import _estimate_fastq_file_stats

    seq = "ACGTACGTAC" * 20  # 200 bp
    member1 = "".join(f"@a{i}\n{seq}\n+\n{'I' * 200}\n" for i in range(150)).encode()
    member2 = "".join(f"@b{i}\n{seq}\n+\n{'I' * 200}\n" for i in range(150)).encode()
    bgzf_like = tmp_path / "multi.fastq.gz"
    bgzf_like.write_bytes(gzip.compress(member1) + gzip.compress(member2))

    est_reads, mean_len = _estimate_fastq_file_stats(bgzf_like)
    assert mean_len == 200.0
    assert 270 <= est_reads <= 330

    empty_fq = tmp_path / "empty.fastq"
    empty_fq.write_bytes(b"")
    assert _estimate_fastq_file_stats(empty_fq) == (0.0, 150.0)

    corrupt_gz = tmp_path / "corrupt.fastq.gz"
    corrupt_gz.write_bytes(b"\x1f\x8b\x08\x00" + b"X" * 1000)
    fallback_reads, fallback_len = _estimate_fastq_file_stats(corrupt_gz)
    assert fallback_reads >= 10.0
    assert fallback_len == 150.0
