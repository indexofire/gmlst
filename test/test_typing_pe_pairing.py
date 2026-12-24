from __future__ import annotations

from pathlib import Path

import pytest

from gmlst.commands.typing_fastq import prepare_sample_paths_for_pairing
from gmlst.readers.sample import (
    SampleInput,
    _extract_fastq_pair_info,
    prepare_sample_inputs,
)


def test_extract_fastq_pair_info_patterns() -> None:
    assert _extract_fastq_pair_info(Path("sample_R1.fastq")) == ("sample", "1")
    assert _extract_fastq_pair_info(Path("sample_R2.fastq.gz")) == ("sample", "2")
    assert _extract_fastq_pair_info(Path("sample_R1_001.fastq.gz")) == ("sample", "1")
    assert _extract_fastq_pair_info(Path("sample_R2_001.fastq.gz")) == ("sample", "2")
    assert _extract_fastq_pair_info(Path("sample_R1_010.fastq.gz")) == ("sample", "1")
    assert _extract_fastq_pair_info(Path("sample_r2_010.fastq.gz")) == ("sample", "2")
    assert _extract_fastq_pair_info(Path("sample.1.fq")) == ("sample", "1")
    assert _extract_fastq_pair_info(Path("sample_2.fq.gz")) == ("sample", "2")
    assert _extract_fastq_pair_info(Path("sample.fasta")) is None


def test_prepare_sample_paths_for_pairing_groups_detected_pairs(
    tmp_path: Path,
) -> None:
    r1 = tmp_path / "abc_R1.fastq"
    r2 = tmp_path / "abc_R2.fastq"
    single = tmp_path / "single.fastq"

    r1.write_text("@r1\nAAAA\n+\n####\n")
    r2.write_text("@r2\nTTTT\n+\n####\n")
    single.write_text("@s\nCCCC\n+\n####\n")

    prepared = prepare_sample_paths_for_pairing((r1, r2, single))
    assert len(prepared) == 2
    pair = prepared[0]
    assert isinstance(pair, SampleInput)
    assert pair.path == r1
    assert pair.mate_path == r2
    assert pair.sample_id == "abc"
    assert prepared[1] == single


def test_prepare_sample_inputs_rejects_cross_dir_same_named_fastq_pairs(
    tmp_path: Path,
) -> None:
    dir_a = tmp_path / "batch1"
    dir_b = tmp_path / "batch2"
    dir_a.mkdir()
    dir_b.mkdir()
    a_r1 = dir_a / "S1_R1.fastq.gz"
    a_r2 = dir_a / "S1_R2.fastq.gz"
    b_r1 = dir_b / "S1_R1.fastq.gz"
    b_r2 = dir_b / "S1_R2.fastq.gz"

    with pytest.raises(ValueError) as exc_info:
        prepare_sample_inputs([a_r1, a_r2, b_r1, b_r2])

    msg = str(exc_info.value)
    assert "S1" in msg
    assert str(a_r1) in msg
    assert str(b_r1) in msg


def test_prepare_sample_inputs_does_not_pair_across_directories(
    tmp_path: Path,
) -> None:
    dir_a = tmp_path / "dirA"
    dir_b = tmp_path / "dirB"
    dir_a.mkdir()
    dir_b.mkdir()
    r1 = dir_a / "S1_1.fq"
    r2 = dir_b / "S1_2.fq"

    prepared = prepare_sample_inputs([r1, r2])
    assert prepared == [r1, r2]


def test_prepare_sample_inputs_rejects_cross_dir_duplicate_unpaired_and_fasta(
    tmp_path: Path,
) -> None:
    dir_a = tmp_path / "dirA"
    dir_b = tmp_path / "dirB"
    dir_a.mkdir()
    dir_b.mkdir()

    fq_a = dir_a / "S1_1.fastq.gz"
    fq_b = dir_b / "S1_1.fastq.gz"
    with pytest.raises(ValueError) as fq_exc:
        prepare_sample_inputs([fq_a, fq_b])
    assert "S1_1" in str(fq_exc.value)
    assert str(fq_a) in str(fq_exc.value)
    assert str(fq_b) in str(fq_exc.value)

    fa_a = dir_a / "S1.fna"
    fa_b = dir_b / "S1.fna"
    with pytest.raises(ValueError) as fa_exc:
        prepare_sample_inputs([fa_a, fa_b])
    assert "S1" in str(fa_exc.value)
    assert str(fa_a) in str(fa_exc.value)
    assert str(fa_b) in str(fa_exc.value)


def test_prepare_sample_inputs_rejects_duplicate_mate_in_same_directory(
    tmp_path: Path,
) -> None:
    r1_plain = tmp_path / "S1_R1.fastq"
    r1_gz = tmp_path / "S1_R1.fastq.gz"
    r2 = tmp_path / "S1_R2.fastq"

    with pytest.raises(ValueError) as exc_info:
        prepare_sample_inputs([r1_plain, r1_gz, r2])

    msg = str(exc_info.value)
    assert "S1" in msg
    assert str(r1_plain) in msg
    assert str(r1_gz) in msg


def test_prepare_sample_inputs_pairs_distinct_cross_dir_and_keeps_unknown_ext(
    tmp_path: Path,
) -> None:
    dir_a = tmp_path / "dirA"
    dir_b = tmp_path / "dirB"
    dir_a.mkdir()
    dir_b.mkdir()
    a_r1 = dir_a / "S1_R1.fastq.gz"
    a_r2 = dir_a / "S1_R2.fastq.gz"
    b_r1 = dir_b / "S2_R1.fastq.gz"
    b_r2 = dir_b / "S2_R2.fastq.gz"
    unknown = dir_b / "notes.txt"

    prepared = prepare_sample_inputs([a_r1, a_r2, b_r2, b_r1, unknown])
    assert prepared == [
        SampleInput.from_fastq_pair(a_r1, a_r2, "S1"),
        SampleInput.from_fastq_pair(b_r1, b_r2, "S2"),
        unknown,
    ]


def test_prepare_sample_inputs_sra_numeric_pairs_strip_mate_suffix(
    tmp_path: Path,
) -> None:
    srr_r1 = tmp_path / "SRR123_1.fastq.gz"
    srr_r2 = tmp_path / "SRR123_2.fastq.gz"
    err_r1 = tmp_path / "ERR456.1.fq.gz"
    err_r2 = tmp_path / "ERR456.2.fq.gz"
    illumina_r1 = tmp_path / "22VPA0001_S1_L001_R1_001.fastq.gz"
    illumina_r2 = tmp_path / "22VPA0001_S1_L001_R2_001.fastq.gz"
    unpaired = tmp_path / "isolate_1.fastq.gz"

    prepared = prepare_sample_inputs(
        [srr_r1, srr_r2, err_r1, err_r2, illumina_r1, illumina_r2, unpaired]
    )

    assert prepared == [
        SampleInput.from_fastq_pair(srr_r1, srr_r2, "SRR123"),
        SampleInput.from_fastq_pair(err_r1, err_r2, "ERR456"),
        SampleInput.from_fastq_pair(illumina_r1, illumina_r2, "22VPA0001"),
        unpaired,
    ]
    assert SampleInput.from_path(unpaired).sample_id == "isolate_1"
