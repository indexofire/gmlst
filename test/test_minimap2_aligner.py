"""Tests for minimap2 aligner (FASTA and FASTQ modes)."""

from pathlib import Path

import pytest

from gmlst.aligners import minimap2 as minimap2_mod


def test_align_fasta_respects_emit_cigar_flag(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1, fasta_emit_cigar=False)
    monkeypatch.setattr(minimap2_mod, "_parse_paf", lambda *_a, **_k: [])

    genome = tmp_path / "genome.fna"
    genome.write_text(">contig1\nATGC\n")
    index_dir = tmp_path / "index"
    index_dir.mkdir()
    (index_dir / "alleles.fasta").write_text(">abc_1\nATGC\n")

    captured: dict[str, object] = {}

    def fake_run_cmd(cmd: list[str], **_kwargs: object) -> None:
        captured["cmd"] = cmd

    monkeypatch.setattr(minimap2_mod, "run_cmd", fake_run_cmd)
    aligner._align_fasta(genome, index_dir, ["abc"])

    assert "-c" not in captured["cmd"]


def test_align_fasta_applies_fast_speed_profile(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1, fasta_speed_profile="fast")
    monkeypatch.setattr(minimap2_mod, "_parse_paf", lambda *_a, **_k: [])

    genome = tmp_path / "genome.fna"
    genome.write_text(">contig1\nATGC\n")
    index_dir = tmp_path / "index"
    index_dir.mkdir()
    (index_dir / "alleles.fasta").write_text(">abc_1\nATGC\n")

    captured: dict[str, object] = {}

    def fake_run_cmd(cmd: list[str], **_kwargs: object) -> None:
        captured["cmd"] = cmd

    monkeypatch.setattr(minimap2_mod, "run_cmd", fake_run_cmd)
    aligner._align_fasta(genome, index_dir, ["abc"])

    assert "-w" in captured["cmd"]
    assert "15" in captured["cmd"]


def test_align_fasta_applies_ultrafast_speed_profile(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1, fasta_speed_profile="ultrafast")
    monkeypatch.setattr(minimap2_mod, "_parse_paf", lambda *_a, **_k: [])

    genome = tmp_path / "genome.fna"
    genome.write_text(">contig1\nATGC\n")
    index_dir = tmp_path / "index"
    index_dir.mkdir()
    (index_dir / "alleles.fasta").write_text(">abc_1\nATGC\n")

    captured: dict[str, object] = {}

    def fake_run_cmd(cmd: list[str], **_kwargs: object) -> None:
        captured["cmd"] = cmd

    monkeypatch.setattr(minimap2_mod, "run_cmd", fake_run_cmd)
    aligner._align_fasta(genome, index_dir, ["abc"])

    assert "-f" in captured["cmd"]
    assert "0.001" in captured["cmd"]


def test_supports_fastq_returns_true() -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1)
    assert aligner.supports_fastq is True


def test_align_fastq_consensus_and_soft_clip_boundary(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import io

    from gmlst.aligners import _minimap2_fastq as mm2_fq

    index_dir = tmp_path / "index"
    index_dir.mkdir()
    # Rep is allele 1; sample has allele 2 differing at last base (pos 39)
    a1 = "ACGT" * 9 + "ACGA"
    a2 = "ACGT" * 9 + "ACGT"
    (index_dir / "alleles.fasta").write_text(f">abc_1\n{a1}\n>abc_2\n{a2}\n")

    r1 = tmp_path / "sample_R1.fastq"
    r1.write_text("@r1\n" + a2 + "\n+\n" + "I" * len(a2) + "\n")

    # Simulate minimap2 soft-clipping the mismatching last base (39M1S)
    sam_row = f"r1\t0\tabc\t1\t60\t39M1S\t*\t0\t0\t{a2}\t{'I' * len(a2)}\n"
    sam_payload = "\n".join([sam_row.strip()] * 15) + "\n"

    class _FakeProc:
        def __init__(self) -> None:
            self.stdout = io.StringIO(sam_payload)
            self.stderr = io.StringIO("")

        def wait(self) -> int:
            return 0

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", lambda *_a, **_k: _FakeProc())

    aligner = minimap2_mod.Minimap2Aligner(threads=1)
    result = aligner.align(r1, index_dir, ["abc"], "fastq")

    assert result.backend == "minimap2"
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "abc"
    assert hit.allele_id == "2"
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
    assert hit.depth == 15.0


def test_align_fastq_detects_mixed_known_alleles(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import io

    from gmlst.aligners import _minimap2_fastq as mm2_fq

    index_dir = tmp_path / "index"
    index_dir.mkdir()
    a1 = "ACGT" * 10
    a2 = "ACGT" * 5 + "TTGT" + "ACGT" * 4
    (index_dir / "alleles.fasta").write_text(f">abc_1\n{a1}\n>abc_2\n{a2}\n")

    r1 = tmp_path / "mixed_R1.fastq"
    r1.write_text("@r1\n" + a1 + "\n+\n" + "I" * len(a1) + "\n")

    sam_lines = [
        f"r1_{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{a1}\t{'I' * 40}" for i in range(20)
    ] + [f"r2_{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{a2}\t{'I' * 40}" for i in range(15)]
    sam_payload = "\n".join(sam_lines) + "\n"

    class _FakeProc:
        def __init__(self) -> None:
            self.stdout = io.StringIO(sam_payload)
            self.stderr = io.StringIO("")

        def wait(self) -> int:
            return 0

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", lambda *_a, **_k: _FakeProc())

    result = minimap2_mod.Minimap2Aligner(threads=1).align(
        r1, index_dir, ["abc"], "fastq"
    )
    allele_ids = sorted(m.allele_id for m in result.matches)
    assert allele_ids == ["1", "2"]
    assert all(m.identity == 100.0 and m.coverage == 1.0 for m in result.matches)


def test_align_fastq_divergent_lineage_triggers_targeted_pass2(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import io

    from gmlst.aligners import _minimap2_fastq as mm2_fq

    index_dir = tmp_path / "index"
    index_dir.mkdir()
    # dat_1 (Pass-1 rep) and dat_3 diverge by 10/80 = 12.5% (>= 3%)
    dat_1 = "ACGT" * 20
    dat_3 = "TGCA" * 2 + "ACGT" * 16 + "TGCA" * 2
    # Pass-1 consensus drops/mismatches 1 base near boundary -> closest allele is dat_3
    dat_3_p1 = "TGCA" * 2 + "ACGT" * 16 + "TGCA" + "TGCG"
    (index_dir / "alleles.fasta").write_text(f">dat_1\n{dat_1}\n>dat_3\n{dat_3}\n")

    r1 = tmp_path / "div_R1.fastq"
    r1.write_text("@r1\n" + dat_3 + "\n+\n" + "I" * len(dat_3) + "\n")

    seen_refs: list[str] = []

    class _FakeProc:
        def __init__(self, payload: str) -> None:
            self.stdout = io.StringIO(payload)
            self.stderr = io.StringIO("")

        def wait(self) -> int:
            return 0

    def _fake_popen(cmd: list[str], **_kwargs: object) -> _FakeProc:
        ref_path = Path(cmd[-2])
        ref_text = ref_path.read_text()
        seen_refs.append(ref_text)
        seq = dat_3_p1 if len(seen_refs) == 1 else dat_3
        sam_lines = [
            f"r_{i}\t0\tdat\t1\t60\t80M\t*\t0\t0\t{seq}\t{'I' * 80}" for i in range(20)
        ]
        return _FakeProc("\n".join(sam_lines) + "\n")

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", _fake_popen)

    result = minimap2_mod.Minimap2Aligner(threads=1).align(
        r1, index_dir, ["dat"], "fastq"
    )
    assert len(seen_refs) == 2
    assert dat_1 in seen_refs[0]
    assert dat_3 in seen_refs[1]
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "dat"
    assert hit.allele_id == "3"
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
