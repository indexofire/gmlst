from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from gmlst.readers.fasta import FastaReader
from gmlst.schemefree.assembly_engine import MegahitAssembler
from gmlst.schemefree.config import AssemblyConfig, SchemaFreeConfig


def test_megahit_missing_raises_runtime_error_by_default(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: None)
    assembler = MegahitAssembler(min_contig_len=4)
    assert assembler.allow_fallback is False

    with pytest.raises(RuntimeError, match="megahit"):
        assembler.assemble(fastq, "s1", tmp_path / "out")


def test_megahit_empty_contigs_raises_runtime_error_by_default(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: "/usr/bin/megahit")
    monkeypatch.setattr(module.subprocess, "run", lambda *_a, **_k: None)

    assembler = MegahitAssembler(min_contig_len=4)
    with pytest.raises(RuntimeError, match="empty contigs"):
        assembler.assemble(fastq, "s1", tmp_path / "out")


def test_megahit_failure_raises_by_default(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: "/usr/bin/megahit")

    def fake_run(cmd, check, capture_output, text, timeout):
        raise subprocess.CalledProcessError(1, cmd, "", "boom")

    monkeypatch.setattr(module.subprocess, "run", fake_run)

    assembler = MegahitAssembler(min_contig_len=4)
    with pytest.raises(subprocess.CalledProcessError):
        assembler.assemble(fastq, "s1", tmp_path / "out")


def test_assembly_config_defaults_allow_fallback_false() -> None:
    cfg = AssemblyConfig()
    assert cfg.allow_fallback is False

    sf_cfg = SchemaFreeConfig()
    assert sf_cfg.assembly.allow_fallback is False
    assert sf_cfg._to_dict()["assembly"]["allow_fallback"] is False

    loaded = SchemaFreeConfig._from_dict({"assembly": {"allow_fallback": True}})
    assert loaded.assembly.allow_fallback is True


def test_fallback_assembly_when_megahit_missing(monkeypatch, tmp_path: Path) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n@r2\nGGGGCCCC\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: None)
    assembler = MegahitAssembler(min_contig_len=4, allow_fallback=True)

    out = assembler.assemble(fastq, "s1", tmp_path / "out")
    assert out.exists()
    seqs = [record.sequence for record in FastaReader(out).records()]
    assert seqs


def test_megahit_path_uses_final_contigs(monkeypatch, tmp_path: Path) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: "/usr/bin/megahit")

    def fake_run(cmd, check, capture_output, text, timeout):
        out_dir = Path(cmd[cmd.index("-o") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "final.contigs.fa").write_text(">contig1\nATCGATCGATCG\n")
        return None

    monkeypatch.setattr(module.subprocess, "run", fake_run)

    assembler = MegahitAssembler(min_contig_len=4, allow_fallback=False)
    out = assembler.assemble(fastq, "s1", tmp_path / "out")
    assert out.name == "final.contigs.fa"
    assert out.exists()


def test_megahit_retries_then_succeeds(monkeypatch, tmp_path: Path) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: "/usr/bin/megahit")
    attempts = {"n": 0}

    def fake_run(cmd, check, capture_output, text, timeout):
        attempts["n"] += 1
        if attempts["n"] == 1:
            raise module.subprocess.CalledProcessError(1, cmd, "", "boom")
        out_dir = Path(cmd[cmd.index("-o") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / "final.contigs.fa").write_text(">contig1\nATCGATCGATCG\n")
        return None

    monkeypatch.setattr(module.subprocess, "run", fake_run)

    assembler = MegahitAssembler(min_contig_len=4, retries=2, allow_fallback=False)
    out = assembler.assemble(fastq, "s1", tmp_path / "out")

    assert out.exists()
    assert attempts["n"] == 2


def test_megahit_timeout_falls_back(monkeypatch, tmp_path: Path) -> None:
    fastq = tmp_path / "sample.fastq"
    fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

    import gmlst.schemefree.assembly_engine as module

    monkeypatch.setattr(module.shutil, "which", lambda _: "/usr/bin/megahit")

    def fake_run(cmd, check, capture_output, text, timeout):
        raise module.subprocess.TimeoutExpired(cmd=cmd, timeout=timeout)

    monkeypatch.setattr(module.subprocess, "run", fake_run)

    assembler = MegahitAssembler(min_contig_len=4, retries=2, allow_fallback=True)
    out = assembler.assemble(fastq, "s1", tmp_path / "out")

    assert out.exists()
    assert out.name.endswith(".fallback.contigs.fasta")
