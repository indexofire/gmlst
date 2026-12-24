"""Unit tests covering gene prediction tiers, training helpers, and fallbacks."""

from __future__ import annotations

import gzip
import io
import random
import subprocess
from pathlib import Path
from typing import Any

import pytest

import gmlst.core.gene_predictor as gp


def _build_synthetic_genome(min_bp: int = 105_000) -> str:
    """Build a deterministic synthetic bacterial contig with realistic 456 bp ORFs."""
    rng = random.Random(42)
    codons = [
        "GCT",
        "GCC",
        "GCA",
        "GAA",
        "GAG",
        "CTG",
        "TTA",
        "AAA",
        "AAG",
        "ATC",
        "ATT",
        "GGT",
        "GGC",
        "CCG",
        "GAC",
        "GAT",
        "TTC",
        "CAG",
        "CAA",
        "CGT",
        "AGC",
        "ACC",
        "GTA",
        "GTG",
    ]
    parts: list[str] = []
    total = 0
    while total < min_bp:
        body = "".join(rng.choice(codons) for _ in range(150))
        unit = f"AAGGAGTTTTTTATG{body}TAATTACGTACGT"
        parts.append(unit)
        total += len(unit)
    return "".join(parts)


def test_predicted_gene_key_property() -> None:
    gene = gp.PredictedGene(sample_id="S01", gene_id="gene_3", sequence="ATGAAATAA")
    assert gene.key == "S01|gene_3"


def test_train_pyrodigal_bytes_unavailable_short_and_valid(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    short_fa = tmp_path / "short.fna"
    short_fa.write_text(">c1\nATGAAATAA\n", encoding="utf-8")

    # pyrodigal missing -> None
    monkeypatch.setattr(gp, "pyrodigal", None)
    assert gp.train_pyrodigal_bytes(short_fa) is None
    monkeypatch.undo()

    # Empty and <20_000 bp samples -> None
    empty_fa = tmp_path / "empty.fna"
    empty_fa.write_text("", encoding="utf-8")
    assert gp.train_pyrodigal_bytes(empty_fa) is None
    assert gp.train_pyrodigal_bytes(short_fa) is None

    # >= 20_000 bp sample -> valid serialized TrainingInfo bytes
    long_fa = tmp_path / "long.fna"
    long_fa.write_text(f">contig1\n{_build_synthetic_genome()}\n", encoding="utf-8")
    raw = gp.train_pyrodigal_bytes(long_fa)
    assert raw is not None
    assert len(raw) > 0
    assert gp.pyrodigal is not None
    loaded = gp.pyrodigal.TrainingInfo.load(io.BytesIO(raw))
    assert loaded is not None


def test_create_pyrodigal_training_file_success_atomic_cleanup_and_errors(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    empty_fa = tmp_path / "empty.fna"
    empty_fa.write_text("", encoding="utf-8")
    out_trn = tmp_path / "models" / "model.trn"

    # Empty FASTA -> ValueError
    with pytest.raises(ValueError, match="No sequences found"):
        gp.create_pyrodigal_training_file(empty_fa, out_trn)

    # Valid genome -> creates .trn file atomically
    long_fa = tmp_path / "long.fna"
    long_fa.write_text(f">c1\n{_build_synthetic_genome()}\n", encoding="utf-8")
    created = gp.create_pyrodigal_training_file(long_fa, out_trn)
    assert created == out_trn
    assert out_trn.is_file()
    assert out_trn.stat().st_size > 0

    # Replace failure cleans up temporary file and re-raises
    failed_trn = tmp_path / "failed_dir" / "model.trn"

    def _fail_replace(_src: str, _dst: Path) -> None:
        raise OSError("rename blocked")

    monkeypatch.setattr(gp.os, "replace", _fail_replace)
    with pytest.raises(OSError, match="rename blocked"):
        gp.create_pyrodigal_training_file(long_fa, failed_trn)
    assert not failed_trn.exists()
    assert list(failed_trn.parent.iterdir()) == []
    monkeypatch.undo()

    # pyrodigal missing -> ImportError
    monkeypatch.setattr(gp, "pyrodigal", None)
    with pytest.raises(ImportError, match="pyrodigal is required"):
        gp.create_pyrodigal_training_file(empty_fa, out_trn)


def test_is_gzip_file_detects_extension_magic_and_plain(tmp_path: Path) -> None:
    gz_ext = tmp_path / "sample.fna.gz"
    gz_ext.write_bytes(b"not-checked-due-to-suffix")
    assert gp.ProdigalPredictor._is_gzip_file(gz_ext) is True

    magic_only = tmp_path / "sample.fna"
    with gzip.open(magic_only, "wb") as handle:
        handle.write(b">c1\nATGAAATAA\n")
    assert gp.ProdigalPredictor._is_gzip_file(magic_only) is True

    plain = tmp_path / "plain.fna"
    plain.write_text(">c1\nATGAAATAA\n", encoding="utf-8")
    assert gp.ProdigalPredictor._is_gzip_file(plain) is False


def test_predict_pyrodigal_error_recovery_and_fallback_paths(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\n" + ("ATG" * 50) + "\n", encoding="utf-8")
    meta_gene = gp.PredictedGene(sample_id="s1", gene_id="gene_1", sequence="ATG" * 40)
    cli_gene = gp.PredictedGene(sample_id="s1", gene_id="gene_cli", sequence="ATG" * 40)

    # 1. Single-mode "at least 20000" error retries meta mode and succeeds.
    calls: list[str | None] = []

    def _retry_meta(
        self: gp.ProdigalPredictor,
        _path: Path,
        _sid: str,
        mode_override: str | None = None,
    ) -> list[gp.PredictedGene]:
        calls.append(mode_override)
        if mode_override is None:
            raise ValueError("sequence must be at least 20000 characters")
        return [meta_gene]

    monkeypatch.setattr(gp.ProdigalPredictor, "_predict_with_pyrodigal", _retry_meta)
    pred = gp.ProdigalPredictor(tool="pyrodigal", mode="single", enable_fallback=True)
    assert pred.predict(sample, "s1") == [meta_gene]
    assert calls == [None, "meta"]

    # 2. Meta retry also raises RuntimeError -> falls back to prodigal CLI.
    def _both_fail(
        self: gp.ProdigalPredictor,
        _path: Path,
        _sid: str,
        mode_override: str | None = None,
    ) -> list[gp.PredictedGene]:
        if mode_override is None:
            raise RuntimeError("cannot find genes without having trained")
        raise RuntimeError("meta also failed")

    monkeypatch.setattr(gp.ProdigalPredictor, "_predict_with_pyrodigal", _both_fail)
    monkeypatch.setattr(
        gp.ProdigalPredictor,
        "_predict_with_prodigal_cli",
        lambda self, _p, _s: [cli_gene],
    )
    assert pred.predict(sample, "s1") == [cli_gene]

    # 3. enable_fallback=False propagates RuntimeError directly.
    strict = gp.ProdigalPredictor(
        tool="pyrodigal", mode="single", enable_fallback=False
    )
    with pytest.raises(RuntimeError, match="without having trained"):
        strict.predict(sample, "s1")

    # 4. ImportError falls back to CLI when enabled, propagates when disabled.
    def _missing_pyrodigal(
        self: gp.ProdigalPredictor,
        _path: Path,
        _sid: str,
        mode_override: str | None = None,
    ) -> list[gp.PredictedGene]:
        raise ImportError("no pyrodigal")

    monkeypatch.setattr(
        gp.ProdigalPredictor, "_predict_with_pyrodigal", _missing_pyrodigal
    )
    assert pred.predict(sample, "s1") == [cli_gene]
    with pytest.raises(ImportError, match="no pyrodigal"):
        strict.predict(sample, "s1")


def test_predict_with_prodigal_cli_missing_file_binary_training_and_error(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    missing_sample = tmp_path / "nope.fna"
    pred = gp.ProdigalPredictor(tool="prodigal", enable_fallback=True)
    with pytest.raises(FileNotFoundError, match="Sample FASTA not found"):
        pred.predict(missing_sample, "s1")

    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\n" + ("A" * 150) + "\n", encoding="utf-8")

    # Prodigal binary missing: fallback -> window slicing; strict -> ImportError.
    monkeypatch.setattr(gp.shutil, "which", lambda _bin: None)
    fallback_genes = pred.predict(sample, "s1")
    assert len(fallback_genes) == 1
    assert fallback_genes[0].sequence == "A" * 150

    strict = gp.ProdigalPredictor(tool="prodigal", enable_fallback=False)
    with pytest.raises(ImportError, match="prodigal is required"):
        strict.predict(sample, "s1")

    # Prodigal binary present, missing training file: strict raises, fallback warns.
    monkeypatch.setattr(gp.shutil, "which", lambda _bin: "/usr/bin/prodigal")
    missing_trn = tmp_path / "missing.trn"

    strict_trn = gp.ProdigalPredictor(
        tool="prodigal",
        mode="single",
        training_file=missing_trn,
        enable_fallback=False,
    )
    with pytest.raises(FileNotFoundError, match="Prodigal training file not found"):
        strict_trn.predict(sample, "s1")

    seen_cmds: list[list[str]] = []

    def _fake_run(
        cmd: list[str],
        **_kwargs: Any,
    ) -> subprocess.CompletedProcess[str]:
        seen_cmds.append(cmd)
        genes_path = Path(cmd[cmd.index("-d") + 1])
        genes_path.write_text(
            ">c1_1 # 1 # 120 # 1 # ID=1_1;partial=00\n"
            + ("A" * 120)
            + "\n"
            + ">c1_2 # 121 # 140 # -1 # ID=1_2;partial=01\n"
            + ("C" * 20)
            + "\n",
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(gp.subprocess, "run", _fake_run)
    fallback_trn = gp.ProdigalPredictor(
        tool="prodigal",
        mode="single",
        training_file=missing_trn,
        closed_ends=True,
        enable_fallback=True,
    )
    parsed = fallback_trn.predict(sample, "s1")
    assert "-t" not in seen_cmds[0]
    assert "-c" in seen_cmds[0]
    # Short 20 bp gene is filtered out (< min_gene_len=100).
    assert len(parsed) == 1
    assert parsed[0].contig_id == "c1"
    assert parsed[0].partial_begin is False
    assert parsed[0].partial_end is False

    # Non-retryable CalledProcessError in meta mode propagates unchanged.
    def _fail_run(
        cmd: list[str],
        **_kwargs: Any,
    ) -> subprocess.CompletedProcess[str]:
        raise subprocess.CalledProcessError(2, cmd, output="", stderr="fatal failure")

    monkeypatch.setattr(gp.subprocess, "run", _fail_run)
    meta_cli = gp.ProdigalPredictor(tool="prodigal", mode="meta", enable_fallback=True)
    with pytest.raises(subprocess.CalledProcessError):
        meta_cli.predict(sample, "s1")


def test_predict_with_prodigal_cli_gzip_training_file_and_meta_retry(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    gz_sample = tmp_path / "reads.fna.gz"
    with gzip.open(gz_sample, "wt", encoding="utf-8") as handle:
        handle.write(">contigA\n" + ("ATG" * 50) + "\n")

    trn_file = tmp_path / "species.trn"
    trn_file.write_bytes(b"trn-placeholder")

    monkeypatch.setattr(gp.shutil, "which", lambda _bin: "/usr/bin/prodigal")
    seen_cmds: list[list[str]] = []
    decompressed_contents: list[str] = []

    def _retry_on_short(
        cmd: list[str],
        **_kwargs: Any,
    ) -> subprocess.CompletedProcess[str]:
        seen_cmds.append(cmd)
        in_path = Path(cmd[cmd.index("-i") + 1])
        decompressed_contents.append(in_path.read_text(encoding="utf-8"))
        if cmd[cmd.index("-p") + 1] == "single":
            raise subprocess.CalledProcessError(
                1, cmd, output="", stderr="Sequence must be >= 20000 characters"
            )
        genes_path = Path(cmd[cmd.index("-d") + 1])
        genes_path.write_text(
            ">contigA_1 # 10 # 130 # -1 # ID=1_1;partial=10\n" + ("G" * 120) + "\n",
            encoding="utf-8",
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(gp.subprocess, "run", _retry_on_short)
    pred = gp.ProdigalPredictor(
        tool="prodigal",
        mode="single",
        training_file=trn_file,
        enable_fallback=True,
    )
    genes = pred.predict(gz_sample, "S2")

    assert len(seen_cmds) == 2
    assert "-t" in seen_cmds[0]
    assert str(trn_file) in seen_cmds[0]
    assert seen_cmds[1][seen_cmds[1].index("-p") + 1] == "meta"
    assert "-t" not in seen_cmds[1]
    assert decompressed_contents[0].startswith(">contigA\n")
    assert len(genes) == 1
    assert genes[0].strand == "-"
    assert genes[0].partial_begin is True
    assert genes[0].partial_end is False


def test_load_training_info_caching_memory_bytes_file_and_errors(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    long_fa = tmp_path / "genome.fna"
    long_fa.write_text(f">contig1\n{_build_synthetic_genome()}\n", encoding="utf-8")
    trn_bytes = gp.train_pyrodigal_bytes(long_fa)
    assert trn_bytes is not None

    # 1. Valid training_info_bytes loads and caches.
    pred_bytes = gp.ProdigalPredictor(mode="single", training_info_bytes=trn_bytes)
    info1 = pred_bytes._load_training_info()
    info2 = pred_bytes._load_training_info()
    assert info1 is not None
    assert info2 is info1

    # 2. Corrupt training_info_bytes: fallback -> None; strict -> raises.
    bad_fb = gp.ProdigalPredictor(
        mode="single", training_info_bytes=b"corrupt", enable_fallback=True
    )
    assert bad_fb._load_training_info() is None

    bad_strict = gp.ProdigalPredictor(
        mode="single", training_info_bytes=b"corrupt", enable_fallback=False
    )
    with pytest.raises((OSError, EOFError, ValueError)):
        bad_strict._load_training_info()

    # 3. Valid training_file loads and caches; corrupt file falls back or raises.
    trn_file = tmp_path / "trained.trn"
    trn_file.write_bytes(trn_bytes)
    pred_file = gp.ProdigalPredictor(mode="single", training_file=trn_file)
    file_info = pred_file._load_training_info()
    assert file_info is not None
    assert pred_file._load_training_info() is file_info

    corrupt_trn = tmp_path / "corrupt.trn"
    corrupt_trn.write_bytes(b"broken")
    assert (
        gp.ProdigalPredictor(
            mode="single", training_file=corrupt_trn, enable_fallback=True
        )._load_training_info()
        is None
    )
    with pytest.raises((OSError, EOFError, ValueError)):
        gp.ProdigalPredictor(
            mode="single", training_file=corrupt_trn, enable_fallback=False
        )._load_training_info()

    # 4. Neither training source -> None.
    assert gp.ProdigalPredictor(mode="single")._load_training_info() is None

    # 5. pyrodigal is None: returns None when no training data, raises when set.
    monkeypatch.setattr(gp, "pyrodigal", None)
    assert gp.ProdigalPredictor(mode="single")._load_training_info() is None
    with pytest.raises(ImportError, match="pyrodigal is required"):
        gp.ProdigalPredictor(
            mode="single", training_info_bytes=trn_bytes
        )._load_training_info()
    with pytest.raises(ImportError, match="pyrodigal is required"):
        gp.ProdigalPredictor(mode="meta")._predict_with_pyrodigal(long_fa, "s1")


def test_predict_with_pyrodigal_modes_and_length_filtering(tmp_path: Path) -> None:
    long_fa = tmp_path / "genome.fna"
    long_fa.write_text(f">contig1\n{_build_synthetic_genome()}\n", encoding="utf-8")
    trn_bytes = gp.train_pyrodigal_bytes(long_fa)
    assert trn_bytes is not None

    # Pre-trained single mode with max_gene_len filtering out longer ORFs (300bp).
    pred_trained = gp.ProdigalPredictor(
        tool="pyrodigal",
        mode="single",
        min_gene_len=100,
        max_gene_len=250,
        training_info_bytes=trn_bytes,
    )
    filtered = pred_trained._predict_with_pyrodigal(long_fa, "s1")
    assert all(100 <= len(g.sequence) <= 250 for g in filtered)

    # Meta mode finds the 300 bp synthetic ORFs.
    pred_meta = gp.ProdigalPredictor(
        tool="pyrodigal",
        mode="meta",
        min_gene_len=100,
        max_gene_len=500,
    )
    meta_genes = pred_meta._predict_with_pyrodigal(long_fa, "s1")
    assert len(meta_genes) > 0
    assert all(100 <= len(g.sequence) <= 500 for g in meta_genes)

    # Untrained single mode on >=20kb sample trains inline via finder.train().
    pred_single = gp.ProdigalPredictor(
        tool="pyrodigal", mode="single", min_gene_len=100, max_gene_len=500
    )
    single_genes = pred_single._predict_with_pyrodigal(long_fa, "s1")
    assert len(single_genes) > 0

    # Auto mode on short sample switches to meta automatically.
    short_fa = tmp_path / "short.fna"
    short_fa.write_text(f">c1\n{_build_synthetic_genome(min_bp=2000)}\n")
    pred_auto = gp.ProdigalPredictor(
        tool="pyrodigal", mode="auto", min_gene_len=100, max_gene_len=500
    )
    auto_genes = pred_auto._predict_with_pyrodigal(short_fa, "s1")
    assert len(auto_genes) > 0


def test_fallback_predict_whole_sliced_and_short_contigs(tmp_path: Path) -> None:
    sample = tmp_path / "contigs.fna"
    sample.write_text(
        ">too_short\n"
        + ("A" * 50)
        + "\n"
        + ">exact_fit\n"
        + ("C" * 180)
        + "\n"
        + ">long_contig\n"
        + ("G" * 450)
        + "\n",
        encoding="utf-8",
    )

    pred = gp.ProdigalPredictor(min_gene_len=100, max_gene_len=200)
    genes = pred._fallback_predict(sample, "S1")

    # too_short (50bp) skipped; exact_fit emitted whole; long_contig (450bp)
    # sliced into windows of 200: [1..200], [201..400], tail 50bp skipped.
    assert len(genes) == 3

    whole = genes[0]
    assert whole.contig_id == "exact_fit"
    assert whole.start == 1
    assert whole.end == 180
    assert whole.partial_begin is False
    assert whole.partial_end is False

    win1, win2 = genes[1], genes[2]
    assert (win1.contig_id, win1.start, win1.end) == ("long_contig", 1, 200)
    assert (win1.partial_begin, win1.partial_end) == (False, True)
    assert (win2.contig_id, win2.start, win2.end) == ("long_contig", 201, 400)
    assert (win2.partial_begin, win2.partial_end) == (True, True)


def test_long_gene_over_5kb_retained_when_uncapped_and_filtered_when_capped(
    tmp_path: Path,
) -> None:
    """Valid >5 kb bacterial ORFs must be kept when max_gene_len is None."""
    rng = random.Random(99)
    sense_codons = [
        "GCT",
        "GCC",
        "GAA",
        "GAG",
        "CTG",
        "AAA",
        "ATC",
        "GGT",
        "CCG",
        "GAC",
        "TTC",
        "CAG",
        "CGT",
        "AGC",
        "ACC",
        "GTG",
    ]
    # Build a 6,006 bp ORF (ATG + 2000 sense codons + TAA) flanked by RBS/spacer.
    long_orf = "ATG" + "".join(rng.choice(sense_codons) for _ in range(2000)) + "TAA"
    assert len(long_orf) == 6006
    contig = "AAGGAGTTTTTT" + long_orf + "TTACGTACGTTT"

    sample = tmp_path / "long_gene.fna"
    sample.write_text(f">c1\n{contig}\n", encoding="utf-8")

    # Uncapped default (max_gene_len=None) keeps the >5 kb gene.
    uncapped = gp.ProdigalPredictor(tool="pyrodigal", mode="meta")
    uncapped_genes = uncapped.predict(sample, "s1")
    assert any(len(g.sequence) > 5000 for g in uncapped_genes)

    # Explicit int cap preserves backward compatibility and filters it out.
    capped = gp.ProdigalPredictor(tool="pyrodigal", mode="meta", max_gene_len=5000)
    capped_genes = capped.predict(sample, "s1")
    assert all(len(g.sequence) <= 5000 for g in capped_genes)

    # Prodigal CLI parser also respects max_gene_len=None vs explicit int.
    genes_fna = tmp_path / "prodigal_out.fna"
    genes_fna.write_text(
        f">c1_1 # 13 # 6018 # 1 # ID=1_1;partial=00\n{long_orf}\n",
        encoding="utf-8",
    )
    assert len(uncapped._parse_predicted_genes(genes_fna, "s1")) == 1
    assert len(capped._parse_predicted_genes(genes_fna, "s1")) == 0

    # cds.predict_cds_genes_impl retains >5 kb genes.
    from gmlst.core.cds import predict_cds_genes_impl

    cds_genes = predict_cds_genes_impl(
        sample,
        cds_prediction_mode="meta",
        cds_training_file=None,
        cds_closed_ends=False,
    )
    assert any(len(g.sequence) > 5000 for g in cds_genes)
