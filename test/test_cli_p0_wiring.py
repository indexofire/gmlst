"""Tests for P0 CLI wiring: duplicate sample IDs and worker CDS coordinate guard."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

import gmlst.commands.typing_runner as typing_runner
import gmlst.commands.typing_schemefree as typing_schemefree
import gmlst.core.pipeline as pipeline
from gmlst.cli import main
from gmlst.readers.sample import SampleInput


def test_typing_mlst_duplicate_sample_id_exits_cleanly(tmp_path: Path) -> None:
    dir_a = tmp_path / "a"
    dir_b = tmp_path / "b"
    dir_a.mkdir()
    dir_b.mkdir()
    fa_a = dir_a / "dup.fna"
    fa_b = dir_b / "dup.fna"
    fa_a.write_text(">c1\nATGCGTACGT\n", encoding="utf-8")
    fa_b.write_text(">c1\nATGCGTACGT\n", encoding="utf-8")

    runner = CliRunner()
    result = runner.invoke(
        main, ["typing", "mlst", "-s", "ecoli_1", str(fa_a), str(fa_b)]
    )

    assert result.exit_code == 1
    assert isinstance(result.exception, SystemExit)
    assert "Error:" in result.output
    assert "dup" in result.output


def test_typing_tgmlst_duplicate_sample_id_exits_cleanly(tmp_path: Path) -> None:
    dir_a = tmp_path / "a"
    dir_b = tmp_path / "b"
    dir_a.mkdir()
    dir_b.mkdir()
    fa_a = dir_a / "dup.fna"
    fa_b = dir_b / "dup.fna"
    fa_a.write_text(">c1\nATGCGTACGT\n", encoding="utf-8")
    fa_b.write_text(">c1\nATGCGTACGT\n", encoding="utf-8")

    runner = CliRunner()
    result = runner.invoke(main, ["typing", "tgmlst", str(fa_a), str(fa_b)])

    assert result.exit_code == 1
    assert isinstance(result.exception, SystemExit)
    assert "Error:" in result.output
    assert "dup" in result.output


def test_typing_tgmlst_engine_value_error_exits_cleanly(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fa = tmp_path / "s1.fna"
    fa.write_text(">c1\nATGCGTACGT\n", encoding="utf-8")

    def _boom(self: Any, *_args: Any, **_kwargs: Any) -> list[Any]:
        raise ValueError("Duplicate sample ID(s) detected: s1")

    monkeypatch.setattr(typing_schemefree.SchemeFreeTyper, "type_sample_files", _boom)

    runner = CliRunner()
    result = runner.invoke(main, ["typing", "tgmlst", "-q", str(fa)])

    assert result.exit_code == 1
    assert isinstance(result.exception, SystemExit)
    assert "Error:" in result.output
    assert "Duplicate sample ID" in result.output


def test_init_process_worker_skips_writing_cds_coordinates(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cds_out = tmp_path / "cds.tsv"
    cds_out.write_text("parent-output\n", encoding="utf-8")
    monkeypatch.setenv("GMLST_CGMLST_CDS_COORDINATES_OUT", str(cds_out))
    monkeypatch.setattr(typing_runner, "_PROCESS_WORKER_CTX", None)

    sample_fa = tmp_path / "s1.fna"
    sample_fa.write_text(">c1\nATGCGTACGT\n", encoding="utf-8")
    sample = SampleInput.from_path(sample_fa)

    captured: dict[str, Any] = {}

    class _DummyCtx:
        scheme = None

        def evolve(self, **_kwargs: Any) -> _DummyCtx:
            return self

    def _fake_setup(
        core: Any, sample_paths: Any, *args: Any, **kwargs: Any
    ) -> tuple[Any, list[SampleInput]]:
        captured.update(kwargs)
        assert core._cgmlst_cds_coordinates_out() == cds_out
        return _DummyCtx(), [sample]

    monkeypatch.setattr(pipeline, "_setup_typing_config", _fake_setup)

    base_kwargs: dict[str, Any] = {
        "scheme_name": "senterica_2",
        "backend": "minimap2",
        "cds_coordinates_out": cds_out,
    }
    typing_runner._init_process_worker(sample, base_kwargs, worker_threads=1)

    assert captured["cds_coordinates_out"] is None
    assert captured["write_cds_coordinates"] is False
    assert cds_out.read_text(encoding="utf-8") == "parent-output\n"
