from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner, Result

from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import LocusCall
from gmlst.calling.st_lookup import STResult
from gmlst.cli import main
from gmlst.commands.utils_extract import _normalize_rendered_allele
from gmlst.database.schema import Scheme


def test_utils_group_help_shows_commands() -> None:
    runner = CliRunner()
    result = runner.invoke(main, ["utils", "--help"])
    assert result.exit_code == 0
    assert "Utility commands for extraction" in result.output
    assert "extract" in result.output
    assert "concat" in result.output
    assert "check" in result.output


def test_utils_subcommand_help_has_descriptions() -> None:
    runner = CliRunner()
    extract_help = runner.invoke(main, ["utils", "extract", "--help"])
    concat_help = runner.invoke(main, ["utils", "concat", "--help"])
    check_help = runner.invoke(main, ["utils", "check", "--help"])

    assert extract_help.exit_code == 0
    assert concat_help.exit_code == 0
    assert check_help.exit_code == 0
    assert "Extract allele/novel data" in extract_help.output
    assert "Concatenate multi-record FASTA" in concat_help.output
    assert "Backend to check dependency installation" in check_help.output


def test_utils_check_reports_backend_available(monkeypatch) -> None:
    class _DummyAligner:
        def check_dependencies(self) -> None:
            return None

    monkeypatch.setattr(
        "gmlst.commands.utils.get_aligner", lambda _name: _DummyAligner()
    )

    runner = CliRunner()
    result = runner.invoke(main, ["utils", "check", "-b", "blastn"])
    assert result.exit_code == 0
    assert "[OK] backend=blastn is available" in result.output


def test_utils_check_reports_backend_missing(monkeypatch) -> None:
    class _DummyAligner:
        def check_dependencies(self) -> None:
            raise RuntimeError("binary not found")

    monkeypatch.setattr(
        "gmlst.commands.utils.get_aligner", lambda _name: _DummyAligner()
    )

    runner = CliRunner()
    result = runner.invoke(main, ["utils", "check", "-b", "blastn"])
    assert result.exit_code == 1
    assert "[FAIL] backend=blastn" in result.output


def test_utils_extract_allele_mode_outputs_fasta(monkeypatch, tmp_path: Path) -> None:
    sample = tmp_path / "sample.fasta"
    sample.write_text(">contig1\nATGCATGCATGC\n")

    dna_path = tmp_path / "dnaN.tfa"
    dna_path.write_text(">dnaN_1\nATGCATGC\n")
    gyr_path = tmp_path / "gyrB.tfa"
    gyr_path.write_text(">gyrB_5\nGCGCGCGC\n")

    scheme = Scheme(
        name="ecoli_1",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": dna_path, "gyrB": gyr_path},
        profile_file=None,
    )

    def _fake_ensure_scheme(self, name: str, **_kwargs):
        assert name == "ecoli_1"
        return scheme

    def _fake_run_typing(**_kwargs):
        return [
            STResult(
                sample_id="sample",
                scheme="ecoli_1",
                st=1,
                locus_calls={
                    "dnaN": LocusCall(
                        locus="dnaN",
                        allele_id="1",
                        call_type="exact",
                        confidence=1.0,
                        best_match=AlleleMatch(
                            locus="dnaN",
                            allele_id="1",
                            identity=100.0,
                            coverage=1.0,
                        ),
                    ),
                    "gyrB": LocusCall(
                        locus="gyrB",
                        allele_id="5",
                        call_type="exact",
                        confidence=1.0,
                        best_match=AlleleMatch(
                            locus="gyrB",
                            allele_id="5",
                            identity=100.0,
                            coverage=1.0,
                        ),
                    ),
                },
                backend="blastn",
                runtime_seconds=0.01,
            )
        ]

    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)
    monkeypatch.setattr(
        "gmlst.commands.utils.DatabaseCache.ensure_scheme",
        _fake_ensure_scheme,
    )

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(sample),
            "-s",
            "ecoli_1",
            "--allele",
            "dnaN",
        ],
    )

    assert result.exit_code == 0
    assert ">sample|dnaN_1" in result.output
    assert "ATGCATGC" in result.output
    assert "gyrB" not in result.output


def test_utils_extract_novel_from_json(tmp_path: Path) -> None:
    payload = [
        {
            "sample_id": "sample_A",
            "scheme": "ecoli_1",
            "st": None,
            "allele_calls": {
                "dnaN": {
                    "allele_id": "101",
                    "call_type": "novel",
                    "novel_sequence": "ATGCATGC",
                },
                "gyrB": {
                    "allele_id": "5",
                    "call_type": "exact",
                    "novel_sequence": None,
                },
            },
        }
    ]
    result_json = tmp_path / "result.json"
    result_json.write_text(json.dumps(payload))

    out_dir = tmp_path / "novel"

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(result_json),
            "--novel-allele",
            "--novel-profile",
            "--data-dir",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0

    allele_file = out_dir / "dnaN_novel.fasta"
    profile_file = out_dir / "profiles_novel.txt"
    assert allele_file.exists()
    assert profile_file.exists()
    assert "dnaN_n1" in allele_file.read_text()
    assert "N1\tsample_A\tn1\t5" in profile_file.read_text()


def test_utils_extract_novel_from_enveloped_json(tmp_path: Path) -> None:
    payload = [
        {
            "sample_id": "sample_A",
            "scheme": "ecoli_1",
            "st": None,
            "allele_calls": {
                "dnaN": {
                    "allele_id": "101",
                    "call_type": "novel",
                    "novel_sequence": "ATGCATGC",
                },
                "gyrB": {
                    "allele_id": "5",
                    "call_type": "exact",
                    "novel_sequence": None,
                },
            },
        }
    ]
    result_json = tmp_path / "result.json"
    result_json.write_text(
        json.dumps({"schema_version": "gmlst-typing-v1", "data": payload}, indent=2)
    )

    out_dir = tmp_path / "novel"

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(result_json),
            "--novel-allele",
            "--novel-profile",
            "--data-dir",
            str(out_dir),
        ],
    )
    assert result.exit_code == 0

    allele_file = out_dir / "dnaN_novel.fasta"
    profile_file = out_dir / "profiles_novel.txt"
    assert allele_file.exists()
    assert profile_file.exists()
    assert "dnaN_n1" in allele_file.read_text()
    assert "N1\tsample_A\tn1\t5" in profile_file.read_text()


def test_utils_extract_novel_from_tsv_with_samples_dir(
    monkeypatch,
    tmp_path: Path,
) -> None:
    tsv = tmp_path / "results.tsv"
    tsv.write_text("sample\tST\tdnaN\tgyrB\nsample_A\t-\t~101\t5\n")

    sample_file = tmp_path / "sample_A.fasta"
    sample_file.write_text(">s\nATGC\n")

    dna_path = tmp_path / "dnaN.tfa"
    dna_path.write_text(">dnaN_1\nATGC\n")
    gyr_path = tmp_path / "gyrB.tfa"
    gyr_path.write_text(">gyrB_5\nGCGC\n")
    scheme = Scheme(
        name="ecoli_1",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": dna_path, "gyrB": gyr_path},
        profile_file=None,
    )

    def _fake_ensure_scheme(self, name: str, **_kwargs):
        assert name == "ecoli_1"
        return scheme

    def _fake_run_typing(**_kwargs):
        return [
            STResult(
                sample_id="sample_A",
                scheme="ecoli_1",
                st=None,
                locus_calls={
                    "dnaN": LocusCall(
                        locus="dnaN",
                        allele_id="101",
                        call_type="novel",
                        confidence=0.9,
                        novel_sequence="ATGCATGC",
                        best_match=AlleleMatch(
                            locus="dnaN",
                            allele_id="101",
                            identity=97.0,
                            coverage=1.0,
                        ),
                    ),
                    "gyrB": LocusCall(
                        locus="gyrB",
                        allele_id="5",
                        call_type="exact",
                        confidence=1.0,
                        best_match=AlleleMatch(
                            locus="gyrB",
                            allele_id="5",
                            identity=100.0,
                            coverage=1.0,
                        ),
                    ),
                },
                backend="blastn",
                runtime_seconds=0.01,
            )
        ]

    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)
    monkeypatch.setattr(
        "gmlst.commands.utils.DatabaseCache.ensure_scheme",
        _fake_ensure_scheme,
    )

    out_dir = tmp_path / "novel_out"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(tsv),
            "-s",
            "ecoli_1",
            "--novel-allele",
            "--novel-profile",
            "--samples-dir",
            str(tmp_path),
            "--data-dir",
            str(out_dir),
        ],
    )

    assert result.exit_code == 0
    assert (out_dir / "dnaN_novel.fasta").exists()
    assert (out_dir / "profiles_novel.txt").exists()


def test_utils_concat_builds_single_sequence(tmp_path: Path) -> None:
    fasta = tmp_path / "alleles.fasta"
    fasta.write_text(">a\nAAAA\n>b\nTTTT\n")

    runner = CliRunner()
    result = runner.invoke(main, ["utils", "concat", "-i", str(fasta)])

    assert result.exit_code == 0
    assert ">alleles_concat" in result.output
    assert "AAAATTTT" in result.output


def test_utils_concat_writes_output_file(tmp_path: Path) -> None:
    fasta = tmp_path / "alleles.fasta"
    fasta.write_text(">a\nAAAA\n>b\nTTTT\n")
    out = tmp_path / "concat.fasta"

    runner = CliRunner()
    result = runner.invoke(main, ["utils", "concat", "-i", str(fasta), "-o", str(out)])

    assert result.exit_code == 0
    assert result.output == ""
    assert out.read_text() == ">alleles_concat\nAAAATTTT\n"


def _novel_json_entry(sample_id: str, **overrides: object) -> dict:
    entry: dict = {
        "sample_id": sample_id,
        "scheme": "ecoli_1",
        "st": None,
        "is_complete": True,
        "has_conflicting_multicopy": False,
        "allele_calls": {
            "dnaN": {
                "allele_id": "5",
                "call_type": "exact",
                "novel_sequence": None,
            },
            "gyrB": {
                "allele_id": "7",
                "call_type": "exact",
                "novel_sequence": None,
            },
        },
    }
    entry.update(overrides)
    return entry


def _run_novel_profile_json(tmp_path: Path, entries: list[dict]) -> Result:
    result_json = tmp_path / "result.json"
    result_json.write_text(json.dumps(entries))

    out_dir = tmp_path / "novel"
    runner = CliRunner()
    return runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(result_json),
            "--novel-profile",
            "--data-dir",
            str(out_dir),
        ],
    )


def test_utils_extract_novel_json_collects_st_null_complete(tmp_path: Path) -> None:
    result = _run_novel_profile_json(
        tmp_path, [_novel_json_entry("sample_A", is_complete=True)]
    )
    assert result.exit_code == 0
    profile_file = tmp_path / "novel" / "profiles_novel.txt"
    assert profile_file.exists()
    assert "N1\tsample_A\t5\t7" in profile_file.read_text()


def test_utils_extract_novel_json_skips_conflicting_multicopy(
    tmp_path: Path,
) -> None:
    result = _run_novel_profile_json(
        tmp_path,
        [_novel_json_entry("sample_A", has_conflicting_multicopy=True)],
    )
    assert result.exit_code == 0
    assert not (tmp_path / "novel" / "profiles_novel.txt").exists()


def test_utils_extract_novel_json_skips_incomplete(tmp_path: Path) -> None:
    result = _run_novel_profile_json(
        tmp_path,
        [_novel_json_entry("sample_A", is_complete=False)],
    )
    assert result.exit_code == 0
    assert not (tmp_path / "novel" / "profiles_novel.txt").exists()


def test_normalize_rendered_allele_variants() -> None:
    assert _normalize_rendered_allele("23") == "23"
    assert _normalize_rendered_allele("23*") == "23"
    assert _normalize_rendered_allele("19;contig1:3153925-3154481:+") == "19"
    assert _normalize_rendered_allele("23*;contig1:1-500:+") == "23"
    assert _normalize_rendered_allele("~2") == "-"
    assert _normalize_rendered_allele("15?") == "-"
    assert _normalize_rendered_allele("1,2") == "-"
    assert _normalize_rendered_allele("-") == "-"
    assert _normalize_rendered_allele("") == "-"


def test_utils_extract_novel_profile_from_tsv_normalizes_rendered_values(
    tmp_path: Path,
) -> None:
    """Plain-TSV novel extraction must not leak render markers into profiles.

    ``23*`` (same-allele multicopy) and ``19;contig…`` (``--detail`` suffix)
    carry valid allele ids and count as resolved; ``~``/``?``/``,``
    markers and known STs disqualify the row.
    """
    tsv = tmp_path / "results.tsv"
    tsv.write_text(
        "sample\tST\tdnaN\tgyrB\n"
        "s_multicopy\t-\t23*\t19;contig1:3153925-3154481:+\n"
        "s_novel\t-\t~2\t5\n"
        "s_known\t3\t1\t2\n"
        "s_partial\t-\t15?\t1\n"
        "s_conflict\t-\t1,2\t3\n"
        "s_missing\t-\t-\t1\n"
    )

    out_dir = tmp_path / "novel"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(tsv),
            "--novel-profile",
            "--data-dir",
            str(out_dir),
        ],
    )

    assert result.exit_code == 0
    profile_file = out_dir / "profiles_novel.txt"
    assert profile_file.exists()
    expected = "ST\tsample\tdnaN\tgyrB\nN1\ts_multicopy\t23\t19\n"
    assert profile_file.read_text() == expected


def test_utils_extract_tsv_retyping_skips_non_tilde_and_writes_direct_profiles(
    monkeypatch,
    tmp_path: Path,
) -> None:
    """Only rows carrying ``~`` markers are re-typed; exact novel STs write directly."""
    tsv = tmp_path / "results.tsv"
    tsv.write_text(
        "FILE\tSCHEME\tST\tSCORE\tSTATUS\tdnaN\tgyrB\n"
        "s_known\tecoli_1\t3\t100.0\tPERFECT\t1\t5\n"
        "s_exact_novel_st\tecoli_1\t-\t100.0\tNOVEL\t23*\t19;contig1:1-500:+\n"
        "s_partial\tecoli_1\t-\t80.0\tMISSING\t15?\t5\n"
        "s_novel\tecoli_1\t-\t98.0\tNOVEL\t~101;contig1:1-500:+\t5\n"
    )

    samples_dir = tmp_path / "samples"
    samples_dir.mkdir()
    # Only s_novel exists on disk; skipped samples must not be resolved or re-typed.
    (samples_dir / "s_novel.fasta").write_text(">c\nATGC\n")

    dna_path = tmp_path / "dnaN.tfa"
    dna_path.write_text(">dnaN_1\nATGC\n")
    gyr_path = tmp_path / "gyrB.tfa"
    gyr_path.write_text(">gyrB_5\nGCGC\n")
    scheme = Scheme(
        name="ecoli_1",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": dna_path, "gyrB": gyr_path},
        profile_file=None,
    )

    retyped_paths: list[Path] = []

    def _fake_run_typing(**kwargs):
        retyped_paths.extend(kwargs["sample_paths"])
        return [
            STResult(
                sample_id="s_novel",
                scheme="ecoli_1",
                st=None,
                locus_calls={
                    "dnaN": LocusCall(
                        locus="dnaN",
                        allele_id="101",
                        call_type="novel",
                        confidence=0.9,
                        novel_sequence="ATGCATGC",
                    ),
                    "gyrB": LocusCall(
                        locus="gyrB",
                        allele_id="5",
                        call_type="exact",
                        confidence=1.0,
                    ),
                },
                backend="blastn",
                runtime_seconds=0.01,
            )
        ]

    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)
    monkeypatch.setattr(
        "gmlst.commands.utils.DatabaseCache.ensure_scheme",
        lambda self, name, **_kwargs: scheme,
    )

    out_dir = tmp_path / "novel_out"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(tsv),
            "-s",
            "ecoli_1",
            "--novel-allele",
            "--novel-profile",
            "--samples-dir",
            str(samples_dir),
            "--data-dir",
            str(out_dir),
        ],
    )

    assert result.exit_code == 0, result.output
    assert [p.name for p in retyped_paths] == ["s_novel.fasta"]
    assert "dnaN_n1" in (out_dir / "dnaN_novel.fasta").read_text()
    assert (out_dir / "profiles_novel.txt").read_text() == (
        "ST\tsample\tdnaN\tgyrB\nN1\ts_novel\tn1\t5\nN2\ts_exact_novel_st\t23\t19\n"
    )


def test_utils_extract_tsv_retyping_skips_typing_completely_when_no_tilde_rows(
    monkeypatch,
    tmp_path: Path,
) -> None:
    tsv = tmp_path / "results.tsv"
    tsv.write_text("sample\tST\tdnaN\tgyrB\ns_known\t3\t1\t5\ns_exact_novel\t-\t2\t9\n")
    samples_dir = tmp_path / "samples"
    samples_dir.mkdir()

    def _forbid(*_args, **_kwargs):
        raise AssertionError("run_typing / ensure_scheme must not be called")

    monkeypatch.setattr("gmlst.core.run_typing", _forbid)
    monkeypatch.setattr("gmlst.commands.utils.DatabaseCache.ensure_scheme", _forbid)

    out_dir = tmp_path / "novel_out"
    result = CliRunner().invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(tsv),
            "-s",
            "ecoli_1",
            "--novel-allele",
            "--novel-profile",
            "--samples-dir",
            str(samples_dir),
            "--data-dir",
            str(out_dir),
        ],
    )

    assert result.exit_code == 0, result.output
    assert not list(out_dir.glob("*_novel.fasta"))
    assert (out_dir / "profiles_novel.txt").read_text() == (
        "ST\tsample\tdnaN\tgyrB\nN1\ts_exact_novel\t2\t9\n"
    )


def test_utils_extract_tsv_retyping_minimal_sample_list_falls_back_to_retyping_all(
    monkeypatch,
    tmp_path: Path,
) -> None:
    tsv = tmp_path / "samples.tsv"
    tsv.write_text("sample\nsample_A\n")
    (tmp_path / "sample_A.fasta").write_text(">c\nATGC\n")

    dna_path = tmp_path / "dnaN.tfa"
    dna_path.write_text(">dnaN_1\nATGC\n")
    scheme = Scheme(
        name="ecoli_1",
        loci=["dnaN"],
        allele_files={"dnaN": dna_path},
        profile_file=None,
    )
    seen: list[Path] = []

    def _fake_run_typing(**kwargs):
        seen.extend(kwargs["sample_paths"])
        return [
            STResult(
                sample_id="sample_A",
                scheme="ecoli_1",
                st=None,
                locus_calls={
                    "dnaN": LocusCall(
                        locus="dnaN",
                        allele_id="1",
                        call_type="novel",
                        confidence=0.9,
                        novel_sequence="ATGCATGC",
                    )
                },
                backend="blastn",
                runtime_seconds=0.01,
            )
        ]

    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)
    monkeypatch.setattr(
        "gmlst.commands.utils.DatabaseCache.ensure_scheme",
        lambda self, name, **_kwargs: scheme,
    )

    out_dir = tmp_path / "novel_out"
    result = CliRunner().invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(tsv),
            "-s",
            "ecoli_1",
            "--novel-allele",
            "--samples-dir",
            str(tmp_path),
            "--data-dir",
            str(out_dir),
        ],
    )

    assert result.exit_code == 0, result.output
    assert [p.name for p in seen] == ["sample_A.fasta"]
    assert (out_dir / "dnaN_novel.fasta").exists()
