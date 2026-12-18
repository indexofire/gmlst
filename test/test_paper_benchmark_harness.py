"""Unit tests for the MLST paper benchmark harness."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

pytest.importorskip(
    "benchmarks.mlst_paper",
    reason="local-only benchmarks/ directory is not tracked in git",
)

from benchmarks.mlst_paper.adapter_base import (  # noqa: E402  # repo root added for non-src benchmarks package
    normalize_st_value,
)
from benchmarks.mlst_paper.config import (  # noqa: E402  # repo root added for non-src benchmarks package
    CONCURRENCY_MODES,
    SCHEMES,
    RunRecord,
    SchemeSpec,
)
from benchmarks.mlst_paper.memory_profiler import (  # noqa: E402  # repo root added for non-src benchmarks package
    ProcessTreeMonitor,
    parse_gnu_time_maxrss_mb,
    wait_popen_with_rusage,
)
from benchmarks.mlst_paper.parsers import (  # noqa: E402  # repo root added for non-src benchmarks package
    parse_ariba_mlst_report,
    parse_cvmmlst_dir,
    parse_fastmlst_tsv,
    parse_gmlst_tsv,
    parse_mentalist_tsv,
    parse_mist_json,
    parse_srst2_tsv,
    parse_stringmlst_tsv,
    parse_tseemann_mlst_tsv,
)
from benchmarks.mlst_paper.report import (  # noqa: E402  # repo root added for non-src benchmarks package
    generate_reports,
    summarize_records,
)
from benchmarks.mlst_paper.samples import (  # noqa: E402  # repo root added for non-src benchmarks package
    discover_fasta_samples,
    discover_fastq_samples,
    partition_samples,
    stage_fasta_samples,
    stage_fastq_samples,
)
from benchmarks.mlst_paper.scheme_utils import (  # noqa: E402  # repo root added for non-src benchmarks package
    clean_profile_table,
)


def test_parse_gnu_time_maxrss_mb() -> None:
    sample = (
        '\tCommand being timed: "gmlst"\n\tMaximum resident set size (kbytes): 102400\n'
    )
    assert parse_gnu_time_maxrss_mb(sample) == 100.0
    assert parse_gnu_time_maxrss_mb("no match here") is None


def test_process_tree_monitor_and_wait4_rusage() -> None:
    code = "import time; buf = bytearray(8 * 1024 * 1024); time.sleep(0.12)"
    with ProcessTreeMonitor(interval_sec=0.015, pss_every=2) as monitor:
        proc = subprocess.Popen(
            [sys.executable, "-c", code],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        monitor.register_pid(proc.pid)
        rc, maxrss_mb = wait_popen_with_rusage(proc, timeout=10.0)
        monitor.unregister_pid(proc.pid)

    snap = monitor.snapshot()
    assert rc == 0
    assert maxrss_mb > 5.0
    assert snap.peak_tree_rss_mb > 5.0
    assert snap.sample_count >= 1
    assert snap.max_active_procs >= 1


def test_partition_samples_balanced() -> None:
    items = [f"s{i}" for i in range(10)]
    chunks = partition_samples(items, 4)
    assert len(chunks) == 4
    assert sorted(x for chunk in chunks for x in chunk) == sorted(items)
    assert [len(chunk) for chunk in chunks] == [3, 3, 2, 2]
    assert partition_samples(["only_one"], 8) == [["only_one"]]
    assert partition_samples([], 4) == []


def test_discover_and_stage_fasta_and_fastq(tmp_path: Path) -> None:
    fasta_dir = tmp_path / "fasta"
    fasta_dir.mkdir()
    (fasta_dir / "isoA.fna").write_text(">c1\nACGTACGT\n", encoding="utf-8")
    with gzip.open(fasta_dir / "isoB.fasta.gz", "wt", encoding="utf-8") as fh:
        fh.write(">c1\nTGCATGCA\n")

    discovered_fa = discover_fasta_samples(fasta_dir)
    assert [s.sample_id for s in discovered_fa] == ["isoA", "isoB"]

    staged_fa = stage_fasta_samples(discovered_fa, tmp_path / "stage_fa")
    assert [s.path.name for s in staged_fa] == ["isoA.fasta", "isoB.fasta"]
    assert staged_fa[1].path.read_text(encoding="utf-8") == ">c1\nTGCATGCA\n"

    fastq_dir = tmp_path / "fastq"
    fastq_dir.mkdir()
    (fastq_dir / "sample1_R1_001.fastq").write_text(
        "@r1\nACGT\n+\nIIII\n",
        encoding="utf-8",
    )
    (fastq_dir / "sample1_R2_001.fastq").write_text(
        "@r1\nTGCA\n+\nIIII\n",
        encoding="utf-8",
    )
    with gzip.open(fastq_dir / "sample2_1.fq.gz", "wt", encoding="utf-8") as fh:
        fh.write("@r1\nAAAA\n+\nIIII\n")
    with gzip.open(fastq_dir / "sample2_2.fq.gz", "wt", encoding="utf-8") as fh:
        fh.write("@r1\nTTTT\n+\nIIII\n")

    discovered_fq = discover_fastq_samples(fastq_dir)
    assert [(s.sample_id, s.is_paired) for s in discovered_fq] == [
        ("sample1", True),
        ("sample2", True),
    ]

    staged_fq = stage_fastq_samples(discovered_fq, tmp_path / "stage_fq")
    assert staged_fq[0].r1.name == "sample1_1.fastq.gz"
    assert staged_fq[0].r2 is not None
    assert staged_fq[0].r2.name == "sample1_2.fastq.gz"
    assert staged_fq[1].r1.is_symlink()


def test_config_concurrency_presets() -> None:
    assert CONCURRENCY_MODES["single_1c"].total_cores == 1
    assert CONCURRENCY_MODES["batch_4j_4t"].total_cores == 16
    assert CONCURRENCY_MODES["batch_8j_2t"].total_cores == 16
    assert CONCURRENCY_MODES["batch_16j_1t"].total_cores == 16
    assert CONCURRENCY_MODES["gmlst_workers_16"].total_cores == 16
    assert set(SCHEMES) == {"lmonocytogenes_1", "saureus_1", "senterica_1"}


def test_normalize_st_and_clean_profile_table(
    tmp_path: Path, monkeypatch: object
) -> None:
    assert normalize_st_value("ST42") == "42"
    assert normalize_st_value("12*") == "12"
    assert normalize_st_value("ND") == "-"
    assert normalize_st_value("NewST") == "-"
    assert normalize_st_value("new_alleles") == "-"
    assert normalize_st_value("0") == "-"

    scheme_dir = tmp_path / "pasteur" / "lmonocytogenes_1"
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "lmonocytogenes_1.txt").write_text(
        "ST\tabcZ\tbglA\tcat\tdapE\tdat\tldh\tlhkA\tCC\tLineage\n"
        "1\t3\t1\t1\t1\t3\t1\t3\tCC1\tI\n",
        encoding="utf-8",
    )
    import benchmarks.mlst_paper.config as cfg

    monkeypatch.setattr(cfg, "GMLST_CACHE_SOURCE", tmp_path)  # type: ignore[attr-defined]  # pytest monkeypatch fixture
    spec = SchemeSpec(
        name="lmonocytogenes_1",
        tier="small",
        provider="pasteur",
        organism="Listeria monocytogenes",
        loci=("abcZ", "bglA", "cat", "dapE", "dat", "ldh", "lhkA"),
    )
    header, rows = clean_profile_table(spec)
    assert header == ["ST", "abcZ", "bglA", "cat", "dapE", "dat", "ldh", "lhkA"]
    assert rows == [["1", "3", "1", "1", "1", "3", "1", "3"]]


def test_all_tool_output_parsers(tmp_path: Path) -> None:
    loci = ("arcC", "aroE")

    gmlst_tsv = tmp_path / "gmlst.tsv"
    gmlst_tsv.write_text(
        "FILE\tSCHEME\tST\tarcC\taroE\niso1_1\tsaureus_1\t5\t1\t4\n",
        encoding="utf-8",
    )
    assert parse_gmlst_tsv(gmlst_tsv, loci, {"iso1"})["iso1"].st == "5"

    mlst_tsv = tmp_path / "mlst.tsv"
    mlst_tsv.write_text("iso1.fasta\tsaureus_1\t5\tarcC(1)\taroE(4)\n")
    parsed_mlst = parse_tseemann_mlst_tsv(mlst_tsv)["iso1"]
    assert parsed_mlst.st == "5"
    assert parsed_mlst.alleles == {"arcC": "1", "aroE": "4"}

    fastmlst_tsv = tmp_path / "fastmlst.tsv"
    fastmlst_tsv.write_text(
        "Genome\tScheme\tST\tarcC\taroE\niso1.fasta\tsaureus_1\t5\t1\t4\n"
    )
    assert parse_fastmlst_tsv(fastmlst_tsv, loci)["iso1"].st == "5"

    mist_json = tmp_path / "mist.json"
    mist_json.write_text(
        json.dumps(
            {
                "profiles": [{"name": "5", "nb_matches": 2}],
                "alleles": {"arcC": {"allele_str": "1"}, "aroE": {"allele_str": "4"}},
            }
        )
    )
    assert parse_mist_json(mist_json, "iso1", loci).st == "5"

    cvm_dir = tmp_path / "cvm"
    cvm_dir.mkdir()
    (cvm_dir / "iso1_tab.txt").write_text(
        "FILE\tScheme\tST\tarcC\taroE\niso1\tbench_saureus_1\t5\t1\t4\n"
    )
    assert parse_cvmmlst_dir(cvm_dir, loci)["iso1"].st == "5"

    smlst_tsv = tmp_path / "stringmlst.tsv"
    smlst_tsv.write_text("Sample\tarcC\taroE\tST\nS00001\t1\t4\t5\n")
    assert (
        parse_stringmlst_tsv(smlst_tsv, loci, {"S00001": "iso1_sub"})["iso1_sub"].st
        == "5"
    )

    srst2_tsv = tmp_path / "srst2.tsv"
    srst2_tsv.write_text("Sample\tST\tarcC\taroE\tmismatches\niso1\t5*\t1\t4\t0\n")
    assert parse_srst2_tsv(srst2_tsv, loci)["iso1"].st == "5"

    ment_tsv = tmp_path / "mentalist.tsv"
    ment_tsv.write_text("Sample\tarcC\taroE\tST\tclonal_complex\niso1\t1\t4\t5\t-\n")
    assert parse_mentalist_tsv(ment_tsv, loci)["iso1"].st == "5"

    ariba_tsv = tmp_path / "mlst_report.tsv"
    ariba_tsv.write_text("ST\tarcC\taroE\n5*\t1\t4\n")
    assert parse_ariba_mlst_report(ariba_tsv, "iso1", loci).st == "5"


def test_report_aggregation_and_concordance(tmp_path: Path) -> None:
    dataset_root = tmp_path / "datasets"
    truth_dir = dataset_root / "saureus_1"
    truth_dir.mkdir(parents=True)
    (truth_dir / "ground_truth.tsv").write_text(
        "sample_id\tST\nS1\t1\nS2\t5\n",
        encoding="utf-8",
    )

    records = [
        RunRecord(
            run_key="k1",
            scheme="saureus_1",
            scheme_tier="medium",
            input_type="fasta",
            tool_id="gmlst_gseek_blastn",
            tool_name="gmlst (gseek/blastn)",
            engine="gseek",
            backend="blastn",
            mode="batch_1j_1t",
            jobs_requested=1,
            jobs_active=1,
            threads_per_job=1,
            gmlst_max_workers=1,
            effective_threads_per_job=1,
            repeat_index=1,
            num_samples=2,
            wall_sec=4.0,
            samples_per_sec=0.5,
            sec_per_sample=2.0,
            peak_tree_rss_mb=120.0,
            peak_tree_pss_mb=110.0,
            max_worker_ru_maxrss_mb=115.0,
            effective_peak_rss_mb=120.0,
            proc_samples=10,
            max_active_procs=2,
            exit_code=0,
            status="ok",
            called_sts={"S1": "1", "S2": "5"},
        ),
        RunRecord(
            run_key="k2",
            scheme="saureus_1",
            scheme_tier="medium",
            input_type="fasta",
            tool_id="gmlst_gseek_blastn",
            tool_name="gmlst (gseek/blastn)",
            engine="gseek",
            backend="blastn",
            mode="batch_4j_4t",
            jobs_requested=4,
            jobs_active=2,
            threads_per_job=4,
            gmlst_max_workers=1,
            effective_threads_per_job=4,
            repeat_index=1,
            num_samples=2,
            wall_sec=1.0,
            samples_per_sec=2.0,
            sec_per_sample=0.5,
            peak_tree_rss_mb=320.0,
            peak_tree_pss_mb=280.0,
            max_worker_ru_maxrss_mb=160.0,
            effective_peak_rss_mb=320.0,
            proc_samples=10,
            max_active_procs=4,
            exit_code=0,
            status="ok",
            called_sts={"S1": "1", "S2": "5"},
        ),
    ]

    summary = summarize_records(records, dataset_root=dataset_root)
    by_mode = {row["mode"]: row for row in summary}
    assert by_mode["batch_4j_4t"]["speedup_vs_1j1t"] == 4.0
    assert by_mode["batch_4j_4t"]["st_concordance_pct"] == 100.0

    out_dir = tmp_path / "results"
    out_dir.mkdir()
    with (out_dir / "raw_runs.jsonl").open("w", encoding="utf-8") as fh:
        for rec in records:
            fh.write(json.dumps(rec.to_dict()) + "\n")

    report_path = generate_reports(output_dir=out_dir, dataset_root=dataset_root)
    assert report_path.exists()
    text = report_path.read_text(encoding="utf-8")
    assert "gmlst_gseek_blastn" in text
    assert "4.00x" in text


def test_consensus_concordance_without_ground_truth_prefers_full_batch() -> None:
    def _rec(tool_id: str, mode: str, calls: dict[str, str]) -> RunRecord:
        return RunRecord(
            run_key=f"{tool_id}:{mode}",
            scheme="saureus_1",
            scheme_tier="medium",
            input_type="fasta",
            tool_id=tool_id,
            tool_name=tool_id,
            engine="legacy" if "legacy" in tool_id else "native",
            backend="blastn",
            mode=mode,
            jobs_requested=1,
            jobs_active=1,
            threads_per_job=1,
            gmlst_max_workers=1,
            effective_threads_per_job=1,
            repeat_index=1,
            num_samples=len(calls),
            wall_sec=2.0,
            samples_per_sec=len(calls) / 2.0,
            sec_per_sample=2.0 / len(calls),
            peak_tree_rss_mb=100.0,
            peak_tree_pss_mb=90.0,
            max_worker_ru_maxrss_mb=100.0,
            effective_peak_rss_mb=100.0,
            proc_samples=5,
            max_active_procs=1,
            exit_code=0,
            status="ok",
            called_sts=calls,
        )

    full_truth = {"S1": "5", "S2": "8", "S3": "22", "S4": "-"}
    outlier = {"S1": "5", "S2": "8", "S3": "99", "S4": "-"}
    records = [
        _rec("gmlst_legacy_blastn", "single_1c", {"S1": "5"}),
        _rec("gmlst_legacy_blastn", "batch_1j_1t", full_truth),
        _rec("mlst", "batch_1j_1t", full_truth),
        _rec("fastmlst", "batch_1j_1t", outlier),
    ]
    summary = summarize_records(records, dataset_root=None)
    by_key = {(row["tool_id"], row["mode"]): row for row in summary}
    assert by_key[("gmlst_legacy_blastn", "batch_1j_1t")]["concordance_n"] == 4
    assert by_key[("gmlst_legacy_blastn", "batch_1j_1t")]["st_concordance_pct"] == 100.0
    assert by_key[("fastmlst", "batch_1j_1t")]["concordance_n"] == 4
    assert by_key[("fastmlst", "batch_1j_1t")]["st_concordance_pct"] == 75.0
    assert by_key[("gmlst_legacy_blastn", "batch_1j_1t")]["valid_st_pct"] == 75.0
