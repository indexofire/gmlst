"""Wave 4 tests for mixed-batch setup, streaming runner memory, VisualOptions,
HierCC, and CLI Newick export."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest
from click.testing import CliRunner

import gmlst.core as core
from conftest import DummyAligner, DummyCache, DummyScheme
from gmlst.commands.typing_runner import execute_typing_run
from gmlst.core.pipeline_setup import _setup_typing_config
from gmlst.readers.sample import SampleInput
from gmlst.visual import mcp_server
from gmlst.visual._api_helpers import compute_hierarchical_clusters
from gmlst.visual.cli import visual_group
from gmlst.visual.session import (
    DEFAULT_VISUAL_OPTIONS,
    VisualOptions,
    VisualSessionStore,
    validate_visual_option,
)

HIERCC_TSV = "\n".join(
    [
        "FILE\tSCHEME\tST\tL1\tL2\tL3\tL4\tL5",
        "S1\tcg\t1\t1\t1\t1\t1\t1",
        "S2\tcg\t1\t1\t1\t1\t1\t1",
        "S3\tcg\t2\t1\t1\t1\t2\t2",
        "S4\tcg\t3\t9\t9\t9\t9\t9",
    ]
)


def test_mixed_fasta_fastq_batch_enables_cluster_index(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    locus_a = tmp_path / "a.tfa"
    locus_a.write_text(">a_1\nATGGCC\n")
    scheme = DummyScheme(name="dummy", loci=["a"], allele_files={"a": locus_a})
    index_dir = tmp_path / "idx"

    monkeypatch.setattr(
        core,
        "DatabaseCache",
        lambda _root: DummyCache(scheme=scheme, index_dir=index_dir),
    )
    monkeypatch.setattr(core, "get_aligner", lambda *_a, **_k: DummyAligner())
    monkeypatch.setattr(core, "_resolve_cgmlst_cds_training_file", lambda **_kw: None)
    monkeypatch.setattr(
        core,
        "_load_or_build_cluster_index",
        lambda **_kw: SimpleNamespace(index_dir=index_dir),
    )
    monkeypatch.setenv("GMLST_CLUSTER_INDEX", "on")

    fa = SampleInput(sample_id="fa", path=tmp_path / "a.fna", input_type="fasta")
    fq = SampleInput(sample_id="fq", path=tmp_path / "b.fastq", input_type="fastq")

    ctx, samples = _setup_typing_config(
        core,
        sample_paths=[fa, fq],
        scheme_name="dummy",
        backend="minimap2",
        provider="pubmlst",
        scheme_type="cgmlst",
        cgmlst_mode="fast",
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        force_reindex=False,
        threads=1,
        count_same_copy=False,
        prefilter_enabled=True,
        prefilter_k=31,
        prefilter_top_n=20,
        prefilter_min_loci_fraction=0.3,
        cds_coordinates_out=None,
        call_policy="default",
        chew_cds_gate=False,
    )
    assert len(samples) == 2
    assert ctx.use_cluster_index is True


def test_execute_typing_run_retain_results_false_streams_in_order(
    tmp_path: Path,
) -> None:
    raw_paths = [tmp_path / f"s{i}.fna" for i in range(4)]
    for path in raw_paths:
        path.write_text(">c1\nATCG\n")
    samples: list[Path | SampleInput] = list(raw_paths)

    def _fake_run(**kwargs: Any) -> list[Any]:
        sp = kwargs["sample_paths"]
        return [SimpleNamespace(sample_id=p.stem, st="1") for p in sp]

    streamed: list[str] = []
    returned = execute_typing_run(
        run_typing_fn=_fake_run,
        prepared_samples=samples,
        scheme_name="demo",
        backend="blastn",
        provider="pubmlst",
        scheme_type="mlst",
        cgmlst_mode="fast",
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        threads=1,
        count_same_copy=False,
        prefilter_enabled=False,
        prefilter_k=31,
        prefilter_top_n=20,
        prefilter_min_loci_fraction=0.3,
        cds_coordinates_out=None,
        call_policy="default",
        chew_cds_gate=False,
        max_workers=2,
        on_result=lambda res: streamed.append(res.sample_id),
        quiet=True,
        retain_results=False,
    )
    assert streamed == ["s0", "s1", "s2", "s3"]
    assert returned == []


def test_visual_options_single_source_of_truth_and_mcp_key_sync() -> None:
    assert (
        tuple(sorted(DEFAULT_VISUAL_OPTIONS)) == mcp_server._DEFAULT_VISUAL_OPTION_KEYS
    )

    opt_a = VisualOptions().to_dict()
    opt_b = VisualOptions().to_dict()
    opt_a["custom_node_colors"]["1"] = "#ff0000"
    assert opt_b["custom_node_colors"] == {}

    assert validate_visual_option("width", "1200") == 1200
    with pytest.raises(ValueError, match="Unknown visual option"):
        validate_visual_option("nonexistent_key", True)
    with pytest.raises(ValueError, match="layout_mode"):
        validate_visual_option("layout_mode", "hexgrid")
    with pytest.raises(ValueError, match="width must be between 320 and 6000"):
        validate_visual_option("width", 100)


def test_hiercc_clustering_session_and_mcp() -> None:
    store = VisualSessionStore()
    session = store.open_session(tsv_text=HIERCC_TSV, aggregate_profiles=True)

    hc = compute_hierarchical_clusters(
        session.nodes, session.edges, thresholds=[0, 2, 5]
    )
    assert hc["columns"] == ["HC0", "HC2", "HC5"]
    assert hc["cluster_counts"] == {"HC0": 3, "HC2": 2, "HC5": 1}

    by_sample = {row["sample_id"]: row["hc"] for row in hc["rows"]}
    # S1/S2 aggregated node (2 samples) is largest -> cluster 1 at HC0, HC2, HC5
    assert by_sample["S1"]["HC0"] == 1
    assert by_sample["S1"]["HC2"] == by_sample["S3"]["HC2"]
    assert by_sample["S1"]["HC2"] != by_sample["S4"]["HC2"]
    assert by_sample["S1"]["HC5"] == by_sample["S4"]["HC5"]

    tsv_text, info = session.export("hiercc_tsv")
    assert info["kind"] == "hiercc_tsv"
    header = tsv_text.splitlines()[0].split("\t")
    assert header[:6] == ["sample_id", "node_id", "member_count", "HC0", "HC2", "HC5"]

    server = mcp_server.VisualMcpServer(store=store)
    resp = server.handle_message(
        {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "tools/call",
            "params": {
                "name": "visual_inspect",
                "arguments": {
                    "session_id": session.session_id,
                    "target": "hiercc",
                    "hc_thresholds": [0, 2, 5],
                },
            },
        }
    )
    assert resp is not None and not resp["result"]["isError"]
    payload = json.loads(resp["result"]["content"][0]["text"])
    assert payload["cluster_counts"] == {"HC0": 3, "HC2": 2, "HC5": 1}


def test_cli_visual_mst_and_export_newick(tmp_path: Path) -> None:
    tsv_path = tmp_path / "profiles.tsv"
    tsv_path.write_text(HIERCC_TSV + "\n", encoding="utf-8")
    nwk_out = tmp_path / "mst.nwk"

    runner = CliRunner()
    res_mst = runner.invoke(
        visual_group,
        [
            "mst",
            "--input",
            str(tsv_path),
            "--format",
            "newick",
            "--output",
            str(nwk_out),
        ],
    )
    assert res_mst.exit_code == 0, res_mst.output
    nwk_text = nwk_out.read_text(encoding="utf-8").strip()
    assert nwk_text.endswith(";")
    assert "S1" in nwk_text and "S4" in nwk_text

    res_exp_raw = runner.invoke(
        visual_group,
        ["export", "--kind", "newick", "--input", str(tsv_path), "--format", "tsv"],
    )
    assert res_exp_raw.exit_code == 0, res_exp_raw.output
    assert res_exp_raw.output.strip().endswith(";")

    res_exp_json = runner.invoke(
        visual_group,
        ["export", "--kind", "newick", "--input", str(tsv_path), "--format", "json"],
    )
    assert res_exp_json.exit_code == 0, res_exp_json.output
    envelope = json.loads(res_exp_json.output)
    assert envelope["kind"] == "newick"
    assert envelope["payload"]["newick"].strip().endswith(";")
    assert envelope["payload"]["node_count"] == 3
