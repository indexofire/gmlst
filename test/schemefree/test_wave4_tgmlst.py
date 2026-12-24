"""Wave 4 tests for tgMLST Pyrodigal persistence, --freeze-loci, and deduplication."""

from __future__ import annotations

import base64
import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from gmlst.commands.typing_schemefree import cmd_typing_tgmlst
from gmlst.core.gene_predictor import PredictedGene
from gmlst.readers.sample import SampleInput
from gmlst.schemefree._prediction_pool import (
    _collect_outcomes,
    prepare_shared_training,
)
from gmlst.schemefree._scheme_anchor import compute_sequence_hash
from gmlst.schemefree.config import SchemaFreeConfig
from gmlst.schemefree.hasher import SafeHashStrategy
from gmlst.schemefree.typing_engine import SCHEME_ANCHOR_SAMPLE_ID, SchemeFreeTyper

SHARED_SEQ = "ATCGATCG" * 8
S1_UNIQUE = "GGGGTTTTACGCAT" * 4
NOVEL_SEQ = "TTTTACGTGGGGCCTA" * 4
SNP_SEQ = SHARED_SEQ[:23] + "C" + SHARED_SEQ[24:]


def _prefix_cluster(genes: list[PredictedGene]) -> dict[str, str]:
    anchors = [g for g in genes if g.sample_id == SCHEME_ANCHOR_SAMPLE_ID]
    assignments = {a.key: f"raw_{a.gene_id}" for a in anchors}
    for gene in genes:
        if gene.sample_id == SCHEME_ANCHOR_SAMPLE_ID:
            continue
        for anchor in anchors:
            if gene.sequence[:8] == anchor.sequence[:8]:
                assignments[gene.key] = f"raw_{anchor.gene_id}"
                break
        else:
            assignments[gene.key] = f"raw_novel_{gene.key}"
    return assignments


def test_training_info_bytes_roundtrip_and_skips_batch2_retraining(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    sample1 = tmp_path / "s1.fna"
    sample1.write_text(">c1\n" + "A" * 25_000 + "\n")
    fake_trn = b"pyrodigal-model-v4-\x00\x01\x02\xff"

    cfg = SchemaFreeConfig()
    cfg.clustering.min_presence = 0.90
    cfg.clustering.method = "sensitive"
    cfg.clustering.cov_mode = 0
    cfg.clustering.cluster_mode = 2
    cfg.gene_prediction.closed_ends = True
    typer = SchemeFreeTyper(cfg)
    typer.gene_predictor.training_info_bytes = fake_trn
    monkeypatch.setattr(
        typer.gene_predictor,
        "predict",
        lambda _p, sid: [PredictedGene(sid, "g1", SHARED_SEQ)],
    )
    monkeypatch.setattr(
        typer.cluster_engine,
        "cluster_genes",
        lambda genes: {g.key: "locus_1" for g in genes},
    )

    typer.type_sample_files([sample1])
    scheme_path = tmp_path / "scheme.json"
    typer.export_scheme(scheme_path)

    payload = json.loads(scheme_path.read_text(encoding="utf-8"))
    gp_cfg = payload["config"]["gene_prediction"]
    cl_cfg = payload["config"]["clustering"]
    assert gp_cfg["closed_ends"] is True
    assert base64.b64decode(gp_cfg["training_info_b64"]) == fake_trn
    assert cl_cfg["min_presence"] == 0.90
    assert cl_cfg["method"] == "sensitive"
    assert cl_cfg["cov_mode"] == 0
    assert cl_cfg["cluster_mode"] == 2

    retyper = SchemeFreeTyper()
    retyper.load_scheme(scheme_path)
    assert retyper.gene_predictor.training_info_bytes == fake_trn

    def _forbid_train(_path: Path) -> bytes:
        raise AssertionError(
            "loaded scheme training_info_bytes must prevent retraining"
        )

    prepare_shared_training(
        retyper.gene_predictor,
        [SampleInput.from_path(sample1)],
        train_fn=_forbid_train,
    )


def test_load_scheme_rejects_corrupt_training_info_b64(tmp_path: Path) -> None:
    bad_scheme = tmp_path / "bad.json"
    bad_scheme.write_text(
        json.dumps(
            {
                "config": {
                    "gene_prediction": {"training_info_b64": "!!!not-base64!!!"}
                },
                "loci": {"locus_1": {"locus_1_1": "abc"}},
                "representatives": {"locus_1": SHARED_SEQ},
                "profiles": {},
            }
        ),
        encoding="utf-8",
    )
    typer = SchemeFreeTyper()
    with pytest.raises(ValueError, match="training_info_b64"):
        typer.load_scheme(bad_scheme)


def test_freeze_loci_drops_unanchored_clusters_and_keeps_anchored_snps(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    s1 = tmp_path / "s1.fna"
    s2 = tmp_path / "s2.fna"
    s1.write_text(">c1\nATCG\n")
    s2.write_text(">c1\nATCG\n")

    builder = SchemeFreeTyper()
    monkeypatch.setattr(
        builder.gene_predictor,
        "predict",
        lambda _p, sid: [
            PredictedGene(sid, "g1", SHARED_SEQ),
            PredictedGene(sid, "g2", S1_UNIQUE),
        ],
    )
    monkeypatch.setattr(
        builder.cluster_engine,
        "cluster_genes",
        lambda genes: {
            g.key: ("locus_1" if g.sequence == SHARED_SEQ else "locus_2") for g in genes
        },
    )
    builder.type_sample_files([s1])
    scheme_path = tmp_path / "core_scheme.json"
    builder.export_scheme(scheme_path)

    cfg = SchemaFreeConfig()
    cfg.clustering.freeze_loci = True
    frozen_typer = SchemeFreeTyper(cfg)
    frozen_typer.load_scheme(scheme_path)
    monkeypatch.setattr(
        frozen_typer.gene_predictor,
        "predict",
        lambda _p, sid: [
            PredictedGene(sid, "g_snp", SNP_SEQ),
            PredictedGene(sid, "g_exact", S1_UNIQUE),
            PredictedGene(sid, "g_contaminant", NOVEL_SEQ),
        ],
    )
    monkeypatch.setattr(frozen_typer.cluster_engine, "cluster_genes", _prefix_cluster)

    results = frozen_typer.type_sample_files([s2])
    assert len(results) == 1
    assert results[0].profile == {
        "locus_1": "locus_1_2",
        "locus_2": "locus_2_1",
    }
    assert frozen_typer.last_run_stats["frozen_loci"] is True
    assert frozen_typer.last_run_stats["novel_loci"] == 0
    assert frozen_typer.last_run_stats["unanchored_genes_dropped"] == 1


def test_cli_freeze_loci_requires_load_scheme(tmp_path: Path) -> None:
    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\nATCGATCG\n")

    runner = CliRunner()
    res = runner.invoke(cmd_typing_tgmlst, ["--freeze-loci", str(sample)])
    assert res.exit_code != 0
    assert "--freeze-loci requires --load-scheme" in res.output


def test_collect_outcomes_deduplicates_sequences_and_safe_hash_precomputed() -> None:
    seq_a = "".join(["A", "T", "G", "C"] * 20)
    seq_b = "".join(["A", "T", "G", "C"] * 20)
    assert seq_a == seq_b
    assert seq_a is not seq_b

    batch = _collect_outcomes(
        [
            ("s1", [PredictedGene("s1", "g1", seq_a)], False, 0.0, 0.01),
            ("s2", [PredictedGene("s2", "g1", seq_b)], False, 0.0, 0.01),
        ],
        max_workers=2,
    )
    assert len(batch.all_genes) == 2
    assert batch.all_genes[0].sequence is batch.all_genes[1].sequence

    md5 = compute_sequence_hash(seq_a)
    strat_fast = SafeHashStrategy()
    strat_plain = SafeHashStrategy()
    assert strat_fast.get_allele_id(
        seq_a, "locus_1", precomputed_md5=md5
    ) == strat_plain.get_allele_id(seq_a, "locus_1")
    assert strat_fast.get_allele_id(
        seq_a, "locus_1", precomputed_md5=md5
    ) == strat_plain.get_allele_id(seq_a, "locus_1")
