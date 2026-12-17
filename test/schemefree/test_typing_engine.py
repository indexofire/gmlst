"""Tests for schemefree typing engine."""

import json
import tempfile
from pathlib import Path

from gmlst.schemefree.config import SchemaFreeConfig
from gmlst.schemefree.gene_predictor import PredictedGene
from gmlst.schemefree.typing_engine import SampleProfile, SchemeFreeTyper


class TestSchemeFreeTyper:
    """Test the main typing engine."""

    def test_basic_initialization(self):
        """Test basic initialization with default config."""
        typer = SchemeFreeTyper()
        assert typer.config is not None
        assert typer.hash_strategy is not None
        assert typer.locus_alleles == {}
        assert typer.profiles == {}

    def test_initialization_with_config(self):
        """Test initialization with custom config."""
        config = SchemaFreeConfig()
        config.hash.strategy = "strict"
        typer = SchemeFreeTyper(config)
        assert typer.config.hash.strategy == "strict"

    def test_type_single_sequence(self):
        """Test typing a single sequence."""
        typer = SchemeFreeTyper()
        allele_id = typer.type_sequence("ATCGATCGATCG", "locus_1", "sample_1")
        assert allele_id == "locus_1_1"

        # Same sequence should get same ID
        allele_id2 = typer.type_sequence("ATCGATCGATCG", "locus_1", "sample_1")
        assert allele_id2 == "locus_1_1"

    def test_type_sample(self):
        """Test typing a sample with multiple genes."""
        typer = SchemeFreeTyper()
        genes = {
            "locus_1": "ATCGATCGATCG",
            "locus_2": "GGCCGGCCGGCC",
        }

        result = typer.type_sample(genes, "sample_1")
        assert result.sample_id == "sample_1"
        assert result.loci_count == 2
        assert "locus_1" in result.profile
        assert "locus_2" in result.profile
        assert result.profile["locus_1"] == "locus_1_1"
        assert result.profile["locus_2"] == "locus_2_1"

    def test_type_multiple_samples(self):
        """Test typing multiple samples."""
        typer = SchemeFreeTyper()
        samples = {
            "sample_1": {
                "locus_1": "ATCGATCGATCG",
                "locus_2": "GGCCGGCCGGCC",
            },
            "sample_2": {
                "locus_1": "ATCGATCGATCG",  # Same as sample_1
                "locus_2": "AAAATTTTCCCC",  # Different
            },
        }

        results = typer.type_multiple_samples(samples)
        assert len(results) == 2

        # Sample 1 and 2 should share locus_1 allele
        assert results[0].profile["locus_1"] == results[1].profile["locus_1"]
        # But have different locus_2 alleles
        assert results[0].profile["locus_2"] != results[1].profile["locus_2"]

    def test_get_stats(self):
        """Test statistics collection."""
        typer = SchemeFreeTyper()
        genes = {
            "locus_1": "ATCGATCGATCG",
            "locus_2": "GGCCGGCCGGCC",
        }
        typer.type_sample(genes, "sample_1")

        stats = typer.get_stats()
        assert stats["samples_typed"] == 1
        assert stats["loci_discovered"] == 2
        assert stats["total_alleles"] == 2
        assert "total_sequences" in stats
        assert "unique_alleles" in stats

    def test_export_and_load_scheme(self):
        """Test scheme export and loading."""
        typer = SchemeFreeTyper()
        genes = {
            "locus_1": "ATCGATCGATCG",
            "locus_2": "GGCCGGCCGGCC",
        }
        typer.type_sample(genes, "sample_1")

        with tempfile.TemporaryDirectory() as tmpdir:
            scheme_path = Path(tmpdir) / "scheme.json"

            # Export
            typer.export_scheme(scheme_path)
            assert scheme_path.exists()

            # Verify JSON structure
            with open(scheme_path) as f:
                scheme = json.load(f)
            assert "config" in scheme
            assert "loci" in scheme
            assert "profiles" in scheme
            assert "locus_1" in scheme["loci"]
            assert "locus_2" in scheme["loci"]

            # Load into new typer
            new_typer = SchemeFreeTyper()
            new_typer.load_scheme(scheme_path)
            assert len(new_typer.locus_alleles) == 2
            assert len(new_typer.profiles) == 1


class TestSampleProfile:
    """Test SampleProfile class."""

    def test_creation(self):
        """Test basic creation."""
        profile = SampleProfile(
            sample_id="sample_1",
            profile={"locus_1": "locus_1_1", "locus_2": "locus_2_1"},
            loci_count=2,
        )
        assert profile.sample_id == "sample_1"
        assert profile.loci_count == 2
        assert profile.profile["locus_1"] == "locus_1_1"

    def test_to_dict(self):
        """Test conversion to dictionary."""
        profile = SampleProfile(
            sample_id="sample_1",
            profile={"locus_1": "locus_1_1"},
            loci_count=1,
        )
        d = profile.to_dict()
        assert d["sample_id"] == "sample_1"
        assert d["loci_count"] == 1
        assert d["profile"]["locus_1"] == "locus_1_1"

    def test_repr(self):
        """Test string representation."""
        profile = SampleProfile(
            sample_id="sample_1",
            profile={"locus_1": "locus_1_1"},
            loci_count=1,
        )
        assert "sample_1" in repr(profile)
        assert "1 loci" in repr(profile)


class TestDifferentHashStrategies:
    """Test typing engine with different hash strategies."""

    def test_with_safe_strategy(self):
        """Test with safe (MD5) strategy."""
        config = SchemaFreeConfig()
        config.hash.strategy = "safe"
        typer = SchemeFreeTyper(config)

        genes = {"locus_1": "ATCGATCGATCG"}
        result = typer.type_sample(genes, "sample_1")
        assert result.profile["locus_1"] == "locus_1_1"


class TestSchemeFreeFilePipeline:
    def test_type_sample_files(self, monkeypatch, tmp_path: Path):
        typer = SchemeFreeTyper()

        sample1 = tmp_path / "s1.fna"
        sample2 = tmp_path / "s2.fna"
        sample1.write_text(">c1\nATCG\n")
        sample2.write_text(">c1\nATCG\n")

        predicted = {
            "s1": [
                PredictedGene("s1", "g1", "ATCGATCG"),
                PredictedGene("s1", "g2", "GGGGCCCC"),
            ],
            "s2": [
                PredictedGene("s2", "g1", "ATCGATCG"),
                PredictedGene("s2", "g2", "TTTTAAAA"),
            ],
        }

        def fake_predict(path: Path, sample_id: str):
            return predicted[sample_id]

        def fake_cluster(genes):
            return {
                "s1|g1": "locus_1",
                "s2|g1": "locus_1",
                "s1|g2": "locus_2",
                "s2|g2": "locus_3",
            }

        monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
        monkeypatch.setattr(typer.cluster_engine, "cluster_genes", fake_cluster)

        results = typer.type_sample_files([sample1, sample2])
        assert len(results) == 2

        by_sample = {result.sample_id: result for result in results}
        assert by_sample["s1"].profile["locus_1"] == by_sample["s2"].profile["locus_1"]
        assert by_sample["s1"].profile["locus_2"].startswith("locus_2_")
        assert by_sample["s2"].profile["locus_3"].startswith("locus_3_")

    def test_type_fastq_sample_files_uses_assembly(self, monkeypatch, tmp_path: Path):
        typer = SchemeFreeTyper()

        fastq = tmp_path / "s1.fastq"
        fastq.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")

        assembled = tmp_path / "assembled.fasta"
        assembled.write_text(">contig1\nATCGATCG\n")

        calls: dict[str, Path] = {}

        def fake_assemble(sample_path: Path, sample_id: str, output_dir: Path):
            calls["input"] = sample_path
            calls["output_dir"] = output_dir
            return assembled

        def fake_predict(path: Path, sample_id: str):
            assert path == assembled
            assert sample_id == "s1"
            return [PredictedGene("s1", "g1", "ATCGATCG")]

        def fake_cluster(genes):
            return {"s1|g1": "locus_1"}

        monkeypatch.setattr(typer.assembly_engine, "assemble", fake_assemble)
        monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
        monkeypatch.setattr(typer.cluster_engine, "cluster_genes", fake_cluster)

        results = typer.type_sample_files([fastq])
        assert len(results) == 1
        assert results[0].sample_id == "s1"
        assert results[0].profile["locus_1"].startswith("locus_1_")
        assert calls["input"] == fastq
        assert typer.last_run_stats["samples_fastq"] == 1
        assert typer.last_run_stats["samples_fasta"] == 0

    def test_with_strict_strategy(self):
        """Test with strict (SHA256) strategy."""
        config = SchemaFreeConfig()
        config.hash.strategy = "strict"
        typer = SchemeFreeTyper(config)

        genes = {"locus_1": "ATCGATCGATCG"}
        result = typer.type_sample(genes, "sample_1")
        assert result.profile["locus_1"] == "locus_1_1"

    def test_type_sample_files_collects_run_stats(self, monkeypatch, tmp_path: Path):
        typer = SchemeFreeTyper()
        sample = tmp_path / "s1.fna"
        sample.write_text(">c1\nATCG\n")

        monkeypatch.setattr(
            typer.gene_predictor,
            "predict",
            lambda _path, _sid: [PredictedGene("s1", "g1", "ATCGATCG")],
        )
        monkeypatch.setattr(
            typer.cluster_engine, "cluster_genes", lambda _genes: {"s1|g1": "locus_1"}
        )

        results = typer.type_sample_files([sample])

        assert len(results) == 1
        stats = typer.last_run_stats
        assert stats["samples_total"] == 1
        assert stats["samples_fasta"] == 1
        assert stats["samples_fastq"] == 0
        assert stats["genes_predicted"] == 1
        assert stats["loci_discovered"] == 1
        assert stats["max_workers_used"] == 1
        assert "seconds_total" in stats

    def test_type_sample_files_reports_parallel_worker_count(
        self, monkeypatch, tmp_path: Path
    ):
        config = SchemaFreeConfig()
        config.assembly.max_parallel_samples = 4
        typer = SchemeFreeTyper(config)

        s1 = tmp_path / "s1.fna"
        s2 = tmp_path / "s2.fna"
        s1.write_text(">c1\nATCG\n")
        s2.write_text(">c1\nATCG\n")

        monkeypatch.setattr(
            typer.gene_predictor,
            "predict",
            lambda path, sid: [PredictedGene(sid, "g1", "ATCGATCG")],
        )
        monkeypatch.setattr(
            typer.cluster_engine,
            "cluster_genes",
            lambda genes: {gene.key: "locus_1" for gene in genes},
        )

        results = typer.type_sample_files([s1, s2])
        assert len(results) == 2
        assert typer.last_run_stats["max_workers_used"] == 2

    def test_type_sample_files_isolates_failed_samples(
        self, monkeypatch, tmp_path: Path
    ):
        typer = SchemeFreeTyper()

        s1 = tmp_path / "s1.fna"
        s2 = tmp_path / "s2.fna"
        s1.write_text(">c1\nATCG\n")
        s2.write_text(">c1\nATCG\n")

        def fake_predict(_path: Path, sample_id: str):
            if sample_id == "s2":
                raise RuntimeError("prediction failed")
            return [PredictedGene("s1", "g1", "ATCGATCG")]

        monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
        monkeypatch.setattr(
            typer.cluster_engine,
            "cluster_genes",
            lambda genes: {gene.key: "locus_1" for gene in genes},
        )

        results = typer.type_sample_files([s1, s2])

        assert len(results) == 1
        assert results[0].sample_id == "s1"
        assert typer.last_run_stats["samples_total"] == 2
        assert typer.last_run_stats["samples_succeeded"] == 1
        assert typer.last_run_stats["samples_failed"] == 1
        assert typer.last_run_stats["run_status"] == "partial_failed"
        assert typer.last_run_errors[0]["sample_id"] == "s2"
        assert typer.last_run_errors[0]["stage"] == "prediction"
        assert typer.last_run_errors[0]["severity"] == "error"


class TestSchemeFreeDeterminism:
    """De novo locus numbering must not depend on run-to-run scheduling."""

    SAMPLE_COUNT = 4

    @staticmethod
    def _order_sensitive_cluster(genes):
        seq_to_locus: dict[str, str] = {}
        assignments: dict[str, str] = {}
        locus_counter = 0
        for gene in genes:
            locus_id = seq_to_locus.get(gene.sequence)
            if locus_id is None:
                locus_counter += 1
                locus_id = f"locus_{locus_counter}"
                seq_to_locus[gene.sequence] = locus_id
            assignments[gene.key] = locus_id
        return assignments

    @classmethod
    def _make_typer(cls, monkeypatch, tmp_path: Path, max_parallel_samples: int):
        config = SchemaFreeConfig()
        config.assembly.max_parallel_samples = max_parallel_samples
        typer = SchemeFreeTyper(config)

        def fake_predict(_path: Path, sample_id: str):
            index = int(sample_id.removeprefix("s"))
            return [
                PredictedGene(sample_id, "g_shared", "ATCGATCG" * 6),
                PredictedGene(sample_id, f"g_unique_{index}", f"GGGGTTTT{index * 7}"),
            ]

        monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
        monkeypatch.setattr(
            typer.cluster_engine, "cluster_genes", cls._order_sensitive_cluster
        )
        return typer

    @classmethod
    def _sample_paths(cls, tmp_path: Path) -> list[Path]:
        paths = []
        for index in range(1, cls.SAMPLE_COUNT + 1):
            path = tmp_path / f"s{index}.fna"
            path.write_text(">c1\nATCG\n")
            paths.append(path)
        return paths

    @classmethod
    def _run_json(cls, monkeypatch, tmp_path: Path, max_parallel_samples: int) -> str:
        typer = cls._make_typer(monkeypatch, tmp_path, max_parallel_samples)
        results = typer.type_sample_files(cls._sample_paths(tmp_path))
        return json.dumps([result.to_dict() for result in results])

    def test_two_engine_runs_produce_identical_profiles(
        self, monkeypatch, tmp_path: Path
    ):
        first = self._run_json(monkeypatch, tmp_path, max_parallel_samples=1)
        second = self._run_json(monkeypatch, tmp_path, max_parallel_samples=1)

        assert first == second

    def test_parallel_run_matches_serial_run(self, monkeypatch, tmp_path: Path):
        serial = self._run_json(monkeypatch, tmp_path, max_parallel_samples=1)
        parallel = self._run_json(monkeypatch, tmp_path, max_parallel_samples=3)

        assert parallel == serial

    def test_parallel_run_preserves_input_sample_order(
        self, monkeypatch, tmp_path: Path
    ):
        typer = self._make_typer(monkeypatch, tmp_path, max_parallel_samples=3)
        results = typer.type_sample_files(self._sample_paths(tmp_path))

        assert [result.sample_id for result in results] == [
            f"s{index}" for index in range(1, self.SAMPLE_COUNT + 1)
        ]
        shared_locus = results[0].profile["locus_1"]
        assert all(result.profile["locus_1"] == shared_locus for result in results)
        assert set(results[0].profile) == {"locus_1", "locus_2"}
        assert set(results[-1].profile) == {
            "locus_1",
            f"locus_{self.SAMPLE_COUNT + 1}",
        }


def test_min_presence_filters_accessory_loci_for_three_or_more_samples(
    monkeypatch, tmp_path: Path
) -> None:
    config = SchemaFreeConfig()
    config.clustering.min_presence = 0.95
    typer = SchemeFreeTyper(config)

    paths = []
    for idx in range(1, 5):
        p = tmp_path / f"s{idx}.fna"
        p.write_text(">c1\nATCG\n")
        paths.append(p)

    def fake_predict(_path: Path, sample_id: str):
        return [
            PredictedGene(sample_id, "g_core", "ATCGATCG" * 6),
            PredictedGene(sample_id, "g_acc", f"GGGGTTTT{sample_id}"),
        ]

    monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
    monkeypatch.setattr(
        typer.cluster_engine,
        "cluster_genes",
        TestSchemeFreeDeterminism._order_sensitive_cluster,
    )

    results = typer.type_sample_files(paths)
    assert len(results) == 4
    # Only locus_1 (present in 4/4 = 100% >= 95%) is retained; 4 singletons dropped.
    assert all(set(r.profile) == {"locus_1"} for r in results)
    assert typer.last_run_stats["loci_total_discovered"] == 5
    assert typer.last_run_stats["loci_discovered"] == 1
    assert typer.last_run_stats["min_presence_applied"] == 0.95


def test_load_scheme_stage0_exact_hash_skips_clustering(
    monkeypatch, tmp_path: Path
) -> None:
    s1 = tmp_path / "s1.fna"
    s1.write_text(">c1\nATCG\n")

    builder = SchemeFreeTyper()
    monkeypatch.setattr(
        builder.gene_predictor,
        "predict",
        lambda _p, sid: [PredictedGene(sid, "g1", "ATCGATCG" * 6)],
    )
    monkeypatch.setattr(
        builder.cluster_engine,
        "cluster_genes",
        lambda genes: {g.key: "locus_1" for g in genes},
    )
    builder.type_sample_files([s1])
    scheme_path = tmp_path / "scheme.json"
    builder.export_scheme(scheme_path)

    retyper = SchemeFreeTyper()
    retyper.load_scheme(scheme_path)
    monkeypatch.setattr(
        retyper.gene_predictor,
        "predict",
        lambda _p, sid: [PredictedGene(sid, "g1", "ATCGATCG" * 6)],
    )

    def boom(_genes):
        raise AssertionError("clustering should be skipped on 100% exact scheme hits")

    monkeypatch.setattr(retyper.cluster_engine, "cluster_genes", boom)

    results = retyper.type_sample_files([s1])
    assert results[0].profile == {"locus_1": "locus_1_1"}


def test_paired_fastq_sample_input_passes_mate_path_to_assembler(
    monkeypatch, tmp_path: Path
) -> None:
    from gmlst.commands.typing_fastq import prepare_sample_paths_for_pairing

    r1 = tmp_path / "sampleA_R1.fastq"
    r2 = tmp_path / "sampleA_R2.fastq"
    r1.write_text("@r1\nATCGATCG\n+\nFFFFFFFF\n")
    r2.write_text("@r2\nATCGATCG\n+\nFFFFFFFF\n")
    assembled = tmp_path / "assembled.fasta"
    assembled.write_text(">c1\nATCGATCG\n")

    typer = SchemeFreeTyper()
    seen: dict[str, object] = {}

    def fake_assemble(sample_path, sample_id, output_dir, *, mate_path=None, threads=1):
        seen["r1"] = sample_path
        seen["r2"] = mate_path
        seen["threads"] = threads
        return assembled

    monkeypatch.setattr(typer.assembly_engine, "assemble", fake_assemble)
    monkeypatch.setattr(
        typer.gene_predictor,
        "predict",
        lambda _p, sid: [PredictedGene(sid, "g1", "ATCGATCG")],
    )
    monkeypatch.setattr(
        typer.cluster_engine,
        "cluster_genes",
        lambda genes: {g.key: "locus_1" for g in genes},
    )

    paired = prepare_sample_paths_for_pairing([r1, r2])
    assert len(paired) == 1
    results = typer.type_sample_files(paired)
    assert len(results) == 1
    assert seen["r1"] == r1
    assert seen["r2"] == r2


def test_tgmlst_detects_same_copy_and_conflicting_multicopy_loci(
    monkeypatch, tmp_path: Path
) -> None:
    from gmlst.schemefree.io_handler import profiles_to_tsv

    s1 = tmp_path / "s1.fna"
    s2 = tmp_path / "s2.fna"
    s1.write_text(">c1\nATCG\n")
    s2.write_text(">c1\nATCG\n")

    typer = SchemeFreeTyper()

    def fake_predict(_path: Path, sample_id: str):
        if sample_id == "s1":
            return [
                PredictedGene("s1", "g1", "ATGAAA" * 10),
                PredictedGene("s1", "g2", "ATGAAA" * 10),  # same copy
            ]
        return [
            PredictedGene("s2", "g1", "ATGAAA" * 10),
            PredictedGene("s2", "g2", "ATGAAG" * 10),  # conflicting copy
        ]

    monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
    monkeypatch.setattr(
        typer.cluster_engine,
        "cluster_genes",
        lambda genes: {g.key: "locus_1" for g in genes},
    )

    results = typer.type_sample_files([s1, s2])
    assert results[0].profile["locus_1"] == "locus_1_1*"
    assert results[1].profile["locus_1"] == "locus_1_1,locus_1_2"
    assert typer.last_run_stats["multicopy_same_calls"] == 1
    assert typer.last_run_stats["multicopy_conflicting_calls"] == 1

    tsv = profiles_to_tsv([r.to_dict() for r in results])
    lines = tsv.splitlines()
    assert lines[0] == "FILE\tSCHEME\tST\tlocus_1"
    assert lines[1] == "s1\ttgmlst\t-\t1*"
    assert lines[2] == "s2\ttgmlst\t-\t1,2"


def test_shared_training_selects_representative_independent_of_input_order(
    monkeypatch, tmp_path: Path
) -> None:
    import gmlst.schemefree.typing_engine as te_mod
    from gmlst.readers.sample import SampleInput

    fa_a = tmp_path / "alpha.fna"
    fa_b = tmp_path / "beta.fna"
    fa_a.write_text(">c1\n" + "A" * 25_000 + "\n")
    fa_b.write_text(">c1\n" + "C" * 25_000 + "\n")

    picked: list[str] = []

    def fake_train(path: Path) -> bytes:
        picked.append(path.name)
        return b"dummy-trn"

    monkeypatch.setattr(te_mod, "train_pyrodigal_bytes", fake_train)

    for order in ([fa_a, fa_b], [fa_b, fa_a]):
        typer = SchemeFreeTyper()
        typer._prepare_shared_training([SampleInput.from_path(p) for p in order])

    assert picked == ["alpha.fna", "alpha.fna"]
