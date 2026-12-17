"""Regression tests for tgMLST sample_id safety (duplicates, paths, MMseqs headers)."""

from __future__ import annotations

import concurrent.futures
import random
import shutil
import subprocess
import threading
from pathlib import Path

import pytest

from gmlst.core.gene_predictor import PredictedGene, ProdigalPredictor
from gmlst.readers.sample import SampleInput
from gmlst.schemefree import assembly_engine as asm_mod
from gmlst.schemefree import cluster_engine as cl_mod
from gmlst.schemefree._prediction_pool import (
    SampleProcessingError,
    parse_sample_inputs,
    prepare_sample_genes,
    run_sample_predictions,
)
from gmlst.schemefree.assembly_engine import MegahitAssembler
from gmlst.schemefree.cluster_engine import MMseqsClusterEngine
from gmlst.schemefree.typing_engine import SchemeFreeTyper


def _write_fastq(path: Path, seq: str = "ATCGATCG") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f"@r1\n{seq}\n+\n{'F' * len(seq)}\n")
    return path


def _make_dna_sequences(count: int, length: int = 300, seed: int = 7) -> list[str]:
    rng = random.Random(seed)
    return ["".join(rng.choice("ACGT") for _ in range(length)) for _ in range(count)]


def _mutate_one_base(seq: str, pos: int) -> str:
    alt = "C" if seq[pos] != "C" else "G"
    return seq[:pos] + alt + seq[pos + 1 :]


# ---------------------------------------------------------------------------
# Duplicate sample_id / gene.key detection
# ---------------------------------------------------------------------------


def test_parse_sample_inputs_rejects_duplicate_paths_and_lists_all(
    tmp_path: Path,
) -> None:
    d1 = tmp_path / "d1"
    d2 = tmp_path / "d2"
    d1.mkdir()
    d2.mkdir()
    paths = [
        d1 / "beta.fna",
        d2 / "beta.fasta",
        d1 / "alpha.fastq",
        d2 / "alpha.fq",
        d1 / "beta.fa",
        d1 / "unique.fna",
    ]
    for path in paths:
        path.write_text(">c\nATCG\n")

    with pytest.raises(ValueError, match="Duplicate sample ID") as exc_info:
        parse_sample_inputs(paths)
    message = str(exc_info.value)
    assert "'alpha'" in message
    assert "'beta'" in message
    assert "unique" not in message


def test_parse_sample_inputs_rejects_duplicate_sample_input_objects(
    tmp_path: Path,
) -> None:
    p1 = tmp_path / "a.fna"
    p2 = tmp_path / "b.fna"
    p1.write_text(">c\nATCG\n")
    p2.write_text(">c\nGGGG\n")

    with pytest.raises(ValueError, match="'dup_sample'"):
        parse_sample_inputs(
            [
                SampleInput("dup_sample", p1, "fasta"),
                SampleInput("dup_sample", p2, "fasta"),
            ]
        )


def test_run_sample_predictions_rejects_duplicate_sample_ids(tmp_path: Path) -> None:
    p1 = tmp_path / "a.fna"
    p2 = tmp_path / "b.fna"
    p1.write_text(">c\nATCG\n")
    p2.write_text(">c\nGGGG\n")
    called = False

    def should_not_run(sample: SampleInput, temp_path: Path):
        nonlocal called
        called = True
        return sample.sample_id, [], False, 0.0, 0.0

    with pytest.raises(ValueError, match="'same'"):
        run_sample_predictions(
            [SampleInput("same", p1, "fasta"), SampleInput("same", p2, "fasta")],
            gene_predictor=ProdigalPredictor(),
            max_parallel_samples=2,
            prepare_sample_fn=should_not_run,
        )
    assert not called


def test_type_sample_files_rejects_duplicate_sample_ids_before_predict(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    f1 = tmp_path / "dir1" / "s1.fna"
    f2 = tmp_path / "dir2" / "s1.fna"
    f1.parent.mkdir()
    f2.parent.mkdir()
    f1.write_text(">c\nATCG\n")
    f2.write_text(">c\nATCG\n")

    typer = SchemeFreeTyper()

    def boom(_path: Path, _sid: str):
        raise AssertionError("predict must not be called on duplicate sample IDs")

    monkeypatch.setattr(typer.gene_predictor, "predict", boom)
    with pytest.raises(ValueError, match="'s1'"):
        typer.type_sample_files([f1, f2])


@pytest.mark.parametrize("has_mmseqs", [True, False])
def test_cluster_genes_rejects_duplicate_gene_keys(
    monkeypatch: pytest.MonkeyPatch, has_mmseqs: bool
) -> None:
    monkeypatch.setattr(
        cl_mod.shutil, "which", lambda _: "/usr/bin/mmseqs" if has_mmseqs else None
    )
    engine = MMseqsClusterEngine(enable_fallback=True)
    genes = [
        PredictedGene("s1", "gene_1", "ATCG"),
        PredictedGene("s1", "gene_1", "GGGG"),
    ]
    with pytest.raises(ValueError, match="'s1'") as exc_info:
        engine.cluster_genes(genes)
    assert "'s1|gene_1'" in str(exc_info.value)


def test_cluster_genes_rejects_pipe_colliding_gene_keys() -> None:
    engine = MMseqsClusterEngine(enable_fallback=True)
    genes = [
        PredictedGene("a|b", "c", "ATCG"),
        PredictedGene("a", "b|c", "GGGG"),
    ]
    with pytest.raises(ValueError, match="'a\\|b\\|c'") as exc_info:
        engine.cluster_genes(genes)
    message = str(exc_info.value)
    assert "'a|b'" in message
    assert "'a'" in message


# ---------------------------------------------------------------------------
# Safe per-sample temp directories & path-traversal / parallel isolation
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("bad_id", ["../victim", "../../etc/passwd", "nested/evil"])
@pytest.mark.parametrize("use_megahit", [True, False])
def test_megahit_assembler_never_escapes_output_dir(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    bad_id: str,
    use_megahit: bool,
) -> None:
    fastq = _write_fastq(tmp_path / "reads.fastq")
    work_dir = tmp_path / "work"
    victim_dir = tmp_path / "victim_megahit"
    victim_dir.mkdir()
    sentinel = victim_dir / "keep.txt"
    sentinel.write_text("do not delete")
    victim_fallback = tmp_path / "victim.fallback.contigs.fasta"
    victim_fallback.write_text("do not overwrite")

    seen_out_dirs: list[Path] = []
    if use_megahit:
        monkeypatch.setattr(asm_mod.shutil, "which", lambda _: "/usr/bin/megahit")

        def fake_run(cmd, check, capture_output, text, timeout):
            out_dir = Path(cmd[cmd.index("-o") + 1])
            # MEGAHIT refuses to run when its -o directory already exists.
            assert not out_dir.exists()
            assert out_dir.parent.exists()
            seen_out_dirs.append(out_dir)
            out_dir.mkdir()
            (out_dir / "final.contigs.fa").write_text(">c1\nATCGATCG\n")
            return None

        monkeypatch.setattr(asm_mod.subprocess, "run", fake_run)
    else:
        monkeypatch.setattr(asm_mod.shutil, "which", lambda _: None)

    assembler = MegahitAssembler(min_contig_len=4, enable_fallback=True)
    result = assembler.assemble(fastq, bad_id, work_dir)

    assert result.exists()
    resolved_work = work_dir.resolve()
    assert result.resolve().is_relative_to(resolved_work)
    rel_parts = result.resolve().relative_to(resolved_work).parts
    assert "victim" not in str(rel_parts)
    assert "evil" not in str(rel_parts)
    assert "passwd" not in str(rel_parts)
    if use_megahit:
        assert seen_out_dirs
        assert seen_out_dirs[0].resolve().is_relative_to(resolved_work)
    assert sentinel.read_text() == "do not delete"
    assert victim_fallback.read_text() == "do not overwrite"


def test_megahit_assembler_cleans_partial_retry_and_failed_temp_dir(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fastq = _write_fastq(tmp_path / "reads.fastq")
    work_dir = tmp_path / "work"
    monkeypatch.setattr(asm_mod.shutil, "which", lambda _: "/usr/bin/megahit")
    attempts: list[Path] = []

    def fake_run(cmd, check, capture_output, text, timeout):
        out_dir = Path(cmd[cmd.index("-o") + 1])
        assert not out_dir.exists()
        out_dir.mkdir()
        (out_dir / "partial.tmp").write_text("leftover")
        attempts.append(out_dir)
        raise subprocess.CalledProcessError(1, cmd, "", "boom")

    monkeypatch.setattr(asm_mod.subprocess, "run", fake_run)

    assembler = MegahitAssembler(min_contig_len=4, retries=2, enable_fallback=False)
    with pytest.raises(subprocess.CalledProcessError):
        assembler.assemble(fastq, "s1", work_dir)

    assert len(attempts) == 2
    assert list(work_dir.iterdir()) == []

    fallback_assembler = MegahitAssembler(
        min_contig_len=4, retries=1, enable_fallback=True
    )
    fallback_out = fallback_assembler.assemble(fastq, "s1", work_dir)
    assert fallback_out.exists()
    assert not any(p.name.startswith("megahit_") for p in work_dir.iterdir())


def test_megahit_fallback_cleans_temp_dir_on_read_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    work_dir = tmp_path / "work"
    monkeypatch.setattr(asm_mod.shutil, "which", lambda _: None)
    assembler = MegahitAssembler(min_contig_len=4, enable_fallback=True)

    with pytest.raises(FileNotFoundError):
        assembler.assemble(tmp_path / "missing.fastq", "s1", work_dir)

    assert list(work_dir.iterdir()) == []


def test_megahit_assembler_parallel_identical_ids_do_not_race(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    work_dir = tmp_path / "work"
    fq1 = _write_fastq(tmp_path / "r1.fastq", "AAAAAAAA")
    fq2 = _write_fastq(tmp_path / "r2.fastq", "CCCCCCCC")
    monkeypatch.setattr(asm_mod.shutil, "which", lambda _: "/usr/bin/megahit")
    barrier = threading.Barrier(2, timeout=5.0)
    out_dirs: list[Path] = []
    lock = threading.Lock()

    def fake_run(cmd, check, capture_output, text, timeout):
        out_dir = Path(cmd[cmd.index("-o") + 1])
        assert not out_dir.exists()
        with lock:
            out_dirs.append(out_dir)
        barrier.wait()
        out_dir.mkdir()
        (out_dir / "final.contigs.fa").write_text(f">{cmd[2]}\nATCGATCG\n")
        return None

    monkeypatch.setattr(asm_mod.subprocess, "run", fake_run)
    assembler = MegahitAssembler(min_contig_len=4, enable_fallback=False)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        f1 = pool.submit(assembler.assemble, fq1, "same", work_dir)
        f2 = pool.submit(assembler.assemble, fq2, "same", work_dir)
        p1, p2 = f1.result(), f2.result()

    assert out_dirs[0] != out_dirs[1]
    assert p1 != p2
    assert p1.exists() and p2.exists()
    assert str(fq1) in p1.read_text()
    assert str(fq2) in p2.read_text()


def test_megahit_fallback_parallel_identical_ids_and_newline_header(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    work_dir = tmp_path / "work"
    fq = _write_fastq(tmp_path / "r.fastq", "ATCGATCG")
    monkeypatch.setattr(asm_mod.shutil, "which", lambda _: None)
    assembler = MegahitAssembler(min_contig_len=4, enable_fallback=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        f1 = pool.submit(assembler.assemble, fq, "same\nid", work_dir)
        f2 = pool.submit(assembler.assemble, fq, "same\nid", work_dir)
        p1, p2 = f1.result(), f2.result()

    assert p1 != p2
    assert p1.exists() and p2.exists()
    lines = p1.read_text().splitlines()
    assert lines == [">same_id_contig_1", "ATCGATCG"]


def test_prepare_sample_genes_isolates_and_cleans_sample_dir(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fastq = _write_fastq(tmp_path / "reads.fastq")
    work_dir = tmp_path / "work"
    monkeypatch.setattr(asm_mod.shutil, "which", lambda _: None)
    assembler = MegahitAssembler(min_contig_len=4, enable_fallback=True)
    predictor = ProdigalPredictor()
    seen_input: list[Path] = []

    def fake_predict(path: Path, sample_id: str) -> list[PredictedGene]:
        assert path.exists()
        assert path.resolve().is_relative_to(work_dir.resolve())
        assert path.parent != work_dir
        seen_input.append(path)
        return [PredictedGene(sample_id, "gene_1", "ATCGATCG")]

    monkeypatch.setattr(predictor, "predict", fake_predict)
    sample = SampleInput("../victim", fastq, "fastq")
    outcome = prepare_sample_genes(
        sample,
        work_dir,
        assembly_engine=assembler,
        gene_predictor=predictor,
        clustering_threads=1,
    )

    assert outcome[0] == "../victim"
    assert not seen_input[0].exists()
    assert list(work_dir.iterdir()) == []

    def failing_predict(_path: Path, _sample_id: str) -> list[PredictedGene]:
        raise RuntimeError("predict failed")

    monkeypatch.setattr(predictor, "predict", failing_predict)
    with pytest.raises(SampleProcessingError):
        prepare_sample_genes(
            sample,
            work_dir,
            assembly_engine=assembler,
            gene_predictor=predictor,
            clustering_threads=1,
        )
    assert list(work_dir.iterdir()) == []


def test_run_sample_predictions_gives_each_worker_isolated_temp_dir(
    tmp_path: Path,
) -> None:
    fq1 = _write_fastq(tmp_path / "a.fastq")
    fq2 = _write_fastq(tmp_path / "b.fastq")
    barrier = threading.Barrier(2, timeout=5.0)
    seen_dirs: dict[str, Path] = {}
    lock = threading.Lock()

    def fake_prepare(sample: SampleInput, sample_dir: Path):
        assert sample_dir.is_dir()
        assert "escape" not in sample_dir.name
        assert "sub" not in sample_dir.name
        (sample_dir / "marker.txt").write_text(sample.sample_id)
        with lock:
            seen_dirs[sample.sample_id] = sample_dir
        barrier.wait()
        return sample.sample_id, [], True, 0.0, 0.0

    batch = run_sample_predictions(
        [
            SampleInput("../escape", fq1, "fastq"),
            SampleInput("dir/sub", fq2, "fastq"),
        ],
        gene_predictor=ProdigalPredictor(),
        max_parallel_samples=2,
        prepare_sample_fn=fake_prepare,
    )

    assert batch.successful_sample_ids == ["../escape", "dir/sub"]
    assert seen_dirs["../escape"] != seen_dirs["dir/sub"]
    assert not seen_dirs["../escape"].exists()
    assert not seen_dirs["dir/sub"].exists()


# ---------------------------------------------------------------------------
# MMseqs2 FASTA header encoding & order invariance
# ---------------------------------------------------------------------------


def test_cluster_genes_encodes_headers_and_roundtrips_whitespace_and_special_ids(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(cl_mod.shutil, "which", lambda _: "/usr/bin/mmseqs")
    seen_headers: list[str] = []

    def fake_mmseqs(cmd, check, capture_output, text, timeout):
        fasta_text = Path(cmd[2]).read_text(encoding="utf-8")
        tokens: list[str] = []
        for line in fasta_text.splitlines():
            if line.startswith(">"):
                header = line[1:]
                seen_headers.append(header)
                # Emulate MMseqs2 splitting identifiers at first whitespace.
                tokens.append(header.split(maxsplit=1)[0])
        assert len(tokens) == len(set(tokens))
        prefix = Path(cmd[3])
        tsv = prefix.with_name(f"{prefix.name}_cluster.tsv")
        tsv.write_text("\n".join(f"{tok}\t{tok}" for tok in tokens) + "\n")
        return None

    monkeypatch.setattr(cl_mod.subprocess, "run", fake_mmseqs)
    genes = [
        PredictedGene("sample 1 A", "g1", "ATCGATCG"),
        PredictedGene("sample 1 B", "g1", "GGGGCCCC"),
        PredictedGene("sp|P12345|FOO", "g1", "TTTTAAAA"),
        PredictedGene("../dir/sub\ttab", "g1", "ATCGATCG"),
    ]
    engine = MMseqsClusterEngine(enable_fallback=False)
    assignments = engine.cluster_genes(genes)

    assert seen_headers == ["seq_0", "seq_1", "seq_2"]
    assert set(assignments) == {gene.key for gene in genes}
    assert assignments["sample 1 A|g1"] == assignments["../dir/sub\ttab|g1"]
    assert assignments["sample 1 A|g1"] != assignments["sample 1 B|g1"]
    assert assignments["sample 1 B|g1"] != assignments["sp|P12345|FOO|g1"]
    assert engine.cluster_genes(list(reversed(genes))) == assignments


def test_cluster_genes_rejects_unknown_id_in_mmseqs_tsv(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(cl_mod.shutil, "which", lambda _: "/usr/bin/mmseqs")

    def fake_mmseqs(cmd, check, capture_output, text, timeout):
        prefix = Path(cmd[3])
        tsv = prefix.with_name(f"{prefix.name}_cluster.tsv")
        tsv.write_text("truncated\ttruncated\n")
        return None

    monkeypatch.setattr(cl_mod.subprocess, "run", fake_mmseqs)
    engine = MMseqsClusterEngine(enable_fallback=False)

    with pytest.raises(RuntimeError, match="Unknown representative ID"):
        engine.cluster_genes([PredictedGene("sample 1", "g1", "ATCG")])


@pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs binary unavailable")
def test_cluster_genes_real_mmseqs_special_ids_and_order_invariance() -> None:
    seq_a, seq_b, seq_c = _make_dna_sequences(3, length=300, seed=123)
    seq_a_snp = _mutate_one_base(seq_a, 150)

    genes = [
        PredictedGene("sample 1 A", "g1", seq_a),
        PredictedGene("sample 1 B", "g1", seq_a_snp),
        PredictedGene("sample 1 B", "g2", seq_b),
        PredictedGene("sp|P12345|FOO", "g1", seq_c),
        PredictedGene("../dir/sample 1", "g1", seq_a),
    ]
    engine = MMseqsClusterEngine(enable_fallback=False, method="fast", threads="1")

    forward = engine.cluster_genes(genes)
    reversed_result = engine.cluster_genes(list(reversed(genes)))

    assert forward == reversed_result
    assert list(forward.items()) == list(reversed_result.items())
    assert set(forward) == {gene.key for gene in genes}
    assert (
        forward["sample 1 A|g1"]
        == forward["sample 1 B|g1"]
        == forward["../dir/sample 1|g1"]
    )
    assert len(set(forward.values())) == 3


@pytest.mark.skipif(shutil.which("mmseqs") is None, reason="mmseqs binary unavailable")
def test_type_sample_files_roundtrips_spaces_and_special_ids(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    seq_a, seq_b = _make_dna_sequences(2, length=300, seed=99)
    f1 = tmp_path / "sample 1 A.fna"
    f2 = tmp_path / "sample 1 B.fna"
    f3 = tmp_path / "third.fna"
    for path in (f1, f2, f3):
        path.write_text(f">c1\n{seq_a}\n")

    gene_map = {
        "sample 1 A": [
            PredictedGene("sample 1 A", "gene_1", seq_a),
            PredictedGene("sample 1 A", "gene_2", seq_b),
        ],
        "sample 1 B": [PredictedGene("sample 1 B", "gene_1", seq_a)],
        "../evil/id": [PredictedGene("../evil/id", "gene_1", seq_b)],
    }

    inputs = [
        SampleInput.from_path(f1),
        SampleInput.from_path(f2),
        SampleInput("../evil/id", f3, "fasta"),
    ]
    typer = SchemeFreeTyper()
    typer.config.clustering.min_presence = 0.0
    typer.config.clustering.threads = "1"
    typer.cluster_engine.enable_fallback = False
    typer.cluster_engine.threads = "1"
    monkeypatch.setattr(typer.gene_predictor, "predict", lambda _p, sid: gene_map[sid])

    profiles = typer.type_sample_files(inputs)
    by_id = {p.sample_id: p for p in profiles}
    assert by_id["sample 1 A"].loci_count == 2
    assert by_id["sample 1 B"].loci_count == 1
    assert by_id["../evil/id"].loci_count == 1
