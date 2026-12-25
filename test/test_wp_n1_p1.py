"""Regression tests for WP-N1 (P1.6 tgMLST & Typing CLI)."""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import random
import subprocess
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from gmlst.calling.allele import LocusCall
from gmlst.calling.st_lookup import STResult
from gmlst.cli import main
from gmlst.commands import typing as typing_cmd
from gmlst.commands import typing_fastq, typing_schemefree
from gmlst.core import species_id
from gmlst.core.gene_predictor import PredictedGene
from gmlst.core.species_id import (
    FINGERPRINT_K,
    FINGERPRINT_SAMPLE_RATE,
    FINGERPRINTS_VERSION,
    save_fingerprints,
    sketch_sequence,
)
from gmlst.database.cache import DatabaseCache
from gmlst.database.schema import Scheme
from gmlst.readers.sample import SampleInput
from gmlst.schemefree._prediction_pool import (
    prepare_sample_genes,
    resolve_assembly_threads,
)
from gmlst.schemefree.config import SchemaFreeConfig
from gmlst.schemefree.hasher import (
    FastHashStrategy,
    SafeHashStrategy,
    StrictHashStrategy,
)
from gmlst.schemefree.typing_engine import SchemeFreeTyper

_ORG_A_SEQ = "ACCTGATCGGTACAGCTAAGGCTTGCAATCGGTACAGGCTTAACCGGATCCAATG" * 6
_ORG_B_SEQ = "TTAAGGCCTTAGGCAATCGGTCAAGGTTACAACCGGTTAAGCCTTGGATCAATC" * 6


def _write_fasta(path: Path, seq: str = "ATCGATCG") -> Path:
    path.write_text(f">c1\n{seq}\n")
    return path


def _write_fastq(path: Path, reads: int, read_len: int = 150) -> Path:
    seq = "ACGTACGTAC" * (read_len // 10)
    is_gz = path.suffix.lower() == ".gz"
    opener = gzip.open if is_gz else open
    with opener(path, "wt") as handle:
        for idx in range(reads):
            handle.write(f"@r{idx}\n{seq}\n+\n{'I' * read_len}\n")
    return path


def _count_plain_fastq_reads(path: Path) -> int:
    with path.open("r", encoding="utf-8") as handle:
        return sum(1 for idx, _ in enumerate(handle) if idx % 4 == 0)


def _make_fingerprints(*pairs: tuple[str, str]) -> dict[str, Any]:
    return {
        "version": FINGERPRINTS_VERSION,
        "k": FINGERPRINT_K,
        "sample_rate": FINGERPRINT_SAMPLE_RATE,
        "fingerprints": [
            {
                "organism": organism,
                "k": FINGERPRINT_K,
                "sample_rate": FINGERPRINT_SAMPLE_RATE,
                "hashes": sorted(sketch_sequence(seq)),
                "source_scheme": "src",
            }
            for organism, seq in pairs
        ],
    }


def _make_st_result(
    sample_id: str,
    scheme: str,
    loci: list[str],
    *,
    confidence: float = 1.0,
    call_type: str = "exact",
) -> STResult:
    return STResult(
        sample_id=sample_id,
        scheme=scheme,
        st=1 if call_type == "exact" else None,
        locus_calls={
            locus: LocusCall(
                locus=locus,
                allele_id="1" if call_type == "exact" else None,
                call_type=call_type,
                confidence=confidence,
            )
            for locus in loci
        },
    )


# ---------------------------------------------------------------------------
# Task 1: Legacy hashless schemes, profiles validation, locus prefix check
# ---------------------------------------------------------------------------


def test_legacy_hashless_scheme_renumbers_novel_loci_and_disables_min_presence(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    scheme_path = tmp_path / "legacy.json"
    scheme_path.write_text(
        json.dumps(
            {
                "config": {},
                "loci": {
                    "locus_1": ["locus_1_1"],
                    "locus_2": ["locus_2_1"],
                },
                "profiles": {},
            }
        )
    )

    config = SchemaFreeConfig()
    config.clustering.min_presence = 0.95
    typer = SchemeFreeTyper(config)
    typer.load_scheme(scheme_path)

    sample_paths = [_write_fasta(tmp_path / f"s{i}.fna") for i in range(1, 5)]

    def fake_predict(_path: Path, sample_id: str) -> list[PredictedGene]:
        return [PredictedGene(sample_id, "g1", f"ATGCCC{sample_id}TTTGGG")]

    def fake_cluster(genes: list[PredictedGene]) -> dict[str, str]:
        return {gene.key: f"locus_{idx}" for idx, gene in enumerate(genes, start=1)}

    monkeypatch.setattr(typer.gene_predictor, "predict", fake_predict)
    monkeypatch.setattr(typer.cluster_engine, "cluster_genes", fake_cluster)

    results = typer.type_sample_files(sample_paths)

    assert len(results) == 4
    assigned_loci = {locus for result in results for locus in result.profile}
    # Novel loci must continue after legacy locus_2 without colliding or being dropped.
    assert assigned_loci == {"locus_3", "locus_4", "locus_5", "locus_6"}
    assert typer.last_run_stats["min_presence_applied"] == 0.0
    assert typer.last_run_stats["loci_discovered"] == 4


@pytest.mark.parametrize(
    "bad_profiles",
    [
        ["not", "a", "dict"],
        "invalid",
        123,
        None,
        {"s1": "not_an_object"},
    ],
)
def test_load_scheme_rejects_invalid_profiles_shape_atomically(
    tmp_path: Path, bad_profiles: object
) -> None:
    scheme_path = tmp_path / "bad_profiles.json"
    scheme_path.write_text(
        json.dumps(
            {
                "config": {},
                "loci": {"locus_1": {"locus_1_5": "abc"}},
                "profiles": bad_profiles,
            }
        )
    )

    typer = SchemeFreeTyper()
    with pytest.raises(ValueError, match="profiles"):
        typer.load_scheme(scheme_path)

    assert typer.locus_alleles == {}
    assert typer.profiles == {}
    assert typer._has_loaded_scheme is False
    assert typer.hash_strategy._locus_highest == {}


def test_type_sequence_matches_exact_locus_name_not_prefix() -> None:
    typer = SchemeFreeTyper()
    seq = "ATCGATCGATCGATCG"
    seq_hash = typer._compute_hash(seq)
    typer.locus_alleles = {"gene": {}, "gene_a": {"gene_a_1": seq_hash}}
    typer._scheme_hash_to_allele = {seq_hash: "gene_a_1"}

    # Must NOT match "gene_a_1" when typing locus "gene".
    assert typer.type_sequence(seq, "gene", "s1") == "gene_1"
    # Must match "gene_a_1" when typing locus "gene_a".
    assert typer.type_sequence(seq, "gene_a", "s1") == "gene_a_1"


# ---------------------------------------------------------------------------
# Task 2: Thread budget in _prediction_pool + tgMLST CLI validation/errors
# ---------------------------------------------------------------------------


def test_resolve_assembly_threads_auto_and_worker_division(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(os, "cpu_count", lambda: 8)
    assert resolve_assembly_threads("auto", max_workers=1) == 8
    assert resolve_assembly_threads("auto", max_workers=4) == 2
    assert resolve_assembly_threads("8", max_workers=2) == 4
    assert resolve_assembly_threads("4", max_workers=4) == 1
    assert resolve_assembly_threads("2", max_workers=8) == 1
    assert resolve_assembly_threads("bogus", max_workers=1) == 1


def test_single_end_fastq_passes_threads_including_auto(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(os, "cpu_count", lambda: 6)
    fq = _write_fastq(tmp_path / "single.fastq", reads=2)
    assembled = _write_fasta(tmp_path / "assembled.fasta")
    seen_threads: list[int] = []

    class FakeAssembler:
        def assemble(
            self,
            sample_path: Path,
            sample_id: str,
            output_dir: Path,
            *,
            mate_path: Path | None = None,
            threads: int = 1,
        ) -> Path:
            assert mate_path is None
            seen_threads.append(threads)
            return assembled

    class FakePredictor:
        def predict(self, path: Path, sample_id: str) -> list[PredictedGene]:
            return [PredictedGene(sample_id, "g1", "ATCGATCG")]

    sample = SampleInput.from_path(fq)
    prepare_sample_genes(
        sample,
        tmp_path / "work",
        assembly_engine=FakeAssembler(),  # type: ignore[arg-type]  # test stub
        gene_predictor=FakePredictor(),  # type: ignore[arg-type]  # test stub
        clustering_threads="auto",
        max_workers=1,
    )
    prepare_sample_genes(
        sample,
        tmp_path / "work",
        assembly_engine=FakeAssembler(),  # type: ignore[arg-type]  # test stub
        gene_predictor=FakePredictor(),  # type: ignore[arg-type]  # test stub
        clustering_threads="4",
        max_workers=1,
    )

    assert seen_threads == [6, 4]


def test_paired_end_fastq_divides_threads_across_workers(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    assembled = _write_fasta(tmp_path / "assembled.fasta")
    seen_threads: list[int] = []

    config = SchemaFreeConfig()
    config.assembly.max_parallel_samples = 4
    config.clustering.threads = "4"
    typer = SchemeFreeTyper(config)

    def fake_assemble(
        sample_path: Path,
        sample_id: str,
        output_dir: Path,
        *,
        mate_path: Path | None = None,
        threads: int = 1,
    ) -> Path:
        seen_threads.append(threads)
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

    samples = []
    for idx in range(4):
        r1 = _write_fastq(tmp_path / f"s{idx}_R1.fastq", reads=2)
        r2 = _write_fastq(tmp_path / f"s{idx}_R2.fastq", reads=2)
        samples.append(SampleInput.from_fastq_pair(r1, r2, f"s{idx}"))

    results = typer.type_sample_files(samples)
    assert len(results) == 4
    # 4 concurrent workers with total budget 4 -> 1 thread each (no 4*4=16 oversub).
    assert seen_threads == [1, 1, 1, 1]


@pytest.mark.parametrize(
    "extra_args",
    [
        ["--max-workers", "0"],
        ["--schemefree-max-workers", "-2"],
        ["--assemble-timeout", "0"],
        ["--assemble-timeout", "-5"],
        ["--assemble-timeout", "nan"],
        ["--schemefree-assemble-timeout", "0"],
    ],
)
def test_tgmlst_cli_rejects_invalid_workers_and_timeout(
    tmp_path: Path, extra_args: list[str]
) -> None:
    sample = _write_fasta(tmp_path / "s1.fna")
    result = CliRunner().invoke(main, ["typing", "tgmlst", *extra_args, str(sample)])
    assert result.exit_code == 2, result.output


def test_tgmlst_cli_handles_runtime_error_cleanly(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s1.fna")

    class FailingTyper:
        def __init__(self, _config: Any) -> None:
            self.last_run_errors: list[dict[str, str]] = []
            self.last_run_stats: dict[str, Any] = {}

        def type_sample_files(self, _samples: Any, **_kwargs: Any) -> list[Any]:
            raise subprocess.CalledProcessError(1, ["mmseqs"], stderr="boom")

    monkeypatch.setattr(typing_schemefree, "SchemeFreeTyper", FailingTyper)
    result = CliRunner().invoke(main, ["typing", "tgmlst", str(sample)])

    assert result.exit_code == 1
    assert "Error:" in result.output
    assert result.exception is None or isinstance(result.exception, SystemExit)


def test_tgmlst_cli_creates_output_parent_and_skips_empty_save_scheme(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s1.fna")
    existing_scheme = tmp_path / "existing_scheme.json"
    existing_scheme.write_text('{"keep": true}\n')
    nested_out = tmp_path / "nested" / "sub" / "out.tsv"

    class EmptyTyper:
        def __init__(self, _config: Any) -> None:
            self.last_run_errors = [
                {
                    "sample_id": "s1",
                    "stage": "prediction",
                    "severity": "error",
                    "error": "failed",
                }
            ]
            self.last_run_stats = {"loci_discovered": 0}
            self.exported = False

        def type_sample_files(self, _samples: Any, **_kwargs: Any) -> list[Any]:
            return []

        def export_scheme(self, _path: Path) -> None:
            self.exported = True
            _path.write_text("{}")

    monkeypatch.setattr(typing_schemefree, "SchemeFreeTyper", EmptyTyper)
    result = CliRunner().invoke(
        main,
        [
            "typing",
            "tgmlst",
            "--save-scheme",
            str(existing_scheme),
            "-o",
            str(nested_out),
            str(sample),
        ],
    )

    assert result.exit_code != 0
    assert existing_scheme.read_text() == '{"keep": true}\n'
    assert nested_out.exists()
    assert "Skipping --save-scheme" in result.output


def test_tgmlst_cli_rejects_directory_output_cleanly(tmp_path: Path) -> None:
    sample = _write_fasta(tmp_path / "s1.fna")
    out_dir = tmp_path / "dir_out"
    out_dir.mkdir()

    result = CliRunner().invoke(
        main, ["typing", "tgmlst", "-o", str(out_dir), str(sample)]
    )

    assert result.exit_code == 1
    assert "is a directory" in " ".join(result.output.split())


# ---------------------------------------------------------------------------
# Task 3: Hasher collision handling & determinism
# ---------------------------------------------------------------------------


class _FixedHash:
    def __init__(self, hex_value: str) -> None:
        self._hex = hex_value

    def hexdigest(self) -> str:
        return self._hex


def test_safe_hash_strategy_deterministic_collision_and_counts(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        hashlib,
        "md5",
        lambda _data, **_kw: _FixedHash("0" * 32),
    )
    seq_a = "AAAA" * 10  # len 40
    seq_b = "CCCC" * 15  # len 60

    hasher = SafeHashStrategy({"verification_rate": 0.01})
    ids = [
        hasher.get_allele_id(seq_a, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
        hasher.get_allele_id(seq_a, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
    ]

    assert ids == [
        "locus_1_1",
        "locus_1_2",
        "locus_1_2",
        "locus_1_1",
        "locus_1_2",
    ]
    assert hasher.get_stats()["unique_alleles"] == 2
    assert hasher.get_stats()["total_sequences"] == 5
    sha_b = hashlib.sha256(seq_b.encode()).hexdigest()
    assert hasher.allele_db["0" * 32]["count"] == 2
    assert hasher.allele_db[sha_b]["count"] == 3


def test_fast_hash_strategy_collision_preserves_db_and_length_index() -> None:
    try:
        hasher = FastHashStrategy()
    except ImportError:
        pytest.skip("xxhash not installed")

    hasher._hasher = lambda _data: _FixedHash("deadbeef01234567")  # type: ignore[assignment]  # collision stub

    seq_a = "AAAA" * 10  # len 40
    seq_b = "CCCC" * 15  # len 60 (different length)
    seq_c = "TTTT" * 10  # len 40 (same length, different prefix)

    ids = [
        hasher.get_allele_id(seq_a, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
        hasher.get_allele_id(seq_c, "locus_1"),
        hasher.get_allele_id(seq_a, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
        hasher.get_allele_id(seq_c, "locus_1"),
    ]

    assert ids == [
        "locus_1_1",
        "locus_1_2",
        "locus_1_3",
        "locus_1_1",
        "locus_1_2",
        "locus_1_3",
    ]
    assert hasher.get_stats()["unique_alleles"] == 3
    assert hasher.allele_db["deadbeef01234567"]["count"] == 2
    assert hasher.allele_db[hashlib.sha256(seq_b.encode()).hexdigest()]["count"] == 2
    assert hasher.allele_db[hashlib.sha256(seq_c.encode()).hexdigest()]["count"] == 2
    # Every length_index entry must point to a matching-length allele_db record.
    for length, keys in hasher.length_index.items():
        for key in keys:
            assert key in hasher.allele_db
            assert hasher.allele_db[key]["length"] == length


def test_strict_hash_strategy_collision_reuses_sha512_without_crashing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(
        hashlib,
        "sha256",
        lambda _data, **_kw: _FixedHash("1" * 64),
    )
    seq_a = "AAAA" * 30  # len 120
    seq_b = "CCCC" * 30  # len 120 (different prefix)
    seq_c = "AAAA" * 35  # len 140 (same 100bp prefix, different length)

    hasher = StrictHashStrategy({"store_full_sequences": False})
    ids = [
        hasher.get_allele_id(seq_a, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
        hasher.get_allele_id(seq_b, "locus_1"),
        hasher.get_allele_id(seq_c, "locus_1"),
        hasher.get_allele_id(seq_c, "locus_1"),
        hasher.get_allele_id(seq_a, "locus_1"),
    ]

    assert ids == [
        "locus_1_1",
        "locus_1_2",
        "locus_1_2",
        "locus_1_3",
        "locus_1_3",
        "locus_1_1",
    ]
    assert hasher.get_stats()["unique_alleles"] == 3
    assert hasher.allele_db["1" * 64]["count"] == 2
    assert hasher.allele_db[hashlib.sha512(seq_b.encode()).hexdigest()]["count"] == 2
    assert hasher.allele_db[hashlib.sha512(seq_c.encode()).hexdigest()]["count"] == 2

    # Simultaneous SHA-256 + SHA-512 collision on distinct sequences still errors.
    monkeypatch.setattr(
        hashlib,
        "sha512",
        lambda _data, **_kw: _FixedHash("2" * 128),
    )
    strict2 = StrictHashStrategy()
    strict2.get_allele_id("AAAA" * 10, "locus_1")
    strict2.get_allele_id("CCCC" * 10, "locus_1")
    with pytest.raises(RuntimeError, match="SHA-256 and SHA-512"):
        strict2.get_allele_id("GGGG" * 10, "locus_1")


# ---------------------------------------------------------------------------
# Task 4: Unpaired FASTQ subsampling sample_id & uppercase .GZ
# ---------------------------------------------------------------------------


def test_maybe_subsample_fastq_preserves_unpaired_sample_id(tmp_path: Path) -> None:
    fq1 = _write_fastq(tmp_path / "isolate_42.fastq", reads=1000)
    fq2 = _write_fastq(tmp_path / "sample_S2_S1_R1.fastq", reads=1000)

    out = typing_fastq.maybe_subsample_fastq([fq1, fq2], max_depth=0.01)

    assert len(out) == 2
    assert isinstance(out[0], Path)
    assert isinstance(out[1], Path)
    assert SampleInput.from_path(out[0]).sample_id == "isolate_42"
    assert SampleInput.from_path(out[1]).sample_id == "sample_S2"
    assert out[0].stem != "sub_0"
    assert out[1].stem != "sub_0"


def test_maybe_subsample_fastq_handles_uppercase_gz_suffix(tmp_path: Path) -> None:
    # Write pseudo-random reads so the compressed .GZ size exceeds max_depth and
    # genuinely exercises the gzip decompression path.
    rng = random.Random(42)
    fq_upper = tmp_path / "CASE_UPPER.FASTQ.GZ"
    fq_short = tmp_path / "reads_R1.fq.GZ"
    for path in (fq_upper, fq_short):
        with gzip.open(path, "wt") as handle:
            for idx in range(500):
                seq = "".join(rng.choice("ACGT") for _ in range(150))
                handle.write(f"@r{idx}\n{seq}\n+\n{'I' * 150}\n")

    out = typing_fastq.maybe_subsample_fastq([fq_upper, fq_short], max_depth=0.001)

    for orig, subsampled, expected_id in zip(
        [fq_upper, fq_short], out, ["CASE_UPPER", "reads"], strict=True
    ):
        assert isinstance(subsampled, Path)
        assert subsampled != orig, "expected FASTQ to be subsampled"
        assert SampleInput.from_path(subsampled).sample_id == expected_id
        raw_head = subsampled.read_bytes()[:4]
        assert not raw_head.startswith(b"\x1f\x8b"), "raw gzip bytes written unparsed"
        assert raw_head.startswith(b"@r0\n")
        assert 1 <= _count_plain_fastq_reads(subsampled) <= 40


def test_maybe_subsample_fastq_zero_depth_passes_through(tmp_path: Path) -> None:
    fq = _write_fastq(tmp_path / "deep.fastq", reads=1000)
    assert typing_fastq.maybe_subsample_fastq([fq], max_depth=0) == [fq]
    assert typing_fastq.maybe_subsample_fastq([fq], max_depth=-1) == [fq]


# ---------------------------------------------------------------------------
# Task 5: Early validation, temp_root_from_output, cgmlst --guess,
#         --guess minscore/error isolation/corrupt fingerprints, -t, -n
# ---------------------------------------------------------------------------


def test_early_validation_preserves_output_and_skips_download_and_subsampling(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fq = _write_fastq(tmp_path / "deep.fastq", reads=1000)
    existing_out = tmp_path / "results.tsv"
    existing_out.write_text("KEEP_ME\n")
    cds_out = tmp_path / "cds.tsv"

    called = {"ensure": 0, "subsample": 0}

    class GuardCache:
        def __init__(self, _root: Path | None) -> None:
            pass

        def detect_provider(self, _name: str, prefer_type: str | None = None) -> str:
            return "pubmlst"

        def load_catalog(self, _provider: str) -> list[dict[str, Any]]:
            return [{"scheme_name": "saureus_2", "scheme_type": "cgmlst"}]

        def ensure_scheme(self, *_args: Any, **_kwargs: Any) -> Any:
            called["ensure"] += 1
            raise AssertionError("ensure_scheme must not run on invalid options")

    def boom_subsample(*_args: Any, **_kwargs: Any) -> list[Any]:
        called["subsample"] += 1
        raise AssertionError("maybe_subsample_fastq must not run on invalid options")

    monkeypatch.setattr(typing_cmd, "DatabaseCache", GuardCache)
    monkeypatch.setattr(typing_cmd, "maybe_subsample_fastq", boom_subsample)

    # 1) --cds-coordinates-out with -j 2 must not truncate existing --output.
    with pytest.raises(SystemExit) as exc1:
        typing_cmd._run_mlst_like_typing(
            mode="cgmlst",
            samples=(fq,),
            scheme="saureus_2",
            backend="minimap2",
            min_id=95.0,
            min_cov=0.95,
            min_depth=10.0,
            fmt="tsv",
            output=existing_out,
            cache_dir=None,
            force_reindex=False,
            no_header=False,
            threads=1,
            max_workers=2,
            count_same_copy=False,
            provider=None,
            cds_coordinates_out=cds_out,
        )
    assert exc1.value.code == 1
    assert existing_out.read_text() == "KEEP_ME\n"
    assert called == {"ensure": 0, "subsample": 0}

    # 2) --novel-profile without --novel-allele fails before subsampling/download.
    with pytest.raises(SystemExit) as exc2:
        typing_cmd._run_mlst_like_typing(
            mode="cgmlst",
            samples=(fq,),
            scheme="saureus_2",
            backend="minimap2",
            min_id=95.0,
            min_cov=0.95,
            min_depth=10.0,
            fmt="tsv",
            output=existing_out,
            cache_dir=None,
            force_reindex=False,
            no_header=False,
            threads=1,
            count_same_copy=False,
            provider=None,
            novel_allele=False,
            novel_profile=True,
        )
    assert exc2.value.code == 1
    assert existing_out.read_text() == "KEEP_ME\n"
    assert called == {"ensure": 0, "subsample": 0}

    # 3) --call-policy chewbbaca on FASTQ rejects before subsampling/download.
    with pytest.raises(SystemExit) as exc3:
        typing_cmd._run_mlst_like_typing(
            mode="cgmlst",
            samples=(fq,),
            scheme="saureus_2",
            backend="kma",
            min_id=95.0,
            min_cov=0.95,
            min_depth=10.0,
            fmt="tsv",
            output=existing_out,
            cache_dir=None,
            force_reindex=False,
            no_header=False,
            threads=1,
            count_same_copy=False,
            provider=None,
            call_policy="chewbbaca",
            max_fastq_depth=0.01,
        )
    assert exc3.value.code == 1
    assert existing_out.read_text() == "KEEP_ME\n"
    assert called == {"ensure": 0, "subsample": 0}

    # 4) Nonexistent parent dir and directory --output fail cleanly with SystemExit(1).
    for bad_out in (tmp_path / "missing_dir" / "out.tsv", tmp_path):
        with pytest.raises(SystemExit) as exc_bad:
            typing_cmd._run_mlst_like_typing(
                mode="cgmlst",
                samples=(fq,),
                scheme="saureus_2",
                backend="minimap2",
                min_id=95.0,
                min_cov=0.95,
                min_depth=10.0,
                fmt="tsv",
                output=bad_out,
                cache_dir=None,
                force_reindex=False,
                no_header=False,
                threads=1,
                count_same_copy=False,
                provider=None,
            )
        assert exc_bad.value.code == 1


def test_suppress_output_never_truncates_output_path(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s1.fna")
    existing_out = tmp_path / "keep.tsv"
    existing_out.write_text("UNTOUCHED\n")

    class DummyCache:
        def __init__(self, _root: Path | None) -> None:
            pass

        def detect_provider(self, _name: str, prefer_type: str | None = None) -> str:
            return "pubmlst"

        def load_catalog(self, _provider: str) -> list[dict[str, Any]]:
            return [{"scheme_name": "saureus_1", "scheme_type": "mlst"}]

        def ensure_scheme(self, _name: str, **_kwargs: Any) -> Scheme:
            return Scheme(name="saureus_1", loci=["arcC"], allele_files={})

    monkeypatch.setattr(typing_cmd, "DatabaseCache", DummyCache)
    monkeypatch.setattr(
        typing_cmd,
        "run_typing",
        lambda **_kw: [_make_st_result("s1", "saureus_1", ["arcC"])],
    )

    sink: list[STResult] = []
    typing_cmd._run_mlst_like_typing(
        mode="mlst",
        samples=(sample,),
        scheme="saureus_1",
        backend="minimap2",
        min_id=95.0,
        min_cov=0.95,
        min_depth=10.0,
        fmt="tsv",
        output=existing_out,
        cache_dir=None,
        force_reindex=False,
        no_header=False,
        threads=1,
        count_same_copy=False,
        provider=None,
        suppress_output=True,
        result_sink=sink,
    )

    assert len(sink) == 1
    assert existing_out.read_text() == "UNTOUCHED\n"


def test_temp_root_from_output_active_for_genbank_and_subsampling(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    out_dir = tmp_path / "out_area"
    out_dir.mkdir()
    out_file = out_dir / "result.tsv"
    fq = _write_fastq(tmp_path / "reads.fastq", reads=10)
    seen_tmpdir: dict[str, str | None] = {}

    from contextlib import contextmanager

    @contextmanager
    def spy_ensure_fasta(paths: tuple[Path, ...]):
        seen_tmpdir["ensure_fasta"] = os.environ.get("GMLST_TMPDIR")
        yield paths

    def spy_subsample(samples: list[Any], max_depth: float) -> list[Any]:
        seen_tmpdir["subsample"] = os.environ.get("GMLST_TMPDIR")
        return samples

    class DummyCache:
        def __init__(self, _root: Path | None) -> None:
            pass

        def detect_provider(self, _name: str, prefer_type: str | None = None) -> str:
            return "pubmlst"

        def load_catalog(self, _provider: str) -> list[dict[str, Any]]:
            return [{"scheme_name": "saureus_1", "scheme_type": "mlst"}]

        def ensure_scheme(self, _name: str, **_kwargs: Any) -> Scheme:
            return Scheme(name="saureus_1", loci=["arcC"], allele_files={})

    monkeypatch.delenv("GMLST_TMPDIR", raising=False)
    monkeypatch.setattr(typing_cmd, "ensure_fasta_samples", spy_ensure_fasta)
    monkeypatch.setattr(typing_cmd, "maybe_subsample_fastq", spy_subsample)
    monkeypatch.setattr(typing_cmd, "DatabaseCache", DummyCache)
    monkeypatch.setattr(typing_cmd, "run_typing", lambda **_kw: [])

    result = CliRunner().invoke(
        main,
        ["typing", "mlst", "-s", "saureus_1", "-o", str(out_file), str(fq)],
    )

    assert result.exit_code == 0, result.output
    expected_root = str(out_dir.resolve())
    assert seen_tmpdir["ensure_fasta"] == expected_root
    assert seen_tmpdir["subsample"] == expected_root
    assert "GMLST_TMPDIR" not in os.environ


def _setup_two_species_guess_env(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    *,
    scheme_type: str = "mlst",
) -> tuple[Path, Path, Path]:
    a = _write_fasta(tmp_path / "a.fna", _ORG_A_SEQ)
    b = _write_fasta(tmp_path / "b.fna", _ORG_B_SEQ)
    catalogs = {
        "pubmlst": [
            {
                "scheme_name": "one_1",
                "organism": "Org one",
                "scheme_type": scheme_type,
                "n_loci": 7,
                "provider": "pubmlst",
            },
            {
                "scheme_name": "two_1",
                "organism": "Org two",
                "scheme_type": scheme_type,
                "n_loci": 7,
                "provider": "pubmlst",
            },
        ]
    }

    def fake_ensure(
        self: Any, name: str, provider: str = "pubmlst", **_kwargs: Any
    ) -> Scheme:
        return Scheme(name=name, loci=[f"{name}_loc"], allele_files={})

    monkeypatch.setattr(
        typing_cmd.DatabaseCache,
        "load_catalog",
        lambda self, prov: catalogs.get(prov),
    )
    monkeypatch.setattr(typing_cmd.DatabaseCache, "ensure_scheme", fake_ensure)
    monkeypatch.setattr(species_id, "bundled_fingerprints_path", lambda: None)

    cache_dir = tmp_path / "cache"
    save_fingerprints(
        _make_fingerprints(("Org one", _ORG_A_SEQ), ("Org two", _ORG_B_SEQ)),
        cache_dir / "species_fingerprints.json.gz",
    )
    return a, b, cache_dir


def test_cgmlst_guess_forwards_prefilter_and_merges_cds_coordinates(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    a, b, cache_dir = _setup_two_species_guess_env(
        monkeypatch, tmp_path, scheme_type="cgmlst"
    )
    cds_out = tmp_path / "merged_cds.tsv"
    seen_calls: list[dict[str, Any]] = []

    def fake_run_typing(**kwargs: Any) -> list[STResult]:
        seen_calls.append(kwargs)
        scheme = kwargs["scheme_name"]
        route_cds: Path | None = kwargs["cds_coordinates_out"]
        if route_cds is not None:
            route_cds.parent.mkdir(parents=True, exist_ok=True)
            sample_name = Path(kwargs["sample_paths"][0]).stem
            route_cds.write_text(
                f"sample_id\tgene_id\n{sample_name}\tg_{scheme}\n",
                encoding="utf-8",
            )
        return [
            _make_st_result(Path(p).name, scheme, [f"{scheme}_loc"])
            for p in kwargs["sample_paths"]
        ]

    monkeypatch.setattr(typing_cmd, "run_typing", fake_run_typing)

    result = CliRunner().invoke(
        main,
        [
            "typing",
            "cgmlst",
            "--guess",
            "--cache-dir",
            str(cache_dir),
            "--no-prefilter",
            "--prefilter-k",
            "27",
            "--prefilter-top-n",
            "9",
            "--prefilter-min-loci-fraction",
            "0.6",
            "--cds-coordinates-out",
            str(cds_out),
            str(a),
            str(b),
        ],
    )

    assert result.exit_code == 0, result.output
    assert len(seen_calls) == 2
    for call in seen_calls:
        assert call["prefilter_enabled"] is False
        assert call["prefilter_k"] == 27
        assert call["prefilter_top_n"] == 9
        assert call["prefilter_min_loci_fraction"] == 0.6
        assert call["cds_coordinates_out"] is not None

    # Both routes' CDS coordinates were merged with a single header line.
    lines = cds_out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "sample_id\tgene_id"
    assert sorted(lines[1:]) == ["a\tg_one_1", "b\tg_two_1"]

    # --cds-coordinates-out + -j 2 must be rejected cleanly in --guess mode.
    bad_res = CliRunner().invoke(
        main,
        [
            "typing",
            "cgmlst",
            "--guess",
            "--cache-dir",
            str(cache_dir),
            "--cds-coordinates-out",
            str(tmp_path / "bad_cds.tsv"),
            "-j",
            "2",
            str(a),
        ],
    )
    assert bad_res.exit_code == 1
    assert "--cds-coordinates-out does not support" in bad_res.output


def test_guess_skips_empty_minscore_routes_and_avoids_empty_output_file(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    a, b, cache_dir = _setup_two_species_guess_env(monkeypatch, tmp_path)

    def fake_run_typing(**kwargs: Any) -> list[STResult]:
        scheme = kwargs["scheme_name"]
        if scheme == "one_1":
            return [_make_st_result("a.fna", "one_1", ["one_1_loc"], confidence=1.0)]
        return [
            _make_st_result(
                "b.fna", "two_1", ["two_1_loc"], confidence=0.0, call_type="missing"
            )
        ]

    monkeypatch.setattr(typing_cmd, "run_typing", fake_run_typing)

    # Partial minscore filter: only one_1 header+row emitted; two_1 emits NO header.
    out_partial = tmp_path / "partial.tsv"
    res_partial = CliRunner().invoke(
        main,
        [
            "typing",
            "mlst",
            "--guess",
            "--minscore",
            "50",
            "--cache-dir",
            str(cache_dir),
            "-o",
            str(out_partial),
            str(a),
            str(b),
        ],
    )
    assert res_partial.exit_code == 0, res_partial.output
    tsv_text = out_partial.read_text(encoding="utf-8")
    assert tsv_text.count("FILE\tSCHEME\tST") == 1
    assert "one_1_loc" in tsv_text
    assert "two_1_loc" not in tsv_text

    # Total minscore filter (typed == 0): no file written, no "Results written to".
    out_empty = tmp_path / "empty.tsv"
    res_empty = CliRunner().invoke(
        main,
        [
            "typing",
            "mlst",
            "--guess",
            "--minscore",
            "101",
            "--cache-dir",
            str(cache_dir),
            "-o",
            str(out_empty),
            str(a),
            str(b),
        ],
    )
    assert res_empty.exit_code == 1
    assert not out_empty.exists()
    assert "Results written to" not in res_empty.output


def test_guess_single_route_error_preserves_other_routes(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    a, b, cache_dir = _setup_two_species_guess_env(monkeypatch, tmp_path)

    def fake_run_typing(**kwargs: Any) -> list[STResult]:
        scheme = kwargs["scheme_name"]
        if scheme == "one_1":
            raise RuntimeError("aligner crashed on one_1")
        return [_make_st_result("b.fna", "two_1", ["two_1_loc"])]

    monkeypatch.setattr(typing_cmd, "run_typing", fake_run_typing)

    out_tsv = tmp_path / "recovered.tsv"
    result = CliRunner().invoke(
        main,
        [
            "typing",
            "mlst",
            "--guess",
            "--cache-dir",
            str(cache_dir),
            "-o",
            str(out_tsv),
            str(a),
            str(b),
        ],
    )

    assert result.exit_code == 0, result.output
    assert "skip:" in result.output
    assert "a.fna" in result.output
    tsv = out_tsv.read_text(encoding="utf-8")
    assert "two_1" in tsv
    assert "one_1" not in tsv


def test_corrupt_fingerprints_handled_cleanly_in_guess_and_autodetect(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s.fna", _ORG_A_SEQ)
    cache_dir = tmp_path / "cache"
    cache_dir.mkdir()
    (cache_dir / "species_fingerprints.json.gz").write_bytes(b"not valid zlib data")
    monkeypatch.setattr(species_id, "bundled_fingerprints_path", lambda: None)

    res_guess = CliRunner().invoke(
        main,
        ["typing", "mlst", "--guess", "--cache-dir", str(cache_dir), str(sample)],
    )
    assert res_guess.exit_code == 1
    assert "corrupt or unreadable" in res_guess.output

    res_auto = CliRunner().invoke(
        main,
        ["typing", "mlst", "--cache-dir", str(cache_dir), str(sample)],
    )
    assert res_auto.exit_code == 2
    assert "corrupt or unreadable" in res_auto.output


@pytest.mark.parametrize("subcmd", ["mlst", "cgmlst"])
@pytest.mark.parametrize("bad_threads", ["0", "-4"])
def test_threads_rejects_non_positive_values(
    tmp_path: Path, subcmd: str, bad_threads: str
) -> None:
    sample = _write_fasta(tmp_path / "s.fna")
    result = CliRunner().invoke(
        main,
        ["typing", subcmd, "-s", "saureus_1", "-t", bad_threads, str(sample)],
    )
    assert result.exit_code == 2
    assert "must be >= 1" in result.output


def test_organism_rejects_empty_and_respects_compute_type(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s.fna")
    captured: dict[str, Any] = {}

    monkeypatch.setattr(
        "gmlst.commands.typing._run_mlst_like_typing",
        lambda **kwargs: captured.update(kwargs),
    )
    monkeypatch.setattr(
        DatabaseCache,
        "load_catalog",
        lambda self, provider: (
            [
                {
                    "scheme_name": "lineage_mlst_1",
                    "organism": "Lineageus testus",
                    "scheme_type": "other",
                    "compute_type": "mlst",
                    "n_loci": 7,
                    "provider": "pubmlst",
                }
            ]
            if provider == "pubmlst"
            else []
        ),
    )

    for empty_arg in ("", "   "):
        res_empty = CliRunner().invoke(
            main, ["typing", "mlst", "-n", empty_arg, str(sample)]
        )
        assert res_empty.exit_code == 2
        assert "non-empty" in res_empty.output

    res_mlst = CliRunner().invoke(
        main, ["typing", "mlst", "-n", "lineageus", str(sample)]
    )
    assert res_mlst.exit_code == 0, res_mlst.output
    assert captured["scheme"] == "lineage_mlst_1"

    res_cgmlst = CliRunner().invoke(
        main, ["typing", "cgmlst", "-n", "lineageus", str(sample)]
    )
    assert res_cgmlst.exit_code == 2


def test_guess_json_and_pretty_formats_with_output_file(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    a, b, cache_dir = _setup_two_species_guess_env(monkeypatch, tmp_path)

    def fake_run_typing(**kwargs: Any) -> list[STResult]:
        scheme = kwargs["scheme_name"]
        return [
            _make_st_result(Path(p).name, scheme, [f"{scheme}_loc"])
            for p in kwargs["sample_paths"]
        ]

    monkeypatch.setattr(typing_cmd, "run_typing", fake_run_typing)

    json_out = tmp_path / "guess.json"
    res_json = CliRunner().invoke(
        main,
        [
            "typing",
            "mlst",
            "--guess",
            "--format",
            "json",
            "--cache-dir",
            str(cache_dir),
            "-o",
            str(json_out),
            str(a),
            str(b),
        ],
    )
    assert res_json.exit_code == 0, res_json.output
    payload = json.loads(json_out.read_text(encoding="utf-8"))
    assert len(payload["data"]) == 2
    assert sorted(item["scheme"] for item in payload["data"]) == ["one_1", "two_1"]

    pretty_out = tmp_path / "guess.txt"
    res_pretty = CliRunner().invoke(
        main,
        [
            "typing",
            "mlst",
            "--guess",
            "--format",
            "pretty",
            "--cache-dir",
            str(cache_dir),
            "-o",
            str(pretty_out),
            str(a),
            str(b),
        ],
    )
    assert res_pretty.exit_code == 0, res_pretty.output
    pretty_lines = pretty_out.read_text(encoding="utf-8").splitlines()
    assert pretty_lines == ["a.fna: ST=1", "b.fna: ST=1"]


def test_blocked_scheme_does_not_trigger_provider_fallback(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s.fna")
    detect_calls = 0

    class BlockedCache:
        def __init__(self, _root: Path | None) -> None:
            pass

        def detect_provider(self, _name: str, prefer_type: str | None = None) -> str:
            nonlocal detect_calls
            detect_calls += 1
            return "pubmlst"

        def load_catalog(self, _provider: str) -> list[dict[str, Any]]:
            return [{"scheme_name": "salmonella_1", "scheme_type": "cgmlst"}]

        def ensure_scheme(self, name: str, provider: str = "pubmlst", **_kw: Any):
            raise ValueError(f"Scheme '{name}' is blocked for provider '{provider}'.")

    monkeypatch.setattr(typing_cmd, "DatabaseCache", BlockedCache)

    with pytest.raises(SystemExit) as exc:
        typing_cmd._run_mlst_like_typing(
            mode="cgmlst",
            samples=(sample,),
            scheme="salmonella_1",
            backend="minimap2",
            min_id=95.0,
            min_cov=0.95,
            min_depth=10.0,
            fmt="tsv",
            output=None,
            cache_dir=None,
            force_reindex=False,
            no_header=False,
            threads=1,
            count_same_copy=False,
            provider=None,
        )
    assert exc.value.code == 1
    # Only initial provider detection ran; fallback re-detection must NOT run.
    assert detect_calls == 1


def test_stream_file_closed_if_header_write_fails(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = _write_fasta(tmp_path / "s.fna")
    out_file = tmp_path / "out.tsv"
    closed = {"flag": False}

    class DummyStream:
        def close(self) -> None:
            closed["flag"] = True

    class DummyCache:
        def __init__(self, _root: Path | None) -> None:
            pass

        def detect_provider(self, _name: str, prefer_type: str | None = None) -> str:
            return "pubmlst"

        def load_catalog(self, _provider: str) -> list[dict[str, Any]]:
            return [{"scheme_name": "saureus_1", "scheme_type": "mlst"}]

        def ensure_scheme(self, _name: str, **_kwargs: Any) -> Scheme:
            return Scheme(name="saureus_1", loci=["arcC"], allele_files={})

    monkeypatch.setattr(typing_cmd, "DatabaseCache", DummyCache)
    monkeypatch.setattr(typing_cmd, "open_stream_output", lambda **_kw: DummyStream())

    def boom_header(**_kw: Any) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(typing_cmd, "stream_header_if_needed", boom_header)

    with pytest.raises(OSError, match="disk full"):
        typing_cmd._run_mlst_like_typing(
            mode="mlst",
            samples=(sample,),
            scheme="saureus_1",
            backend="minimap2",
            min_id=95.0,
            min_cov=0.95,
            min_depth=10.0,
            fmt="tsv",
            output=out_file,
            cache_dir=None,
            force_reindex=False,
            no_header=False,
            threads=1,
            count_same_copy=False,
            provider=None,
        )
    assert closed["flag"] is True
