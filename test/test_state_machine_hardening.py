"""Regression tests for explicit state machine hardening across subsystems."""

from __future__ import annotations

import json
import subprocess
import zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
import requests

from gmlst.commands.typing_runner import execute_typing_run
from gmlst.commands.typing_runtime import normalize_cgmlst_fastq_runtime
from gmlst.database.cache import DatabaseCache
from gmlst.database.download import _RedirectValidatingSession
from gmlst.database.providers.cgmlst import (
    CgmlstProvider,
    _extract_missing_fasta_entries,
)
from gmlst.database.providers.enterobase import EnterobaseProvider
from gmlst.database.url_guard import UrlGuardError, assert_public_url
from gmlst.novel.reader import NovelDataReader
from gmlst.novel.service import merge_custom_scheme_update_metadata
from gmlst.novel.writer import NovelProfileWriter
from gmlst.readers.sample import SampleInput
from gmlst.schemefree.assembly_engine import MegahitAssembler
from gmlst.schemefree.cluster_engine import MMseqsClusterEngine
from gmlst.schemefree.hasher import StrictHashStrategy
from gmlst.visual.mst_shared import _restore_duplicate_leaves


def test_strict_hash_strategy_handles_repeated_long_sequences() -> None:
    """Sequences >100 bp must not trigger false SHA-256 collisions on repeat."""
    strategy = StrictHashStrategy()
    long_seq = "ATGC" * 60  # 240 bp

    first = strategy.get_allele_id(long_seq, "locus_1")
    second = strategy.get_allele_id(long_seq, "locus_1")
    third = strategy.get_allele_id(long_seq, "locus_1")

    assert first == second == third == "locus_1_1"


def test_megahit_assembler_honors_disable_fallback_on_timeout(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fq = tmp_path / "reads.fq"
    fq.write_text("@r1\n" + ("A" * 100) + "\n+\n" + ("I" * 100) + "\n")

    monkeypatch.setattr("shutil.which", lambda _name: "/usr/bin/megahit")

    def _timeout(*_args, **_kwargs):
        raise subprocess.TimeoutExpired(cmd=["megahit"], timeout=1.0)

    monkeypatch.setattr("subprocess.run", _timeout)

    assembler = MegahitAssembler(enable_fallback=False, retries=1, timeout_sec=1.0)
    with pytest.raises(subprocess.TimeoutExpired):
        assembler.assemble(fq, "s1", tmp_path / "out")


def test_mmseqs_cluster_engine_honors_disable_fallback_when_tsv_missing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.core.gene_predictor import PredictedGene

    monkeypatch.setattr("shutil.which", lambda _name: "/usr/bin/mmseqs")
    monkeypatch.setattr(
        "subprocess.run",
        lambda *_a, **_k: subprocess.CompletedProcess(args=["mmseqs"], returncode=0),
    )

    engine = MMseqsClusterEngine(enable_fallback=False)
    genes = [PredictedGene(sample_id="s1", gene_id="g1", sequence="ATGC" * 40)]
    with pytest.raises(RuntimeError, match="cluster TSV"):
        engine.cluster_genes(genes)


def test_novel_profile_writer_clears_buffer_after_write(tmp_path: Path) -> None:
    writer = NovelProfileWriter(tmp_path, ["abc", "def"])
    assert writer.add_profile("s1", {"abc": "1", "def": "n1"}) == "N1"
    first_path = writer.write()
    assert first_path is not None
    # Second write without new entries must be a no-op (no duplicate rows).
    assert writer.write() is None
    lines = first_path.read_text().strip().splitlines()
    assert len(lines) == 2


def test_novel_reader_handles_underscore_locus_names(tmp_path: Path) -> None:
    fasta = tmp_path / "gene_alpha_novel.fasta"
    fasta.write_text(">gene_alpha_n3 sample=s1 s2\nATGCATGC\n")
    reader = NovelDataReader(tmp_path)
    alleles, _ = reader.read_all()
    assert "gene_alpha" in alleles
    assert alleles["gene_alpha"][0].allele_id == "n3"


def test_merge_custom_scheme_update_metadata_does_not_mutate_nested_lists() -> None:
    original_ids = ["n1"]
    meta = {
        "novel_profiles": ["N1"],
        "novel_alleles": {"dnaN": original_ids},
        "last_allele_number": {"dnaN": 1},
    }
    updated = merge_custom_scheme_update_metadata(
        meta,
        last_allele_numbers={"dnaN": 2},
        current_st_num=2,
        novel_alleles={"dnaN": [SimpleNamespace(allele_id="n2")]},
        updated_at="2026-01-02T00:00:00Z",
    )
    assert original_ids == ["n1"]
    assert updated["novel_alleles"]["dnaN"] == ["n1", "n2"]


def test_parallel_runner_does_not_stall_on_empty_worker_batch(tmp_path: Path) -> None:
    s1 = tmp_path / "s1.fna"
    s2 = tmp_path / "s2.fna"
    s3 = tmp_path / "s3.fna"
    for p in (s1, s2, s3):
        p.write_text(">c\nATGC\n")

    def _fake_run(**kwargs):
        entry = kwargs["sample_paths"][0]
        if entry == s1:
            return []  # Empty batch must NOT stall flushing s2 and s3
        return [SimpleNamespace(sample_id=entry.stem)]

    flushed: list[str] = []
    results = execute_typing_run(
        prepared_samples=[s1, s2, s3],
        scheme_name="demo",
        backend="blastn",
        provider="pubmlst",
        scheme_type="mlst",
        cgmlst_mode="fast",
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=5.0,
        min_join_overlap=10,
        count_same_copy=False,
        prefilter_enabled=False,
        prefilter_k=17,
        prefilter_top_n=25,
        prefilter_min_loci_fraction=0.5,
        cds_coordinates_out=None,
        call_policy="default",
        chew_cds_gate=True,
        force_reindex=False,
        threads=1,
        max_workers=2,
        quiet=True,
        on_result=lambda r: flushed.append(r.sample_id),
        run_typing_fn=_fake_run,
    )
    assert flushed == ["s2", "s3"]
    assert [r.sample_id for r in results] == ["s2", "s3"]


def test_normalize_cgmlst_fastq_rejects_chew_exact() -> None:
    err_console = MagicMock()
    sample = SampleInput(
        path=Path("reads.fastq.gz"),
        mate_path=None,
        sample_id="reads",
        input_type="fastq",
    )
    with pytest.raises(SystemExit) as exc_info:
        normalize_cgmlst_fastq_runtime(
            mode="cgmlst",
            prepared_samples=[sample],
            normalized_policy="chew-exact",
            backend="kma",
            cgmlst_mode="fast",
            max_workers=1,
            threads=1,
            contains_fastq_samples_fn=lambda _s: True,
            fastq_kma_auto_threads_fn=lambda: 4,
            err_console=err_console,
        )
    assert exc_info.value.code == 1


def test_cgmlst_extract_overwrites_existing_loci_on_update(tmp_path: Path) -> None:
    dest_dir = tmp_path / "scheme"
    dest_dir.mkdir()
    locus_file = dest_dir / "L1.fasta"
    locus_file.write_text(">L1_1\nAAAA\n")

    zip_path = tmp_path / "updated.zip"
    with zipfile.ZipFile(zip_path, "w") as zf:
        zf.writestr("L1.fasta", ">L1_1\nAAAA\n>L1_2\nCCCC\n")

    # Default resume mode skips existing files
    _extract_missing_fasta_entries(zip_path, dest_dir, overwrite=False)
    assert ">L1_2" not in locus_file.read_text()

    # Update mode overwrites modified loci atomically
    _extract_missing_fasta_entries(zip_path, dest_dir, overwrite=True)
    assert ">L1_2" in locus_file.read_text()


def test_enterobase_update_passes_overwrite_to_download_profiles(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = EnterobaseProvider()
    dest_dir = tmp_path / "ecoli"
    dest_dir.mkdir()
    (dest_dir / "adk.tfa").write_text(">adk_1\nATGC\n")
    (dest_dir / "ecoli.txt").write_text("ST\tadk\n1\t1\n")
    (dest_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "ecoli",
                "directory": "Escherichia.Achtman7GeneMLST",
                "loci": ["adk"],
                "profiles_remote": {"etag": '"old"'},
                "locus_remote": {"adk": {"etag": '"same"'}},
            }
        )
    )

    monkeypatch.setattr(provider, "_get_loci", lambda _d: ["adk"])
    monkeypatch.setattr(
        "gmlst.database.providers.enterobase._head_remote_file",
        lambda _url: {"etag": '"new"'},
    )
    monkeypatch.setattr(
        provider,
        "_fetch_locus_headers",
        lambda _d, _loci: {"adk": {"etag": '"same"'}},
    )

    captured: dict[str, object] = {}

    def _fake_dl_profiles(*_args, **kwargs):
        captured["overwrite"] = kwargs.get("overwrite")

    monkeypatch.setattr(provider, "_download_profiles", _fake_dl_profiles)
    changed = provider.update_scheme("ecoli", dest_dir)
    assert changed is True
    assert captured["overwrite"] is True


def test_redirect_validating_session_strips_auth_on_cross_host_redirect(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("gmlst.database.download.assert_public_url", lambda _url: None)
    session = _RedirectValidatingSession()

    orig_req = requests.Request(
        "GET", "https://origin.example/secret", headers={"Authorization": "Bearer tok"}
    ).prepare()
    resp = requests.Response()
    resp.request = orig_req
    resp.url = "https://origin.example/secret"

    redirected_req = requests.Request(
        "GET", "https://evil.example/steal", headers={"Authorization": "Bearer tok"}
    ).prepare()
    session.rebuild_auth(redirected_req, resp)
    assert "Authorization" not in redirected_req.headers


def test_url_guard_rejects_file_scheme_even_when_allow_private_enabled(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr("gmlst.database.url_guard._ALLOW_PRIVATE", True)
    with pytest.raises(UrlGuardError, match="non-http"):
        assert_public_url("file:///etc/passwd")


def test_restore_duplicate_leaves_rejects_unknown_method() -> None:
    with pytest.raises(ValueError, match="Unsupported MST method"):
        _restore_duplicate_leaves([], [], include_missing=False, method="bogus")


def test_cache_load_scheme_skips_internal_underscore_fastas(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("demo", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "adk.tfa").write_text(">adk_1\nATGC\n")
    (scheme_dir / "_all_alleles.fasta").write_text(">adk_1\nATGC\n")
    (scheme_dir / ".meta.json").write_text(
        json.dumps({"scheme": "demo", "loci": ["adk"]})
    )

    scheme = cache.load_scheme("demo", provider="pubmlst")
    assert scheme.loci == ["adk"]
    assert "_all_alleles" not in scheme.allele_files


def test_cgmlst_provider_update_calls_download_with_overwrite_true(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = CgmlstProvider()
    dest_dir = tmp_path / "cg"
    dest_dir.mkdir()
    (dest_dir / "L1.fasta").write_text(">L1_1\nATGC\n")
    (dest_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "abaumannii",
                "schema_id": "3956907",
                "remote": {
                    "version": "1.0",
                    "last_change": "2025-01-01",
                    "locus_count": "1",
                },
            }
        )
    )
    monkeypatch.setattr(
        "gmlst.database.providers.cgmlst._fetch_schema_status",
        lambda _sid: {
            "version": "2.0",
            "last_change": "2026-01-01",
            "locus_count": "1",
        },
    )
    captured: dict[str, object] = {}

    def _fake_download(*_args, **kwargs):
        captured["overwrite"] = kwargs.get("overwrite")

    monkeypatch.setattr(provider, "download_scheme", _fake_download)
    assert provider.update_scheme("abaumannii", dest_dir) is True
    assert captured["overwrite"] is True


def test_b1_classify_match_and_lookup_st_non_exact() -> None:
    from gmlst.aligners.base import AlleleMatch, CallType, classify_match
    from gmlst.calling.allele import call_best_allele
    from gmlst.calling.st_lookup import lookup_st

    match = AlleleMatch(locus="adk", allele_id="7", identity=97.0, coverage=0.85)
    assert classify_match(match, min_identity=95.0, min_coverage=0.80) == (
        CallType.CLOSEST
    )
    call = call_best_allele([match], min_identity=95.0, min_coverage=0.80)
    assert call.call_type == CallType.CLOSEST

    class _FakeScheme:
        name = "demo"

        @staticmethod
        def lookup_st(_alleles: dict[str, str]) -> int:
            return 99

    result = lookup_st("s1", _FakeScheme(), {"adk": call})  # type: ignore[arg-type]  # minimal scheme stub for lookup_st unit test
    assert result.st is None


def test_b2_chew_codes_and_memo_registration(tmp_path: Path) -> None:
    from gmlst.calling.chew_codes import ChewCategory, is_chew_token
    from gmlst.calling.chew_policy import _CHEW_METADATA_CACHE, _load_chew_metadata
    from gmlst.scheme_load_cache import clear_scheme_load_memos

    assert is_chew_token(ChewCategory.INF)
    assert is_chew_token("INF-42")
    assert is_chew_token(ChewCategory.PAMA)

    fasta = tmp_path / "L1.tfa"
    fasta.write_text(">L1_1\nATGCATGC\n")
    _load_chew_metadata({"L1": fasta})
    assert len(_CHEW_METADATA_CACHE) >= 1
    clear_scheme_load_memos()
    assert len(_CHEW_METADATA_CACHE) == 0


def test_b5_ensure_scheme_force_restores_backup_on_download_failure(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    scheme_dir = cache.scheme_dir("demo", "pubmlst")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "adk.tfa").write_text(">adk_1\nATGC\n")
    (scheme_dir / ".meta.json").write_text(
        json.dumps({"scheme": "demo", "loci": ["adk"]})
    )

    def _boom(*_args, **_kwargs) -> None:
        raise RuntimeError("network down")

    monkeypatch.setattr(cache, "_download", _boom)
    with pytest.raises(RuntimeError, match="network down"):
        cache.ensure_scheme("demo", provider="pubmlst", force=True)

    # Original cached scheme must survive the failed forced re-download intact.
    assert (scheme_dir / "adk.tfa").read_text() == ">adk_1\nATGC\n"
    assert (scheme_dir / ".meta.json").exists()


def test_b5_detect_provider_matches_wgmlst_under_cgmlst_mode(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    cache.save_catalog(
        "pubmlst",
        [
            {
                "scheme_name": "demo_wg",
                "display_name": "Demo wgMLST",
                "organism": "Demo",
                "scheme_type": "wgmlst",
                "compute_type": "wgmlst",
                "n_loci": 2000,
                "provider": "pubmlst",
            }
        ],
    )
    saved_name = cache.load_catalog("pubmlst")[0]["scheme_name"]
    assert cache.detect_provider(saved_name, prefer_type="cgmlst") == "pubmlst"


def test_b6_enterobase_per_call_token_does_not_mutate_singleton(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    provider = EnterobaseProvider(token=None)
    seen_headers: list[dict[str, str] | None] = []

    def _fake_fetch(_method, _url, *, timeout=30, headers=None):
        seen_headers.append(headers)
        return SimpleNamespace(text='href="adk.fasta.gz"', headers={})

    monkeypatch.setattr(
        "gmlst.database.providers.enterobase.fetch_with_retry", _fake_fetch
    )
    loci = provider._get_loci("Escherichia.Achtman7GeneMLST", token="secret-tok")
    assert loci == ["adk"]
    assert seen_headers == [{"Authorization": "Basic secret-tok"}]
    # Singleton state must remain untouched!
    assert provider._token is None


def test_b6_bigsdb_two_phase_update_prevents_torn_write(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gmlst.database.providers.bigsdb import BigSdbProvider

    provider = BigSdbProvider(
        name="pubmlst", label="PubMLST", base_url="https://rest.pubmlst.org/db"
    )
    dest_dir = tmp_path / "demo"
    dest_dir.mkdir()
    (dest_dir / "L1.tfa").write_text(">L1_1\nAAAA\n")
    (dest_dir / "L2.tfa").write_text(">L2_1\nCCCC\n")
    (dest_dir / "demo.txt").write_text("ST\tL1\tL2\n1\t1\t1\n")
    (dest_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": "demo",
                "loci": ["L1", "L2"],
                "locus_meta": {
                    "L1": {"records": 1, "last_updated": "2025-01-01"},
                    "L2": {"records": 1, "last_updated": "2025-01-01"},
                },
                "profile_meta": {"records": 1, "last_updated": "2025-01-01"},
            }
        )
    )

    monkeypatch.setattr(
        provider,
        "_fetch_scheme_detail",
        lambda *_a, **_k: (
            "https://rest.pubmlst.org/db/pubmlst_demo_seqdef",
            "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/schemes/1",
            {
                "loci": [
                    "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/loci/L1",
                    "https://rest.pubmlst.org/db/pubmlst_demo_seqdef/loci/L2",
                ],
                "records": 1,
                "last_updated": "2025-01-01",
            },
        ),
    )
    monkeypatch.setattr(
        "gmlst.database.providers.bigsdb._get_json",
        lambda *_a, **_k: {"records": 2, "last_updated": "2026-01-01"},
    )

    def _fake_dl(pairs, **_kwargs):
        for _url, tmp_path_file in pairs:
            if tmp_path_file.name == "L1.tfa.tmp":
                tmp_path_file.write_text(">L1_1\nAAAA\n>L1_2\nGGGG\n")
            else:
                # Truncated L2 (only 1 allele instead of expected 2)
                tmp_path_file.write_text(">L2_1\nCCCC\n")

    monkeypatch.setattr(
        "gmlst.database.providers.bigsdb.download_required_files", _fake_dl
    )

    with pytest.raises(RuntimeError, match="Incomplete locus download for L2"):
        provider.update_scheme("demo", dest_dir)

    # Two-phase commit: L1 must NOT have been overwritten before L2 passed!
    assert (dest_dir / "L1.tfa").read_text() == ">L1_1\nAAAA\n"
    assert not (dest_dir / "L1.tfa.tmp").exists()
    assert not (dest_dir / "L2.tfa.tmp").exists()
