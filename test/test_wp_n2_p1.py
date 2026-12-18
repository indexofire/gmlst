"""Regression tests for WP-N2 (P1.6: Scheme, Config, Utils CLI & Readers/IO)."""

from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
from click.testing import CliRunner

from gmlst import config_registry
from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import LocusCall
from gmlst.calling.st_lookup import STResult
from gmlst.cli import main
from gmlst.commands.scheme_common import _load_schemes, refresh_all_catalogs
from gmlst.commands.utils_benchmark import (
    _render_cgmlst_gate_tsv,
    render_report,
    run_benchmark,
    run_cgmlst_gate,
    to_tsv,
)
from gmlst.config_registry import (
    env_file_export_value,
    find_env_file,
    load_env_file_into_environ,
    read_env_file_exports,
)
from gmlst.database.cache import DatabaseCache
from gmlst.database.schema import Scheme
from gmlst.metadata_io import read_json_metadata, write_json_metadata
from gmlst.readers.fasta import FastaReader, FastaRecord
from gmlst.readers.fastq import FastqReader, FastqRecord
from gmlst.utils import open_text, run_cmd

_MINIMAL_GBK = """\
LOCUS       contig1                   12 bp    DNA     linear   BCT 01-JAN-2026
ORIGIN
        1 atgcatgcat gc
//
"""


def _write_catalog(cache: DatabaseCache, provider: str, schemes: list[dict]) -> Path:
    path = cache._catalog_path(provider)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "provider": provider,
        "scheme_type": "all",
        "updated_at": "2026-01-01T00:00:00Z",
        "count": len(schemes),
        "schemes": schemes,
    }
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


def _make_cached_scheme(
    cache: DatabaseCache,
    scheme: str,
    provider: str,
    *,
    scheme_type: str = "mlst",
    loci: list[str] | None = None,
    profile_text: str | None = None,
) -> Path:
    loci = loci or ["abc", "def"]
    scheme_dir = cache.scheme_dir(scheme, provider)
    scheme_dir.mkdir(parents=True, exist_ok=True)
    for locus in loci:
        (scheme_dir / f"{locus}.tfa").write_text(
            f">{locus}_1\nATGCATGC\n", encoding="utf-8"
        )
    if profile_text is None:
        header = "\t".join(["ST", *loci])
        row = "\t".join(["1", *("1" for _ in loci)])
        profile_text = f"{header}\n{row}\n"
    (scheme_dir / f"{scheme}.txt").write_text(profile_text, encoding="utf-8")
    (scheme_dir / ".meta.json").write_text(
        json.dumps(
            {
                "scheme": scheme,
                "provider": provider,
                "scheme_type": scheme_type,
                "loci": loci,
            }
        ),
        encoding="utf-8",
    )
    return scheme_dir


def _parse_trailing_json(output: str) -> dict:
    return json.loads(output[output.index("{") :])


# ---------------------------------------------------------------------------
# 1. Scheme commands: _load_schemes, update, list, download, refresh, export, show
# ---------------------------------------------------------------------------


def test_load_schemes_provider_all_includes_local_and_defaults_provider(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    _write_catalog(
        cache,
        "pubmlst",
        [
            {
                "scheme_name": "ecoli_1",
                "organism": "Escherichia coli",
                "scheme_type": "mlst",
                "n_loci": 7,
                # provider intentionally omitted
            }
        ],
    )
    _write_catalog(
        cache,
        "local",
        [
            {
                "scheme_name": "custom_1",
                "organism": "Custom E. coli",
                "scheme_type": "mlst",
                "n_loci": 7,
                "provider": "",  # empty provider should fall back to 'local'
            }
        ],
    )

    loaded = _load_schemes(cache, "all", "all")
    by_name = {item.scheme_name: item for item in loaded}
    assert "ecoli_1" in by_name
    assert "custom_1" in by_name
    assert by_name["ecoli_1"].provider == "pubmlst"
    assert by_name["custom_1"].provider == "local"

    runner = CliRunner()
    result = runner.invoke(
        main, ["scheme", "list", "--format", "json", "--cache-dir", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    payload = json.loads(result.stdout)
    names = {row["scheme_name"] for row in payload["data"]}
    assert {"ecoli_1", "custom_1"}.issubset(names)


def test_scheme_list_available_empty_emits_valid_json_and_tsv(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    monkeypatch.setattr(DatabaseCache, "load_catalog", lambda self, _p: [])

    runner = CliRunner()
    res_json = runner.invoke(
        main,
        [
            "scheme",
            "list",
            "--available",
            "-f",
            "json",
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert res_json.exit_code == 0
    assert json.loads(res_json.stdout) == {
        "schema_version": "gmlst-scheme-list-v1",
        "data": [],
    }

    res_tsv = runner.invoke(
        main,
        [
            "scheme",
            "list",
            "--available",
            "-f",
            "tsv",
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert res_tsv.exit_code == 0
    assert res_tsv.stdout.strip().startswith("downloaded\tscheme_name\t")

    res_table = runner.invoke(
        main,
        ["scheme", "list", "--available", "--cache-dir", str(cache.root)],
    )
    assert res_table.exit_code == 0
    assert "No downloaded schemes found." in res_table.output


def test_scheme_list_tracks_downloaded_by_provider_and_name(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    _make_cached_scheme(cache, "shared_1", "local")

    def _fake_catalog(self, provider: str):
        if provider in {"pubmlst", "local"}:
            return [
                {
                    "scheme_name": "shared_1",
                    "organism": "Demo sp.",
                    "scheme_type": "mlst",
                    "n_loci": 2,
                    "provider": provider,
                }
            ]
        return []

    monkeypatch.setattr(DatabaseCache, "load_catalog", _fake_catalog)

    runner = CliRunner()
    result = runner.invoke(
        main,
        ["scheme", "list", "-f", "json", "--cache-dir", str(tmp_path)],
    )
    assert result.exit_code == 0
    rows = json.loads(result.stdout)["data"]
    by_provider = {row["provider"]: row["downloaded"] for row in rows}
    assert by_provider == {"local": True, "pubmlst": False}


def test_scheme_download_cached_json_uses_canonical_scheme_op_v1_keys(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    _write_catalog(
        cache,
        "pubmlst",
        [
            {
                "scheme_name": "ecoli_1",
                "organism": "Escherichia coli",
                "scheme_type": "mlst",
                "n_loci": 2,
                "provider": "pubmlst",
            }
        ],
    )
    dest = _make_cached_scheme(cache, "ecoli_1", "pubmlst", loci=["abc", "def"])

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "scheme",
            "download",
            "ecoli_1",
            "--format",
            "json",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    payload = _parse_trailing_json(result.output)
    assert payload == {
        "schema_version": "gmlst-scheme-op-v1",
        "data": {
            "scheme": "ecoli_1",
            "provider": "pubmlst",
            "scheme_type": "mlst",
            "path": str(dest),
            "n_loci": 2,
            "cached": True,
        },
    }
    assert "loci_count" not in payload["data"]


def test_scheme_update_single_local_custom_emits_accurate_hint(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    _write_catalog(
        cache,
        "local",
        [
            {
                "scheme_name": "custom_1",
                "organism": "Custom",
                "scheme_type": "mlst",
                "n_loci": 2,
                "provider": "local",
            }
        ],
    )
    _make_cached_scheme(cache, "custom_1", "local")

    runner = CliRunner()
    result = runner.invoke(
        main,
        ["scheme", "update", "-s", "custom_1", "--cache-dir", str(tmp_path)],
    )
    assert result.exit_code == 1
    assert "update-custom custom_1" in result.output
    assert "network connectivity" not in result.output


def test_scheme_update_all_skips_local_custom_schemes(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    _make_cached_scheme(cache, "custom_1", "local")

    runner = CliRunner()
    # Case 1: Only local custom scheme cached -> exit 0 with empty JSON summary.
    res_only_local = runner.invoke(
        main,
        [
            "scheme",
            "update",
            "--all",
            "--yes",
            "--format",
            "json",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_only_local.exit_code == 0, res_only_local.output
    assert "Skipping 1 local custom scheme(s): custom_1" in res_only_local.output
    payload = _parse_trailing_json(res_only_local.output)
    assert payload == {
        "schema_version": "gmlst-scheme-op-v1",
        "data": {
            "total": 0,
            "updated": 0,
            "unchanged": 0,
            "failed": 0,
            "results": [],
        },
    }

    # Case 2: Mix of remote and local custom schemes -> updates only remote.
    _make_cached_scheme(cache, "ecoli_1", "pubmlst")
    updated_calls: list[tuple[str, str]] = []

    def _fake_update_scheme(self, name: str, **kwargs):
        updated_calls.append((name, str(kwargs.get("provider"))))
        return (object(), True)

    monkeypatch.setattr(DatabaseCache, "update_scheme", _fake_update_scheme)
    res_mixed = runner.invoke(
        main,
        [
            "scheme",
            "update",
            "--all",
            "--yes",
            "--format",
            "json",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_mixed.exit_code == 0, res_mixed.output
    assert updated_calls == [("ecoli_1", "pubmlst")]
    mixed_payload = _parse_trailing_json(res_mixed.output)
    assert mixed_payload["data"]["total"] == 1
    assert mixed_payload["data"]["updated"] == 1
    assert mixed_payload["data"]["failed"] == 0


def test_refresh_all_catalogs_survives_provider_runtime_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    seen: list[str] = []

    def _flaky(self, provider: str, scheme_type: str = "all", token: str | None = None):
        seen.append(provider)
        if provider == "pubmlst":
            raise RuntimeError("HTTP 503 service unavailable")
        return []

    monkeypatch.setattr(DatabaseCache, "update_catalog", _flaky)

    refresh_all_catalogs(cache)
    assert "pubmlst" in seen
    assert len(seen) >= 2


def test_scheme_update_force_survives_single_provider_runtime_error(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path)
    _write_catalog(
        cache,
        "pubmlst",
        [
            {
                "scheme_name": "ecoli_1",
                "organism": "Escherichia coli",
                "scheme_type": "mlst",
                "n_loci": 2,
                "provider": "pubmlst",
            }
        ],
    )
    _make_cached_scheme(cache, "ecoli_1", "pubmlst")

    def _flaky_catalog(
        self, provider: str, scheme_type: str = "all", token: str | None = None
    ):
        if provider == "enterobase":
            raise RuntimeError("enterobase unreachable")
        return []

    monkeypatch.setattr(DatabaseCache, "update_catalog", _flaky_catalog)
    monkeypatch.setattr(
        DatabaseCache, "update_scheme", lambda self, name, **_kw: (object(), False)
    )

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "scheme",
            "update",
            "-s",
            "ecoli_1",
            "--force",
            "--format",
            "json",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    payload = _parse_trailing_json(result.output)
    assert payload["data"] == {
        "scheme": "ecoli_1",
        "provider": "pubmlst",
        "changed": False,
    }


def test_scheme_export_original_and_grapetree_handles_short_rows(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    _make_cached_scheme(
        cache,
        "custom_1",
        "local",
        loci=["abc", "def"],
        profile_text="ST\tabc\tdef\n1\t10\t20\n2\t11\n\t12\t22\n",
    )

    runner = CliRunner()
    orig_out = tmp_path / "nested" / "original.tsv"
    res_orig = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "custom_1",
            "--format",
            "original",
            "-o",
            str(orig_out),
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_orig.exit_code == 0, res_orig.output
    assert orig_out.exists()

    gt_out = tmp_path / "nested2" / "grapetree.tsv"
    res_gt = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "custom_1",
            "--format",
            "grapetree",
            "-o",
            str(gt_out),
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_gt.exit_code == 0, res_gt.output
    lines = gt_out.read_text(encoding="utf-8").splitlines()
    assert lines == [
        "#Strain\tabc\tdef",
        "ST1\t10\t20",
        "ST2\t11\t-",
        "Unknown\t12\t22",
    ]


def test_scheme_export_clean_errors_on_invalid_id_corrupt_meta_and_oserror(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    runner = CliRunner()

    res_bad_id = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "../bad",
            "--format",
            "original",
            "-o",
            str(tmp_path / "out.tsv"),
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_bad_id.exit_code == 1
    assert "Error:" in res_bad_id.output
    assert "Traceback" not in res_bad_id.output

    scheme_dir = _make_cached_scheme(cache, "broken_1", "local")
    (scheme_dir / ".meta.json").write_text("{corrupt", encoding="utf-8")
    res_corrupt = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "broken_1",
            "--format",
            "original",
            "-o",
            str(tmp_path / "out.tsv"),
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_corrupt.exit_code == 1
    assert "Error:" in res_corrupt.output
    assert "Traceback" not in res_corrupt.output

    _make_cached_scheme(cache, "good_1", "local")
    out_dir = tmp_path / "is_a_directory"
    out_dir.mkdir()
    res_oserr = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "good_1",
            "--format",
            "grapetree",
            "-o",
            str(out_dir),
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_oserr.exit_code == 1
    assert "Error:" in res_oserr.output
    assert "Traceback" not in res_oserr.output


def test_scheme_show_handles_corrupt_meta_json_without_traceback(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    _write_catalog(
        cache,
        "pubmlst",
        [
            {
                "scheme_name": "ecoli_1",
                "organism": "Escherichia coli",
                "scheme_type": "mlst",
                "n_loci": 2,
                "provider": "pubmlst",
            }
        ],
    )
    scheme_dir = _make_cached_scheme(cache, "ecoli_1", "pubmlst")
    (scheme_dir / ".meta.json").write_text("{not-valid-json", encoding="utf-8")

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "scheme",
            "show",
            "ecoli_1",
            "--all",
            "-f",
            "json",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Traceback" not in result.output
    payload = json.loads(result.stdout)
    assert payload["data"]["scheme_name"] == "ecoli_1"
    assert payload["data"]["n_profiles"] is None


# ---------------------------------------------------------------------------
# 2. config_registry: resilient env.sh loading & POSIX comment/value parsing
# ---------------------------------------------------------------------------


def test_find_env_file_ignores_directory(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    as_dir = tmp_path / "env.sh"
    as_dir.mkdir()
    fallback = tmp_path / "fallback_env.sh"
    fallback.write_text("export GMLST_TMPDIR=/ok\n", encoding="utf-8")
    monkeypatch.setattr(config_registry, "ENV_FILE_CANDIDATES", [as_dir, fallback])

    assert find_env_file() == fallback


def test_config_registry_survives_non_utf8_and_unreadable_env_file(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    bad_utf8 = tmp_path / "bad_utf8.sh"
    bad_utf8.write_bytes(b"\xff\xfeexport GMLST_TMPDIR=/tmp\n")
    monkeypatch.setattr(config_registry, "ENV_FILE_CANDIDATES", [bad_utf8])

    assert read_env_file_exports() == {}
    assert load_env_file_into_environ() == {}

    def _deny_read(self: Path, *_args: object, **_kwargs: object) -> str:
        raise PermissionError("permission denied")

    monkeypatch.setattr(Path, "read_text", _deny_read)
    assert read_env_file_exports() == {}
    assert load_env_file_into_environ() == {}


def test_config_registry_parses_unquoted_hash_comments_and_single_read(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    env_file = tmp_path / "env.sh"
    env_file.write_text(
        "\n".join(
            [
                "# leading comment",
                "export GMLST_PUBMLST_API_KEY=abc#123 # don't break on apostrophe",
                "export GMLST_PASTEUR_API_KEY=#leading-hash # comment",
                'export GMLST_TMPDIR="/tmp/a # b" # trailing comment',
                "export GMLST_CACHE_DIR='/tmp/my'\\''cache' # single quote escape",
                "export ENTEROBASE_TOKEN=first_tok stray_arg",
                "export GMLST_DOWNLOAD_DELAY= # empty with comment",
                'export GMLST_CLUSTER_INDEX="unterminated',
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(config_registry, "ENV_FILE_CANDIDATES", [env_file])

    exports = read_env_file_exports()
    assert exports["GMLST_PUBMLST_API_KEY"] == "abc#123"
    assert exports["GMLST_PASTEUR_API_KEY"] == "#leading-hash"
    assert exports["GMLST_TMPDIR"] == "/tmp/a # b"
    assert exports["GMLST_CACHE_DIR"] == "/tmp/my'cache"
    assert exports["ENTEROBASE_TOKEN"] == "first_tok"
    assert exports["GMLST_DOWNLOAD_DELAY"] == ""
    assert "GMLST_CLUSTER_INDEX" not in exports
    assert env_file_export_value("GMLST_PUBMLST_API_KEY") == "abc#123"

    # Verify load_env_file_into_environ reads env.sh only once (not 41 times).
    read_calls = 0
    real_read_text = Path.read_text

    def _counting_read(self: Path, *args: object, **kwargs: object) -> str:
        nonlocal read_calls
        if self == env_file:
            read_calls += 1
        return real_read_text(self, *args, **kwargs)  # type: ignore[arg-type]  # forwarding Path.read_text signature

    monkeypatch.delenv("GMLST_PUBMLST_API_KEY", raising=False)
    monkeypatch.setattr(Path, "read_text", _counting_read)
    injected = load_env_file_into_environ()
    assert read_calls == 1
    assert injected["GMLST_PUBMLST_API_KEY"] == "abc#123"


# ---------------------------------------------------------------------------
# 3. utils_benchmark, utils_extract, commands/utils
# ---------------------------------------------------------------------------


def _mk_locus_call(
    locus: str,
    allele_id: str | None,
    call_type: str,
    *,
    multiple_hits: bool = False,
    allele_ids: list[str] | None = None,
) -> LocusCall:
    return LocusCall(
        locus=locus,
        allele_id=allele_id,
        call_type=call_type,
        confidence=1.0 if call_type == "exact" else 0.8,
        multiple_hits=multiple_hits,
        allele_ids=allele_ids
        if allele_ids is not None
        else ([allele_id] if allele_id else []),
    )


def test_run_benchmark_counts_exact_novel_failed_and_respects_scheme_type(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path / "cache")
    _write_catalog(
        cache,
        "enterobase",
        [
            {
                "scheme_name": "demo_cg",
                "organism": "Demo",
                "scheme_type": "cgmlst",
                "n_loci": 2,
                "provider": "enterobase",
            }
        ],
    )
    samples = [tmp_path / f"s{i}.fna" for i in range(5)]
    for s in samples:
        s.write_text(">c\nATGC\n", encoding="utf-8")

    ensure_calls: list[dict[str, object]] = []
    typing_calls: list[dict[str, object]] = []

    def _fake_ensure(self, name: str, **kwargs):
        ensure_calls.append({"name": name, **kwargs})
        return Scheme(name=name, loci=["l1", "l2"], allele_files={})

    attempt = {"count": 0}

    def _fake_run_typing(**kwargs):
        typing_calls.append(kwargs)
        attempt["count"] += 1
        if attempt["count"] == 1:
            raise RuntimeError("transient error on run 1")
        return [
            # Exact ST
            STResult(
                sample_id="s0",
                scheme="demo_cg",
                st=42,
                locus_calls={
                    "l1": _mk_locus_call("l1", "1", "exact"),
                    "l2": _mk_locus_call("l2", "2", "exact"),
                },
            ),
            # Novel ST (all exact, absent from ST table -> st=None)
            STResult(
                sample_id="s1",
                scheme="demo_cg",
                st=None,
                locus_calls={
                    "l1": _mk_locus_call("l1", "1", "exact"),
                    "l2": _mk_locus_call("l2", "9", "exact"),
                },
            ),
            # Novel allele (complete, unambiguous -> st=None)
            STResult(
                sample_id="s2",
                scheme="demo_cg",
                st=None,
                locus_calls={
                    "l1": _mk_locus_call("l1", "1", "novel"),
                    "l2": _mk_locus_call("l2", "2", "exact"),
                },
            ),
            # Incomplete (partial -> failed)
            STResult(
                sample_id="s3",
                scheme="demo_cg",
                st=None,
                locus_calls={
                    "l1": _mk_locus_call("l1", "1", "partial"),
                    "l2": _mk_locus_call("l2", "2", "exact"),
                },
            ),
            # Conflicting multicopy (-> failed)
            STResult(
                sample_id="s4",
                scheme="demo_cg",
                st=None,
                locus_calls={
                    "l1": _mk_locus_call(
                        "l1",
                        "1",
                        "exact",
                        multiple_hits=True,
                        allele_ids=["1", "3"],
                    ),
                    "l2": _mk_locus_call("l2", "2", "exact"),
                },
            ),
        ]

    monkeypatch.setattr(DatabaseCache, "ensure_scheme", _fake_ensure)
    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)

    result = run_benchmark(
        scheme_name="demo_cg",
        sample_paths=list(samples),
        backends=["minimap2"],
        repeat=2,
        cache_root=cache.root,
    )

    assert ensure_calls == [
        {"name": "demo_cg", "provider": "enterobase", "scheme_type": "cgmlst"}
    ]
    assert typing_calls[0]["provider"] == "enterobase"
    assert typing_calls[0]["scheme_type"] == "cgmlst"

    m = result.metrics["minimap2"]
    assert m.n_failed_runs == 1
    assert m.n_exact_sts == 1
    assert m.n_novel_sts == 2
    assert m.n_failed == 2
    assert m.success_rate == pytest.approx(0.6)

    report = render_report(result)
    assert "demo_cg" in report
    assert "minimap2" in report
    tsv = to_tsv(result)
    assert "n_novel_st" in tsv.splitlines()[0]
    assert "\t1\t2\t2\t1\t" in tsv


def test_run_cgmlst_gate_diffs_call_type_multiple_hits_and_detects_provider(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path / "cache")
    _write_catalog(
        cache,
        "cgmlst",
        [
            {
                "scheme_name": "vpara_cg",
                "organism": "Vibrio",
                "scheme_type": "cgmlst",
                "n_loci": 2,
                "provider": "cgmlst",
            }
        ],
    )
    sample = tmp_path / "s1.fna"
    sample.write_text(">c\nATGC\n", encoding="utf-8")

    seen_providers: list[str] = []
    runs = [
        [
            SimpleNamespace(
                sample_id="s1",
                st=None,
                locus_calls={
                    "l1": _mk_locus_call("l1", "1", "partial"),
                    "l2": _mk_locus_call(
                        "l2", "5", "exact", multiple_hits=True, allele_ids=["5", "6"]
                    ),
                },
            )
        ],
        [
            SimpleNamespace(
                sample_id="s1",
                st=None,
                locus_calls={
                    "l1": _mk_locus_call("l1", "1", "exact"),
                    "l2": _mk_locus_call(
                        "l2", "5", "exact", multiple_hits=False, allele_ids=["5"]
                    ),
                },
            )
        ],
    ]

    def _fake_run_typing(**kwargs):
        seen_providers.append(str(kwargs.get("provider")))
        return runs.pop(0)

    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)

    gate = run_cgmlst_gate(
        scheme_name="vpara_cg",
        sample_paths=[sample],
        backend="minimap2",
        cache_root=cache.root,
    )
    assert seen_providers == ["cgmlst", "cgmlst"]
    assert gate["mismatch_count"] == 1
    diffs = {d["locus"]: d for d in gate["mismatch_details"][0]["differing_loci"]}
    assert set(diffs) == {"l1", "l2"}
    assert "partial" in diffs["l1"]["on"] and "exact" in diffs["l1"]["off"]
    assert "multiple_hits" in diffs["l2"]["on"]
    assert "cgmlst-gate\tvpara_cg\tminimap2\t1\t1\ts1\t" in _render_cgmlst_gate_tsv(
        gate
    )

    # Duplicate sample_id raises ValueError instead of silently overwriting.
    dup = SimpleNamespace(sample_id="s1", st=None, locus_calls={})
    monkeypatch.setattr("gmlst.core.run_typing", lambda **_kw: [dup, dup])
    with pytest.raises(ValueError, match="Duplicate sample_id 's1'"):
        run_cgmlst_gate(
            scheme_name="vpara_cg",
            sample_paths=[sample],
            backend="minimap2",
            cache_root=cache.root,
        )


def test_utils_extract_autodetects_provider_scheme_type_and_handles_genbank(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path / "cache")
    _write_catalog(
        cache,
        "cgmlst",
        [
            {
                "scheme_name": "demo_cg",
                "organism": "Demo",
                "scheme_type": "cgmlst",
                "n_loci": 1,
                "provider": "cgmlst",
            }
        ],
    )
    gbk = tmp_path / "isolate.gbk"
    gbk.write_text(_MINIMAL_GBK, encoding="utf-8")

    dna_path = tmp_path / "dnaN.tfa"
    dna_path.write_text(">dnaN_1\nATGCATGCATGC\n", encoding="utf-8")
    scheme = Scheme(name="demo_cg", loci=["dnaN"], allele_files={"dnaN": dna_path})

    captured: dict[str, object] = {}

    def _fake_ensure(self, name: str, **kwargs):
        captured["ensure"] = {"name": name, **kwargs}
        return scheme

    def _fake_run_typing(**kwargs):
        captured["typing"] = {
            "provider": kwargs["provider"],
            "scheme_type": kwargs["scheme_type"],
            "sample_suffix": Path(kwargs["sample_paths"][0]).suffix,
            "sample_exists": Path(kwargs["sample_paths"][0]).exists(),
        }
        return [
            STResult(
                sample_id="isolate",
                scheme="demo_cg",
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
                    )
                },
            )
        ]

    monkeypatch.setattr(DatabaseCache, "ensure_scheme", _fake_ensure)
    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)

    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(gbk),
            "-s",
            "demo_cg",
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert result.exit_code == 0, result.output
    assert ">isolate|dnaN_1" in result.output
    assert captured["ensure"] == {
        "name": "demo_cg",
        "provider": "cgmlst",
        "scheme_type": "cgmlst",
    }
    assert captured["typing"] == {
        "provider": "cgmlst",
        "scheme_type": "cgmlst",
        "sample_suffix": ".fna",
        "sample_exists": True,
    }


def test_utils_extract_tsv_retyping_autodetects_local_provider_and_scheme_type(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache = DatabaseCache(tmp_path / "cache")
    _make_cached_scheme(cache, "custom_1", "local", scheme_type="cgmlst", loci=["dnaN"])

    tsv = tmp_path / "results.tsv"
    tsv.write_text("sample\tST\tdnaN\nsample_A\t-\t~1\n", encoding="utf-8")
    (tmp_path / "sample_A.fna").write_text(">c\nATGCATGC\n", encoding="utf-8")

    captured: dict[str, object] = {}

    def _fake_ensure(self, name: str, **kwargs):
        captured["ensure"] = {"name": name, **kwargs}
        return cache.load_scheme(name, provider=str(kwargs["provider"]))

    def _fake_run_typing(**kwargs):
        captured["typing"] = {
            "provider": kwargs["provider"],
            "scheme_type": kwargs["scheme_type"],
        }
        return [
            STResult(
                sample_id="sample_A",
                scheme="custom_1",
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
            )
        ]

    monkeypatch.setattr(DatabaseCache, "ensure_scheme", _fake_ensure)
    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)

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
            "custom_1",
            "--novel-allele",
            "--novel-profile",
            "--samples-dir",
            str(tmp_path),
            "--data-dir",
            str(out_dir),
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert result.exit_code == 0, result.output
    assert captured["ensure"] == {
        "name": "custom_1",
        "provider": "local",
        "scheme_type": "cgmlst",
    }
    assert captured["typing"] == {"provider": "local", "scheme_type": "cgmlst"}
    assert (out_dir / "dnaN_novel.fasta").exists()
    assert (out_dir / "profiles_novel.txt").exists()


def test_utils_extract_novel_profile_tsv_guards_short_and_extra_rows(
    tmp_path: Path,
) -> None:
    tsv = tmp_path / "results.tsv"
    tsv.write_text(
        "sample\tST\tdnaN\tgyrB\n"
        "s_short\t-\t5\n"
        "s_extra\t-\t5\t7\tignored_extra\n"
        "\t-\t5\t7\n",
        encoding="utf-8",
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
    assert result.exit_code == 0, result.output
    text = (out_dir / "profiles_novel.txt").read_text(encoding="utf-8")
    assert "None" not in text
    assert "s_short" not in text
    assert text == "ST\tsample\tdnaN\tgyrB\nN1\ts_extra\t5\t7\n"


def test_utils_cli_validation_and_clean_prepare_errors(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    runner = CliRunner()
    a_dir = tmp_path / "some_dir"
    a_dir.mkdir()
    sample = tmp_path / "s1.fna"
    sample.write_text(">c\nATGC\n", encoding="utf-8")

    # dir_okay=False rejections
    for args in (
        ["utils", "extract", "-i", str(a_dir), "-s", "ecoli_1"],
        ["utils", "concat", "-i", str(a_dir)],
        ["utils", "benchmark", "-s", "ecoli_1", str(a_dir)],
    ):
        res = runner.invoke(main, args)
        assert res.exit_code == 2

    # Invalid backend choice on utils extract
    res_bad_backend = runner.invoke(
        main,
        ["utils", "extract", "-i", str(sample), "-s", "ecoli_1", "-b", "bogus"],
    )
    assert res_bad_backend.exit_code == 2

    # Empty --backends "" rejected cleanly on utils benchmark
    res_empty_b = runner.invoke(
        main,
        ["utils", "benchmark", "-s", "ecoli_1", "-b", "", str(sample)],
    )
    assert res_empty_b.exit_code == 2
    assert "At least one backend" in res_empty_b.output

    # Duplicate sample_id ValueError from prepare_sample_inputs -> clean CLI error
    d1 = tmp_path / "d1"
    d2 = tmp_path / "d2"
    d1.mkdir()
    d2.mkdir()
    s1 = d1 / "dup.fna"
    s2 = d2 / "dup.fna"
    s1.write_text(">c\nATGC\n", encoding="utf-8")
    s2.write_text(">c\nATGC\n", encoding="utf-8")

    for extra_args in ([], ["--cgmlst-gate", "-b", "minimap2"]):
        res_dup = runner.invoke(
            main,
            ["utils", "benchmark", "-s", "ecoli_1", *extra_args, str(s1), str(s2)],
        )
        assert res_dup.exit_code == 1
        assert "Error:" in res_dup.output
        assert "Duplicate sample_id" in res_dup.output
        assert "Traceback" not in res_dup.output

    # GenBank sample converted cleanly before run_benchmark
    gbk = tmp_path / "strain.gbk"
    gbk.write_text(_MINIMAL_GBK, encoding="utf-8")
    seen_paths: list[Path] = []

    def _fake_bench(**kwargs):
        seen_paths.extend(kwargs["sample_paths"])
        from gmlst.commands.utils_benchmark import BackendMetrics, BenchmarkResult

        return BenchmarkResult(
            scheme="ecoli_1",
            samples=kwargs["sample_paths"],
            metrics={"kma": BackendMetrics(backend="kma", n_samples=1, n_exact_sts=1)},
        )

    monkeypatch.setattr("gmlst.commands.utils.run_benchmark", _fake_bench)
    res_gbk = runner.invoke(
        main,
        ["utils", "benchmark", "-s", "ecoli_1", "-b", "kma", str(gbk)],
    )
    assert res_gbk.exit_code == 0, res_gbk.output
    assert len(seen_paths) == 1
    assert seen_paths[0].suffix == ".fna"
    assert seen_paths[0].stem == "strain"


# ---------------------------------------------------------------------------
# 4. src/gmlst/utils.py & src/gmlst/metadata_io.py
# ---------------------------------------------------------------------------


def test_run_cmd_capture_false_handles_none_stderr() -> None:
    with pytest.raises(RuntimeError, match=r"Command failed \(exit 2\)"):
        run_cmd(
            [sys.executable, "-c", "import sys; sys.exit(2)"],
            capture=False,
            check=True,
        )

    res = run_cmd(
        [sys.executable, "-c", "import sys; sys.exit(3)"],
        capture=False,
        check=False,
    )
    assert res.returncode == 3

    with pytest.raises(RuntimeError, match="stderr_marker"):
        run_cmd(
            [
                sys.executable,
                "-c",
                "import sys; sys.stderr.write('stderr_marker\\n'); sys.exit(1)",
            ],
            capture=True,
            check=True,
        )


def test_open_text_utf8_and_invalid_byte_replacement(tmp_path: Path) -> None:
    plain = tmp_path / "utf8.txt"
    plain.write_text("café 中文\n", encoding="utf-8")
    with open_text(plain) as fh:
        assert fh.read() == "café 中文\n"

    gz = tmp_path / "utf8.txt.gz"
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write("résumé 日本語\n")
    with open_text(gz) as fh:
        assert fh.read() == "résumé 日本語\n"

    latin1 = tmp_path / "latin1.txt"
    latin1.write_bytes(b"M\xfcller\n")
    with open_text(latin1) as fh:
        assert fh.read() == "M\ufffdller\n"


def test_metadata_io_utf8_atomic_and_corrupt_non_utf8_fallback(tmp_path: Path) -> None:
    meta = tmp_path / "sub" / "meta.json"
    write_json_metadata(meta, {"author": "Müller", "note": "中文"})
    assert read_json_metadata(meta, default={}) == {
        "author": "Müller",
        "note": "中文",
    }
    # No stray temp files left behind after atomic replace.
    assert [p.name for p in meta.parent.iterdir()] == ["meta.json"]

    bad = tmp_path / "bad.json"
    bad.write_bytes(b"\xff\xfe{}")
    assert read_json_metadata(bad, default={"fallback": True}) == {"fallback": True}


# ---------------------------------------------------------------------------
# 5. FastqReader & FastaReader
# ---------------------------------------------------------------------------


def test_fastq_reader_handles_blank_lines_gzip_and_read_id(tmp_path: Path) -> None:
    content = "\n@read1 desc\nacgt\n+\nIIII\n\n@@read2/1\nGGCC\n+read2\nHHHH\n\n"
    fq = tmp_path / "reads.fastq"
    fq.write_text(content, encoding="utf-8")

    reader = FastqReader(fq)
    records = list(reader.records())
    assert len(records) == 2
    assert records[0].read_id == "read1"
    assert records[0].sequence == "ACGT"
    assert records[1].read_id == "@read2/1"
    assert records[1].length == 4
    assert reader.read_count() == 2
    assert reader.estimate_coverage(4) == pytest.approx(2.0)
    assert reader.estimate_coverage(0) == 0.0

    fq_gz = tmp_path / "reads.fastq.gz"
    with gzip.open(fq_gz, "wt", encoding="utf-8") as fh:
        fh.write(content)
    assert FastqReader(fq_gz).read_count() == 2


@pytest.mark.parametrize(
    ("content", "match"),
    [
        ("@r1\nACGT\n+\n", "Truncated FASTQ"),
        ("@r1\nACGT\n", "Truncated FASTQ"),
        ("@r1\nACGT\n+\nIII\n", "does not match quality length"),
        (">r1\nACGT\n+\nIIII\n", "expected header starting with '@'"),
        ("@   \nACGT\n+\nIIII\n", "empty read header"),
        ("@r1\nACGT\n-\nIIII\n", "expected '\\+' separator"),
        ("@r1\n\n+\n\n", "empty sequence"),
    ],
)
def test_fastq_reader_rejects_truncated_and_malformed_records(
    tmp_path: Path, content: str, match: str
) -> None:
    fq = tmp_path / "bad.fastq"
    fq.write_text(content, encoding="utf-8")
    with pytest.raises(ValueError, match=match):
        list(FastqReader(fq).records())


def test_fastq_record_read_id_rejects_empty_header() -> None:
    with pytest.raises(ValueError, match="empty"):
        _ = FastqRecord("@", "ACGT", "IIII").read_id
    with pytest.raises(ValueError, match="empty"):
        _ = FastqRecord("", "ACGT", "IIII").read_id


def test_fasta_reader_valid_and_rejects_empty_headers(tmp_path: Path) -> None:
    fa = tmp_path / "seqs.fasta"
    fa.write_text(">c1 desc\nacgt\nTGCA\n\n>c2\ngg\n", encoding="utf-8")
    reader = FastaReader(fa)
    assert reader.to_dict() == {"c1": "ACGTTGCA", "c2": "GG"}
    assert reader.total_length() == 10

    fa_gz = tmp_path / "seqs.fasta.gz"
    with gzip.open(fa_gz, "wt", encoding="utf-8") as fh:
        fh.write(">c1\nacgt\n")
    assert FastaReader(fa_gz).to_dict() == {"c1": "ACGT"}

    empty_header = tmp_path / "empty_header.fasta"
    empty_header.write_text(">   \nACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="empty record header"):
        list(FastaReader(empty_header).records())

    with pytest.raises(ValueError, match="empty header"):
        _ = FastaRecord("", "ACGT").seq_id
    with pytest.raises(ValueError, match="empty header"):
        _ = FastaRecord("   ", "ACGT").seq_id

    runner = CliRunner()
    res = runner.invoke(main, ["utils", "concat", "-i", str(empty_header)])
    assert res.exit_code == 2
    assert "Invalid FASTA input" in res.output
