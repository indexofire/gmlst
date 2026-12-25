"""Behavioral coverage tests for CLI rendering, scheme ops, --guess, visual export,
and benchmark utilities."""

from __future__ import annotations

import json
import resource
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import click
import pytest
from click.testing import CliRunner
from rich.console import Console

from gmlst.calling.allele import LocusCall
from gmlst.calling.st_lookup import STResult
from gmlst.cli import main
from gmlst.commands import (
    scheme as scheme_cmd,
)
from gmlst.commands import (
    scheme_common,
    typing_guess_run,
    utils_benchmark,
)
from gmlst.commands.scheme_render import (
    _build_scheme_list_table,
    _render_scheme_list_text,
    _render_scheme_show_text,
    render_locus_stats_table,
    render_scheme_show_table,
)
from gmlst.commands.typing_guess import GuessPlan, GuessRoute
from gmlst.core import species_id
from gmlst.database.cache import DatabaseCache
from gmlst.database.providers.base import SchemeInfo
from gmlst.visual._cli_export import emit_export_payload

# ---------------------------------------------------------------------------
# Shared test helpers
# ---------------------------------------------------------------------------


def _render_rich_table(table: Any, width: int = 120) -> str:
    console = Console(record=True, width=width, force_terminal=False)
    console.print(table)
    return console.export_text()


def _seed_cached_scheme(
    cache: DatabaseCache,
    scheme_name: str,
    provider: str = "local",
    *,
    loci_seqs: dict[str, list[tuple[str, str]]] | None = None,
    profile_text: str | None = "ST\tabc\n1\t1\n",
    downloaded_at: str = "",
    updated_at: str = "",
    register_local_catalog: bool = False,
) -> Path:
    """Create a cached scheme directory on disk with optional alleles and profiles."""
    seqs = (
        loci_seqs
        if loci_seqs is not None
        else {"abc": [("abc_1", "ATGC"), ("abc_2", "ATGCATGC")]}
    )
    scheme_dir = cache.scheme_dir(scheme_name, provider)
    scheme_dir.mkdir(parents=True, exist_ok=True)
    for locus, records in seqs.items():
        fasta_lines = [f">{header}\n{seq}\n" for header, seq in records]
        (scheme_dir / f"{locus}.tfa").write_text("".join(fasta_lines), encoding="utf-8")
    if profile_text is not None:
        (scheme_dir / f"{scheme_name}.txt").write_text(profile_text, encoding="utf-8")
    meta: dict[str, Any] = {
        "scheme": scheme_name,
        "provider": provider,
        "scheme_type": "mlst",
        "loci": list(seqs.keys()),
    }
    if downloaded_at:
        meta["downloaded_at"] = downloaded_at
    if updated_at:
        meta["updated_at"] = updated_at
    (scheme_dir / ".meta.json").write_text(json.dumps(meta), encoding="utf-8")

    if register_local_catalog and provider == "local":
        catalog_path = cache.local_catalog_path()
        catalog_path.parent.mkdir(parents=True, exist_ok=True)
        existing: list[dict[str, Any]] = []
        if catalog_path.exists():
            existing = list(
                json.loads(catalog_path.read_text(encoding="utf-8")).get("schemes", [])
            )
        existing = [s for s in existing if s.get("scheme_name") != scheme_name]
        existing.append(
            {
                "scheme_name": scheme_name,
                "display_name": f"Custom {scheme_name}",
                "organism": f"Test organism ({scheme_name})",
                "scheme_type": "mlst",
                "n_loci": len(seqs),
                "provider": "local",
                "extra": {"custom": True},
            }
        )
        catalog_path.write_text(
            json.dumps(
                {
                    "provider": "local",
                    "scheme_type": "mlst",
                    "updated_at": "2026-01-01T00:00:00Z",
                    "count": len(existing),
                    "schemes": existing,
                }
            ),
            encoding="utf-8",
        )
    return scheme_dir


# ---------------------------------------------------------------------------
# 1. src/gmlst/commands/scheme_render.py
# ---------------------------------------------------------------------------


def test_build_scheme_list_table_widths_auth_and_download_status(
    tmp_path: Path,
) -> None:
    cache = DatabaseCache(tmp_path)
    _seed_cached_scheme(cache, "saureus_1", "pubmlst")
    schemes = [
        SchemeInfo(
            scheme_name="saureus_1",
            display_name="Staphylococcus aureus MLST",
            organism="Staphylococcus aureus",
            scheme_type="mlst",
            n_loci=7,
            provider="pubmlst",
            extra={},
        ),
        SchemeInfo(
            scheme_name="ecoli_9",
            display_name="Escherichia coli cgMLST",
            organism="Escherichia coli",
            scheme_type="cgmlst",
            n_loci=0,
            provider="enterobase",
            extra={"auth_required": True},
        ),
    ]

    narrow_text = _render_rich_table(
        _build_scheme_list_table(schemes, cache, "Narrow", terminal_width=70),
        width=70,
    )
    assert "Organism" not in narrow_text
    assert "Description" not in narrow_text
    assert "✓" in narrow_text
    assert "?" in narrow_text

    medium_text = _render_rich_table(
        _build_scheme_list_table(schemes, cache, "Medium", terminal_width=90),
        width=90,
    )
    assert "Organism" not in medium_text
    assert "Description" in medium_text
    assert "(token required)" in medium_text

    wide_text = _render_rich_table(
        _build_scheme_list_table(schemes, cache, "Wide", terminal_width=130),
        width=130,
    )
    assert "Organism" in wide_text
    assert "Description" in wide_text
    assert "Staphylococcus aureus" in wide_text
    assert "Escherichia coli" in wide_text


def test_render_scheme_list_text_empty_and_populated() -> None:
    assert _render_scheme_list_text([]) == "No schemes found."

    text = _render_scheme_list_text(
        [
            {
                "scheme_name": "saureus_1",
                "organism": "Staphylococcus aureus",
                "scheme_type": "mlst",
                "n_loci": 7,
                "provider": "pubmlst",
                "downloaded": True,
            },
            {
                "scheme_name": "ecoli_1",
                "organism": "Escherichia coli",
                "scheme_type": "mlst",
                "n_loci": 7,
                "provider": "pubmlst",
                "downloaded": False,
            },
        ]
    )
    lines = text.splitlines()
    assert len(lines) == 2
    assert "saureus_1" in lines[0] and lines[0].endswith("downloaded")
    assert "ecoli_1" in lines[1] and lines[1].endswith("not-downloaded")


def test_render_scheme_show_text_downloaded_and_not_downloaded() -> None:
    downloaded_text = _render_scheme_show_text(
        {
            "display_name": "S. aureus MLST",
            "scheme_name": "saureus_1",
            "organism": "Staphylococcus aureus",
            "scheme_type": "mlst",
            "n_loci": 7,
            "n_profiles": 4200,
            "provider": "pubmlst",
            "downloaded": True,
            "scheme_dir": "/cache/pubmlst/saureus_1",
            "downloaded_at": "2026-01-10T00:00:00Z",
            "updated_at": "2026-02-15T00:00:00Z",
        }
    )
    assert "Profiles: 4200" in downloaded_text
    assert "Downloaded: 2026-01-10T00:00:00Z" in downloaded_text
    assert "Updated: 2026-02-15T00:00:00Z" in downloaded_text
    assert "Status: Downloaded -> /cache/pubmlst/saureus_1" in downloaded_text

    not_downloaded_text = _render_scheme_show_text(
        {
            "display_name": "E. coli MLST",
            "scheme_name": "ecoli_1",
            "organism": "Escherichia coli",
            "scheme_type": "mlst",
            "n_loci": 7,
            "n_profiles": None,
            "provider": "pubmlst",
            "downloaded": False,
            "scheme_dir": None,
            "downloaded_at": "",
            "updated_at": "",
        }
    )
    assert "Profiles:" not in not_downloaded_text
    assert "Downloaded:" not in not_downloaded_text
    assert "Updated:" not in not_downloaded_text
    assert "Status: Not downloaded" in not_downloaded_text
    assert "Run: gmlst scheme download ecoli_1" in not_downloaded_text


def test_render_scheme_show_table_downloaded_and_not_downloaded() -> None:
    downloaded_table = render_scheme_show_table(
        {
            "display_name": "S. aureus MLST",
            "scheme_name": "saureus_1",
            "organism": "Staphylococcus aureus",
            "scheme_type": "mlst",
            "n_loci": 7,
            "n_profiles": 125,
            "provider": "pubmlst",
            "downloaded": True,
            "scheme_dir": "/cache/pubmlst/saureus_1",
            "downloaded_at": "2026-01-01T00:00:00Z",
            "updated_at": "2026-02-02T00:00:00Z",
        },
        scheme="saureus_1",
    )
    downloaded_out = _render_rich_table(downloaded_table)
    assert "S. aureus MLST" in downloaded_out
    assert "Profiles" in downloaded_out and "125" in downloaded_out
    assert "2026-01-01T00:00:00Z" in downloaded_out
    assert "2026-02-02T00:00:00Z" in downloaded_out
    assert "Downloaded -> /cache/pubmlst/saureus_1" in downloaded_out

    missing_dir_table = render_scheme_show_table(
        {
            "display_name": "E. coli MLST",
            "scheme_name": "ecoli_1",
            "organism": "Escherichia coli",
            "scheme_type": "mlst",
            "n_loci": 7,
            "n_profiles": None,
            "provider": "pubmlst",
            "downloaded": False,
            "scheme_dir": "",
            "downloaded_at": "",
            "updated_at": "",
        },
        scheme="ecoli_1",
    )
    missing_out = _render_rich_table(missing_dir_table)
    assert "Not downloaded" in missing_out
    assert "gmlst scheme download ecoli_1" in missing_out


def test_render_locus_stats_table_renders_columns_and_values() -> None:
    table = render_locus_stats_table(
        [
            {
                "locus": "adk",
                "alleles": 42,
                "min_len": 530,
                "max_len": 540,
                "avg_len": 536,
            },
            {
                "locus": "fumC",
                "alleles": 17,
                "min_len": 465,
                "max_len": 471,
                "avg_len": 469,
            },
        ]
    )
    out = _render_rich_table(table)
    assert "Allele Statistics" in out
    for col in ("Locus", "Alleles", "Min bp", "Max bp", "Avg bp"):
        assert col in out
    assert "adk" in out and "536" in out
    assert "fumC" in out and "469" in out


# ---------------------------------------------------------------------------
# 2. src/gmlst/commands/scheme.py
# ---------------------------------------------------------------------------


def test_scheme_list_table_title_with_provider_and_type_filters(tmp_path: Path) -> None:
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "scheme",
            "list",
            "-p",
            "pubmlst",
            "-t",
            "mlst",
            "--limit",
            "3",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert result.exit_code == 0, result.output
    assert "Provider: pubmlst" in result.output
    assert "Type: MLST" in result.output
    assert "Showing 3 of" in result.output


def test_scheme_list_pager_pipes_to_less_and_falls_back_when_missing(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    captured_cmd: list[str] = []
    captured_stdin: list[bytes] = []

    class _FakeProc:
        def communicate(self, data: bytes | None = None) -> tuple[bytes, bytes]:
            if data is not None:
                captured_stdin.append(data)
            return (b"", b"")

    def _fake_popen(cmd: list[str], **_kwargs: Any) -> _FakeProc:
        captured_cmd.extend(cmd)
        return _FakeProc()

    monkeypatch.setattr(subprocess, "Popen", _fake_popen)
    runner = CliRunner()
    res_ok = runner.invoke(
        main,
        [
            "scheme",
            "list",
            "-p",
            "pasteur",
            "--limit",
            "2",
            "--pager",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_ok.exit_code == 0, res_ok.output
    assert captured_cmd == ["less", "-RFX"]
    assert captured_stdin
    paged = captured_stdin[0].decode("utf-8", errors="replace")
    assert "Available Schemes" in paged
    assert "gmlst scheme download" in paged

    def _missing_less(*_args: Any, **_kwargs: Any) -> Any:
        raise FileNotFoundError("less not found")

    monkeypatch.setattr(subprocess, "Popen", _missing_less)
    res_fallback = runner.invoke(
        main,
        [
            "scheme",
            "list",
            "-p",
            "pasteur",
            "--limit",
            "2",
            "--pager",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert res_fallback.exit_code == 0, res_fallback.output
    assert "Available Schemes" in res_fallback.output


def test_scheme_show_all_downloaded_table_and_json(tmp_path: Path) -> None:
    cache = DatabaseCache(tmp_path)
    _seed_cached_scheme(
        cache,
        "custom_show_1",
        provider="local",
        loci_seqs={
            "abc": [("abc_1", "ATGC"), ("abc_2", "ATGCATGC")],
            "empty_locus": [],
        },
        profile_text="ST\tabc\tempty_locus\n1\t1\t1\n2\t2\t1\n",
        downloaded_at="2026-01-01T00:00:00Z",
        updated_at="2026-02-01T00:00:00Z",
        register_local_catalog=True,
    )
    runner = CliRunner()

    table_res = runner.invoke(
        main,
        [
            "scheme",
            "show",
            "custom_show_1",
            "--all",
            "--format",
            "table",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert table_res.exit_code == 0, table_res.output
    assert "Allele Statistics" in table_res.output
    assert "abc" in table_res.output
    assert "Total: 1 loci, 2 alleles" in table_res.output
    assert "2026-01-01T00:00:00Z" in table_res.output

    json_res = runner.invoke(
        main,
        [
            "scheme",
            "show",
            "custom_show_1",
            "--all",
            "--format",
            "json",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert json_res.exit_code == 0, json_res.output
    payload = json.loads(json_res.output)["data"]
    assert payload["n_profiles"] == 2
    assert payload["locus_stats"] == [
        {"locus": "abc", "alleles": 2, "min_len": 4, "max_len": 8, "avg_len": 6}
    ]
    assert "scheme_dir" not in payload
    assert "downloaded_at" not in payload
    assert "updated_at" not in payload


def test_scheme_show_all_not_downloaded_and_no_allele_files(tmp_path: Path) -> None:
    runner = CliRunner()

    not_dl = runner.invoke(
        main,
        ["scheme", "show", "saureus_1", "--all", "--cache-dir", str(tmp_path)],
    )
    assert not_dl.exit_code == 0, not_dl.output
    assert "Scheme not downloaded" in not_dl.output

    cache = DatabaseCache(tmp_path)
    _seed_cached_scheme(
        cache,
        "empty_alleles_1",
        provider="local",
        loci_seqs={"abc": []},
        register_local_catalog=True,
    )
    no_alleles = runner.invoke(
        main,
        ["scheme", "show", "empty_alleles_1", "--all", "--cache-dir", str(tmp_path)],
    )
    assert no_alleles.exit_code == 0, no_alleles.output
    assert "No allele files found." in no_alleles.output


def test_scheme_show_handles_invalid_cache_identifier_value_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def _bad_is_downloaded(
        _self: DatabaseCache, _name: str, _provider: str = "pubmlst"
    ) -> bool:
        raise ValueError("invalid scheme identifier")

    monkeypatch.setattr(DatabaseCache, "is_downloaded", _bad_is_downloaded)
    runner = CliRunner()
    res = runner.invoke(
        main,
        ["scheme", "show", "saureus_1", "--cache-dir", str(tmp_path)],
    )
    assert res.exit_code == 1
    assert "invalid scheme identifier" in res.output


def test_scheme_download_missing_name_quiet_not_found_and_runtime_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    runner = CliRunner()

    missing = runner.invoke(
        main,
        ["scheme", "download", "--force", "--cache-dir", str(tmp_path)],
    )
    assert missing.exit_code == 2
    assert "Scheme name is required." in missing.output

    unknown = runner.invoke(
        main,
        [
            "scheme",
            "download",
            "nonexistent_scheme_xyz",
            "--quiet",
            "--cache-dir",
            str(tmp_path),
        ],
    )
    assert unknown.exit_code == 1
    assert "nonexistent_scheme_xyz" in unknown.output

    def _boom(*_args: Any, **_kwargs: Any) -> Any:
        raise RuntimeError("offline download failure")

    monkeypatch.setattr(DatabaseCache, "ensure_scheme", _boom)
    failed = runner.invoke(
        main,
        ["scheme", "download", "saureus_1", "--quiet", "--cache-dir", str(tmp_path)],
    )
    assert failed.exit_code == 1
    assert "offline download failure" in failed.output


def test_format_size_kb_and_mb() -> None:
    assert scheme_cmd._format_size(512) == "0.5 KB"
    assert scheme_cmd._format_size(2 * 1024 * 1024) == "2.0 MB"


def test_scheme_remove_invalid_id_symlink_escape_rmtree_and_catalog_errors(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    runner = CliRunner()
    cache = DatabaseCache(tmp_path / "cache")

    # Invalid identifier -> ValueError caught cleanly.
    bad_id = runner.invoke(
        main,
        ["scheme", "remove", "../escape", "--yes", "--cache-dir", str(cache.root)],
    )
    assert bad_id.exit_code == 1
    assert "Error:" in bad_id.output

    # Symlink pointing outside cache root -> refused without deleting target.
    outside_dir = tmp_path / "outside_target"
    outside_dir.mkdir()
    (outside_dir / "keep.txt").write_text("safe", encoding="utf-8")
    local_root = cache.root / "local"
    local_root.mkdir(parents=True, exist_ok=True)
    symlink_scheme = local_root / "symlink_escape_1"
    symlink_scheme.symlink_to(outside_dir)

    escape_res = runner.invoke(
        main,
        [
            "scheme",
            "remove",
            "symlink_escape_1",
            "-p",
            "local",
            "--yes",
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert escape_res.exit_code == 1
    assert "Refusing to delete path outside cache root" in escape_res.output
    assert (outside_dir / "keep.txt").exists()

    # shutil.rmtree OSError -> exits 1 cleanly.
    _seed_cached_scheme(
        cache, "locked_1", provider="local", register_local_catalog=True
    )

    def _fail_rmtree(_path: Path) -> None:
        raise OSError("permission denied")

    monkeypatch.setattr(shutil, "rmtree", _fail_rmtree)
    rmtree_res = runner.invoke(
        main,
        [
            "scheme",
            "remove",
            "locked_1",
            "-p",
            "local",
            "--yes",
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert rmtree_res.exit_code == 1
    assert "Failed to remove 'locked_1'" in rmtree_res.output

    # Local catalog update OSError -> scheme still removed, warning logged, exits 0.
    monkeypatch.undo()
    _seed_cached_scheme(
        cache, "warn_cat_1", provider="local", register_local_catalog=True
    )

    def _fail_catalog(_cache: DatabaseCache, _scheme: str) -> None:
        raise OSError("catalog read-only")

    monkeypatch.setattr(scheme_cmd, "_remove_from_local_catalog", _fail_catalog)
    warn_res = runner.invoke(
        main,
        [
            "scheme",
            "remove",
            "warn_cat_1",
            "-p",
            "local",
            "--yes",
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert warn_res.exit_code == 0, warn_res.output
    assert "failed to update the local catalog" in warn_res.output
    assert not cache.scheme_dir("warn_cat_1", "local").exists()


def test_scheme_export_grapetree_original_and_error_branches(tmp_path: Path) -> None:
    runner = CliRunner()
    cache = DatabaseCache(tmp_path / "cache")

    # Missing scheme name -> UsageError (exit 2).
    missing_name = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "--format",
            "grapetree",
            "-o",
            str(tmp_path / "out.tsv"),
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert missing_name.exit_code == 2
    assert "Scheme name is required." in missing_name.output

    # Uncached scheme -> exit 1.
    not_found = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "not_cached_1",
            "--format",
            "grapetree",
            "-o",
            str(tmp_path / "out.tsv"),
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert not_found.exit_code == 1
    assert "Scheme 'not_cached_1' not found." in not_found.output

    # Cached scheme without profile file -> exit 1.
    _seed_cached_scheme(cache, "no_prof_1", provider="local", profile_text=None)
    no_prof = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "no_prof_1",
            "--format",
            "grapetree",
            "-o",
            str(tmp_path / "out.tsv"),
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert no_prof.exit_code == 1
    assert "No profile file found for 'no_prof_1'." in no_prof.output

    # Valid cached scheme: export both grapetree and original formats.
    profile_content = "ST\tabc\tdef\n1\t10\t20\n\t\t30\n"
    _seed_cached_scheme(
        cache,
        "exp_ok_1",
        provider="local",
        loci_seqs={
            "abc": [("abc_10", "ATGC")],
            "def": [("def_20", "CGTA"), ("def_30", "TGCA")],
        },
        profile_text=profile_content,
    )

    gt_out = tmp_path / "exports" / "grapetree.tsv"
    gt_res = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "exp_ok_1",
            "--format",
            "grapetree",
            "-o",
            str(gt_out),
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert gt_res.exit_code == 0, gt_res.output
    assert gt_out.read_text(encoding="utf-8").splitlines() == [
        "#Strain\tabc\tdef",
        "ST1\t10\t20",
        "Unknown\t-\t30",
    ]

    orig_out = tmp_path / "exports" / "original.txt"
    orig_res = runner.invoke(
        main,
        [
            "scheme",
            "export",
            "exp_ok_1",
            "--format",
            "original",
            "-o",
            str(orig_out),
            "--cache-dir",
            str(cache.root),
        ],
    )
    assert orig_res.exit_code == 0, orig_res.output
    assert orig_out.read_text(encoding="utf-8") == profile_content


# ---------------------------------------------------------------------------
# 3. src/gmlst/commands/typing_guess_run.py
# ---------------------------------------------------------------------------


def test_validate_guess_output_path_branches(tmp_path: Path) -> None:
    assert typing_guess_run._validate_guess_output_path(None) is True
    assert typing_guess_run._validate_guess_output_path(tmp_path / "ok.tsv") is True

    existing_dir = tmp_path / "adir"
    existing_dir.mkdir()
    assert typing_guess_run._validate_guess_output_path(existing_dir) is False

    missing_parent = tmp_path / "does_not_exist" / "out.tsv"
    assert typing_guess_run._validate_guess_output_path(missing_parent) is False

    regular_file = tmp_path / "plain_file"
    regular_file.write_text("hi", encoding="utf-8")
    assert (
        typing_guess_run._validate_guess_output_path(regular_file / "child.tsv")
        is False
    )


def test_load_guess_fingerprints_invalid_type_and_corrupt(tmp_path: Path) -> None:
    list_json = tmp_path / "list.json"
    list_json.write_text(json.dumps([1, 2, 3]), encoding="utf-8")
    assert typing_guess_run._load_guess_fingerprints(list_json) is None

    corrupt_json = tmp_path / "corrupt.json"
    corrupt_json.write_text("{not valid json", encoding="utf-8")
    assert typing_guess_run._load_guess_fingerprints(corrupt_json) is None


def test_merge_cds_coordinate_files_empty_and_multi(tmp_path: Path) -> None:
    dest_empty = tmp_path / "unused.tsv"
    typing_guess_run._merge_cds_coordinate_files(
        [tmp_path / "missing1.tsv", tmp_path / "missing2.tsv"], dest_empty
    )
    assert not dest_empty.exists()

    src1 = tmp_path / "r1.tsv"
    src2 = tmp_path / "r2.tsv"
    src1.write_text("sample\tlocus\tstart\ns1\tabc\t1\n", encoding="utf-8")
    src2.write_text("sample\tlocus\tstart\ns2\tdef\t50\n", encoding="utf-8")
    dest = tmp_path / "merged" / "cds.tsv"
    typing_guess_run._merge_cds_coordinate_files([src1, src2], dest)
    assert dest.read_text(encoding="utf-8").splitlines() == [
        "sample\tlocus\tstart",
        "s1\tabc\t1",
        "s2\tdef\t50",
    ]


def _default_guess_kwargs(
    sample: Path, cache_dir: Path, **overrides: Any
) -> dict[str, Any]:
    kwargs: dict[str, Any] = {
        "mode": "mlst",
        "samples": (sample,),
        "backend": "gseek",
        "cgmlst_mode": "default",
        "min_id": 95.0,
        "min_cov": 0.95,
        "min_depth": 10.0,
        "min_join_overlap": 10,
        "minscore": 0.0,
        "fmt": "tsv",
        "output": None,
        "cache_dir": cache_dir,
        "force_reindex": False,
        "no_header": False,
        "threads": 1,
        "max_workers": 1,
        "count_same_copy": False,
        "quiet": True,
        "detail": False,
    }
    kwargs.update(overrides)
    return kwargs


def test_run_guess_typing_validation_errors(tmp_path: Path) -> None:
    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\nATGC\n", encoding="utf-8")
    cache_dir = tmp_path / "cache"

    assert (
        typing_guess_run._run_guess_typing(
            **_default_guess_kwargs(sample, cache_dir, threads=0)
        )
        == 1
    )

    cds_dir = tmp_path / "cds_dir"
    cds_dir.mkdir()
    assert (
        typing_guess_run._run_guess_typing(
            **_default_guess_kwargs(sample, cache_dir, cds_coordinates_out=cds_dir)
        )
        == 1
    )

    out_dir = tmp_path / "out_dir"
    out_dir.mkdir()
    assert (
        typing_guess_run._run_guess_typing(
            **_default_guess_kwargs(sample, cache_dir, output=out_dir)
        )
        == 1
    )


def test_run_guess_typing_fingerprint_fallbacks_and_all_skipped(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\nATGC\n", encoding="utf-8")
    cache_dir = tmp_path / "cache"

    # 1. Bundled fingerprints exists, but is invalid -> returns 1.
    bad_bundled = tmp_path / "bad_bundled.json"
    bad_bundled.write_text("[]", encoding="utf-8")
    monkeypatch.setattr(species_id, "bundled_fingerprints_path", lambda: bad_bundled)
    assert (
        typing_guess_run._run_guess_typing(**_default_guess_kwargs(sample, cache_dir))
        == 1
    )

    # 2. No cached & no bundled fingerprints -> builds & saves, then all skipped -> 1.
    monkeypatch.setattr(species_id, "bundled_fingerprints_path", lambda: None)
    built_payload: dict[str, Any] = {
        "version": species_id.FINGERPRINTS_VERSION,
        "k": 21,
        "sample_rate": 7,
        "fingerprints": [],
    }
    monkeypatch.setattr(
        scheme_common,
        "build_fingerprints_with_progress",
        lambda _cache: (built_payload, {"built": 0}),
    )
    from gmlst.commands import typing_guess

    monkeypatch.setattr(
        typing_guess,
        "resolve_guess_routes",
        lambda samples, **_kw: GuessPlan(
            routes=[],
            skipped=[(samples[0], "no confident species match")],
        ),
    )

    rc = typing_guess_run._run_guess_typing(**_default_guess_kwargs(sample, cache_dir))
    assert rc == 1
    cache = DatabaseCache(cache_dir)
    assert species_id.fingerprints_path(cache).exists()


def test_run_guess_typing_mixed_species_json_pretty_and_io_errors(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cache_dir = tmp_path / "cache"
    cache = DatabaseCache(cache_dir)
    _seed_cached_scheme(cache, "org_a_1", provider="local", register_local_catalog=True)
    _seed_cached_scheme(cache, "org_b_1", provider="local", register_local_catalog=True)
    fp_path = species_id.fingerprints_path(cache)
    species_id.save_fingerprints(
        {
            "version": species_id.FINGERPRINTS_VERSION,
            "k": 21,
            "sample_rate": 7,
            "fingerprints": [],
        },
        fp_path,
    )

    sample_a = tmp_path / "a.fna"
    sample_b = tmp_path / "b.fna"
    sample_skip = tmp_path / "skip.fna"
    for p in (sample_a, sample_b, sample_skip):
        p.write_text(">c1\nATGC\n", encoding="utf-8")

    from gmlst.commands import typing_guess, typing_output
    from gmlst.commands.typing_options import TypingOptions

    monkeypatch.setattr(
        typing_guess,
        "resolve_guess_routes",
        lambda _samples, **_kw: GuessPlan(
            routes=[
                GuessRoute(
                    scheme="org_a_1",
                    provider="local",
                    samples=[sample_a],
                ),
                GuessRoute(
                    scheme="org_b_1",
                    provider="local",
                    samples=[sample_b],
                ),
            ],
            skipped=[(sample_skip, "unidentified")],
        ),
    )

    def _fake_run_scheme(
        self: TypingOptions,
        *,
        samples: tuple[Path, ...],
        scheme: str,
        provider: str | None = None,
        result_sink: list[STResult] | None = None,
    ) -> None:
        if self.cds_coordinates_out is not None:
            self.cds_coordinates_out.write_text(
                f"sample\tscheme\n{samples[0].stem}\t{scheme}\n",
                encoding="utf-8",
            )
        if result_sink is not None:
            result_sink.append(
                STResult(
                    sample_id=samples[0].stem,
                    scheme=scheme,
                    st="1",
                    locus_calls={
                        "abc": LocusCall(
                            locus="abc",
                            allele_id="1",
                            call_type="exact",
                            confidence=1.0,
                        )
                    },
                )
            )

    monkeypatch.setattr(TypingOptions, "run_scheme", _fake_run_scheme)

    # 1. Mixed-species JSON output to file + merged CDS coordinates.
    json_out = tmp_path / "guess.json"
    cds_out = tmp_path / "merged_cds.tsv"
    rc_json = typing_guess_run._run_guess_typing(
        **_default_guess_kwargs(
            sample_a,
            cache_dir,
            samples=(sample_a, sample_b, sample_skip),
            fmt="json",
            output=json_out,
            cds_coordinates_out=cds_out,
        )
    )
    assert rc_json == 0
    parsed = json.loads(json_out.read_text(encoding="utf-8"))
    assert [row["sample_id"] for row in parsed["data"]] == ["a", "b"]
    assert cds_out.read_text(encoding="utf-8").splitlines() == [
        "sample\tscheme",
        "a\torg_a_1",
        "b\torg_b_1",
    ]

    # 2. Mixed-species pretty output to file.
    pretty_out = tmp_path / "guess_pretty.txt"
    rc_pretty = typing_guess_run._run_guess_typing(
        **_default_guess_kwargs(
            sample_a,
            cache_dir,
            samples=(sample_a, sample_b),
            fmt="pretty",
            output=pretty_out,
        )
    )
    assert rc_pretty == 0
    pretty_text = pretty_out.read_text(encoding="utf-8")
    assert "a" in pretty_text and "b" in pretty_text

    # 3. CDS merge OSError -> returns 1.
    def _fail_merge(_sources: list[Path], _dest: Path) -> None:
        raise OSError("disk full")

    monkeypatch.setattr(typing_guess_run, "_merge_cds_coordinate_files", _fail_merge)
    rc_cds_err = typing_guess_run._run_guess_typing(
        **_default_guess_kwargs(
            sample_a,
            cache_dir,
            samples=(sample_a, sample_b),
            fmt="json",
            output=tmp_path / "unused.json",
            cds_coordinates_out=tmp_path / "fail_cds.tsv",
        )
    )
    assert rc_cds_err == 1

    # 4. JSON write OSError -> returns 1.
    def _fail_emit_json(*_args: Any, **_kwargs: Any) -> None:
        raise OSError("cannot write json")

    monkeypatch.setattr(typing_guess_run, "emit_final_typing_output", _fail_emit_json)
    rc_json_err = typing_guess_run._run_guess_typing(
        **_default_guess_kwargs(
            sample_a,
            cache_dir,
            samples=(sample_a, sample_b),
            fmt="json",
            output=tmp_path / "fail.json",
        )
    )
    assert rc_json_err == 1

    # 5. Stream open OSError for tsv/pretty -> returns 1.
    def _fail_open_stream(*_args: Any, **_kwargs: Any) -> Any:
        raise OSError("cannot open stream")

    monkeypatch.setattr(typing_output, "open_stream_output", _fail_open_stream)
    rc_stream_err = typing_guess_run._run_guess_typing(
        **_default_guess_kwargs(
            sample_a,
            cache_dir,
            samples=(sample_a, sample_b),
            fmt="tsv",
            output=tmp_path / "fail.tsv",
        )
    )
    assert rc_stream_err == 1


# ---------------------------------------------------------------------------
# 4. src/gmlst/visual/_cli_export.py
# ---------------------------------------------------------------------------


def test_emit_export_payload_columns_validation_errors(tmp_path: Path) -> None:
    mst_payload: dict[str, Any] = {
        "nodes": [{"label": "s1", "meta": {}}, {"label": "s2", "meta": {}}],
        "edges": [
            {
                "source_label": "s1",
                "target_label": "s2",
                "weight": 2.0,
                "asymmetric_weight": 2.0,
            }
        ],
        "metadata_fields": [],
        "aggregate_profiles": False,
    }

    with pytest.raises(click.UsageError, match="at least one column name"):
        emit_export_payload(
            kind="mst",
            payload=mst_payload,
            output=tmp_path / "empty_cols.tsv",
            output_format="tsv",
            schema_version="v1",
            include_meta=False,
            columns_spec=" , , ",
        )

    with pytest.raises(click.UsageError, match="Unknown column"):
        emit_export_payload(
            kind="mst",
            payload=mst_payload,
            output=tmp_path / "bad_cols.tsv",
            output_format="tsv",
            schema_version="v1",
            include_meta=False,
            columns_spec="source_label,not_a_real_column",
        )


def test_emit_export_payload_locus_diff_mst_and_heatmap_meta(tmp_path: Path) -> None:
    diff_payload: dict[str, Any] = {
        "left_label": "sampleA",
        "right_label": "sampleB",
        "distance": 2,
        "differences": [
            {"locus": "abc", "left": "1", "right": "2", "type": "allele_diff"},
            {"locus": "def", "left": "3", "right": "-", "type": "missing"},
        ],
    }
    diff_out = tmp_path / "locus_diff.tsv"
    emit_export_payload(
        kind="locus-diff",
        payload=diff_payload,
        output=diff_out,
        output_format="tsv",
        schema_version="gmlst-visual-v1",
        include_meta=False,
        columns_spec=None,
    )
    assert diff_out.read_text(encoding="utf-8").splitlines() == [
        "locus\tleft\tright\ttype",
        "abc\t1\t2\tallele_diff",
        "def\t3\t-\tmissing",
    ]

    # MST export with colliding metadata field ("label" collides with "source_label").
    mst_payload: dict[str, Any] = {
        "nodes": [
            {"label": "s1", "meta": {"label": "M1", "meta_label": "X1"}},
            {"label": "s2", "meta": {"label": "M2", "meta_label": "X2"}},
        ],
        "edges": [
            {
                "source_label": "s1",
                "target_label": "s2",
                "weight": 1.0,
                "asymmetric_weight": 1.0,
            }
        ],
        "metadata_fields": ["label", "meta_label"],
        "aggregate_profiles": False,
    }
    mst_out = tmp_path / "mst_meta.tsv"
    emit_export_payload(
        kind="mst",
        payload=mst_payload,
        output=mst_out,
        output_format="tsv",
        schema_version="gmlst-visual-v1",
        include_meta=True,
        columns_spec=None,
    )
    mst_lines = mst_out.read_text(encoding="utf-8").splitlines()
    assert mst_lines[0].startswith("source_label\ttarget_label\tweight\t")
    assert "source_meta_label" in mst_lines[0]
    assert "target_meta_label" in mst_lines[0]
    assert "M1" in mst_lines[1] and "M2" in mst_lines[1]

    # Heatmap export with include_meta=True and colliding "sample_id" metadata key.
    heatmap_payload: dict[str, Any] = {
        "labels": ["s1"],
        "loci": ["abc"],
        "cells": [[{"value": "1"}]],
        "nodes": [{"label": "s1", "meta": {"sample_id": "EXT1"}}],
        "metadata_fields": ["sample_id"],
        "aggregate_profiles": False,
    }
    hm_out = tmp_path / "heatmap_meta.tsv"
    emit_export_payload(
        kind="heatmap",
        payload=heatmap_payload,
        output=hm_out,
        output_format="tsv",
        schema_version="gmlst-visual-v1",
        include_meta=True,
        columns_spec=None,
    )
    assert hm_out.read_text(encoding="utf-8").splitlines() == [
        "sample_id\tabc\tmeta_sample_id",
        "s1\t1\tEXT1",
    ]


# ---------------------------------------------------------------------------
# 5. src/gmlst/commands/utils_benchmark.py
# ---------------------------------------------------------------------------


def test_run_benchmark_short_results_all_fail_and_rusage_fallback(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cache_dir = tmp_path / "cache"
    cache = DatabaseCache(cache_dir)
    _seed_cached_scheme(cache, "bench_1", provider="local", register_local_catalog=True)

    s1 = tmp_path / "s1.fna"
    s2 = tmp_path / "s2.fna"
    s1.write_text(">c1\nATGC\n", encoding="utf-8")
    s2.write_text(">c1\nCGTA\n", encoding="utf-8")

    import gmlst.core as core_mod

    def _fake_run_typing(**kwargs: Any) -> list[STResult]:
        if kwargs["backend"] == "broken":
            raise RuntimeError("backend crashed")
        # Return only 1 result for 2 samples to exercise short-result accounting.
        return [
            STResult(
                sample_id="s1",
                scheme="bench_1",
                st="1",
                locus_calls={
                    "abc": LocusCall(
                        locus="abc",
                        allele_id="1",
                        call_type="exact",
                        confidence=1.0,
                    )
                },
            )
        ]

    monkeypatch.setattr(core_mod, "run_typing", _fake_run_typing)

    def _no_rusage(_who: int) -> Any:
        raise AttributeError("simulated Windows without getrusage")

    monkeypatch.setattr(resource, "getrusage", _no_rusage)

    result = utils_benchmark.run_benchmark(
        scheme_name="bench_1",
        sample_paths=[s1, s2],
        backends=["partial", "broken"],
        provider="local",
        repeat=2,
        cache_root=cache_dir,
    )

    partial = result.metrics["partial"]
    assert partial.n_samples == 2
    assert partial.n_repeats == 2
    assert partial.n_exact_sts == 1
    assert partial.n_failed == 1
    assert partial.n_failed_runs == 0
    assert partial.peak_memory_mb == 0.0
    assert partial.success_rate == pytest.approx(0.5)

    broken = result.metrics["broken"]
    assert broken.n_failed_runs == 2
    assert broken.n_failed == 2
    assert broken.success_rate == 0.0

    report = utils_benchmark.render_report(result)
    assert "Benchmark results — scheme: bench_1" in report
    assert "partial" in report and "broken" in report

    tsv_lines = utils_benchmark.to_tsv(result).splitlines()
    assert tsv_lines[0].startswith("backend\ttotal_time_s\t")
    assert len(tsv_lines) == 3

    parsed = json.loads(utils_benchmark.to_json(result))
    assert parsed["data"]["n_samples"] == 2
    assert parsed["data"]["metrics"]["partial"]["n_failed"] == 1
    assert parsed["data"]["metrics"]["broken"]["n_failed_runs"] == 2


def test_run_cgmlst_gate_missing_samples_and_allele_ids_tiebreaker(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    cache_dir = tmp_path / "cache"
    cache = DatabaseCache(cache_dir)
    _seed_cached_scheme(cache, "gate_1", provider="local", register_local_catalog=True)
    sample = tmp_path / "s1.fna"
    sample.write_text(">c1\nATGC\n", encoding="utf-8")

    # Locus l1: identical formatted string without allele_ids ("1 (exact)"),
    # but differing allele_ids -> triggers include_allele_ids=True tie-breaker.
    # Locus l2: present only in prefilter-on -> triggers _locus_call_signature(None).
    call_l1_on = SimpleNamespace(
        allele_id="1",
        call_type="exact",
        multiple_hits=False,
        allele_ids=("1",),
    )
    call_l1_off = SimpleNamespace(
        allele_id="1",
        call_type="exact",
        multiple_hits=False,
        allele_ids=("1", "2"),
    )
    call_l2_on = SimpleNamespace(
        allele_id="9",
        call_type="exact",
        multiple_hits=False,
        allele_ids=("9",),
    )

    import gmlst.core as core_mod

    def _fake_gate_typing(**kwargs: Any) -> list[Any]:
        if kwargs["prefilter_enabled"]:
            return [
                SimpleNamespace(
                    sample_id="s1",
                    st="10",
                    locus_calls={"l1": call_l1_on, "l2": call_l2_on},
                ),
                SimpleNamespace(sample_id="s_only_on", st="20", locus_calls={}),
            ]
        return [
            SimpleNamespace(
                sample_id="s1",
                st="10",
                locus_calls={"l1": call_l1_off},
            ),
            SimpleNamespace(sample_id="s_only_off", st="30", locus_calls={}),
        ]

    monkeypatch.setattr(core_mod, "run_typing", _fake_gate_typing)

    gate = utils_benchmark.run_cgmlst_gate(
        scheme_name="gate_1",
        sample_paths=[sample],
        backend="gseek",
        provider="local",
        cache_root=cache_dir,
    )

    assert gate["n_samples"] == 3
    assert gate["mismatch_count"] == 3
    assert gate["mismatches"] == ["s1", "s_only_off", "s_only_on"]

    by_id = {detail["sample_id"]: detail for detail in gate["mismatch_details"]}
    assert by_id["s_only_on"]["st_on"] == "20"
    assert by_id["s_only_on"]["st_off"] is None
    assert by_id["s_only_on"]["differing_loci"] == [
        {"locus": "*missing*", "on": "", "off": ""}
    ]
    assert by_id["s_only_off"]["st_on"] is None
    assert by_id["s_only_off"]["st_off"] == "30"

    s1_diffs = {d["locus"]: d for d in by_id["s1"]["differing_loci"]}
    assert s1_diffs["l1"] == {
        "locus": "l1",
        "on": "1 (exact, allele_ids=1)",
        "off": "1 (exact, allele_ids=1,2)",
    }
    assert s1_diffs["l2"] == {"locus": "l2", "on": "9 (exact)", "off": ""}

    gate_tsv = utils_benchmark._render_cgmlst_gate_tsv(gate)
    lines = gate_tsv.splitlines()
    assert len(lines) == 2
    assert "s1,s_only_off,s_only_on" in lines[1]

    # Duplicate sample_id raises ValueError.
    with pytest.raises(ValueError, match="Duplicate sample_id 'dup'"):
        utils_benchmark._index_results_by_sample_id(
            [SimpleNamespace(sample_id="dup"), SimpleNamespace(sample_id="dup")],
            label="prefilter-on",
        )
