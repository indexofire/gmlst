"""Regression tests for WP-F2 (P0.2/P0.3 novel, config, and custom scheme fixes)."""

from __future__ import annotations

import contextlib
import json
import logging
import os
import stat
import subprocess
import tempfile
from collections.abc import Iterator
from pathlib import Path
from types import SimpleNamespace

import pytest
from click.testing import CliRunner

from gmlst import config_registry
from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import LocusCall
from gmlst.calling.st_lookup import STResult
from gmlst.cli import main
from gmlst.commands import scheme_custom
from gmlst.commands.config import config_group
from gmlst.commands.utils_extract import _resolve_sample_paths
from gmlst.database.cache import DatabaseCache
from gmlst.database.schema import Scheme
from gmlst.novel.reader import NovelDataReader
from gmlst.novel.service import (
    collect_novel_typing_results,
    max_novel_st_number,
    merge_custom_scheme_update_metadata,
)
from gmlst.novel.writer import NovelAlleleWriter, NovelProfileWriter

# ---------------------------------------------------------------------------
# 1. config env / get / set
# ---------------------------------------------------------------------------


def test_config_env_quotes_safely_without_markup_or_wrapping(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    for entry in config_registry.CONFIG_REGISTRY:
        monkeypatch.delenv(entry.name, raising=False)

    sentinel = tmp_path / "pwned"
    tricky = (
        f'/tmp/my"dir/$HOME/$(touch {sentinel})/`id`/[markup]/' + "a'b" + ("x" * 90)
    )
    monkeypatch.setenv("GMLST_TMPDIR", tricky)

    result = CliRunner().invoke(config_group, ["env"])

    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    assert len(lines) == 1
    assert lines[0].startswith("export GMLST_TMPDIR=")

    # Evaluate the exported line in a POSIX shell and confirm exact round-trip
    # without command substitution or variable expansion.
    proc = subprocess.run(
        ["/bin/sh", "-c", f'{lines[0]}; printf "%s" "$GMLST_TMPDIR"'],
        capture_output=True,
        text=True,
        check=True,
        env={"HOME": "/should-not-expand"},
    )
    assert proc.stdout == tricky
    assert not sentinel.exists()


def test_config_get_preserves_rich_markup_and_long_values(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    value = "/data/[bold]keep[/bold]/[foo]/" + ("z" * 100)
    monkeypatch.setenv("GMLST_TMPDIR", value)

    result = CliRunner().invoke(config_group, ["get", "GMLST_TMPDIR"])

    assert result.exit_code == 0, result.output
    assert result.output == f"{value}\n"

    secret = "sk-[red]secret[/red]-token-12345"
    monkeypatch.setenv("GMLST_PUBMLST_API_KEY", secret)
    revealed = CliRunner().invoke(
        config_group, ["get", "GMLST_PUBMLST_API_KEY", "--reveal"]
    )
    assert revealed.exit_code == 0, revealed.output
    assert revealed.output == f"{secret}\n"


def test_config_set_writes_atomically_with_0600_from_creation(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    env_file = tmp_path / "env.sh"
    monkeypatch.setattr(config_registry, "ENV_FILE_CANDIDATES", [env_file])

    observed_modes: list[tuple[Path, int]] = []
    real_mkstemp = tempfile.mkstemp
    real_replace = os.replace
    replace_calls: list[tuple[Path, Path]] = []

    def _spy_mkstemp(*args: object, **kwargs: object) -> tuple[int, str]:
        fd, name = real_mkstemp(*args, **kwargs)  # type: ignore[arg-type]  # spy forwards exact kwargs to tempfile.mkstemp
        path = Path(name)
        observed_modes.append((path, stat.S_IMODE(path.stat().st_mode)))
        return fd, name

    def _spy_replace(src: str | os.PathLike[str], dst: str | os.PathLike[str]) -> None:
        replace_calls.append((Path(src), Path(dst)))
        real_replace(src, dst)

    monkeypatch.setattr("gmlst.commands.config.tempfile.mkstemp", _spy_mkstemp)
    monkeypatch.setattr("gmlst.commands.config.os.replace", _spy_replace)

    result = CliRunner().invoke(
        config_group, ["set", "GMLST_PUBMLST_API_KEY", "super-secret-value"]
    )

    assert result.exit_code == 0, result.output
    assert len(observed_modes) == 1
    tmp_created, initial_mode = observed_modes[0]
    assert tmp_created.parent == tmp_path
    assert initial_mode == 0o600
    assert replace_calls == [(tmp_created, env_file)]
    assert not tmp_created.exists()
    assert stat.S_IMODE(env_file.stat().st_mode) == 0o600
    assert "export GMLST_PUBMLST_API_KEY=super-secret-value" in env_file.read_text()


def test_config_set_cleans_up_temp_file_on_replace_failure(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    env_file = tmp_path / "env.sh"
    env_file.write_text("export GMLST_TMPDIR=/original\n")
    os.chmod(env_file, 0o600)
    monkeypatch.setattr(config_registry, "ENV_FILE_CANDIDATES", [env_file])

    def _boom(_src: object, _dst: object) -> None:
        raise OSError("simulated disk error")

    monkeypatch.setattr("gmlst.commands.config.os.replace", _boom)

    result = CliRunner().invoke(config_group, ["set", "GMLST_TMPDIR", "/updated"])

    assert result.exit_code != 0
    assert env_file.read_text() == "export GMLST_TMPDIR=/original\n"
    assert list(tmp_path.iterdir()) == [env_file]


# ---------------------------------------------------------------------------
# 2. _resolve_sample_paths containment
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_id",
    [
        "",
        ".",
        "..",
        "../secret",
        "sub/sample",
        "sub\\sample",
        "/etc/passwd",
        "a..b",
        "sample\x00.fasta",
    ],
)
def test_resolve_sample_paths_rejects_traversal_and_special_ids(
    tmp_path: Path, bad_id: str
) -> None:
    import click

    samples_dir = tmp_path / "samples"
    samples_dir.mkdir()
    (tmp_path / "secret.fasta").write_text(">x\nATGC\n")

    with pytest.raises(click.UsageError):
        _resolve_sample_paths([bad_id], samples_dir)


def test_resolve_sample_paths_rejects_symlink_escaping_samples_dir(
    tmp_path: Path,
) -> None:
    import click

    outside = tmp_path / "outside.fasta"
    outside.write_text(">x\nATGC\n")
    samples_dir = tmp_path / "samples"
    samples_dir.mkdir()

    escape_link = samples_dir / "escaped.fasta"
    escape_link.symlink_to(outside)
    with pytest.raises(click.UsageError, match="outside"):
        _resolve_sample_paths(["escaped"], samples_dir)

    dangling_link = samples_dir / "dangling.fasta"
    dangling_link.symlink_to(tmp_path / "missing_outside.fasta")
    with pytest.raises(click.UsageError, match="outside"):
        _resolve_sample_paths(["dangling"], samples_dir)

    internal = samples_dir / "real.fasta"
    internal.write_text(">r\nATGC\n")
    internal_link = samples_dir / "alias.fasta"
    internal_link.symlink_to(internal)
    assert _resolve_sample_paths(["alias"], samples_dir) == [internal_link]


# ---------------------------------------------------------------------------
# 3. NovelAlleleWriter & NovelProfileWriter validation / sanitization / dedup
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_locus",
    [
        "",
        ".",
        "..",
        "a..b",
        "../x",
        "a/b",
        "a\\b",
        "dna N",
        "dnaN\n",
        "dnaN$1",
        "dna\tN",
    ],
)
def test_novel_allele_writer_rejects_invalid_locus(
    tmp_path: Path, bad_locus: str
) -> None:
    writer = NovelAlleleWriter(tmp_path)
    assert writer.add_novel_allele(bad_locus, "isoA", "ATGC") is None
    assert writer.write() == {}


def test_novel_allele_writer_accepts_valid_locus_and_normalizes_sequence(
    tmp_path: Path,
) -> None:
    writer = NovelAlleleWriter(tmp_path)
    assert writer.add_novel_allele("gene_1.2-a", "isoA", "") is None
    assert writer.add_novel_allele("gene_1.2-a", "isoA", "---") is None
    assert writer.add_novel_allele("gene_1.2-a", "isoA", "   \t\r\n - ") is None
    assert writer.add_novel_allele("gene_1.2-a", "isoA", "at-gc \n ta") == "n1"
    # Same normalized sequence from another sample returns bare "n1".
    assert writer.add_novel_allele("gene_1.2-a", "isoB", "ATGCTA") == "n1"
    # Independent numbering on another locus.
    assert writer.add_novel_allele("gyrB", "isoB", "ATGCTA") == "n1"

    written = writer.write()
    assert set(written) == {"gene_1.2-a", "gyrB"}
    assert (
        written["gene_1.2-a"].read_text() == ">gene_1.2-a_n1 sample=isoA isoB\nATGCTA\n"
    )


def test_novel_writers_sanitize_headers_and_tsv_cells(tmp_path: Path) -> None:
    allele_writer = NovelAlleleWriter(tmp_path)
    assert allele_writer.add_novel_allele("dnaN", "", "ATGC") is None
    assert allele_writer.add_novel_allele("dnaN", "   \t\n", "ATGC") is None
    assert (
        allele_writer.add_novel_allele("dnaN", "iso A\n>evil_n9 sample=x\r\t1", "ATGC")
        == "n1"
    )
    allele_files = allele_writer.write()
    fasta_lines = allele_files["dnaN"].read_text().splitlines()
    assert len(fasta_lines) == 2
    assert fasta_lines[0] == ">dnaN_n1 sample=iso_A_>evil_n9_sample=x__1"
    assert fasta_lines[1] == "ATGC"

    alleles, _ = NovelDataReader(tmp_path).read_all()
    assert alleles["dnaN"][0].samples == ["iso_A_>evil_n9_sample=x__1"]

    profile_writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
    assert profile_writer.add_profile("", {"dnaN": "n1", "gyrB": "5"}) is None
    assert profile_writer.add_profile(" \t\r\n ", {"dnaN": "n1", "gyrB": "5"}) is None
    assert (
        profile_writer.add_profile(
            "iso A\tb\nc\rd",
            {"dnaN": "n1\t9", "gyrB": "5\nN9\tevil\t1\t1\r"},
        )
        == "N1"
    )
    profile_path = profile_writer.write()
    assert profile_path is not None
    tsv_lines = profile_path.read_text().splitlines()
    assert len(tsv_lines) == 2
    assert tsv_lines[1].split("\t") == [
        "N1",
        "iso_A_b_c_d",
        "n1_9",
        "5_N9_evil_1_1_",
    ]


# ---------------------------------------------------------------------------
# 4. Only exact & sequenced novel calls recorded; closest/partial/unsequenced -> "-"
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("call_type", "novel_seq", "is_complete"),
    [
        ("closest", None, True),
        ("partial", None, True),
        ("partial", None, False),
        ("novel", None, True),
        ("novel", "", True),
        ("novel", "---", True),
    ],
)
def test_collect_novel_typing_results_never_records_template_allele_id(
    caplog: pytest.LogCaptureFixture,
    call_type: str,
    novel_seq: str | None,
    is_complete: bool,
    tmp_path: Path,
) -> None:
    recorded_profiles: list[dict[str, str]] = []

    class _SpyProfileWriter:
        def add_profile(self, *, sample: str, allele_calls: dict[str, str]) -> None:
            recorded_profiles.append(dict(allele_calls))
            return None

    real_allele_writer = NovelAlleleWriter(tmp_path)
    result = SimpleNamespace(
        sample_id="s1",
        st=None,
        is_complete=is_complete,
        has_conflicting_multicopy=False,
        locus_calls={
            "dnaN": SimpleNamespace(
                call_type=call_type, allele_id="99", novel_sequence=novel_seq
            ),
            "gyrB": SimpleNamespace(
                call_type="exact", allele_id="5", novel_sequence=None
            ),
        },
    )

    test_logger = logging.getLogger("test.novel.p0")
    with caplog.at_level(logging.WARNING, logger="test.novel.p0"):
        collect_novel_typing_results(
            results=[result],
            allele_writer=real_allele_writer,
            profile_writer=_SpyProfileWriter(),
            logger=test_logger,
        )

    assert any(rec.levelno == logging.WARNING for rec in caplog.records)
    if is_complete:
        assert recorded_profiles == [{"dnaN": "-", "gyrB": "5"}]
    else:
        assert recorded_profiles == []
    assert real_allele_writer.write() == {}


def test_collect_novel_typing_results_noop_when_writers_disabled(
    caplog: pytest.LogCaptureFixture,
) -> None:
    result = SimpleNamespace(
        sample_id="s1",
        st=None,
        is_complete=True,
        has_conflicting_multicopy=False,
        locus_calls={
            "dnaN": SimpleNamespace(
                call_type="closest", allele_id="99", novel_sequence=None
            )
        },
    )
    test_logger = logging.getLogger("test.novel.noop")
    with caplog.at_level(logging.WARNING, logger="test.novel.noop"):
        collect_novel_typing_results(
            results=[result],
            allele_writer=None,
            profile_writer=None,
            logger=test_logger,
        )
    assert caplog.records == []


def test_collect_novel_logs_bare_id_on_duplicate(
    caplog: pytest.LogCaptureFixture, tmp_path: Path
) -> None:
    writer = NovelAlleleWriter(tmp_path)
    results = [
        SimpleNamespace(
            sample_id=sid,
            st=None,
            is_complete=True,
            has_conflicting_multicopy=False,
            locus_calls={
                "dnaN": SimpleNamespace(
                    call_type="novel", allele_id="9", novel_sequence="ATGC"
                )
            },
        )
        for sid in ("s1", "s2")
    ]
    test_logger = logging.getLogger("test.novel.dup")
    with caplog.at_level(logging.DEBUG, logger="test.novel.dup"):
        collect_novel_typing_results(
            results=results,
            allele_writer=writer,
            profile_writer=None,
            logger=test_logger,
        )
    messages = [rec.getMessage() for rec in caplog.records]
    assert all("dnaN_dnaN_" not in msg for msg in messages)
    assert "Assigned dnaN_n1 to sample s2" in messages


def test_utils_extract_json_excludes_non_exact_and_dedups_shared_novel(
    caplog: pytest.LogCaptureFixture, tmp_path: Path
) -> None:
    payload = [
        {
            "sample_id": "s_closest",
            "st": None,
            "allele_calls": {
                "dnaN": {"allele_id": "99", "call_type": "closest"},
                "gyrB": {"allele_id": "5", "call_type": "exact"},
            },
        },
        {
            "sample_id": "s_partial_legacy",
            "st": None,
            "allele_calls": {
                "dnaN": {"allele_id": "88", "call_type": "partial"},
                "gyrB": {"allele_id": "5", "call_type": "exact"},
            },
        },
        {
            "sample_id": "s_novel_noseq",
            "st": None,
            "allele_calls": {
                "dnaN": {
                    "allele_id": "77",
                    "call_type": "novel",
                    "novel_sequence": None,
                },
                "gyrB": {"allele_id": "5", "call_type": "exact"},
            },
        },
        {
            "sample_id": "s_novel_gap",
            "st": None,
            "allele_calls": {
                "dnaN": {
                    "allele_id": "66",
                    "call_type": "novel",
                    "novel_sequence": "----",
                },
                "gyrB": {"allele_id": "5", "call_type": "exact"},
            },
        },
        {
            "sample_id": "s_ok_1",
            "st": None,
            "allele_calls": {
                "dnaN": {
                    "allele_id": "10",
                    "call_type": "novel",
                    "novel_sequence": "ATGCATGC",
                },
                "gyrB": {"allele_id": "5", "call_type": "exact"},
            },
        },
        {
            "sample_id": "s_ok_2",
            "st": None,
            "allele_calls": {
                "dnaN": {
                    "allele_id": "10",
                    "call_type": "novel",
                    "novel_sequence": "ATGCATGC",
                },
                "gyrB": {"allele_id": "5", "call_type": "exact"},
            },
        },
    ]
    json_path = tmp_path / "results.json"
    json_path.write_text(json.dumps(payload))
    out_dir = tmp_path / "novel"

    extract_logger = logging.getLogger("gmlst.commands.utils_extract")
    extract_logger.addHandler(caplog.handler)
    try:
        with caplog.at_level(logging.WARNING, logger="gmlst.commands.utils_extract"):
            result = CliRunner().invoke(
                main,
                [
                    "utils",
                    "extract",
                    "-i",
                    str(json_path),
                    "--novel-allele",
                    "--novel-profile",
                    "--data-dir",
                    str(out_dir),
                ],
            )
    finally:
        extract_logger.removeHandler(caplog.handler)

    assert result.exit_code == 0, result.output
    assert len(caplog.records) >= 4
    assert all(rec.levelno == logging.WARNING for rec in caplog.records)
    profile_text = (out_dir / "profiles_novel.txt").read_text()
    assert profile_text == (
        "ST\tsample\tdnaN\tgyrB\nN1\ts_ok_1\tn1\t5\nN1\ts_ok_2\tn1\t5\n"
    )
    assert "dnaN_n1" not in profile_text

    # Empty allele_calls dict must not emit an empty-locus profiles_novel.txt.
    empty_json = tmp_path / "empty.json"
    empty_json.write_text(json.dumps([{"sample_id": "s0", "allele_calls": {}}]))
    empty_out = tmp_path / "empty_novel"
    empty_res = CliRunner().invoke(
        main,
        [
            "utils",
            "extract",
            "-i",
            str(empty_json),
            "--novel-profile",
            "--data-dir",
            str(empty_out),
        ],
    )
    assert empty_res.exit_code == 0
    assert not (empty_out / "profiles_novel.txt").exists()


def test_utils_extract_tsv_retyping_skips_closest_and_keeps_shared_novel(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    tmp_path: Path,
) -> None:
    samples_dir = tmp_path / "samples"
    samples_dir.mkdir()
    for name in ("s_closest", "s_ok_1", "s_ok_2"):
        (samples_dir / f"{name}.fasta").write_text(">c\nATGC\n")

    tsv = tmp_path / "results.tsv"
    tsv.write_text(
        "sample\tST\tdnaN\tgyrB\n"
        "s_closest\t-\t~99\t5\n"
        "s_ok_1\t-\t~10\t5\n"
        "s_ok_2\t-\t~10\t5\n"
    )

    dna_tfa = tmp_path / "dnaN.tfa"
    dna_tfa.write_text(">dnaN_1\nATGC\n")
    gyr_tfa = tmp_path / "gyrB.tfa"
    gyr_tfa.write_text(">gyrB_5\nGCGC\n")
    scheme = Scheme(
        name="ecoli_1",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": dna_tfa, "gyrB": gyr_tfa},
        profile_file=None,
    )
    monkeypatch.setattr(DatabaseCache, "ensure_scheme", lambda *_a, **_k: scheme)

    def _exact_gyrb() -> LocusCall:
        return LocusCall(
            locus="gyrB",
            allele_id="5",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch("gyrB", "5", 100.0, 1.0),
        )

    def _fake_run_typing(**_kwargs: object) -> list[STResult]:
        return [
            STResult(
                sample_id="s_closest",
                scheme="ecoli_1",
                st=None,
                locus_calls={
                    "dnaN": LocusCall("dnaN", "99", "closest", 0.98),
                    "gyrB": _exact_gyrb(),
                },
                backend="blastn",
                runtime_seconds=0.01,
            ),
            STResult(
                sample_id="s_ok_1",
                scheme="ecoli_1",
                st=None,
                locus_calls={
                    "dnaN": LocusCall(
                        "dnaN", "10", "novel", 0.9, novel_sequence="ATGCATGC"
                    ),
                    "gyrB": _exact_gyrb(),
                },
                backend="blastn",
                runtime_seconds=0.01,
            ),
            STResult(
                sample_id="s_ok_2",
                scheme="ecoli_1",
                st=None,
                locus_calls={
                    "dnaN": LocusCall(
                        "dnaN", "10", "novel", 0.9, novel_sequence="ATGCATGC"
                    ),
                    "gyrB": _exact_gyrb(),
                },
                backend="blastn",
                runtime_seconds=0.01,
            ),
        ]

    monkeypatch.setattr("gmlst.core.run_typing", _fake_run_typing)
    out_dir = tmp_path / "novel_out"
    cache_dir = tmp_path / "cache"

    extract_logger = logging.getLogger("gmlst.commands.utils_extract")
    extract_logger.addHandler(caplog.handler)
    try:
        with caplog.at_level(logging.WARNING, logger="gmlst.commands.utils_extract"):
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
                    "--cache-dir",
                    str(cache_dir),
                ],
            )
    finally:
        extract_logger.removeHandler(caplog.handler)

    assert result.exit_code == 0, result.output
    assert any("closest" in rec.getMessage() for rec in caplog.records)
    assert (out_dir / "profiles_novel.txt").read_text() == (
        "ST\tsample\tdnaN\tgyrB\nN1\ts_ok_1\tn1\t5\nN1\ts_ok_2\tn1\t5\n"
    )


# ---------------------------------------------------------------------------
# 5. scheme update-custom locking and collision-free ST numbering
# ---------------------------------------------------------------------------


def test_merge_custom_scheme_update_metadata_uses_max_st_not_length() -> None:
    assert max_novel_st_number(["N1", "N1", "N-old", "N12", "12"]) == 12
    meta = {
        "novel_profiles": ["N1", "N1"],
        "novel_alleles": {"dnaN": ["n1"]},
        "last_allele_number": {"dnaN": 1},
    }
    updated = merge_custom_scheme_update_metadata(
        meta,
        last_allele_numbers={"dnaN": 2},
        current_st_num=2,
        novel_alleles={"dnaN": [SimpleNamespace(allele_id="n2")]},
        updated_at="2026-01-02T00:00:00Z",
    )
    assert updated["novel_profiles"] == ["N1", "N1", "N2"]
    assert meta["novel_profiles"] == ["N1", "N1"]


def test_update_custom_reads_metadata_inside_lock(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    cache_dir = tmp_path / "cache"
    cache = DatabaseCache(cache_dir)
    scheme_dir = cache.scheme_dir("custom_1", provider="local")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "dnaN.tfa").write_text(">dnaN_1\nATGC\n")
    (scheme_dir / "custom_1.txt").write_text("ST\tdnaN\n1\t1\nN1\tn1\n")
    cache.write_scheme_metadata(
        "custom_1",
        "local",
        {
            "scheme": "custom_1",
            "loci": ["dnaN"],
            "last_allele_number": {"dnaN": 1},
            "novel_profiles": ["N1"],
            "novel_alleles": {"dnaN": ["n1"]},
        },
    )

    data_dir = tmp_path / "batch1"
    data_dir.mkdir()
    (data_dir / "dnaN_novel.fasta").write_text(">dnaN_n1 sample=s2\nATGCA\n")

    lock_held = False
    events: list[str] = []

    @contextlib.contextmanager
    def _spy_lock(_cache: DatabaseCache) -> Iterator[None]:
        nonlocal lock_held
        events.append("lock_enter")
        lock_held = True
        try:
            yield
        finally:
            lock_held = False
            events.append("lock_exit")

    real_get_meta = DatabaseCache.get_scheme_metadata

    def _spy_get_meta(
        self: DatabaseCache, scheme: str, provider: str = "pubmlst"
    ) -> dict[str, object] | None:
        events.append(f"get_meta:locked={lock_held}")
        return real_get_meta(self, scheme, provider)

    monkeypatch.setattr(scheme_custom, "_locked_local_catalog", _spy_lock)
    monkeypatch.setattr(DatabaseCache, "get_scheme_metadata", _spy_get_meta)

    result = CliRunner().invoke(
        main,
        [
            "scheme",
            "update-custom",
            "custom_1",
            "--data-dir",
            str(data_dir),
            "--cache-dir",
            str(cache_dir),
        ],
    )

    assert result.exit_code == 0, result.output
    assert events == ["lock_enter", "get_meta:locked=True", "lock_exit"]


def test_update_custom_multi_sample_multi_round_no_st_collisions(
    tmp_path: Path,
) -> None:
    cache_dir = tmp_path / "cache"
    cache = DatabaseCache(cache_dir)
    scheme_dir = cache.scheme_dir("custom_1", provider="local")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "dnaN.tfa").write_text(">dnaN_1\nAAAA\n>dnaN_n1 sample=s1 s2\nAAAT\n")
    (scheme_dir / "custom_1.txt").write_text("ST\tdnaN\n1\t1\nN1\tn1\nN1\tn1\n")
    cache.write_scheme_metadata(
        "custom_1",
        "local",
        {
            "scheme": "custom_1",
            "loci": ["dnaN"],
            "last_allele_number": {"dnaN": 1},
            # Two samples shared N1 during `scheme create` (len=2, max=1).
            "novel_profiles": ["N1", "N1"],
            "novel_alleles": {"dnaN": ["n1"]},
        },
    )

    # Round 1: single novel profile (must become N2 and persist N2 in metadata).
    batch1 = tmp_path / "batch1"
    batch1.mkdir()
    (batch1 / "dnaN_novel.fasta").write_text(">dnaN_n1 sample=s3\nAAAC\n")
    (batch1 / "profiles_novel.txt").write_text("ST\tsample\tdnaN\nN1\ts3\tn1\n")

    runner = CliRunner()
    r1 = runner.invoke(
        main,
        [
            "scheme",
            "update-custom",
            "custom_1",
            "--data-dir",
            str(batch1),
            "--cache-dir",
            str(cache_dir),
        ],
    )
    assert r1.exit_code == 0, r1.output

    # Round 2: two samples sharing N1 plus one distinct N2.
    batch2 = tmp_path / "batch2"
    batch2.mkdir()
    (batch2 / "dnaN_novel.fasta").write_text(
        ">dnaN_n1 sample=s4 s5\nAAAG\n>dnaN_n2 sample=s6\nAATA\n"
    )
    (batch2 / "profiles_novel.txt").write_text(
        "ST\tsample\tdnaN\nN1\ts4\tn1\nN1\ts5\tn1\nN2\ts6\tn2\n"
    )
    r2 = runner.invoke(
        main,
        [
            "scheme",
            "update-custom",
            "custom_1",
            "--data-dir",
            str(batch2),
            "--cache-dir",
            str(cache_dir),
        ],
    )
    assert r2.exit_code == 0, r2.output

    # Round 3: malformed batch where two DIFFERENT profiles reuse label N1.
    batch3 = tmp_path / "batch3"
    batch3.mkdir()
    (batch3 / "dnaN_novel.fasta").write_text(
        ">dnaN_n1 sample=s7\nAATC\n>dnaN_n2 sample=s8\nAATG\n"
    )
    (batch3 / "profiles_novel.txt").write_text(
        "ST\tsample\tdnaN\nN1\ts7\tn1\nN1\ts8\tn2\n"
    )
    r3 = runner.invoke(
        main,
        [
            "scheme",
            "update-custom",
            "custom_1",
            "--data-dir",
            str(batch3),
            "--cache-dir",
            str(cache_dir),
        ],
    )
    assert r3.exit_code == 0, r3.output

    rows = (scheme_dir / "custom_1.txt").read_text().splitlines()
    assert rows == [
        "ST\tdnaN",
        "1\t1",
        "N1\tn1",
        "N1\tn1",
        "N2\tn2",
        "N3\tn3",
        "N3\tn3",
        "N4\tn4",
        "N5\tn5",
        "N6\tn6",
    ]
    # Verify every distinct ST maps to a single allele profile (no collision).
    st_to_alleles: dict[str, set[str]] = {}
    for row in rows[1:]:
        st_val, allele_val = row.split("\t")
        st_to_alleles.setdefault(st_val, set()).add(allele_val)
    assert all(len(alleles) == 1 for alleles in st_to_alleles.values())

    meta = cache.get_scheme_metadata("custom_1", "local")
    assert meta is not None
    assert meta["novel_profiles"] == ["N1", "N1", "N2", "N3", "N4", "N5", "N6"]


def test_update_custom_respects_existing_profile_file_st_when_meta_lags(
    tmp_path: Path,
) -> None:
    cache_dir = tmp_path / "cache"
    cache = DatabaseCache(cache_dir)
    scheme_dir = cache.scheme_dir("custom_1", provider="local")
    scheme_dir.mkdir(parents=True)
    (scheme_dir / "dnaN.tfa").write_text(
        ">dnaN_1\nAAAA\n>dnaN_n1\nAAAT\n>dnaN_n2\nAAAC\n"
    )
    # Legacy scheme: N2 is already in custom_1.txt, even though metadata only has N1.
    (scheme_dir / "custom_1.txt").write_text("ST\tdnaN\n1\t1\nN1\tn1\nN1\tn1\nN2\tn2\n")
    cache.write_scheme_metadata(
        "custom_1",
        "local",
        {
            "scheme": "custom_1",
            "loci": ["dnaN"],
            "last_allele_number": {"dnaN": 2},
            "novel_profiles": ["N1", "N1"],
            "novel_alleles": {"dnaN": ["n1", "n2"]},
        },
    )

    batch = tmp_path / "batch"
    batch.mkdir()
    (batch / "dnaN_novel.fasta").write_text(">dnaN_n1 sample=s4\nAAAG\n")
    (batch / "profiles_novel.txt").write_text("ST\tsample\tdnaN\nN1\ts4\tn1\n")

    result = CliRunner().invoke(
        main,
        [
            "scheme",
            "update-custom",
            "custom_1",
            "--data-dir",
            str(batch),
            "--cache-dir",
            str(cache_dir),
        ],
    )
    assert result.exit_code == 0, result.output
    assert (scheme_dir / "custom_1.txt").read_text().splitlines()[-1] == "N3\tn3"
