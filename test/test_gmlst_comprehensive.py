"""End-to-end CLI smoke and catalog integrity tests."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from typing import Any

import gmlst


def run_command(cmd: list[str], timeout: int = 30) -> subprocess.CompletedProcess[str]:
    return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)


def gmlst_cmd(*args: str) -> list[str]:
    return [sys.executable, "-m", "gmlst", *args]


def _parse_json_envelope(stdout: str) -> dict[str, Any]:
    payload = json.loads(stdout)
    assert isinstance(payload, dict), f"Expected JSON object, got {type(payload)}"
    assert "schema_version" in payload and "data" in payload
    return payload


def _parse_rich_table_column(stdout: str, column_header: str) -> list[str]:
    """Extract non-empty data cells from the named Rich table column."""
    header_idx: int | None = None
    cells: list[str] = []
    for line in stdout.splitlines():
        if not line.startswith("│"):
            continue
        parts = [part.strip() for part in line.split("│")]
        if header_idx is None:
            for idx, cell in enumerate(parts):
                if cell == column_header:
                    header_idx = idx
                    break
            continue
        if header_idx < len(parts) and parts[header_idx]:
            cells.append(parts[header_idx])
    assert header_idx is not None, (
        f"Column header {column_header!r} not found in rendered table"
    )
    return cells


def test_basic_commands() -> None:
    result = run_command(gmlst_cmd("--help"))
    assert result.returncode == 0, f"Help failed: {result.stderr}"
    assert "gmlst" in result.stdout, "Help output should mention gmlst"
    for subcommand in ("mlst", "cgmlst", "scheme", "visual", "utils", "config"):
        assert subcommand in result.stdout, (
            f"Expected subcommand {subcommand!r} in --help output"
        )

    result = run_command(gmlst_cmd("--version"))
    assert result.returncode == 0, f"Version failed: {result.stderr}"
    assert gmlst.__version__ in result.stdout, (
        f"Expected version {gmlst.__version__!r} in stdout: {result.stdout!r}"
    )

    result = run_command(gmlst_cmd("invalidcmd"))
    assert result.returncode == 2, (
        f"Invalid command should exit 2, got {result.returncode}"
    )
    assert "No such command" in result.stderr
    assert "invalidcmd" in result.stderr


def test_scheme_listing() -> None:
    providers = ["pubmlst", "pasteur", "enterobase", "cgmlst"]
    provider_counts: dict[str, int] = {}

    for provider in providers:
        table_res = run_command(
            gmlst_cmd("scheme", "list", "-p", provider),
            timeout=60,
        )
        assert table_res.returncode == 0, (
            f"List schemes failed for {provider}: {table_res.stderr}"
        )
        assert f"Provider: {provider}" in table_res.stdout
        assert "total)" in table_res.stdout
        table_providers = _parse_rich_table_column(table_res.stdout, "Provider")
        assert table_providers, f"No table rows rendered for {provider}"
        assert all(cell == provider for cell in table_providers), (
            f"Unexpected provider values in {provider} table: {set(table_providers)}"
        )

        json_res = run_command(
            gmlst_cmd("scheme", "list", "-p", provider, "--format", "json"),
            timeout=60,
        )
        assert json_res.returncode == 0, (
            f"JSON list failed for {provider}: {json_res.stderr}"
        )
        envelope = _parse_json_envelope(json_res.stdout)
        items = envelope["data"]
        assert isinstance(items, list) and len(items) > 0, (
            f"Expected non-empty catalog for {provider}"
        )
        assert all(item["provider"] == provider for item in items)
        provider_counts[provider] = len(items)

        if provider in ("enterobase", "cgmlst"):
            cg_table = run_command(
                gmlst_cmd("scheme", "list", "-p", provider, "--type", "cgmlst"),
                timeout=60,
            )
            assert cg_table.returncode == 0, (
                f"cgmlst filter failed for {provider}: {cg_table.stderr}"
            )
            assert "Type: CGMLST" in cg_table.stdout
            cg_types = _parse_rich_table_column(cg_table.stdout, "Type")
            assert cg_types and all(cell == "cgmlst" for cell in cg_types)

            cg_json = run_command(
                gmlst_cmd(
                    "scheme",
                    "list",
                    "-p",
                    provider,
                    "--type",
                    "cgmlst",
                    "--format",
                    "json",
                ),
                timeout=60,
            )
            assert cg_json.returncode == 0, cg_json.stderr
            cg_items = _parse_json_envelope(cg_json.stdout)["data"]
            assert len(cg_items) > 0, f"No cgmlst schemes returned for {provider}"
            assert all(
                item["provider"] == provider and item["scheme_type"] == "cgmlst"
                for item in cg_items
            )

    all_table = run_command(
        gmlst_cmd("scheme", "list", "--provider", "all"),
        timeout=120,
    )
    assert all_table.returncode == 0, f"List all providers failed: {all_table.stderr}"
    expected_total = sum(provider_counts.values())
    assert f"({expected_total} total)" in all_table.stdout

    all_json = run_command(
        gmlst_cmd("scheme", "list", "--provider", "all", "--format", "json"),
        timeout=120,
    )
    assert all_json.returncode == 0, all_json.stderr
    all_items = _parse_json_envelope(all_json.stdout)["data"]
    assert len(all_items) == expected_total
    assert {item["provider"] for item in all_items} == set(providers)


def test_scheme_uniqueness() -> None:
    json_res = run_command(
        gmlst_cmd("scheme", "list", "--provider", "all", "--format", "json"),
        timeout=120,
    )
    assert json_res.returncode == 0, (
        f"Scheme uniqueness check failed: {json_res.stderr}"
    )
    items = _parse_json_envelope(json_res.stdout)["data"]
    scheme_names = [str(item["scheme_name"]) for item in items]
    assert len(scheme_names) >= 200, (
        f"Expected full catalog (>=200 schemes), got {len(scheme_names)}"
    )

    seen: set[str] = set()
    duplicates: list[str] = []
    for name in scheme_names:
        if name in seen:
            duplicates.append(name)
        seen.add(name)

    assert not duplicates, f"Duplicate scheme names found: {duplicates[:5]}"

    # Also confirm the default Rich table renders actual Scheme column rows.
    table_res = run_command(
        gmlst_cmd("scheme", "list", "--provider", "all"),
        timeout=120,
    )
    assert table_res.returncode == 0, table_res.stderr
    rendered_scheme_cells = _parse_rich_table_column(table_res.stdout, "Scheme")
    assert len(rendered_scheme_cells) >= len(scheme_names)


def test_cgmlst_schemes() -> None:
    table_res = run_command(
        gmlst_cmd("scheme", "list", "-p", "cgmlst", "--type", "cgmlst"),
        timeout=60,
    )
    assert table_res.returncode == 0, (
        f"cgmlst scheme listing failed: {table_res.stderr}"
    )
    assert "Provider: cgmlst" in table_res.stdout
    assert "Type: CGMLST" in table_res.stdout

    expected = ["senterica", "ecoli", "abaumannii"]
    for exp in expected:
        assert exp in table_res.stdout.lower(), f"Expected {exp} in cgmlst schemes"

    json_res = run_command(
        gmlst_cmd(
            "scheme", "list", "-p", "cgmlst", "--type", "cgmlst", "--format", "json"
        ),
        timeout=60,
    )
    assert json_res.returncode == 0, json_res.stderr
    items = _parse_json_envelope(json_res.stdout)["data"]
    assert len(items) >= len(expected)
    assert all(
        item["provider"] == "cgmlst"
        and item["scheme_type"] == "cgmlst"
        and isinstance(item["n_loci"], int)
        and item["n_loci"] > 0
        for item in items
    )
    names = [str(item["scheme_name"]).lower() for item in items]
    for exp in expected:
        assert any(exp in name for name in names), (
            f"Expected scheme matching {exp!r} in cgmlst JSON catalog"
        )


def test_naming_conventions() -> None:
    json_res = run_command(
        gmlst_cmd("scheme", "list", "--provider", "all", "--format", "json"),
        timeout=120,
    )
    assert json_res.returncode == 0, (
        f"Naming convention check failed: {json_res.stderr}"
    )
    items = _parse_json_envelope(json_res.stdout)["data"]
    scheme_names = [str(item["scheme_name"]) for item in items]
    assert len(scheme_names) >= 200, (
        f"Expected full catalog (>=200 schemes), got {len(scheme_names)}"
    )

    bad_spp = [
        name
        for name in scheme_names
        if "spp" in name.lower() and not name.startswith("spp")
    ]
    assert not bad_spp, f"Names with 'spp' suffix found: {bad_spp[:5]}"

    invalid_chars = [
        name for name in scheme_names if not re.fullmatch(r"[a-z0-9][a-z0-9_.-]*", name)
    ]
    assert not invalid_chars, (
        f"Scheme names violate naming convention: {invalid_chars[:5]}"
    )

    # Verify the rendered Rich table's actual Scheme column (not Status column).
    table_res = run_command(
        gmlst_cmd("scheme", "list", "--provider", "all"),
        timeout=120,
    )
    assert table_res.returncode == 0, table_res.stderr
    rendered_schemes = _parse_rich_table_column(table_res.stdout, "Scheme")
    assert len(rendered_schemes) >= len(scheme_names)
    assert any("_" in cell for cell in rendered_schemes), (
        "Scheme column cells did not contain expected scheme identifiers"
    )
    bad_rendered = [
        cell
        for cell in rendered_schemes
        if "spp" in cell.lower() and not cell.lower().startswith("spp")
    ]
    assert not bad_rendered, f"Rendered Scheme column had 'spp': {bad_rendered[:5]}"


def test_error_handling() -> None:
    result = run_command(gmlst_cmd("scheme", "list", "-p", "cgmlst", "--type", "mlst"))
    assert result.returncode == 0, f"Unexpected non-zero exit: {result.stderr}"
    assert result.stdout == ""
    assert "No schemes found" in result.stderr, (
        f"Empty filter result should report no schemes on stderr: {result.stderr!r}"
    )

    result = run_command(gmlst_cmd("scheme", "list", "-p", "invalid_provider"))
    assert result.returncode == 2, (
        f"Invalid provider should exit 2, got {result.returncode}"
    )
    assert "Invalid value" in result.stderr
    assert "invalid_provider" in result.stderr
