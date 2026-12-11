from __future__ import annotations

import json
from pathlib import Path
from typing import cast

import pytest
from click.testing import CliRunner

from gmlst.cli import main
from gmlst.visual.app import create_visual_app
from gmlst.visual.mst import build_mst_from_tsv
from gmlst.visual.mst_shared import (
    _MAX_LOCI_COUNT,
    _MAX_SAMPLE_COUNT,
    MstNode,
    pack_profiles,
    validate_tsv_scale,
)


def test_root_help_shows_visual_group() -> None:
    runner = CliRunner()
    result = runner.invoke(main, ["--help"])
    assert result.exit_code == 0
    assert "visual" in result.output


def test_visual_group_shows_web_subcommand() -> None:
    runner = CliRunner()
    result = runner.invoke(main, ["visual", "--help"])
    assert result.exit_code == 0
    assert "Launch interactive visualization tools" in result.output
    assert "web" in result.output
    assert "mst" in result.output
    assert "matrix" in result.output
    assert "heatmap" in result.output
    assert "compare" in result.output
    assert "locus-diff" in result.output
    assert "export" in result.output


def test_visual_web_help_options() -> None:
    runner = CliRunner()
    result = runner.invoke(main, ["visual", "web", "--help"])
    assert result.exit_code == 0
    assert (
        "Run the local web UI for Grapetree-style MST visualization." in result.output
    )
    assert "--host" in result.output
    assert "--port" in result.output
    assert "--open-browser" in result.output


def test_visual_mst_subcommand_outputs_json_payload() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = "profiles.tsv"
        Path(input_path).write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(main, ["visual", "mst", "--input", input_path])

    assert result.exit_code == 0
    payload = json.loads(result.output)
    assert payload["schema_version"] == "gmlst-visual-mst-v1"
    data = payload["data"]
    assert len(data["nodes"]) == 2
    assert len(data["edges"]) == 1
    assert data["metadata_fields"] == ["SCHEME", "ST"]
    assert data["aggregate_profiles"] is True


def test_visual_mst_format_summary_outputs_compact_digest() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = "profiles.tsv"
        Path(input_path).write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                    "s3\tvpa\t13\t2\t2",
                ]
            )
        )

        result = runner.invoke(
            main, ["visual", "mst", "--input", input_path, "--format", "summary"]
        )

    assert result.exit_code == 0
    payload = json.loads(result.output)
    assert payload["schema_version"] == "gmlst-visual-mst-summary-v1"
    data = payload["data"]
    assert data["sample_count"] == 3
    assert "mst_summary" in data
    assert "clusters" in data
    assert data["method"] == "grapetree_classic"
    assert data["include_missing"] is False
    assert data["aggregate_profiles"] is True
    assert data["cluster_edge_threshold"] == 15
    assert data["outlier_weight"] == 50
    assert data["cluster_count"] == 0
    assert data["unclustered_samples"] == 3
    assert data["truncated"] is False


def test_visual_mst_format_summary_flags_truncated_cluster_cap() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        header = "\t".join(["FILE", "SCHEME", "ST", *[f"L{i}" for i in range(16)]])
        lines = [header]
        for group in range(21):
            allele = str(group + 1)
            for member in range(5):
                lines.append(
                    "\t".join([f"g{group}s{member}", "vpa", allele, *[allele] * 16])
                )
        input_path = "profiles.tsv"
        Path(input_path).write_text("\n".join(lines))

        result = runner.invoke(
            main,
            [
                "visual",
                "mst",
                "--input",
                input_path,
                "--format",
                "summary",
                "--no-aggregate-profiles",
            ],
        )

    assert result.exit_code == 0
    payload = json.loads(result.output)
    data = payload["data"]
    assert data["sample_count"] == 105
    assert data["aggregate_profiles"] is False
    assert data["truncated"] is True
    assert data["cluster_count"] == 20
    assert len(data["clusters"]) == 20
    assert data["unclustered_samples"] == 5


def test_visual_mst_subcommand_reads_input_from_stdin_dash() -> None:
    runner = CliRunner()
    result = runner.invoke(
        main,
        ["visual", "mst", "--input", "-"],
        input="FILE\tSCHEME\tST\tL1\ns1\tvpa\t1\t1\n",
    )

    assert result.exit_code == 0
    payload = json.loads(result.output)
    assert payload["schema_version"] == "gmlst-visual-mst-v1"
    data = payload["data"]
    assert len(data["nodes"]) == 1
    assert data["edges"] == []
    assert data["metadata_fields"] == ["SCHEME", "ST"]


@pytest.mark.parametrize(
    ("command_args", "expected_header"),
    [
        (["matrix", "--input", "-", "--format", "tsv"], "sample_id\ts1\ts2"),
        (
            ["heatmap", "--input", "-", "--format", "tsv", "--no-aggregate-profiles"],
            "sample_id\tL1\tL2",
        ),
        (
            [
                "locus-diff",
                "--input",
                "-",
                "--left-label",
                "s1",
                "--right-label",
                "s2",
                "--format",
                "tsv",
            ],
            "locus\tleft\tright\ttype",
        ),
    ],
)
def test_visual_subcommands_read_input_from_stdin_dash(
    command_args: list[str], expected_header: str
) -> None:
    runner = CliRunner()
    result = runner.invoke(
        main,
        ["visual", *command_args],
        input="FILE\tSCHEME\tST\tL1\tL2\ns1\tvpa\t11\t1\t1\ns2\tvpa\t12\t1\t2\n",
    )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == expected_header


def test_visual_compare_subcommand_reads_left_from_stdin_dash() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        right_path = Path("right.tsv")
        right_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t21\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            ["visual", "compare", "--left", "-", "--right", str(right_path)],
            input="\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            ),
        )

    assert result.exit_code == 0
    payload = json.loads(result.output)
    assert payload["schema_version"] == "gmlst-visual-compare-v1"
    assert payload["data"]["summary"]["matched_samples"] == 2
    assert payload["data"]["summary"]["different_st"] == 1


def test_visual_mst_subcommand_empty_stdin_matches_empty_file_error() -> None:
    runner = CliRunner()
    stdin_result = runner.invoke(main, ["visual", "mst", "--input", "-"], input="")
    with runner.isolated_filesystem():
        empty_path = Path("empty.tsv")
        empty_path.write_text("")
        file_result = runner.invoke(main, ["visual", "mst", "--input", str(empty_path)])

    assert stdin_result.exit_code == 2
    assert stdin_result.exit_code == file_result.exit_code
    assert stdin_result.output == file_result.output
    assert "No TSV content provided" in stdin_result.output


def test_visual_compare_subcommand_writes_output_file() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        left_path = Path("left.tsv")
        right_path = Path("right.tsv")
        out_path = Path("comparison.json")

        left_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )
        right_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t21\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "compare",
                "--left",
                str(left_path),
                "--right",
                str(right_path),
                "--output",
                str(out_path),
            ],
        )

        payload = json.loads(out_path.read_text())

    assert result.exit_code == 0
    assert "Results written to" in result.output
    assert payload["schema_version"] == "gmlst-visual-compare-v1"
    assert payload["data"]["summary"]["matched_samples"] == 2
    assert payload["data"]["summary"]["different_st"] == 1


def test_visual_matrix_subcommand_supports_tsv_format() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "matrix",
                "--input",
                str(input_path),
                "--format",
                "tsv",
            ],
        )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == "sample_id\ts1\ts2"
    assert result.output.splitlines()[1] == "s1\t0\t1"
    assert result.output.splitlines()[2] == "s2\t1\t0"


def test_visual_mst_subcommand_supports_tsv_format() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "mst",
                "--input",
                str(input_path),
                "--format",
                "tsv",
            ],
        )

    assert result.exit_code == 0
    assert (
        result.output.splitlines()[0]
        == "source_label\ttarget_label\tweight\tasymmetric_weight"
    )
    assert result.output.splitlines()[1] == "s1\ts2\t1\t1"


def test_visual_compare_subcommand_supports_table_format() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        left_path = Path("left.tsv")
        right_path = Path("right.tsv")

        left_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )
        right_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t21\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "compare",
                "--left",
                str(left_path),
                "--right",
                str(right_path),
                "--format",
                "table",
            ],
        )

    assert result.exit_code == 0
    assert "matched_samples: 2" in result.output
    assert "different_st: 1" in result.output
    assert "sample_id" in result.output
    assert "s2" in result.output
    assert "different_st" in result.output


def test_visual_heatmap_subcommand_supports_tsv_format() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "heatmap",
                "--input",
                str(input_path),
                "--format",
                "tsv",
                "--no-aggregate-profiles",
            ],
        )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == "sample_id\tL1\tL2"
    assert result.output.splitlines()[1] == "s1\t1\t1"
    assert result.output.splitlines()[2] == "s2\t1\t2"


def test_visual_locus_diff_subcommand_supports_tsv_format() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2\tL3",
                    "s1\tvpa\t11\t1\t1\t1",
                    "s2\tvpa\t12\t1\t2\t3",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "locus-diff",
                "--input",
                str(input_path),
                "--left-label",
                "s1",
                "--right-label",
                "s2",
                "--format",
                "tsv",
            ],
        )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == "locus\tleft\tright\ttype"
    assert result.output.splitlines()[1] == "L2\t1\t2\tallele_difference"
    assert result.output.splitlines()[2] == "L3\t1\t3\tallele_difference"


def test_visual_export_subcommand_writes_matrix_json() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        output_path = Path("matrix-export.json")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "export",
                "--kind",
                "matrix",
                "--input",
                str(input_path),
                "--output",
                str(output_path),
            ],
        )
        payload = json.loads(output_path.read_text())

    assert result.exit_code == 0
    assert "Results written to" in result.output
    assert payload["schema_version"] == "gmlst-visual-export-v1"
    assert payload["kind"] == "matrix"
    assert payload["payload"]["labels"] == ["s1", "s2"]
    assert payload["payload"]["matrix"] == [[0, 1], [1, 0]]


def test_visual_export_subcommand_supports_matrix_tsv_stdout() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "export",
                "--kind",
                "matrix",
                "--input",
                str(input_path),
                "--format",
                "tsv",
            ],
        )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == "sample_id\ts1\ts2"
    assert result.output.splitlines()[1] == "s1\t0\t1"
    assert result.output.splitlines()[2] == "s2\t1\t0"


def test_visual_export_subcommand_supports_compare_table_stdout() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        left_path = Path("left.tsv")
        right_path = Path("right.tsv")
        left_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )
        right_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t21\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "export",
                "--kind",
                "compare",
                "--left",
                str(left_path),
                "--right",
                str(right_path),
                "--format",
                "table",
            ],
        )

    assert result.exit_code == 0
    assert "matched_samples: 2" in result.output
    assert "different_st: 1" in result.output
    assert "sample_id" in result.output


def test_visual_export_subcommand_supports_custom_schema_version() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        output_path = Path("matrix-export.json")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "export",
                "--kind",
                "matrix",
                "--input",
                str(input_path),
                "--schema-version",
                "custom-v2",
                "--output",
                str(output_path),
            ],
        )
        payload = json.loads(output_path.read_text())

    assert result.exit_code == 0
    assert payload["schema_version"] == "custom-v2"
    assert payload["kind"] == "matrix"


def test_visual_export_subcommand_supports_include_meta_for_matrix_tsv() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "export",
                "--kind",
                "matrix",
                "--input",
                str(input_path),
                "--format",
                "tsv",
                "--include-meta",
            ],
        )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == "sample_id\ts1\ts2\tSCHEME\tST"
    assert result.output.splitlines()[1] == "s1\t0\t1\tvpa\t11"


def test_visual_export_subcommand_supports_columns_projection() -> None:
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1\tL2",
                    "s1\tvpa\t11\t1\t1",
                    "s2\tvpa\t12\t1\t2",
                ]
            )
        )

        result = runner.invoke(
            main,
            [
                "visual",
                "export",
                "--kind",
                "matrix",
                "--input",
                str(input_path),
                "--format",
                "tsv",
                "--columns",
                "sample_id,s2",
            ],
        )

    assert result.exit_code == 0
    assert result.output.splitlines()[0] == "sample_id\ts2"
    assert result.output.splitlines()[1] == "s1\t1"
    assert result.output.splitlines()[2] == "s2\t0"


def test_build_mst_from_tsv_creates_tree_edges() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\t1\t2",
            "s3\tvpa\t-\t2\t2",
        ]
    )
    nodes, edges, metadata_fields = build_mst_from_tsv(tsv, include_missing=False)
    assert len(nodes) == 3
    assert len(edges) == 2
    assert all(edge["weight"] >= 0 for edge in edges)
    assert metadata_fields == ["SCHEME", "ST"]


def test_build_mst_from_tsv_single_sample_returns_no_edges() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t2",
        ]
    )
    nodes, edges, metadata_fields = build_mst_from_tsv(tsv, include_missing=False)
    assert nodes == [
        {
            "id": 0,
            "label": "s1",
            "meta": {"SCHEME": "vpa", "ST": "-"},
            "meta_breakdown": {"SCHEME": {"vpa": 1}, "ST": {"-": 1}},
            "profile_key": "1|2",
            "member_count": 1,
            "members": ["s1"],
        }
    ]
    assert edges == []
    assert metadata_fields == ["SCHEME", "ST"]


def test_build_mst_from_tsv_missing_penalty_toggle_changes_weights() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\tLNF\t1",
            "s3\tvpa\t-\t2\t1",
        ]
    )

    _, edges_without_penalty, _ = build_mst_from_tsv(tsv, include_missing=False)
    _, edges_with_penalty, _ = build_mst_from_tsv(tsv, include_missing=True)

    assert max(edge["weight"] for edge in edges_without_penalty) == 0
    assert max(edge["weight"] for edge in edges_with_penalty) == 1


def test_build_mst_grapetree_header_uses_first_column_as_sample() -> None:
    tsv = "\n".join(
        [
            "#Strain\tL1\tL2",
            "A\t1\t1",
            "B\t1\t1",
        ]
    )
    _, edges, _ = build_mst_from_tsv(
        tsv, include_missing=False, aggregate_profiles=False
    )
    assert len(edges) == 1
    assert edges[0]["weight"] == 0


def test_build_mst_accepts_csv_profile_input() -> None:
    csv_text = "\n".join(
        [
            "FILE,SCHEME,ST,L1,L2",
            "s1,vpa,-,1,1",
            "s2,vpa,-,1,2",
            "s3,vpa,-,2,2",
        ]
    )

    nodes, edges, metadata_fields = build_mst_from_tsv(csv_text, include_missing=False)

    assert len(nodes) == 3
    assert len(edges) == 2
    assert metadata_fields == ["SCHEME", "ST"]


def test_build_mst_restores_duplicate_profiles_as_zero_length_leaves() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "A\tvpa\t-\t1\t1",
            "B\tvpa\t-\t1\t1",
            "C\tvpa\t-\t1\t2",
        ]
    )

    nodes, edges, _ = build_mst_from_tsv(
        tsv, include_missing=False, aggregate_profiles=False
    )

    assert [node["label"] for node in nodes] == ["A", "B", "C"]
    assert len(edges) == 2
    assert {
        (edge["source_label"], edge["target_label"], edge["weight"]) for edge in edges
    } == {
        ("A", "B", 0),
        ("A", "C", 1),
    }


def test_build_mst_aggregate_profiles_collapses_duplicates_before_tree() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "A\tvpa\t-\t1\t1",
            "B\tvpa\t-\t1\t1",
            "C\tvpa\t-\t1\t2",
        ]
    )

    nodes, edges, _ = build_mst_from_tsv(
        tsv,
        include_missing=False,
        aggregate_profiles=True,
    )

    assert len(nodes) == 2
    assert nodes[0]["member_count"] == 2
    assert nodes[0]["members"] == ["A", "B"]
    assert len(edges) == 1
    assert edges[0]["weight"] == 1


def test_build_mst_edges_include_mismatch_loci_details() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "s1\tvpa\t-\t1\t1\t1",
            "s2\tvpa\t-\t1\t2\t3",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, include_missing=False)

    assert edges == [
        {
            "source": 0,
            "target": 1,
            "weight": 2,
            "asymmetric_weight": 2,
            "source_label": "s1",
            "target_label": "s2",
            "mismatch_count": 2,
            "mismatch_loci": ["L2", "L3"],
            "asymmetric_mismatch_loci": ["L2", "L3"],
        }
    ]


def test_asymmetric_branching_can_choose_more_central_parent_under_missing_data() -> (
    None
):
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "root\tvpa\t-\t1\t1\t1",
            "a\tvpa\t-\tLNF\t1\t2",
            "b\tvpa\t-\t1\t1\t2",
            "c\tvpa\t-\t1\t2\t2",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, method="edmonds", include_missing=False)

    assert {
        (
            edge["source_label"],
            edge["target_label"],
            edge["weight"],
            edge["asymmetric_weight"],
        )
        for edge in edges
    } == {
        ("b", "root", 1, 1),
        ("b", "a", 0, 0),
        ("b", "c", 1, 1),
    }


def test_asymmetric_edge_fields_capture_branching_direction() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "a\tvpa\t-\tLNF\t1",
            "b\tvpa\t-\t1\t1",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, method="edmonds", include_missing=False)

    assert edges == [
        {
            "source": 1,
            "target": 0,
            "weight": 0,
            "asymmetric_weight": 0,
            "source_label": "b",
            "target_label": "a",
            "mismatch_count": 0,
            "mismatch_loci": [],
            "asymmetric_mismatch_loci": [],
        }
    ]


def test_recrafting_prefers_more_resolved_equal_cost_parent() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "a\tvpa\t-\tLNF\t1\t1",
            "b\tvpa\t-\t1\t1\t1",
            "c\tvpa\t-\tLNF\t1\t2",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, method="edmonds", include_missing=False)

    assert {
        (
            edge["source_label"],
            edge["target_label"],
            edge["weight"],
            edge["asymmetric_weight"],
        )
        for edge in edges
    } == {
        ("b", "a", 0, 0),
        ("b", "c", 1, 1),
    }


def test_recrafting_can_prefer_more_resolved_nearby_parent_with_small_cost_delta() -> (
    None
):
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "a\tvpa\t-\tLNF\t1\t1",
            "b\tvpa\t-\t1\t1\t1",
            "c\tvpa\t-\t2\t1\t2",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, method="edmonds", include_missing=False)

    assert {
        (
            edge["source_label"],
            edge["target_label"],
            edge["weight"],
            edge["asymmetric_weight"],
        )
        for edge in edges
    } == {
        ("b", "a", 0, 0),
        ("a", "c", 1, 2),
    }


def test_subtree_aware_recrafting_prefers_parent_better_for_descendants() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3\tL4",
            "a\tvpa\t-\tLNF\t1\t1\t1",
            "b\tvpa\t-\t1\t1\t1\t1",
            "c\tvpa\t-\tLNF\t1\t2\t2",
            "d\tvpa\t-\tLNF\t1\t2\t3",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, method="edmonds", include_missing=False)

    assert {
        (
            edge["source_label"],
            edge["target_label"],
            edge["weight"],
            edge["asymmetric_weight"],
        )
        for edge in edges
    } == {
        ("b", "a", 0, 0),
        ("b", "c", 2, 2),
        ("c", "d", 1, 1),
    }


def test_multistep_recrafting_revisits_affected_subtree() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3\tL4",
            "a\tvpa\t-\tLNF\t1\t1\t1",
            "b\tvpa\t-\t1\t1\t1\t1",
            "c\tvpa\t-\tLNF\t1\t2\t2",
            "d\tvpa\t-\tLNF\t1\t2\t4",
            "e\tvpa\t-\tLNF\t1\t2\t5",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, method="edmonds", include_missing=False)

    assert {
        (
            edge["source_label"],
            edge["target_label"],
            edge["weight"],
            edge["asymmetric_weight"],
        )
        for edge in edges
    } == {
        ("b", "a", 0, 0),
        ("b", "c", 2, 2),
        ("c", "d", 1, 1),
        ("c", "e", 1, 1),
    }


def test_recrafting_keeps_parent_under_subtree_cost_gate() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3\tL4",
            "a\tvpa\t-\tLNF\t1\t1\t1",
            "b\tvpa\t-\t1\t1\t1\t1",
            "c\tvpa\t-\tLNF\t1\t2\t2",
            "d\tvpa\t-\tLNF\t1\t2\t2",
        ]
    )

    _, edges, _ = build_mst_from_tsv(
        tsv, method="edmonds", include_missing=False, aggregate_profiles=False
    )

    assert {
        (
            edge["source_label"],
            edge["target_label"],
            edge["weight"],
            edge["asymmetric_weight"],
        )
        for edge in edges
    } == {
        ("b", "a", 0, 0),
        ("b", "c", 2, 2),
        ("c", "d", 0, 0),
    }


def test_build_mst_returns_expected_unique_topology() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "s1\tvpa\t-\t1\t1\t1",
            "s2\tvpa\t-\t1\t1\t2",
            "s3\tvpa\t-\t1\t2\t2",
            "s4\tvpa\t-\t2\t2\t2",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, include_missing=False)

    assert {
        (edge["source_label"], edge["target_label"], edge["weight"]) for edge in edges
    } == {
        ("s1", "s2", 1),
        ("s2", "s3", 1),
        ("s3", "s4", 1),
    }


def test_build_mst_total_weight_matches_expected_minimum() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "a\tvpa\t-\t1\t1\t1",
            "b\tvpa\t-\t1\t1\t2",
            "c\tvpa\t-\t1\t2\t2",
            "d\tvpa\t-\t1\t2\t3",
        ]
    )

    _, edges, _ = build_mst_from_tsv(tsv, include_missing=False)

    assert len(edges) == 3
    assert sum(edge["weight"] for edge in edges) == 3


def test_build_mst_metadata_join_merges_external_metadata() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\t1\t2",
        ]
    )
    metadata_tsv = "\n".join(
        [
            "ID\tCountry\tYear",
            "s1\tCN\t2024",
            "s2\tJP\t2025",
        ]
    )

    nodes, _, metadata_fields = build_mst_from_tsv(
        tsv,
        include_missing=False,
        metadata_text=metadata_tsv,
    )

    assert metadata_fields == ["SCHEME", "ST", "Country", "Year"]
    assert nodes[0]["meta"]["Country"] == "CN"
    assert nodes[1]["meta"]["Year"] == "2025"


def test_build_mst_aggregate_profiles_merges_member_metadata_values() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "A\tvpa\t-\t1\t1",
            "B\tvpa\t-\t1\t1",
            "C\tvpa\t-\t1\t2",
        ]
    )
    metadata_tsv = "\n".join(
        [
            "ID,Country,Source",
            "A,CN,food",
            "B,JP,clinical",
            "C,US,water",
        ]
    )

    nodes, _, _ = build_mst_from_tsv(
        tsv,
        include_missing=False,
        aggregate_profiles=True,
        metadata_text=metadata_tsv,
    )

    first_meta = cast(dict[str, str], nodes[0]["meta"])
    first_meta_breakdown = cast(dict[str, dict[str, int]], nodes[0]["meta_breakdown"])
    second_meta_breakdown = cast(dict[str, dict[str, int]], nodes[1]["meta_breakdown"])

    assert nodes[0]["member_count"] == 2
    assert first_meta["Country"] == "CN | JP"
    assert first_meta["Source"] == "food | clinical"
    assert first_meta_breakdown == {
        "Country": {"CN": 1, "JP": 1},
        "SCHEME": {"vpa": 2},
        "ST": {"-": 2},
        "Source": {"food": 1, "clinical": 1},
    }
    assert second_meta_breakdown == {
        "Country": {"US": 1},
        "SCHEME": {"vpa": 1},
        "ST": {"-": 1},
        "Source": {"water": 1},
    }


def test_create_visual_app_serves_index_and_health() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    index = client.get("/")
    assert index.status_code == 200
    assert "visual test" in index.get_data(as_text=True)

    health = client.get("/health")
    assert health.status_code == 200
    assert health.get_json() == {"status": "ok"}


def test_create_visual_app_api_mst_works_and_validates_input() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    bad = client.post("/api/mst", json={"tsv": ""})
    assert bad.status_code == 400
    assert "error" in bad.get_json()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\t1\t2",
        ]
    )
    ok = client.post("/api/mst", json={"tsv": tsv, "include_missing": False})
    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["sample_count"] == 2
    assert payload["node_count"] == 2
    assert payload["edge_count"] == 1
    assert payload["metadata_fields"] == ["SCHEME", "ST"]
    assert payload["aggregate_profiles"] is True
    assert payload["layout"]["root_id"] == 0
    assert payload["layout"]["mode"] == "cluster-aware-tree"
    assert payload["export"]["schema_version"] == "gmlst-visual-export-v1"
    assert payload["export"]["formats"] == ["graph-json", "session-json"]
    assert payload["default_color_field"] is None
    assert payload["suggested_color_fields"] == []


def test_create_visual_app_api_mst_can_return_sample_graph() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\t1\t1",
            "s3\tvpa\t-\t1\t2",
        ]
    )
    ok = client.post(
        "/api/mst",
        json={
            "tsv": tsv,
            "include_missing": False,
            "aggregate_profiles": False,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["sample_count"] == 3
    assert payload["node_count"] == 3
    assert payload["aggregate_profiles"] is False


def test_create_visual_app_api_mst_chooses_stable_central_root() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "s1\tvpa\t-\t1\t1\t1",
            "s2\tvpa\t-\t1\t1\t2",
            "s3\tvpa\t-\t1\t2\t2",
            "s4\tvpa\t-\t2\t2\t2",
        ]
    )

    ok = client.post("/api/mst", json={"tsv": tsv, "include_missing": False})

    assert ok.status_code == 200
    payload = ok.get_json()
    root_id = payload["layout"]["root_id"]
    assert payload["nodes"][root_id]["label"] == "s2"


def test_create_visual_app_api_mst_accepts_metadata_join() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\t1\t1",
            "s3\tvpa\t-\t1\t2",
        ]
    )
    metadata_tsv = "\n".join(
        [
            "ID\tCountry",
            "s1\tCN",
            "s2\tJP",
            "s3\tUS",
        ]
    )
    ok = client.post(
        "/api/mst",
        json={
            "tsv": tsv,
            "metadata_tsv": metadata_tsv,
            "include_missing": False,
            "aggregate_profiles": True,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["sample_count"] == 3
    assert payload["node_count"] == 2
    assert "Country" in payload["metadata_fields"]
    assert payload["nodes"][0]["meta"]["Country"] == "CN | JP"
    assert payload["layout"]["root_id"] == 0
    assert payload["default_color_field"] == "Country"
    assert payload["suggested_color_fields"][0] == "Country"


def test_create_visual_app_api_mst_returns_table_rows() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
            "s2\tvpa\t12\t1\t2",
        ]
    )
    ok = client.post(
        "/api/mst",
        json={"tsv": tsv, "include_missing": False, "aggregate_profiles": False},
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["table_rows"] == [
        {
            "cluster_id": 0,
            "id": 0,
            "sample_id": "s1",
            "label": "s1",
            "member_count": 1,
            "members": ["s1"],
            "profile_key": "1|1",
            "meta": {"SCHEME": "vpa", "ST": "11"},
        },
        {
            "cluster_id": 0,
            "id": 1,
            "sample_id": "s2",
            "label": "s2",
            "member_count": 1,
            "members": ["s2"],
            "profile_key": "1|2",
            "meta": {"SCHEME": "vpa", "ST": "12"},
        },
    ]


def test_create_visual_app_api_mst_returns_cluster_assignments_and_summary() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
            "s2\tvpa\t12\t1\t2",
            "s3\tvpa\t13\t5\t5",
        ]
    )
    ok = client.post(
        "/api/mst",
        json={
            "tsv": tsv,
            "include_missing": False,
            "aggregate_profiles": False,
            "cluster_threshold": 1,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert [node["cluster_id"] for node in payload["nodes"]] == [0, 0, 1]
    assert [row["cluster_id"] for row in payload["table_rows"]] == [0, 0, 1]
    assert payload["cluster_summary"] == [
        {
            "cluster_id": 0,
            "node_count": 2,
            "sample_count": 2,
            "members": ["s1", "s2"],
        },
        {
            "cluster_id": 1,
            "node_count": 1,
            "sample_count": 1,
            "members": ["s3"],
        },
    ]


def test_create_visual_app_api_distance_matrix_returns_pairwise_distances() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
            "s2\tvpa\t12\t1\t2",
            "s3\tvpa\t13\t5\t5",
        ]
    )

    ok = client.post(
        "/api/distance-matrix",
        json={
            "tsv": tsv,
            "include_missing": False,
            "aggregate_profiles": False,
            "cluster_threshold": 1,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["labels"] == ["s1", "s2", "s3"]
    assert payload["matrix"] == [
        [0, 1, 2],
        [1, 0, 2],
        [2, 2, 0],
    ]
    assert payload["metadata_fields"] == ["SCHEME", "ST"]
    assert [row["sample_id"] for row in payload["table_rows"]] == ["s1", "s2", "s3"]
    assert [row["cluster_id"] for row in payload["table_rows"]] == [0, 0, 1]
    assert payload["cluster_summary"] == [
        {
            "cluster_id": 0,
            "node_count": 2,
            "sample_count": 2,
            "members": ["s1", "s2"],
        },
        {
            "cluster_id": 1,
            "node_count": 1,
            "sample_count": 1,
            "members": ["s3"],
        },
    ]


def test_create_visual_app_api_locus_diff_returns_pairwise_locus_differences() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "s1\tvpa\t11\t1\t1\t1",
            "s2\tvpa\t12\t1\t2\t3",
        ]
    )

    ok = client.post(
        "/api/locus-diff",
        json={
            "tsv": tsv,
            "left_label": "s1",
            "right_label": "s2",
            "include_missing": False,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload == {
        "left_label": "s1",
        "right_label": "s2",
        "distance": 2,
        "differences": [
            {"locus": "L2", "left": "1", "right": "2", "type": "allele_difference"},
            {"locus": "L3", "left": "1", "right": "3", "type": "allele_difference"},
        ],
    }


def test_create_visual_app_api_locus_diff_classifies_missing_mismatches() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "s1\tvpa\t11\t1\tLNF\t1",
            "s2\tvpa\t12\t1\t2\tLNF",
        ]
    )

    ok = client.post(
        "/api/locus-diff",
        json={
            "tsv": tsv,
            "left_label": "s1",
            "right_label": "s2",
            "include_missing": True,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["distance"] == 2
    assert payload["differences"] == [
        {"locus": "L2", "left": "LNF", "right": "2", "type": "left_missing"},
        {"locus": "L3", "left": "1", "right": "LNF", "type": "right_missing"},
    ]


def test_create_visual_app_api_allele_heatmap_returns_cells() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "s1\tvpa\t11\t1\t1\tLNF",
            "s2\tvpa\t12\t1\t2\t3",
        ]
    )

    ok = client.post(
        "/api/allele-heatmap",
        json={"tsv": tsv, "aggregate_profiles": False},
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["labels"] == ["s1", "s2"]
    assert payload["loci"] == ["L1", "L2", "L3"]
    assert payload["cells"] == [
        [
            {"value": "1", "state": "present_allele"},
            {"value": "1", "state": "present_allele"},
            {"value": "LNF", "state": "missing_token"},
        ],
        [
            {"value": "1", "state": "present_allele"},
            {"value": "2", "state": "present_allele"},
            {"value": "3", "state": "present_allele"},
        ],
    ]
    assert payload["metadata_fields"] == ["SCHEME", "ST"]
    assert [row["sample_id"] for row in payload["table_rows"]] == ["s1", "s2"]


def test_create_visual_app_api_compare_results_returns_st_difference_summary() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    left_tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
            "s2\tvpa\t12\t1\t2",
            "s3\tvpa\t13\t5\t5",
        ]
    )
    right_tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
            "s2\tvpa\t21\t1\t2",
            "s4\tvpa\t14\t7\t7",
        ]
    )

    ok = client.post(
        "/api/compare-results",
        json={"left_tsv": left_tsv, "right_tsv": right_tsv},
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload == {
        "summary": {
            "matched_samples": 2,
            "same_st": 1,
            "different_st": 1,
            "samples_with_locus_differences": 0,
            "left_only": 1,
            "right_only": 1,
        },
        "rows": [
            {
                "sample_id": "s1",
                "left_st": "11",
                "right_st": "11",
                "status": "same_st",
                "differing_loci_count": 0,
            },
            {
                "sample_id": "s2",
                "left_st": "12",
                "right_st": "21",
                "status": "different_st",
                "differing_loci_count": 0,
            },
            {
                "sample_id": "s3",
                "left_st": "13",
                "right_st": "",
                "status": "left_only",
                "differing_loci_count": 0,
            },
            {
                "sample_id": "s4",
                "left_st": "",
                "right_st": "14",
                "status": "right_only",
                "differing_loci_count": 0,
            },
        ],
    }


def test_create_visual_app_api_rejects_non_object_json_payload() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    bad = client.post("/api/mst", json=["not", "an", "object"])
    assert bad.status_code == 400
    assert bad.get_json() == {"error": "JSON body must be an object"}


def test_create_visual_app_api_mst_parses_string_booleans() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\tLNF\t1",
            "s2\tvpa\t-\t1\t1",
        ]
    )

    ok = client.post(
        "/api/mst",
        json={
            "tsv": tsv,
            "include_missing": "false",
            "aggregate_profiles": "false",
        },
    )
    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["aggregate_profiles"] is False
    assert payload["edges"][0]["weight"] == 0


def test_create_visual_app_api_rejects_negative_cluster_threshold() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t-\t1\t1",
            "s2\tvpa\t-\t1\t2",
        ]
    )

    bad = client.post(
        "/api/distance-matrix",
        json={"tsv": tsv, "cluster_threshold": -1},
    )
    assert bad.status_code == 400
    assert bad.get_json() == {"error": "'cluster_threshold' must be >= 0"}


def test_create_visual_app_api_compare_results_requires_st_column() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    left_tsv = "\n".join(
        [
            "FILE\tSCHEME\tL1\tL2",
            "s1\tvpa\t1\t1",
        ]
    )
    right_tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
        ]
    )

    bad = client.post(
        "/api/compare-results",
        json={"left_tsv": left_tsv, "right_tsv": right_tsv},
    )
    assert bad.status_code == 400
    assert bad.get_json() == {"error": "TSV must include an ST column"}


def test_create_visual_app_api_compare_results_rejects_duplicate_sample_ids() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    left_tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
            "s1\tvpa\t12\t1\t2",
        ]
    )
    right_tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t11\t1\t1",
        ]
    )

    bad = client.post(
        "/api/compare-results",
        json={"left_tsv": left_tsv, "right_tsv": right_tsv},
    )
    assert bad.status_code == 400
    assert bad.get_json() == {"error": "Duplicate sample ID in comparison input: s1"}


def test_create_visual_app_api_compare_results_rejects_non_string_tsv_values() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "FILE\tSCHEME\tST\tL1\ns1\tvpa\t1\t1"

    bad_left = client.post(
        "/api/compare-results",
        json={"left_tsv": 123, "right_tsv": tsv},
    )
    assert bad_left.status_code == 400
    assert bad_left.get_json() == {"error": "'left_tsv' must be a string"}

    bad_right = client.post(
        "/api/compare-results",
        json={"left_tsv": tsv, "right_tsv": {"not": "a string"}},
    )
    assert bad_right.status_code == 400
    assert bad_right.get_json() == {"error": "'right_tsv' must be a string"}


def test_create_visual_app_api_unknown_route_returns_json_404() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    missing = client.get("/api/does-not-exist")
    assert missing.status_code == 404
    assert missing.content_type == "application/json"
    assert "error" in missing.get_json()


def test_create_visual_app_api_wrong_method_returns_json_405() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    wrong = client.get("/api/mst")
    assert wrong.status_code == 405
    assert wrong.content_type == "application/json"
    assert "error" in wrong.get_json()


def test_create_visual_app_api_oversized_body_returns_json_413() -> None:
    app = create_visual_app(title="visual test")
    app.config["MAX_CONTENT_LENGTH"] = 16
    client = app.test_client()

    oversized = client.post("/api/mst", json={"tsv": "x" * 200})
    assert oversized.status_code == 413
    assert oversized.content_type == "application/json"
    assert "error" in oversized.get_json()


def test_create_visual_app_api_malformed_json_returns_400() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    bad = client.post(
        "/api/mst",
        data="{invalid json",
        content_type="application/json",
    )
    assert bad.status_code == 400
    assert "Invalid JSON body" in bad.get_json()["error"]


def test_create_visual_app_api_empty_body_returns_400() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    bad = client.post(
        "/api/mst",
        data="",
        content_type="application/json",
    )
    assert bad.status_code == 400
    assert "error" in bad.get_json()


def test_create_visual_app_api_wrong_content_type_returns_400() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    bad = client.post(
        "/api/mst",
        data='{"tsv":""}',
        content_type="text/plain",
    )
    assert bad.status_code == 400
    assert "error" in bad.get_json()


def test_create_visual_app_api_mst_rejects_unknown_method() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    bad = client.post(
        "/api/mst",
        json={"tsv": "FILE\tL1\ns1\t1", "method": "nonexistent"},
    )
    assert bad.status_code == 400
    assert "Unknown MST method" in bad.get_json()["error"]


def test_create_visual_app_api_mst_rejects_duplicate_sample_ids() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tL1\tL2",
            "s1\t1\t1",
            "s1\t1\t2",
        ]
    )

    bad = client.post("/api/mst", json={"tsv": tsv})
    assert bad.status_code == 400
    assert "Duplicate sample ID" in bad.get_json()["error"]


def test_validate_tsv_scale_rejects_too_many_samples() -> None:
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(10))
    lines = [header] + [
        f"s{i}\t" + "\t".join("1" for _ in range(10))
        for i in range(_MAX_SAMPLE_COUNT + 1)
    ]
    with pytest.raises(ValueError, match="Too many samples"):
        validate_tsv_scale("\n".join(lines))


def test_validate_tsv_scale_rejects_too_many_loci() -> None:
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(_MAX_LOCI_COUNT + 1))
    lines = [header, "s1\t" + "\t".join("1" for _ in range(_MAX_LOCI_COUNT + 1))]
    with pytest.raises(ValueError, match="Too many loci"):
        validate_tsv_scale("\n".join(lines))


def test_validate_tsv_scale_allows_within_limits() -> None:
    header = "FILE\tL1\tL2"
    lines = [header, "s1\t1\t1", "s2\t1\t2"]
    validate_tsv_scale("\n".join(lines))


def test_build_mst_allows_tables_above_the_old_cell_guard() -> None:
    """400 samples x 700 loci (280k cells) used to be rejected outright."""
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(700))
    rows = []
    for i in range(400):
        value = i + 1
        values = []
        for _ in range(700):
            value = (value * 1103515245 + 12345) % 2147483648
            values.append(str(value % 97 + 1))
        rows.append(f"s{i}\t" + "\t".join(values))
    tsv = "\n".join([header, *rows])

    validate_tsv_scale(tsv)
    nodes, edges, _metadata = build_mst_from_tsv(tsv, method="grapetree_classic")

    assert len(nodes) > 350
    assert len(edges) == len(nodes) - 1


def test_validate_tsv_scale_allows_cgmlst_sized_tables() -> None:
    """605 samples x 1502 loci (~909k cells) is a realistic cgMLST table."""
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(1502))
    lines = [header] + [
        f"s{i}\t" + "\t".join("1" for _ in range(1502)) for i in range(605)
    ]
    validate_tsv_scale("\n".join(lines))

    too_big_header = "FILE\t" + "\t".join(f"L{i}" for i in range(1502))
    too_big = [too_big_header] + [
        f"s{i}\t" + "\t".join("1" for _ in range(1502)) for i in range(2000)
    ]
    with pytest.raises(ValueError, match="Combined scale too large"):
        validate_tsv_scale("\n".join(too_big))


def test_pack_profiles_counts_match_per_locus_diff() -> None:
    nodes = [
        MstNode("a", ("1", "2", "-", "~4", ""), {}, ("a",), "a"),
        MstNode("b", ("1", "3", "5", "4", "LNF"), {}, ("b",), "b"),
        MstNode("c", ("2", "2", "5", "4", "9"), {}, ("c",), "c"),
    ]
    packed = pack_profiles(nodes, normalize=True)
    assert packed is not None
    # a vs b: comparable at loci 0,1,3 -> differ at locus 1 only.
    assert packed.counts(0, 1) == (1, 3)
    # Present on exactly one side only at locus 2 (both sides miss locus 4).
    assert packed.missing_mismatches(0, 1) == 1
    # a vs c: comparable at 0,1,3 -> only locus 0 differs ("~4" == "4").
    assert packed.counts(0, 2) == (1, 3)
    # b vs c: no missing values -> 4 comparable loci, 2 differences.
    assert packed.counts(1, 2) == (2, 4)


def test_pack_profiles_supports_wide_lanes() -> None:
    """A locus with >255 distinct alleles must switch to 16-bit lanes."""
    nodes = [MstNode(str(i), (str(i),), {}, (str(i),), str(i)) for i in range(1, 301)]
    packed = pack_profiles(nodes, normalize=False)
    assert packed is not None
    assert packed.lane_bits == 16
    assert packed.counts(0, 1) == (1, 1)
    assert packed.counts(5, 5) == (0, 1)


def test_visual_locus_diff_enforces_scale_limit_unless_force_large(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import mst_shared

    monkeypatch.setattr(mst_shared, "_MAX_SAMPLE_COUNT", 1)
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tSCHEME\tST\tL1",
                    "s1\tvpa\t11\t1",
                    "s2\tvpa\t12\t2",
                ]
            )
        )

        blocked = runner.invoke(
            main,
            [
                "visual",
                "locus-diff",
                "--input",
                str(input_path),
                "--left-label",
                "s1",
                "--right-label",
                "s2",
            ],
        )
        forced = runner.invoke(
            main,
            [
                "visual",
                "--force-large",
                "locus-diff",
                "--input",
                str(input_path),
                "--left-label",
                "s1",
                "--right-label",
                "s2",
            ],
        )

    assert blocked.exit_code != 0
    assert "Too many samples" in blocked.output
    assert forced.exit_code == 0
    assert "Warning: bypassing TSV scale limits" in forced.output
    assert '"left_label": "s1"' in forced.output


def test_create_visual_app_api_locus_diff_rejects_duplicate_sample_ids() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tL1\tL2",
            "s1\t1\t1",
            "s1\t1\t2",
        ]
    )

    bad = client.post(
        "/api/locus-diff",
        json={"tsv": tsv, "left_label": "s1", "right_label": "s1"},
    )
    assert bad.status_code == 400
    assert "Duplicate sample ID" in bad.get_json()["error"]


def test_create_visual_app_api_allele_heatmap_rejects_duplicate_sample_ids() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tL1\tL2",
            "s1\t1\t1",
            "s1\t1\t2",
        ]
    )

    bad = client.post("/api/allele-heatmap", json={"tsv": tsv})
    assert bad.status_code == 400
    assert "Duplicate sample ID" in bad.get_json()["error"]


def test_create_visual_app_api_distance_matrix_rejects_duplicate_sample_ids() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv = "\n".join(
        [
            "FILE\tL1\tL2",
            "s1\t1\t1",
            "s1\t1\t2",
        ]
    )

    bad = client.post("/api/distance-matrix", json={"tsv": tsv})
    assert bad.status_code == 400
    assert "Duplicate sample ID" in bad.get_json()["error"]


def test_heatmap_api_response_contains_labels_for_export() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t1\t1\t2",
            "s2\tvpa\t2\t3\t1",
            "s3\tvpa\t1\t1\t1",
        ]
    )

    app = create_visual_app(title="heatmap export test")
    client = app.test_client()
    ok = client.post("/api/allele-heatmap", json={"tsv": tsv})
    assert ok.status_code == 200

    payload = ok.get_json()
    assert "labels" in payload
    assert len(payload["labels"]) == 3
    assert "loci" in payload
    assert "cells" in payload
    assert len(payload["cells"]) == len(payload["labels"])
    for row in payload["cells"]:
        assert len(row) == len(payload["loci"])


def test_heatmap_api_tsv_export_endpoint_returns_valid_tsv() -> None:
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2",
            "s1\tvpa\t1\t1\t2",
            "s2\tvpa\t2\t3\t1",
        ]
    )

    app = create_visual_app(title="heatmap tsv test")
    client = app.test_client()
    ok = client.post("/api/allele-heatmap", json={"tsv": tsv})
    assert ok.status_code == 200

    payload = ok.get_json()
    labels = payload["labels"]
    loci = payload["loci"]
    cells = payload["cells"]
    assert labels
    assert loci
    assert cells
    assert len(cells) == len(labels)
    assert all(len(row) == len(loci) for row in cells)


def test_create_visual_app_sets_secret_key() -> None:
    app = create_visual_app(title="secret test")
    assert app.config["SECRET_KEY"]
    assert len(app.config["SECRET_KEY"]) >= 32


def test_security_headers_present_on_index() -> None:
    app = create_visual_app(title="headers test")
    client = app.test_client()
    response = client.get("/")
    assert response.status_code == 200
    assert response.headers["Content-Security-Policy"] == (
        "default-src 'self'; "
        "script-src 'self'; "
        "style-src 'self' 'unsafe-inline'; "
        "img-src 'self' data:; "
        "connect-src 'self'"
    )
    assert response.headers["X-Frame-Options"] == "DENY"
    assert response.headers["X-Content-Type-Options"] == "nosniff"
    assert response.headers["Referrer-Policy"] == "same-origin"


def test_security_headers_present_on_error_response() -> None:
    app = create_visual_app(title="headers error test")
    client = app.test_client()
    response = client.post("/api/mst", json={"tsv": ""})
    assert response.status_code == 400
    assert response.headers["X-Frame-Options"] == "DENY"
    assert response.headers["X-Content-Type-Options"] == "nosniff"
    assert response.headers["Referrer-Policy"] == "same-origin"


def test_cross_origin_post_blocked() -> None:
    app = create_visual_app(title="csrf test")
    client = app.test_client()
    blocked = client.post(
        "/api/mst",
        json={"tsv": ""},
        headers={"Origin": "http://evil.com"},
    )
    assert blocked.status_code == 403
    assert blocked.get_json() == {"error": "Cross-origin requests are not allowed"}


def test_cross_origin_post_blocked_by_referer() -> None:
    app = create_visual_app(title="csrf referer test")
    client = app.test_client()
    blocked = client.post(
        "/api/mst",
        json={"tsv": ""},
        headers={"Referer": "http://evil.com/page"},
    )
    assert blocked.status_code == 403
    assert blocked.get_json() == {"error": "Cross-origin requests are not allowed"}


def test_same_origin_post_allowed() -> None:
    app = create_visual_app(title="same origin test")
    client = app.test_client()
    probe = client.get("/health")
    host_url = probe.request.url.rstrip("/").replace("/health", "")
    response = client.post(
        "/api/mst",
        json={"tsv": ""},
        headers={"Origin": host_url},
    )
    assert response.status_code != 403


def test_no_origin_post_allowed() -> None:
    app = create_visual_app(title="no origin test")
    client = app.test_client()
    response = client.post("/api/mst", json={"tsv": ""})
    assert response.status_code != 403


def test_get_routes_unaffected_by_origin_check() -> None:
    app = create_visual_app(title="get unaffected test")
    client = app.test_client()
    index = client.get("/", headers={"Origin": "http://evil.com"})
    assert index.status_code == 200
    health = client.get("/health", headers={"Origin": "http://evil.com"})
    assert health.status_code == 200


def test_visual_default_upload_cap_matches_client_file_limit() -> None:
    from gmlst.visual import app as visual_app

    assert visual_app._MAX_CONTENT_LENGTH == 512 * 1024 * 1024


def test_suggest_color_fields_skips_high_cardinality_fields() -> None:
    """Fields with many distinct values stay selectable but are never the
    default/suggested coloring (a legend with hundreds of chips buries the
    graph, e.g. cgMLST ST values)."""
    app = create_visual_app(title="visual test")
    client = app.test_client()

    tsv_lines = ["FILE\tSCHEME\tST\tL1"]
    meta_lines = ["ID\tCountry\tRun"]
    for index in range(35):
        sample = f"s{index:02d}"
        allele = "1" if index % 2 == 0 else "2"
        tsv_lines.append(f"{sample}\tvpa\t-\t{allele}")
        meta_lines.append(f"{sample}\t{'CN' if index % 3 else 'JP'}\trun-{index}")

    ok = client.post(
        "/api/mst",
        json={
            "tsv": "\n".join(tsv_lines),
            "metadata_tsv": "\n".join(meta_lines),
            "include_missing": False,
            # No aggregation: otherwise per-node metadata is joined with
            # " | " and the distinct-value count collapses.
            "aggregate_profiles": False,
        },
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["default_color_field"] == "Country"
    assert "Country" in payload["suggested_color_fields"]
    assert "Run" not in payload["suggested_color_fields"]


def test_grapetree_distance_normalizes_decorations_and_skips_missing() -> None:
    """Pre-normalized distances keep the documented semantics.

    `~3` counts as allele 3, `3?` as 3, and loci missing on either side are
    excluded from the comparable count; the reported weight applies the
    (diffs + 0.01) * n / (comparable + 0.01) smoothing.
    """
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "A\tvpa\t-\t1\t2\t3",
            "B\tvpa\t-\t1\t2\t~3",
            "C\tvpa\t-\t-\t2\t4",
        ]
    )
    _, edges, _ = build_mst_from_tsv(
        tsv, include_missing=False, aggregate_profiles=False
    )

    by_pair = {
        frozenset((edge["source_label"], edge["target_label"])): edge for edge in edges
    }
    # A vs B: identical after normalizing `~3` -> 3.
    assert by_pair[frozenset(("A", "B"))]["weight"] == 0
    # A vs C: L1 is missing on C (excluded), L2 matches, L3 differs -> 1.
    assert by_pair[frozenset(("A", "C"))]["weight"] == 1


def test_missing_tokens_do_not_split_aggregation() -> None:
    """`-` and `LNF` are both missing; identical present alleles must merge."""
    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1\tL2\tL3",
            "A\tvpa\t-\t1\t-\t3",
            "B\tvpa\t-\t~1\tLNF\t3",
            "C\tvpa\t-\t1\t2\t3",
        ]
    )
    nodes, _edges, _fields = build_mst_from_tsv(
        tsv, include_missing=False, aggregate_profiles=True
    )
    assert len(nodes) == 2
    labels = {node["label"] for node in nodes}
    assert any(label.startswith("A") or label.startswith("B") for label in labels)
    counts = sorted(node["member_count"] for node in nodes)
    assert counts == [1, 2]


def test_build_mst_rejects_oversized_non_classic_before_parsing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import mst

    header = "FILE\tL1\tL2"
    rows = [f"s{i}\t1\t2" for i in range(mst.MAX_MST_NODES["edmonds"] + 1)]
    tsv = "\n".join([header, *rows])

    def fail_parse(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("oversized method input should be rejected before parsing")

    monkeypatch.setattr(mst, "_parse_rows", fail_parse)
    with pytest.raises(ValueError, match="too many nodes"):
        mst.build_mst_from_tsv(tsv, method="edmonds", aggregate_profiles=False)


def test_create_visual_app_api_locus_diff_finds_samples_beyond_peek() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()

    rows = ["FILE\tL1\tL2\tL3"]
    for index in range(30):
        rows.append(f"decoy{index:02d}\t1\t1\t1")
    rows.append("target1\t1\t2\t3")
    rows.append("target2\t1\t4\t3")
    tsv = "\n".join(rows)

    ok = client.post(
        "/api/locus-diff",
        json={"tsv": tsv, "left_label": "target1", "right_label": "target2"},
    )

    assert ok.status_code == 200
    payload = ok.get_json()
    assert payload["distance"] == 1
    assert payload["differences"] == [
        {"locus": "L2", "left": "2", "right": "4", "type": "allele_difference"}
    ]


def test_create_visual_app_api_locus_diff_tolerates_ragged_rows() -> None:
    app = create_visual_app(title="visual test")
    client = app.test_client()
    tsv = "\n".join(
        [
            "FILE\tST\tL1\tL2",
            "decoy\t1\t1\t1",
            "short",  # missing every cell after the sample id
            "target1\t1\t1\t2",
            "target2\t1\t3\t2",
        ]
    )
    ok = client.post(
        "/api/locus-diff",
        json={"tsv": tsv, "left_label": "target1", "right_label": "target2"},
    )
    assert ok.status_code == 200
    assert ok.get_json()["distance"] == 1


def test_build_mst_rejects_oversized_cells_for_non_classic(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import mst

    monkeypatch.setitem(mst.MAX_MST_CELLS, "edmonds", 1_000_000)
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(1001))
    row = "1\t" * 1000 + "1"
    rows = [f"s{i}\t{row}" for i in range(1001)]
    tsv = "\n".join([header, *rows])

    def fail_parse(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("oversized method input should be rejected before parsing")

    monkeypatch.setattr(mst, "_parse_rows", fail_parse)
    monkeypatch.setattr(mst, "build_fast_mst", fail_parse)
    with pytest.raises(ValueError, match="too many cells"):
        mst.build_mst_from_tsv(tsv, method="edmonds")


def test_cli_force_large_bypasses_mst_method_caps(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import mst

    monkeypatch.setitem(mst.MAX_MST_NODES, "edmonds", 2)
    monkeypatch.setitem(mst.MAX_MST_CELLS, "edmonds", 6)
    runner = CliRunner()
    with runner.isolated_filesystem():
        input_path = Path("profiles.tsv")
        input_path.write_text(
            "\n".join(
                [
                    "FILE\tL1\tL2\tL3",
                    "s1\t1\t1\t1",
                    "s2\t1\t1\t2",
                    "s3\t1\t2\t2",
                    "s4\t2\t2\t2",
                ]
            )
        )
        blocked = runner.invoke(
            main,
            ["visual", "mst", "--input", str(input_path), "--method", "edmonds"],
        )
        forced = runner.invoke(
            main,
            [
                "visual",
                "--force-large",
                "mst",
                "--input",
                str(input_path),
                "--method",
                "edmonds",
                "--format",
                "json",
            ],
        )

    assert blocked.exit_code != 0
    assert "too many cells" in blocked.output
    assert forced.exit_code == 0
    assert "Warning: bypassing TSV scale limits" in forced.output
    assert '"nodes":' in forced.output


def test_profile_scale_ignores_blank_lines_and_metadata_columns() -> None:
    from gmlst.visual.mst_shared import profile_scale

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tL1",
            "",
            "s1\tvpa\t11\t1",
            "s2\tvpa\t12\t2",
            "",
        ]
    )
    assert profile_scale(tsv) == (2, 1)


def test_api_mst_routes_through_the_fast_path(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import mst as mst_module

    monkeypatch.setattr(mst_module, "FAST_PATH_CELLS", 0)
    monkeypatch.setattr(mst_module, "FAST_PATH_SAMPLES", 0)
    rows = ["FILE\t" + "\t".join(f"L{i}" for i in range(10))]
    for index in range(30):
        rows.append(
            f"S{index}\t"
            + "\t".join(str((index + locus) % 4 + 1) for locus in range(10))
        )
    tsv = "\n".join(rows)

    app = create_visual_app(title="visual test")
    client = app.test_client()
    ok = client.post("/api/mst", json={"tsv": tsv, "aggregate_profiles": False})

    assert ok.status_code == 200
    payload = ok.get_json()
    assert len(payload["nodes"]) == 30
    assert len(payload["edges"]) == 29
    assert len(payload["table_rows"]) == 30
    assert payload["layout"]["root_id"] is not None
