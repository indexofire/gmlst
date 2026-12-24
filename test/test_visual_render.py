"""Tests for Python MST layout, SVG rendering, PNG rasterization, and CLI render."""

from __future__ import annotations

import json
import xml.etree.ElementTree as ET
from pathlib import Path

from click.testing import CliRunner

from gmlst.cli import main
from gmlst.visual.mst import build_mst_from_tsv
from gmlst.visual.render_layout import (
    build_newick_from_mst,
    build_spanning_forest,
    compute_mst_layout,
)
from gmlst.visual.render_svg import rasterize_svg_to_png, render_mst_svg

SAMPLE_PROFILE_TSV = (
    "FILE\tST\tloc1\tloc2\tloc3\tloc4\n"
    "ISO_A.fna\t11\t1\t1\t1\t1\n"
    "ISO_B.fna\t11\t1\t1\t1\t1\n"
    "ISO_C.fna\t11\t1\t1\t2\t1\n"
    "ISO_D.fna\t19\t1\t2\t2\t2\n"
    "ISO_E.fna\t34\t9\t8\t7\t6\n"
)

SAMPLE_META_TSV = (
    "ID\tCountry\tHost\n"
    "ISO_A\tCN\tHuman\n"
    "ISO_B\tJP\tHuman\n"
    "ISO_C\tCN\tFood\n"
    "ISO_D\tUS\tFood\n"
    "ISO_E\tDE\tEnv\n"
)


def test_compute_mst_layout_supports_grapetree_radial_tree_and_overrides() -> None:
    nodes, edges, _meta = build_mst_from_tsv(
        SAMPLE_PROFILE_TSV, metadata_text=SAMPLE_META_TSV
    )
    for mode in ("grapetree", "radial", "tree"):
        pos, parent_of, _children = compute_mst_layout(nodes, edges, layout_mode=mode)
        assert len(pos) == len(nodes)
        assert len(parent_of) == len(nodes)

    overridden, _, _ = compute_mst_layout(
        nodes,
        edges,
        position_overrides={"0": {"x": 123.5, "y": 456.5}},
    )
    assert overridden[0] == (123.5, 456.5)


def test_build_newick_from_mst_serializes_tree() -> None:
    nodes, edges, _meta = build_mst_from_tsv(SAMPLE_PROFILE_TSV)
    newick = build_newick_from_mst(nodes, edges)
    assert newick.strip().endswith(";")
    assert "ISO_E.fna" in newick


def test_render_mst_svg_produces_valid_standalone_svg_with_legend_and_pies() -> None:
    nodes, edges, _meta = build_mst_from_tsv(
        SAMPLE_PROFILE_TSV, metadata_text=SAMPLE_META_TSV
    )
    svg_text, meta = render_mst_svg(
        nodes,
        edges,
        options={
            "color_by": "Country",
            "shape_by": "Host",
            "color_scheme": "vivid",
            "theme": "dark",
            "show_edge_labels": True,
            "show_directed_arrows": True,
            "show_svg_legend": True,
            "long_branch_mode": "shorten",
            "long_branch_threshold": 2,
        },
    )
    assert "var(" not in svg_text
    assert 'class="svg-legend"' in svg_text
    assert 'class="scale-bar"' in svg_text
    assert 'stroke-dasharray="6,4"' in svg_text
    assert 'marker-end="url(#mst-arrow)"' in svg_text
    assert meta["visible_nodes"] == 4  # ISO_A and ISO_B aggregated
    assert meta["color_categories"] == 4
    assert meta["legend_box"] is not None

    # Must be well-formed XML
    root = ET.fromstring(svg_text)
    assert root.tag.endswith("svg")


def test_rasterize_svg_to_png_produces_valid_png() -> None:
    nodes, edges, _meta = build_mst_from_tsv(
        SAMPLE_PROFILE_TSV, metadata_text=SAMPLE_META_TSV
    )
    svg_text, _ = render_mst_svg(nodes, edges, options={"color_by": "Country"})
    png_bytes, backend = rasterize_svg_to_png(
        svg_text, width=800, height=600, scale=1.0
    )
    assert png_bytes.startswith(b"\x89PNG")
    assert backend in ("rsvg-convert", "cairosvg", "chromium")


def test_cli_visual_render_svg_png_and_session_roundtrip(tmp_path: Path) -> None:
    profile = tmp_path / "profile.tsv"
    meta_file = tmp_path / "meta.tsv"
    cfg_file = tmp_path / "style.json"
    svg_out = tmp_path / "tree.svg"
    png_out = tmp_path / "tree.png"
    session_out = tmp_path / "session.json"
    svg_from_session = tmp_path / "from_session.svg"

    profile.write_text(SAMPLE_PROFILE_TSV, encoding="utf-8")
    meta_file.write_text(SAMPLE_META_TSV, encoding="utf-8")
    cfg_file.write_text(
        json.dumps({"color_scheme": "pastel", "show_edge_labels": True}),
        encoding="utf-8",
    )

    runner = CliRunner()
    res_svg = runner.invoke(
        main,
        [
            "visual",
            "render",
            "--input",
            str(profile),
            "--metadata",
            str(meta_file),
            "--config",
            str(cfg_file),
            "--color-by",
            "Country",
            "--layout",
            "radial",
            "--output",
            str(svg_out),
            "--export-session",
            str(session_out),
        ],
    )
    assert res_svg.exit_code == 0, res_svg.output
    assert svg_out.exists()
    assert 'class="svg-legend"' in svg_out.read_text(encoding="utf-8")
    assert session_out.exists()

    # Re-render directly from exported session JSON into PNG
    res_png = runner.invoke(
        main,
        [
            "visual",
            "render",
            "--session",
            str(session_out),
            "--theme",
            "dark",
            "--scale",
            "1",
            "--output",
            str(png_out),
        ],
    )
    assert res_png.exit_code == 0, res_png.output
    assert png_out.read_bytes().startswith(b"\x89PNG")

    res_session_svg = runner.invoke(
        main,
        [
            "visual",
            "render",
            "--session",
            str(session_out),
            "--output",
            str(svg_from_session),
        ],
    )
    assert res_session_svg.exit_code == 0, res_session_svg.output
    assert svg_from_session.exists()


def test_build_spanning_forest_respects_root_and_multiple_components() -> None:
    """build_spanning_forest places root_id first and handles large/multi-component."""
    nodes = [{"id": i} for i in range(6)]
    edges = [
        {"source": 0, "target": 1, "weight": 1},
        {"source": 1, "target": 2, "weight": 2},
        {"source": 3, "target": 4, "weight": 1},
    ]
    roots, parent_of, children, _weights = build_spanning_forest(
        nodes, edges, root_id=2
    )
    assert roots == [2, 3, 5]
    assert parent_of[2] == -1
    assert parent_of[1] == 2
    assert parent_of[0] == 1
    assert children[3] == [4]

    # Invalid root_id falls back cleanly to node order
    roots_fallback, _, _, _ = build_spanning_forest(nodes, edges, root_id=999)
    assert roots_fallback == [0, 3, 5]

    # Large graph (linear O(N) ordered_starts)
    large_nodes = [{"id": i} for i in range(2000)]
    large_edges = [{"source": i, "target": i + 1, "weight": 1} for i in range(1999)]
    large_roots, large_parents, _, _ = build_spanning_forest(
        large_nodes, large_edges, root_id=1000
    )
    assert large_roots == [1000]
    assert len(large_parents) == 2000


def test_render_svg_spatial_index_perimeter_arrows_collapse_and_style_block() -> None:
    from gmlst.visual.render_svg import _SpatialBoxIndex

    idx = _SpatialBoxIndex(cell_size=32.0)
    b1 = (10.0, 10.0, 50.0, 24.0)
    b2 = (45.0, 12.0, 80.0, 26.0)
    b3 = (52.0, 10.0, 90.0, 24.0)
    assert idx.overlaps(b1) is False
    idx.insert(b1)
    assert idx.overlaps(b2) is True
    assert idx.overlaps(b3) is False
    idx.insert(b3)
    assert idx.overlaps(b2) is True

    nodes, edges, _meta = build_mst_from_tsv(
        SAMPLE_PROFILE_TSV, metadata_text=SAMPLE_META_TSV
    )
    svg_full, meta_full = render_mst_svg(
        nodes,
        edges,
        options={"show_directed_arrows": True, "show_edge_labels": True},
    )
    assert "<style>" in svg_full
    assert "var(" not in svg_full
    assert 'marker-end="url(#mst-arrow)"' in svg_full
    assert 'refX="9"' in svg_full
    assert "labels_hidden_overlap" in meta_full
    assert meta_full["collapsed_nodes"] == 0

    # Verify perimeter shortening: arrow line endpoint stops short of target center
    root = ET.fromstring(svg_full)
    ns = {"svg": "http://www.w3.org/2000/svg"}
    node_centers: set[tuple[float, float]] = set()
    for g in root.findall(".//svg:g[@class='mst-node']", ns):
        tf = g.attrib["transform"]
        coords = tf[tf.index("(") + 1 : tf.index(")")].split(",")
        node_centers.add((round(float(coords[0]), 2), round(float(coords[1]), 2)))
    edge_lines = root.findall(".//svg:g[@class='mst-edges']/svg:line", ns)
    assert edge_lines
    assert any(
        (round(float(line.attrib["x2"]), 2), round(float(line.attrib["y2"]), 2))
        not in node_centers
        for line in edge_lines
    )

    # Collapse via collapse_threshold -> prunes descendants + draws '+' badge
    svg_collapsed, meta_collapsed = render_mst_svg(
        nodes,
        edges,
        options={"collapse_threshold": 1},
    )
    assert meta_collapsed["visible_nodes"] < meta_full["visible_nodes"]
    assert meta_collapsed["collapsed_nodes"] >= 1
    assert 'class="collapse-badge"' in svg_collapsed

    # Manual collapse via collapsed_nodes dict
    svg_manual, meta_manual = render_mst_svg(
        nodes,
        edges,
        options={"collapsed_nodes": {"0": True}},
    )
    assert meta_manual["visible_nodes"] < meta_full["visible_nodes"]
    assert meta_manual["collapsed_nodes"] == 1
    assert 'class="collapse-badge"' in svg_manual
