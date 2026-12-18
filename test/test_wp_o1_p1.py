"""Regression tests for WP-O1 (P1.7 visual MST, parsing, summary, API, export)."""

from __future__ import annotations

import io
import json
import random
from pathlib import Path
from typing import cast

import numpy as np
import pytest

from gmlst.visual import api_routes, fast_mst, mst_edmonds, mst_grapetree
from gmlst.visual._api_helpers import _choose_root_id
from gmlst.visual._cli_export import emit_export_payload
from gmlst.visual.app import create_visual_app
from gmlst.visual.fast_mst import (
    _eburst_weights,
    _packed_distance_matrix,
    _prim_mst,
    build_fast_mst,
    parse_packed_table,
)
from gmlst.visual.mst import (
    build_allele_heatmap_from_tsv,
    build_distance_matrix_from_tsv,
    build_locus_diff_from_tsv,
    build_mst_from_tsv,
    build_result_comparison_from_tsv,
)
from gmlst.visual.mst_edmonds import build_edmonds_mst
from gmlst.visual.mst_grapetree import build_grapetree_v2_mst
from gmlst.visual.mst_shared import (
    MstNode,
    _is_allele_like,
    _parse_metadata_text,
    _parse_rows,
    profile_scale,
)
from gmlst.visual.mst_summary import summarize_mst_payload


def _edge_triples(edges: list[dict[str, object]]) -> set[tuple[str, str, int]]:
    return {
        (
            str(e["source_label"]),
            str(e["target_label"]),
            int(cast(int, e["weight"])),
        )
        for e in edges
    }


def _undirected_triples(edges: list[dict[str, object]]) -> set[tuple[str, str, int]]:
    return {
        (
            min(str(e["source_label"]), str(e["target_label"])),
            max(str(e["source_label"]), str(e["target_label"])),
            int(cast(int, e["weight"])),
        )
        for e in edges
    }


# ---------------------------------------------------------------------------
# Task 2a: Slow vs fast MST parity under aggregate_profiles=False (group_sizes)
# ---------------------------------------------------------------------------


def test_slow_and_fast_match_for_aggregate_profiles_false_duplicate_ties() -> None:
    """Duplicate multiplicity must break equidistant ties identically on slow & fast."""
    # Equidistant triangle: {A1, A2} (multiplicity 2), B (1), C (1), pairwise dist 2.
    # Because A has group size 2, GrapeTree semantics favor A as hub for both
    # grapetree_v2 (harmonic tie-break) and grapetree_classic (eBURST tie-break).
    tsv = "\n".join(
        [
            "FILE\tL1\tL2\tL3",
            "C\t3\t3\t1",
            "B\t2\t2\t1",
            "A1\t1\t1\t1",
            "A2\t1\t1\t1",
        ]
    )

    nodes_v2_s, edges_v2_s, _ = build_mst_from_tsv(
        tsv, method="grapetree_v2", aggregate_profiles=False
    )
    nodes_v2_f, edges_v2_f, _ = build_fast_mst(
        tsv, method="grapetree_v2", aggregate_profiles=False
    )
    assert [(n["id"], n["label"], n["member_count"]) for n in nodes_v2_s] == [
        (n["id"], n["label"], n["member_count"]) for n in nodes_v2_f
    ]
    assert edges_v2_s == edges_v2_f
    # A1 (multiplicity 2) roots the equidistant triangle instead of C.
    assert ("A1", "B", 2) in _edge_triples(edges_v2_s)
    assert ("A1", "C", 2) in _edge_triples(edges_v2_s)
    assert ("A1", "A2", 0) in _edge_triples(edges_v2_s)

    nodes_cl_s, edges_cl_s, _ = build_mst_from_tsv(
        tsv, method="grapetree_classic", aggregate_profiles=False
    )
    nodes_cl_f, edges_cl_f, _ = build_fast_mst(
        tsv, method="grapetree_classic", aggregate_profiles=False
    )
    assert [(n["id"], n["label"], n["member_count"]) for n in nodes_cl_s] == [
        (n["id"], n["label"], n["member_count"]) for n in nodes_cl_f
    ]
    assert _undirected_triples(edges_cl_s) == _undirected_triples(edges_cl_f)
    assert ("A1", "B", 2) in _undirected_triples(edges_cl_s)
    assert ("A1", "C", 2) in _undirected_triples(edges_cl_s)
    assert ("A1", "A2", 0) in _undirected_triples(edges_cl_s)


# ---------------------------------------------------------------------------
# Task 2b: fast_mst float64 rounding/truncation & eBURST tie-break precision
# ---------------------------------------------------------------------------


def test_packed_distance_matrix_matches_float64_rounding_boundaries(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Packed int32 distances preserve exact float64 rint() and int() at boundaries."""
    # L = 3000 boundary cases where float32 differs from float64:
    # 1) diffs=322, comp=402 -> d64=2402.999925... (int=2402, rint=2403; f32=2403.0)
    # 2) diffs=155, comp=227 -> d64=2048.500066... (int=2048, rint=2049; f32=2048.5)
    n_loci = 3000
    codes = np.zeros((4, n_loci), dtype=np.uint8)
    # Row 0 & 1: comp=402, diffs=322
    codes[0, :402] = 1
    codes[1, :402] = 1
    codes[1, :322] = 2
    # Row 2 & 3: comp=227, diffs=155
    codes[2, :227] = 1
    codes[3, :227] = 1
    codes[3, :155] = 2

    packed_numba = _packed_distance_matrix(codes)
    monkeypatch.setattr(fast_mst, "_NUMBA", None)
    packed_numpy = _packed_distance_matrix(codes)
    assert np.array_equal(packed_numba, packed_numpy)

    # Pair (0, 1): trunc == 2402, rint == 2403
    p01 = int(packed_numba[0, 1])
    assert (p01 >> 1) == 2403
    assert (p01 >> 1) - (p01 & 1) == 2402

    # Pair (2, 3): trunc == 2048, rint == 2049
    p23 = int(packed_numba[2, 3])
    assert (p23 >> 1) == 2049
    assert (p23 >> 1) - (p23 & 1) == 2048


def test_prim_mst_preserves_float64_eburst_tie_breaking_at_large_distance() -> None:
    """eBURST rank differences < float32 ULP at cost=4096 must still break ties."""
    # At cost=4096, float32 ULP is 4.88e-4, which collapses rank steps of 1/15000
    # (~6.67e-5). With float64 row evaluation inside _prim_mst, node 2 (strictly
    # smaller rank than node 1) must still win as parent of node 3.
    cost = np.array(
        [
            [0, 1, 1, 4096],
            [1, 0, 10, 4096],
            [1, 10, 0, 4096],
            [4096, 4096, 4096, 0],
        ],
        dtype=np.int32,
    )
    # Ranks separated by 1/15000 (way below float32 ULP at 4096):
    # weights[2] < weights[1] < weights[0]
    weights = np.array(
        [3.0 / 15_000.0, 2.0 / 15_000.0, 1.0 / 15_000.0, 4.0 / 15_000.0],
        dtype=np.float64,
    )
    parents = _prim_mst(cost, weights=weights)
    assert int(parents[3]) == 2

    # Confirm _eburst_weights itself returns float64 with full precision.
    w = _eburst_weights(cost.astype(np.float32), [1, 2, 3, 1])
    assert w.dtype == np.float64


def test_numba_and_numpy_fallback_match_with_include_missing_and_all_missing(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Numba and NumPy kernels match for include_missing=True and all-missing rows."""
    rng = random.Random(101)
    n_samples = 240
    n_loci = 220  # 52,800 cells >= _NUMBA_MIN_CELLS (50,000)
    loci = [f"L{k}" for k in range(n_loci)]
    ancestors = [[str(rng.randint(1, 4)) for _ in range(n_loci)] for _ in range(3)]
    nodes: list[MstNode] = []
    for i in range(n_samples):
        if i == 0:
            # All-missing profile exercises present_t == 0 branch.
            prof = ["-"] * n_loci
        else:
            prof = list(ancestors[i % 3])
            for _ in range(rng.randint(1, 4)):
                prof[rng.randrange(n_loci)] = str(rng.randint(5, 10))
            if i % 4 == 0:
                prof[rng.randrange(n_loci)] = "-"
        profile = tuple(prof)
        key = "|".join("" if v == "-" else v for v in profile)
        nodes.append(MstNode(f"S{i:03d}", profile, {}, (f"S{i:03d}",), key))

    v2_numba = build_grapetree_v2_mst(nodes, loci, include_missing=True)
    ed_numba = build_edmonds_mst(nodes, loci, include_missing=True)

    monkeypatch.setattr(mst_grapetree, "_NUMBA", None)
    monkeypatch.setattr(mst_edmonds, "_NUMBA", None)

    v2_numpy = build_grapetree_v2_mst(nodes, loci, include_missing=True)
    ed_numpy = build_edmonds_mst(nodes, loci, include_missing=True)

    assert v2_numba == v2_numpy
    assert ed_numba == ed_numpy


# ---------------------------------------------------------------------------
# Task 3: Ragged comparison, single-locus diff, profile_scale, novel alleles, BOM
# ---------------------------------------------------------------------------


def test_result_comparison_does_not_stringify_none_on_ragged_rows() -> None:
    """Ragged short rows must treat omitted trailing fields as '', not 'None'."""
    left_tsv = "FILE\tST\tL1\tL2\ns1\t10\t1\n"
    right_tsv = "FILE\tST\tL1\tL2\ns1\t10\t1\t\n"

    result = build_result_comparison_from_tsv(left_tsv, right_tsv)
    assert result["summary"]["matched_samples"] == 1
    assert result["summary"]["same_st"] == 1
    assert result["summary"]["samples_with_locus_differences"] == 0
    assert result["rows"] == [
        {
            "sample_id": "s1",
            "left_st": "10",
            "right_st": "10",
            "status": "same_st",
            "differing_loci_count": 0,
        }
    ]

    # Ragged missing ST column must also become "" instead of "None".
    left_short_st = "FILE\tST\tL1\ns1\n"
    right_empty_st = "FILE\tST\tL1\ns1\t\t\n"
    res_st = build_result_comparison_from_tsv(left_short_st, right_empty_st)
    assert res_st["rows"][0]["left_st"] == ""
    assert res_st["rows"][0]["right_st"] == ""
    assert res_st["rows"][0]["status"] == "same_st"


def test_locus_diff_accepts_single_locus_free_text() -> None:
    """Single-locus free-text tables must not drop their only locus column."""
    tsv = "FILE\tClade\ns1\tclade0\ns2\tclade1\n"
    diff = build_locus_diff_from_tsv(
        tsv,
        left_label="s1",
        right_label="s2",
        include_missing=False,
    )
    assert diff["distance"] == 1
    assert diff["differences"] == [
        {
            "locus": "Clade",
            "left": "clade0",
            "right": "clade1",
            "type": "allele_difference",
        }
    ]


def test_profile_scale_ignores_leading_blank_lines_and_bom() -> None:
    """Leading blank lines and UTF-8 BOM must not inflate sample_count or loci_count."""
    tsv = "\n\n\t\nFILE\tSCHEME\tST\tL1\tL2\ns1\tvpa\t1\t1\t2\n\ns2\tvpa\t2\t2\t1\n"
    assert profile_scale(tsv) == (2, 2)

    bom_tsv = "\ufeffSCHEME\tFILE\tL1\tL2\nvpa\ts1\t1\t2\nvpa\ts2\t2\t1\n"
    assert profile_scale(bom_tsv) == (2, 2)


def test_is_allele_like_accepts_novel_allele_ids_and_rejects_free_text() -> None:
    """gmlst novel allele IDs (n1, n2, N10, 1,n1) stay loci; text words stay meta."""
    for token in ("n1", "n2", "N42", "~n3", "n4?", "n5*", "1,n1", "n1,n2", "~n1,2*"):
        assert _is_allele_like(token) is True, f"expected allele-like: {token!r}"
    for text in ("clade0", "Norway", "north", "n/a", "node1", "ST131"):
        assert _is_allele_like(text) is False, f"expected non-allele: {text!r}"

    # 25 rows with novel alleles in L1 + free text in Clade: L1 stays a locus,
    # Clade is auto-detected as metadata across both slow and fast parsers.
    lines = ["FILE\tClade\tL1\tL2"]
    for idx in range(25):
        lines.append(f"S{idx:02d}\tnorth\tn{idx + 1}\t{idx + 1}")
    tsv = "\n".join(lines)

    nodes, loci, meta_fields = _parse_rows(
        tsv, metadata_by_sample={}, extra_metadata_fields=[]
    )
    assert loci == ["L1", "L2"]
    assert "Clade" in meta_fields
    assert len(nodes) == 25

    table = parse_packed_table(tsv, None)
    assert table.loci == ["L1", "L2"]
    assert "Clade" in table.metadata_fields


def test_utf8_bom_stripped_consistently_across_slow_and_fast_parsers() -> None:
    """Leading UTF-8 BOM is stripped identically in all profile & metadata parsers."""
    # Put SCHEME first so an unstripped BOM would break META_COLUMNS matching.
    tsv_bom = "\ufeffSCHEME\tFILE\tST\tL1\tL2\nvpa\ts1\t1\t1\t1\nvpa\ts2\t2\t1\t2\n"
    meta_bom = "\ufeffCountry\tID\nUS\ts1\nUK\ts2\n"

    meta_map, meta_fields = _parse_metadata_text(meta_bom)
    assert meta_fields == ["Country"]
    assert meta_map == {"s1": {"Country": "US"}, "s2": {"Country": "UK"}}

    nodes_s, edges_s, fields_s = build_mst_from_tsv(
        tsv_bom, metadata_text=meta_bom, method="grapetree_classic"
    )
    nodes_f, edges_f, fields_f = build_fast_mst(
        tsv_bom, metadata_text=meta_bom, method="grapetree_classic"
    )
    assert fields_s == ["SCHEME", "ST", "Country"]
    assert fields_f == fields_s
    assert [(n["label"], n["meta"]) for n in nodes_s] == [
        (n["label"], n["meta"]) for n in nodes_f
    ]
    assert len(edges_s) == len(edges_f) == 1

    # Quoted CSV header with BOM
    csv_bom = '\ufeff"FILE","L1","L2"\n"s1","1","1"\n"s2","1","2"\n'
    table = parse_packed_table(csv_bom, None)
    assert table.loci == ["L1", "L2"]
    assert table.labels == ["s1", "s2"]

    # locus-diff, distance-matrix, heatmap, and result comparison with BOM
    diff = build_locus_diff_from_tsv(
        tsv_bom, left_label="s1", right_label="s2", include_missing=False
    )
    assert diff["distance"] == 1
    assert diff["differences"][0]["locus"] == "L2"

    labels, matrix, _, _ = build_distance_matrix_from_tsv(
        tsv_bom, include_missing=False
    )
    assert labels == ["s1", "s2"]
    assert matrix == [[0, 1], [1, 0]]

    h_labels, h_loci, _, _, _ = build_allele_heatmap_from_tsv(tsv_bom)
    assert h_labels == ["s1", "s2"]
    assert h_loci == ["L1", "L2"]

    cmp_bom = "\ufeffST\tFILE\tL1\n1\ts1\t1\n2\ts2\t2\n"
    cmp_res = build_result_comparison_from_tsv(cmp_bom, cmp_bom)
    assert cmp_res["summary"]["matched_samples"] == 2
    assert cmp_res["summary"]["same_st"] == 2


# ---------------------------------------------------------------------------
# Task 4: mst_summary member_count / meta_breakdown / node_count / loci_truncated
# ---------------------------------------------------------------------------


def test_mst_summary_respects_aggregated_member_count_and_meta_breakdown() -> None:
    """Aggregated nodes report true sample_count, cluster sizes, and weighted purity."""
    # 10 identical outbreak samples collapse into 1 node (8 US, 2 UK) + 1 singleton.
    lines = ["FILE\tSCHEME\tST\tL1\tL2"]
    meta_lines = ["ID\tCountry"]
    for idx in range(10):
        lines.append(f"outbreak_{idx:02d}\tvpa\t10\t1\t1")
        meta_lines.append(f"outbreak_{idx:02d}\t{'US' if idx < 8 else 'UK'}")
    lines.append("outlier\tvpa\t99\t9\t9")
    meta_lines.append("outlier\tJP")

    nodes, edges, meta_fields = build_mst_from_tsv(
        "\n".join(lines),
        metadata_text="\n".join(meta_lines),
        aggregate_profiles=True,
    )
    # Add a 20-locus jump edge? Here weight=2 <= 15 so all 11 samples cluster together.
    summary = summarize_mst_payload(
        {
            "nodes": nodes,
            "edges": edges,
            "metadata_fields": meta_fields,
            "aggregate_profiles": True,
        },
        method="grapetree_classic",
    )
    assert summary["node_count"] == 2
    assert summary["sample_count"] == 11
    assert summary["cluster_count"] == 1
    assert summary["unclustered_samples"] == 0
    assert summary["loci_truncated"] is False

    cluster = summary["clusters"][0]
    assert cluster["size"] == 11
    assert cluster["node_count"] == 2
    assert cluster["Country_dominant"] == "US"
    # 8 US / 11 total = 0.73 (instead of treating 10-sample node as weight 1).
    assert cluster["Country_purity"] == round(8 / 11, 2)
    assert cluster["Country_composition"] == {"US": 8, "UK": 2, "JP": 1}


def test_mst_summary_single_aggregated_outbreak_node_forms_cluster() -> None:
    """A single aggregated node with >=5 identical samples is detected as a cluster."""
    payload = {
        "nodes": [
            {
                "id": 0,
                "label": "s1 (+9)",
                "member_count": 10,
                "members": [f"s{i}" for i in range(1, 11)],
                "meta": {"Source": "clinic | food"},
                "meta_breakdown": {"Source": {"clinic": 7, "food": 1}},
            }
        ],
        "edges": [],
        "metadata_fields": ["Source"],
        "aggregate_profiles": True,
    }
    summary = summarize_mst_payload(payload, method="grapetree_v2")
    assert summary["node_count"] == 1
    assert summary["sample_count"] == 10
    assert summary["cluster_count"] == 1
    assert summary["unclustered_samples"] == 0
    cluster = summary["clusters"][0]
    assert cluster["size"] == 10
    assert cluster["node_count"] == 1
    assert cluster["Source_dominant"] == "clinic"
    assert cluster["Source_purity"] == 0.7
    # 2 members without Source value are credited to "unknown".
    assert cluster["Source_composition"] == {"clinic": 7, "unknown": 2, "food": 1}


def test_mst_summary_detects_fast_mst_loci_truncation() -> None:
    """Positive-weight edges with omitted mismatch_loci set loci_truncated=True."""
    payload = {
        "nodes": [
            {"id": 0, "label": "s1", "member_count": 1, "meta": {}},
            {"id": 1, "label": "s2", "member_count": 1, "meta": {}},
            {"id": 2, "label": "s3", "member_count": 1, "meta": {}},
        ],
        "edges": [
            {
                "source": 0,
                "target": 1,
                "source_label": "s1",
                "target_label": "s2",
                "weight": 5,
                "mismatch_loci": ["L1", "L2", "L3", "L4", "L5"],
            },
            {
                "source": 1,
                "target": 2,
                "source_label": "s2",
                "target_label": "s3",
                "weight": 2,
                "mismatch_loci": [],
            },
        ],
        "metadata_fields": [],
        "aggregate_profiles": True,
    }
    summary = summarize_mst_payload(payload, method="grapetree_classic")
    assert summary["loci_truncated"] is True
    assert any("omitted" in tip for tip in summary["suggested_analysis"])


# ---------------------------------------------------------------------------
# Task 5: Chunked 413, /api/schemes & post-processing JSON 500, export collisions
# ---------------------------------------------------------------------------


def test_chunked_oversized_request_returns_413_json_not_400() -> None:
    """Chunked body exceeding MAX_CONTENT_LENGTH (no Content-Length) returns 413."""
    app = create_visual_app(title="chunked test")
    app.config["MAX_CONTENT_LENGTH"] = 64
    client = app.test_client()

    body = json.dumps({"tsv": "FILE\tL1\n" + "s1\t1\n" * 20}).encode("utf-8")
    assert len(body) > 64

    # Simulate Werkzeug's chunked WSGI environ (no CONTENT_LENGTH +
    # wsgi.input_terminated=True) so _reject_oversized_bodies sees
    # content_length=None and _require_payload_dict enforces the cap.
    resp = client.post(
        "/api/mst",
        environ_overrides={
            "wsgi.input": io.BytesIO(body),
            "wsgi.input_terminated": True,
            "CONTENT_LENGTH": "",
            "CONTENT_TYPE": "application/json",
            "HTTP_TRANSFER_ENCODING": "chunked",
        },
    )
    assert resp.status_code == 413
    assert resp.content_type == "application/json"
    assert "error" in resp.get_json()

    # Exact-boundary chunked JSON (== MAX_CONTENT_LENGTH) must still succeed.
    exact_body = json.dumps({"tsv": "FILE\tL1\ns1\t1\ns2\t2"}).encode("utf-8")
    app.config["MAX_CONTENT_LENGTH"] = len(exact_body)
    ok_resp = client.post(
        "/api/mst",
        environ_overrides={
            "wsgi.input": io.BytesIO(exact_body),
            "wsgi.input_terminated": True,
            "CONTENT_LENGTH": "",
            "CONTENT_TYPE": "application/json",
            "HTTP_TRANSFER_ENCODING": "chunked",
        },
    )
    assert ok_resp.status_code == 200

    # Malformed JSON still returns 400 JSON.
    bad_resp = client.post(
        "/api/mst",
        data="{not-json",
        content_type="application/json",
    )
    assert bad_resp.status_code == 400
    assert bad_resp.content_type == "application/json"


def test_api_schemes_and_postprocessing_errors_return_json_500(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Uncaught /api/schemes and post-processing failures return JSON 500."""
    app = create_visual_app(title="500 test")
    app.config["TESTING"] = True
    client = app.test_client()
    tsv = "FILE\tL1\tL2\ns1\t1\t1\ns2\t1\t2\n"

    # 1) GET /api/schemes internal failure -> JSON 500
    def _boom_schemes() -> list[dict[str, object]]:
        raise RuntimeError("corrupt cache")

    monkeypatch.setattr(api_routes, "list_available_schemes", _boom_schemes)
    resp_schemes = client.get("/api/schemes")
    assert resp_schemes.status_code == 500
    assert resp_schemes.content_type == "application/json"
    assert resp_schemes.get_json() == {"error": "Scheme listing failed"}

    # 2) POST /api/mst post-processing failure -> JSON 500
    def _boom_cluster(*_args: object, **_kwargs: object) -> object:
        raise RuntimeError("cluster boom")

    monkeypatch.setattr(api_routes, "_cluster_nodes", _boom_cluster)
    resp_mst = client.post("/api/mst", json={"tsv": tsv})
    assert resp_mst.status_code == 500
    assert resp_mst.content_type == "application/json"
    assert resp_mst.get_json() == {"error": "MST generation failed"}

    # 3) POST /api/distance-matrix post-processing failure -> JSON 500
    monkeypatch.setattr(api_routes, "_cluster_nodes_by_matrix", _boom_cluster)
    resp_mat = client.post("/api/distance-matrix", json={"tsv": tsv})
    assert resp_mat.status_code == 500
    assert resp_mat.content_type == "application/json"
    assert resp_mat.get_json() == {"error": "Distance matrix generation failed"}

    # 4) POST /api/allele-heatmap post-processing failure -> JSON 500
    monkeypatch.setattr(api_routes, "_build_table_rows", _boom_cluster)
    resp_hm = client.post("/api/allele-heatmap", json={"tsv": tsv})
    assert resp_hm.status_code == 500
    assert resp_hm.content_type == "application/json"
    assert resp_hm.get_json() == {"error": "Allele heatmap generation failed"}


def test_choose_root_id_terminates_on_cyclic_edges() -> None:
    """_choose_root_id must not infinite-loop if given cyclic adjacency."""
    nodes = [
        {"id": 0, "label": "a", "member_count": 1},
        {"id": 1, "label": "b", "member_count": 1},
        {"id": 2, "label": "c", "member_count": 1},
    ]
    cyclic_edges = [
        {"source": 0, "target": 1, "weight": 1},
        {"source": 1, "target": 2, "weight": 1},
        {"source": 2, "target": 0, "weight": 1},
    ]
    root = _choose_root_id(nodes, cyclic_edges)
    assert root in (0, 1, 2)


def test_cli_export_disambiguates_colliding_metadata_columns(tmp_path: Path) -> None:
    """--include-meta must never overwrite base row keys or duplicate headers."""
    # Matrix export: metadata contains "sample_id" and a sample label "s1".
    matrix_out = tmp_path / "matrix.tsv"
    emit_export_payload(
        kind="matrix",
        payload={
            "labels": ["s1", "s2"],
            "matrix": [[0, 3], [3, 0]],
            "nodes": [
                {
                    "label": "s1",
                    "meta": {"sample_id": "META1", "s1": "ALT1", "ST": "11"},
                },
                {
                    "label": "s2",
                    "meta": {"sample_id": "META2", "s1": "ALT2", "ST": "12"},
                },
            ],
            "metadata_fields": ["sample_id", "s1", "ST"],
            "aggregate_profiles": True,
        },
        output=matrix_out,
        output_format="tsv",
        schema_version="gmlst-visual-export-v1",
        include_meta=True,
        columns_spec=None,
    )
    mat_lines = matrix_out.read_text(encoding="utf-8").splitlines()
    assert mat_lines[0] == "sample_id\ts1\ts2\tmeta_sample_id\tmeta_s1\tST"
    assert mat_lines[1] == "s1\t0\t3\tMETA1\tALT1\t11"
    assert mat_lines[2] == "s2\t3\t0\tMETA2\tALT2\t12"

    # Heatmap export: metadata contains "sample_id", locus "L1", and "meta_L1".
    heatmap_out = tmp_path / "heatmap.tsv"
    emit_export_payload(
        kind="heatmap",
        payload={
            "labels": ["s1"],
            "loci": ["L1", "L2"],
            "cells": [[{"value": "1"}, {"value": "2"}]],
            "nodes": [
                {
                    "label": "s1",
                    "meta": {
                        "sample_id": "M_ID",
                        "meta_L1": "M_FIRST",
                        "L1": "M_L1",
                    },
                }
            ],
            "metadata_fields": ["sample_id", "meta_L1", "L1"],
            "aggregate_profiles": True,
        },
        output=heatmap_out,
        output_format="tsv",
        schema_version="gmlst-visual-export-v1",
        include_meta=True,
        columns_spec=None,
    )
    hm_lines = heatmap_out.read_text(encoding="utf-8").splitlines()
    assert hm_lines[0] == "sample_id\tL1\tL2\tmeta_sample_id\tmeta_L1\tmeta_L1_2"
    assert hm_lines[1] == "s1\t1\t2\tM_ID\tM_FIRST\tM_L1"

    # MST export: metadata contains "label" colliding with source/target_label.
    mst_out = tmp_path / "mst.tsv"
    emit_export_payload(
        kind="mst",
        payload={
            "nodes": [
                {"label": "s1", "meta": {"label": "L_A", "ST": "1"}},
                {"label": "s2", "meta": {"label": "L_B", "ST": "2"}},
            ],
            "edges": [
                {
                    "source_label": "s1",
                    "target_label": "s2",
                    "weight": 1,
                    "asymmetric_weight": 1,
                }
            ],
            "metadata_fields": ["label", "ST"],
            "aggregate_profiles": True,
        },
        output=mst_out,
        output_format="tsv",
        schema_version="gmlst-visual-export-v1",
        include_meta=True,
        columns_spec=None,
    )
    mst_lines = mst_out.read_text(encoding="utf-8").splitlines()
    assert mst_lines[0] == (
        "source_label\ttarget_label\tweight\tasymmetric_weight\t"
        "source_meta_label\tsource_ST\ttarget_meta_label\ttarget_ST"
    )
    assert mst_lines[1] == "s1\ts2\t1\t1\tL_A\t1\tL_B\t2"


def test_app_unexpected_exception_handler_returns_json_500_on_non_api_route() -> None:
    """Uncaught exceptions on non-/api routes must return JSON 500, not HTML."""
    app = create_visual_app(title="fallback 500 test")
    app.config["TESTING"] = False
    app.config["PROPAGATE_EXCEPTIONS"] = False

    @app.get("/boom")
    def _boom() -> str:
        raise RuntimeError("unexpected non-api failure")

    client = app.test_client()
    resp = client.get("/boom")
    assert resp.status_code == 500
    assert resp.is_json
    assert resp.get_json() == {"error": "Internal server error"}

    # HTTPException (404) continues delegating to _json_http_error.
    not_found = client.get("/does-not-exist")
    assert not_found.status_code == 404
    assert not_found.is_json
    assert "error" in not_found.get_json()
