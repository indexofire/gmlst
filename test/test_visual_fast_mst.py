"""Tests for the packed numpy/numba fast MST path."""

from __future__ import annotations

import random
from pathlib import Path
from typing import cast

import numpy as np
import pytest

from gmlst.visual import fast_mst
from gmlst.visual.fast_mst import build_fast_mst, parse_packed_table
from gmlst.visual.mst import build_mst_from_tsv
from gmlst.visual.mst_shared import (
    _aggregate_profiles,
    _parse_metadata_text,
    _parse_rows,
    _profile_difference,
    is_missing,
)


def _make_tsv(
    rows: int,
    loci: int,
    *,
    seed: int = 7,
    missing_rate: float = 0.1,
) -> str:
    rng = random.Random(seed)
    header = "FILE\tSCHEME\tST\t" + "\t".join(f"L{i}" for i in range(loci))
    lines = [header]
    for row in range(rows):
        values = []
        for locus in range(loci):
            if rng.random() < missing_rate:
                values.append(rng.choice(["-", "LNF", "~", ""]))
            elif rng.random() < 0.2:
                values.append(f"~{100 + (row + locus * 3) % 7}")
            else:
                values.append(str(100 + (row + locus * 3) % 7))
        lines.append(f"S{row:03d}\tsenterica\t{100 + row % 3}\t" + "\t".join(values))
    return "\n".join(lines)


def test_packed_parser_reproduces_profiles() -> None:
    tsv = _make_tsv(40, 30)
    table = parse_packed_table(tsv, None)
    metadata_by_sample, extra = _parse_metadata_text(None)
    nodes, loci, _fields = _parse_rows(
        tsv,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra,
    )

    assert table.loci == loci
    assert table.labels == [node.label for node in nodes]
    for row, node in enumerate(nodes):
        for locus, value in enumerate(node.profile):
            code = int(table.codes[row, locus])
            expected = "" if is_missing(value) else value
            assert table.tokens[locus][code] == expected


def test_packed_aggregation_matches_reference() -> None:
    tsv = _make_tsv(60, 25)
    table = parse_packed_table(tsv, None)
    metadata_by_sample, extra = _parse_metadata_text(None)
    nodes, _loci, _fields = _parse_rows(
        tsv,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra,
    )
    expected = sorted(sorted(node.members) for node in _aggregate_profiles(nodes)[0])
    groups = fast_mst._group_profiles(table)
    actual = sorted(
        sorted(table.labels[index] for index in members) for members in groups.values()
    )
    assert actual == expected


def test_packed_distance_matches_reference() -> None:
    tsv = _make_tsv(30, 20)
    table = parse_packed_table(tsv, None)
    metadata_by_sample, extra = _parse_metadata_text(None)
    nodes, loci, _fields = _parse_rows(
        tsv,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra,
    )
    from gmlst.visual.mst_grapetree import _normalized_symmetric_distance

    expected = np.asarray(_normalized_symmetric_distance(nodes, loci))
    actual = fast_mst._distance_matrix(table.codes)
    assert np.allclose(actual, expected, atol=1e-4)


@pytest.mark.parametrize("include_missing", [False, True])
def test_fast_mst_edge_weights_match_profile_difference(
    include_missing: bool,
) -> None:
    tsv = _make_tsv(50, 20)
    nodes, edges, _fields = build_fast_mst(
        tsv,
        include_missing=include_missing,
        aggregate_profiles=True,
    )
    metadata_by_sample, extra = _parse_metadata_text(None)
    parsed, loci, _ = _parse_rows(
        tsv,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra,
    )
    member_to_node = {
        member: node
        for node in _aggregate_profiles(parsed)[0]
        for member in node.members
    }
    payload_by_id = {int(cast(int, node["id"])): node for node in nodes}
    for edge in edges:
        src_members = cast(
            list[str], payload_by_id[int(cast(int, edge["source"]))]["members"]
        )
        tgt_members = cast(
            list[str], payload_by_id[int(cast(int, edge["target"]))]["members"]
        )
        left = member_to_node[str(src_members[0])]
        right = member_to_node[str(tgt_members[0])]
        weight, _ = _profile_difference(
            left.profile,
            right.profile,
            loci,
            include_missing=include_missing,
        )
        assert edge["weight"] == weight


def test_fast_mst_aggregation_off_keeps_every_sample() -> None:
    tsv = _make_tsv(20, 10, missing_rate=0)
    # Duplicate every profile (with fresh sample IDs) so aggregation has work.
    lines = tsv.splitlines()
    for line in lines[1:]:
        cells = line.split("\t")
        cells[0] = cells[0] + "-copy"
        lines.append("\t".join(cells))
    duplicated = "\n".join(lines)

    nodes, edges, _fields = build_fast_mst(
        duplicated,
        aggregate_profiles=False,
    )
    assert len(nodes) == 40
    assert len(edges) == 39
    assert any(edge["weight"] == 0 for edge in edges)


def test_fast_mst_wide_allele_space_uses_16_bit_codes() -> None:
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(3))
    lines = [header]
    for row in range(300):
        lines.append(f"S{row}\t{row}\t{row % 7}\t{row % 5}")
    table = parse_packed_table("\n".join(lines), None)
    assert table.codes.dtype == np.uint16

    nodes, edges, _fields = build_fast_mst("\n".join(lines))
    assert len(nodes) == 300
    assert len(edges) == 299


def test_build_mst_routes_large_inputs_to_fast_path(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import mst

    monkeypatch.setattr(mst, "FAST_PATH_CELLS", 1)
    monkeypatch.setattr(mst, "FAST_PATH_SAMPLES", 1)
    tsv = _make_tsv(25, 12)
    nodes, edges, _fields = build_mst_from_tsv(tsv, method="grapetree_classic")
    assert len(nodes) == 25
    assert len(edges) == 24


def test_fast_mst_rejects_inputs_above_the_node_cap() -> None:
    tsv = _make_tsv(30, 8, missing_rate=0)
    with pytest.raises(ValueError, match="too many nodes"):
        build_fast_mst(tsv, max_nodes=3)


def test_fast_mst_single_sample_is_edgeless() -> None:
    nodes, edges, _fields = build_fast_mst("FILE\tL1\nS0\t1")
    assert len(nodes) == 1
    assert edges == []


def test_register_token_rejects_more_than_65535_codes() -> None:
    tokens = [""] + [str(index) for index in range(65535)]
    by_raw: dict[str, int] = {}
    by_normalised = {str(index): index for index in range(65535)}
    with pytest.raises(ValueError, match="65535"):
        fast_mst._register_token(tokens, by_raw, by_normalised, "new-allele")


def test_fast_mst_numpy_fallback_matches_numba(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    tsv = _make_tsv(30, 15)
    nodes_fast, edges_fast, _ = build_fast_mst(tsv)
    monkeypatch.setattr(fast_mst, "_NUMBA", None)
    nodes_slow, edges_slow, _ = build_fast_mst(tsv)

    def key(edges: list[dict[str, object]]) -> list[tuple[object, object, object]]:
        return [(edge["source"], edge["target"], edge["weight"]) for edge in edges]

    assert len(nodes_fast) == len(nodes_slow)
    assert key(edges_fast) == key(edges_slow)


def test_fast_mst_mismatch_loci_are_locus_names() -> None:
    tsv = _make_tsv(25, 12)
    table = parse_packed_table(tsv, None)
    nodes, edges, _fields = build_fast_mst(tsv, aggregate_profiles=True)
    assert len(nodes) <= 2000  # locus lists are included on this path
    locus_names = set(table.loci)
    for edge in edges:
        assert set(cast(list[str], edge["mismatch_loci"])) <= locus_names
        assert set(cast(list[str], edge["asymmetric_mismatch_loci"])) <= locus_names


def test_packed_distance_with_no_comparable_loci_matches_reference() -> None:
    tsv = "\n".join(
        [
            "FILE\tA\tB\tC\tD",
            "S1\t-\t-\t-\t-",
            "S2\t1\t1\t1\t1",
            "S3\t1\t1\t2\t2",
        ]
    )
    table = parse_packed_table(tsv, None)
    metadata_by_sample, extra = _parse_metadata_text(None)
    nodes, loci, _fields = _parse_rows(
        tsv,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra,
    )
    from gmlst.visual.mst_grapetree import _normalized_symmetric_distance

    expected = np.asarray(_normalized_symmetric_distance(nodes, loci))
    actual = fast_mst._distance_matrix(table.codes)
    assert np.allclose(actual, expected, atol=1e-5)
    assert float(actual[0, 1]) == pytest.approx(4.0)


def test_fast_eburst_weights_match_reference_below_cap() -> None:
    from gmlst.visual.mst_grapetree import _eburst_weights as reference

    rng = np.random.default_rng(11)
    n = 24
    dist = rng.integers(0, 10, size=(n, n)).astype(np.float32)
    dist = np.maximum(dist, dist.T)
    np.fill_diagonal(dist, 0)
    groups = [int(value) for value in rng.integers(1, 4, size=n)]

    fast = fast_mst._eburst_weights(dist, groups)
    expected = np.asarray(reference(dist.tolist(), groups), dtype=np.float64)
    assert fast.dtype == np.float64
    assert np.array_equal(fast, expected)


def test_packed_parser_handles_quotes_and_blank_lines() -> None:
    quoted = 'FILE,Note,L1,L2\ns1,"a,b",1,2\ns2,"c",3,4'
    table = parse_packed_table(quoted, None)
    assert table.loci == ["L1", "L2"]
    assert table.labels == ["s1", "s2"]

    blank = "FILE\tClade\tL1\tL2\n\ns1\tclade0\t1\t2\ns2\tclade1\t3\t4"
    table = parse_packed_table(blank, None)
    assert table.loci == ["L1", "L2"]
    assert "Clade" in table.metadata_fields


def test_packed_parser_keeps_single_locus_free_text() -> None:
    tsv = "FILE\tClade\ns1\tclade0\ns2\tclade1"
    table = parse_packed_table(tsv, None)
    assert table.loci == ["Clade"]


def test_fast_mst_mismatch_loci_order_matches_reference() -> None:
    tsv = "FILE\tA\tB\tC\nS1\t1\t-\t3\nS2\t2\t1\t4"
    _nodes, edges, _fields = build_fast_mst(tsv, include_missing=True)
    metadata_by_sample, extra = _parse_metadata_text(None)
    parsed, loci, _ = _parse_rows(
        tsv,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra,
    )
    weight, mismatch = _profile_difference(
        parsed[0].profile,
        parsed[1].profile,
        loci,
        include_missing=True,
    )
    assert edges[0]["weight"] == weight
    assert edges[0]["mismatch_loci"] == list(mismatch)


def test_fast_mst_keeps_loci_for_top_edges_above_the_cutoff() -> None:
    rows = ["FILE\tL1"] + [f"S{index}\t{index + 1}" for index in range(2501)]
    nodes, edges, _fields = build_fast_mst("\n".join(rows))
    assert len(nodes) == 2501
    kept = [edge for edge in edges if edge["mismatch_loci"]]
    assert len(kept) == fast_mst.PAYLOAD_LOCI_TOP_EDGES
    assert all(edge["mismatch_loci"] == ["L1"] for edge in kept)


@pytest.mark.parametrize("method", ["grapetree_classic", "grapetree_v2", "edmonds"])
@pytest.mark.parametrize("include_missing", [False, True])
@pytest.mark.parametrize("aggregate_profiles", [True, False])
def test_fast_mst_matches_slow_path(
    method: str,
    include_missing: bool,
    aggregate_profiles: bool,
) -> None:
    """Packed fast path must produce identical payloads to the string path.

    classic resolves ties with the string path's Kruskal edge order
    (``_prim_mst_lex``), v2 and edmonds with the same solvers on canonically
    ordered nodes.
    """
    base_tsv = _make_tsv(30, 18, seed=13, missing_rate=0.12)
    lines = base_tsv.splitlines()
    # Add duplicates and EnteroBase '0'/'N' missing tokens to exercise aggregation.
    for idx in (1, 2, 5):
        parts = lines[idx].split("\t")
        parts[0] = parts[0] + "_dup"
        lines.append("\t".join(parts))
    lines.append(
        "S_ZERO\tsenterica\t100\t"
        + "\t".join(
            "0" if k % 3 == 0 else ("N" if k % 5 == 0 else "101") for k in range(18)
        )
    )
    tsv = "\n".join(lines)

    nodes_slow, edges_slow, meta_slow = build_mst_from_tsv(
        tsv,
        include_missing=include_missing,
        aggregate_profiles=aggregate_profiles,
        method=method,  # type: ignore[arg-type] - parametrized valid literal
    )
    nodes_fast, edges_fast, meta_fast = build_fast_mst(
        tsv,
        include_missing=include_missing,
        aggregate_profiles=aggregate_profiles,
        method=method,
    )

    assert meta_fast == meta_slow
    assert [(n["id"], n["label"], n["members"]) for n in nodes_fast] == [
        (n["id"], n["label"], n["members"]) for n in nodes_slow
    ]
    assert edges_fast == edges_slow


def test_multicopy_as_missing_matches_niph_across_slow_fast_matrix_and_cli(
    tmp_path: Path,
) -> None:
    import json

    from click.testing import CliRunner

    from gmlst.cli import main
    from gmlst.visual.mst import (
        build_distance_matrix_from_tsv,
        build_locus_diff_from_tsv,
    )

    tsv = "\n".join(
        [
            "FILE\tSCHEME\tST\tl1\tl2\tl3",
            "s1\tdemo\t-\t1\t2*\t3",
            "s2\tdemo\t-\t1,2\t2\t3",
            "s3\tdemo\t-\t1\t2\t4",
        ]
    )

    # Default: "1,2" vs "1" counts as +1 difference (s1 vs s2 distance = 1)
    _, mat_default, _, _ = build_distance_matrix_from_tsv(
        tsv, include_missing=False, aggregate_profiles=False
    )
    assert mat_default[0][1] == 1

    # With multicopy_as_missing=True: "1,2" acts like NIPH (missing -> distance 0),
    # while "2*" still normalizes to "2" (distance 0).
    _, mat_mc, _, _ = build_distance_matrix_from_tsv(
        tsv,
        include_missing=False,
        multicopy_as_missing=True,
        aggregate_profiles=False,
    )
    assert mat_mc[0][1] == 0
    assert mat_mc[0][2] == 1

    # Slow and fast MST agree with multicopy_as_missing=True
    nodes_s, edges_s, _ = build_mst_from_tsv(
        tsv,
        include_missing=False,
        multicopy_as_missing=True,
        aggregate_profiles=False,
    )
    nodes_f, edges_f, _ = build_fast_mst(
        tsv,
        include_missing=False,
        multicopy_as_missing=True,
        aggregate_profiles=False,
    )
    assert edges_s == edges_f
    assert sorted(int(cast(int, e["weight"])) for e in edges_s) == [0, 1]

    # Locus diff reports distance 0 between s1 and s2 when multicopy_as_missing=True
    diff = build_locus_diff_from_tsv(
        tsv,
        left_label="s1",
        right_label="s2",
        include_missing=False,
        multicopy_as_missing=True,
    )
    assert diff["distance"] == 0

    # CLI flag --multicopy-as-missing works end-to-end
    tsv_path = tmp_path / "mc.tsv"
    tsv_path.write_text(tsv)
    res = CliRunner().invoke(
        main,
        [
            "visual",
            "mst",
            "--input",
            str(tsv_path),
            "--no-aggregate-profiles",
            "--multicopy-as-missing",
            "--format",
            "json",
        ],
    )
    assert res.exit_code == 0, res.output
    payload = json.loads(res.output)["data"]
    assert sorted(int(e["weight"]) for e in payload["edges"]) == [0, 1]


def test_numba_kernels_compile_with_disk_cache() -> None:
    """All visual MST Numba kernels must compile and execute with cache=True."""
    from gmlst.visual import _mst_edmonds_kernels, mst_edmonds, mst_grapetree

    if fast_mst._NUMBA is None:
        pytest.skip("numba not installed")

    codes_u8 = np.array([[1, 1, 2], [1, 2, 2], [2, 2, 0]], dtype=np.uint8)
    codes_i32 = codes_u8.astype(np.int32)
    out_f32 = np.zeros((3, 3), dtype=np.float32)
    out_i32 = np.zeros((3, 3), dtype=np.int32)

    k_float = fast_mst._get_or_compile_kernel(1, packed=False)
    k_packed = fast_mst._get_or_compile_kernel(1, packed=True)
    k_asym = mst_grapetree._get_asym_kernel()
    k_sym_asym = _mst_edmonds_kernels.get_sym_asym_kernel(mst_edmonds._NUMBA)
    k_contract = _mst_edmonds_kernels.get_edmonds_contract_kernel(mst_edmonds._NUMBA)

    assert k_float is not None and k_float._cache is not None
    assert k_packed is not None and k_packed._cache is not None
    assert k_asym is not None and k_asym._cache is not None
    assert k_sym_asym is not None and k_sym_asym._cache is not None
    assert k_contract is not None and k_contract._cache is not None

    k_float(codes_u8, out_f32, 8)
    k_packed(codes_u8, out_i32, 8)
    k_asym(codes_i32, out_f32, False)
    k_sym_asym(codes_i32, out_i32, out_i32.copy(), False, 8)

    w = np.array([[np.inf, 1.0], [2.0, np.inf]], dtype=np.float64)
    ou = np.array([[0, 0], [1, 1]], dtype=np.int32)
    ov = np.array([[0, 1], [0, 1]], dtype=np.int32)
    k_contract(w, ou, ov, 0)


def test_grapetree_v2_shortcuts_preserve_exact_float_distances() -> None:
    """Shortcuts and branch recrafting preserve exact float dist (no int trunc)."""
    from gmlst.visual.mst_grapetree import (
        _branch_recraft_v2,
        _shortcut_links_and_contract,
    )

    dist = np.array(
        [
            [0.0, 1.5, 1.75],
            [1.5, 0.0, 2.5],
            [1.75, 2.5, 0.0],
        ],
        dtype=np.float32,
    )
    weights = np.array([0.0, 0.33, 0.66], dtype=np.float64)
    shortcuts, presence = _shortcut_links_and_contract(dist.copy(), weights)

    assert len(shortcuts) == 2
    by_target = {tgt: (src, length) for src, tgt, length in shortcuts}
    assert by_target[1] == (0, pytest.approx(1.5))
    assert by_target[2] == (0, pytest.approx(1.75))
    assert presence.tolist() == [0]

    recrafted = _branch_recraft_v2(shortcuts, dist, weights, n_loci=4)
    assert recrafted == [(0, 1), (0, 2)]
