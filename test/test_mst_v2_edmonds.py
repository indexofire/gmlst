"""Regression and performance tests for grapetree_v2 and edmonds MST backends."""

from __future__ import annotations

import random
import time
from typing import cast

import numpy as np
import pytest

from gmlst.visual import mst_edmonds, mst_grapetree
from gmlst.visual.mst import build_mst_from_tsv
from gmlst.visual.mst_edmonds import (
    build_edmonds_mst,
    build_edmonds_mst_rootless,
    solve_rootless_arborescence,
)
from gmlst.visual.mst_grapetree import (
    _asymmetric_distance_matrix,
    _encode_v2_profiles,
    _harmonic_weights,
    build_grapetree_v2_mst,
)
from gmlst.visual.mst_shared import DirectedEdge, MstNode


def _undirected_edge_set(
    edges: list[dict[str, object]],
) -> set[tuple[str, str, int]]:
    return {
        (
            min(str(e["source_label"]), str(e["target_label"])),
            max(str(e["source_label"]), str(e["target_label"])),
            cast(int, e["weight"]),
        )
        for e in edges
    }


def test_v2_asymmetric_distance_direction_complete_parent_to_missing_child() -> None:
    """Complete ancestor must have 0 asymmetric distance to its missing-data child."""
    loci = ["L1", "L2", "L3", "L4"]
    parent = MstNode("parent", ("1", "1", "1", "1"), {}, ("parent",), "1|1|1|1")
    child = MstNode("child", ("-", "-", "1", "1"), {}, ("child",), "||1|1")
    other = MstNode("other", ("2", "2", "2", "2"), {}, ("other",), "2|2|2|2")
    nodes = [parent, child, other]

    codes = _encode_v2_profiles(nodes, len(loci))
    dist = _asymmetric_distance_matrix(codes, include_missing=False)

    # dist[source, target]: parent -> child ignores child's missing loci (0.0);
    # child -> parent penalizes missing loci in child where parent is present (>0).
    assert float(dist[0, 1]) == pytest.approx(0.0)
    assert float(dist[1, 0]) == pytest.approx(2.0)

    tsv = "\n".join(
        [
            "FILE\tL1\tL2\tL3\tL4",
            "parent\t1\t1\t1\t1",
            "child\t-\t-\t1\t1",
            "other\t2\t2\t2\t2",
        ]
    )
    _, edges, _ = build_mst_from_tsv(tsv, include_missing=False, method="grapetree_v2")
    directed = {(str(e["source_label"]), str(e["target_label"])) for e in edges}
    assert ("parent", "child") in directed
    assert ("child", "parent") not in directed


def test_v2_harmonic_weights_prioritize_harmonic_mean_over_group_size() -> None:
    """Central singleton hub must outrank a duplicated peripheral leaf."""
    # Node 0 is central (dist 1 to 1,2,3, dist 2 to peripheral 4).
    # Node 4 is peripheral (dist 2 to 0, dist 3 to 1,2,3) but has group_size=2.
    dist = np.array(
        [
            [0.0, 1.0, 1.0, 1.0, 2.0],
            [1.0, 0.0, 2.0, 2.0, 3.0],
            [1.0, 2.0, 0.0, 2.0, 3.0],
            [1.0, 2.0, 2.0, 0.0, 3.0],
            [2.0, 3.0, 3.0, 3.0, 0.0],
        ],
        dtype=np.float32,
    )
    weights = _harmonic_weights(dist, group_sizes=[1, 1, 1, 1, 2])
    assert float(weights[0]) == 0.0
    assert float(weights[0]) < float(weights[4])


def test_edmonds_rootless_breaks_heavy_cycle_edge() -> None:
    """Rootless Edmonds must break the heaviest cycle edge (100), not by label."""
    nodes = [
        MstNode("a", ("1",), {}, ("a",), "1"),
        MstNode("b", ("2",), {}, ("b",), "2"),
        MstNode("c", ("3",), {}, ("c",), "3"),
    ]
    # Directed 3-cycle: a->b (100), b->c (2), c->a (2).
    # Optimal rootless arborescence roots at b: b->c (2), c->a (2) => total 4.
    edges = [
        DirectedEdge(0, 1, 100, 100, 100.0, "a", "b", (), ()),
        DirectedEdge(1, 2, 2, 2, 2.0, "b", "c", (), ()),
        DirectedEdge(2, 0, 2, 2, 2.0, "c", "a", (), ()),
        DirectedEdge(1, 0, 50, 50, 50.0, "b", "a", (), ()),
        DirectedEdge(2, 1, 50, 50, 50.0, "c", "b", (), ()),
        DirectedEdge(0, 2, 50, 50, 50.0, "a", "c", (), ()),
    ]
    selected = build_edmonds_mst_rootless(nodes, edges)
    assert len(selected) == 2
    assert sum(edge.combined_weight for edge in selected) == pytest.approx(4.0)
    assert {(edge.source, edge.target) for edge in selected} == {(1, 2), (2, 0)}


def test_solve_rootless_arborescence_deep_mutual_cycles_no_recursion_error() -> None:
    """1100 nodes with nested 2-cycles must complete iteratively without overflow."""
    n = 1100
    # Increasing chain distances force >1000 nested mutual-nearest-neighbor
    # contractions (well past Python's default 1000-frame recursion limit).
    idx = np.arange(n, dtype=np.float64)
    # Pairwise distance |i - j| plus tiny monotonic asymmetry so every step
    # contracts sequentially from left to right.
    cost = (
        np.abs(idx[:, None] - idx[None, :]) * 10.0
        + (idx[:, None] + idx[None, :]) * 1e-4
    )
    np.fill_diagonal(cost, np.inf)

    started = time.perf_counter()
    arcs = solve_rootless_arborescence(cost)
    elapsed = time.perf_counter() - started

    assert len(arcs) == n - 1
    assert elapsed < 10.0
    # Every edge in a chain MST connects adjacent indices |u - v| == 1.
    assert all(abs(u - v) == 1 for u, v in arcs)


def test_v2_is_invariant_to_input_row_order() -> None:
    """Shuffling profile TSV rows must yield the same grapetree_v2 edge set."""
    rng = random.Random(2026)
    loci = [f"L{k}" for k in range(30)]
    base = ["1"] * len(loci)
    rows: list[str] = ["FILE\t" + "\t".join(loci)]
    sample_rows: list[str] = []
    for i in range(40):
        prof = list(base)
        for _ in range(rng.randint(1, 5)):
            pos = rng.randrange(len(loci))
            prof[pos] = str(rng.randint(2, 6))
        if i % 4 == 0:
            prof[rng.randrange(len(loci))] = "-"
        sample_rows.append(f"S{i:03d}\t" + "\t".join(prof))

    tsv_forward = "\n".join([*rows, *sample_rows])
    shuffled = list(sample_rows)
    rng.shuffle(shuffled)
    tsv_shuffled = "\n".join([*rows, *shuffled])

    _, edges_fwd, _ = build_mst_from_tsv(
        tsv_forward, include_missing=False, method="grapetree_v2"
    )
    _, edges_shuf, _ = build_mst_from_tsv(
        tsv_shuffled, include_missing=False, method="grapetree_v2"
    )

    assert _undirected_edge_set(edges_fwd) == _undirected_edge_set(edges_shuf)
    assert sum(cast(int, e["weight"]) for e in edges_fwd) == sum(
        cast(int, e["weight"]) for e in edges_shuf
    )


def test_numba_and_numpy_fallback_match_for_edmonds_and_v2(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Numba distance kernels and NumPy fallbacks must produce identical MSTs."""
    rng = random.Random(99)
    n_samples = 250
    n_loci = 210  # 52,500 cells >= _NUMBA_MIN_CELLS (50,000)
    loci = [f"L{k}" for k in range(n_loci)]
    ancestors = [[str(rng.randint(1, 4)) for _ in range(n_loci)] for _ in range(4)]
    nodes: list[MstNode] = []
    for i in range(n_samples):
        prof = list(ancestors[i % 4])
        for _ in range(rng.randint(1, 4)):
            prof[rng.randrange(n_loci)] = str(rng.randint(5, 12))
        if i % 5 == 0:
            prof[rng.randrange(n_loci)] = "-"
        profile = tuple(prof)
        key = "|".join("" if v == "-" else v for v in profile)
        nodes.append(MstNode(f"S{i:03d}", profile, {}, (f"S{i:03d}",), key))

    v2_fast = build_grapetree_v2_mst(nodes, loci, include_missing=False)
    ed_fast = build_edmonds_mst(nodes, loci, include_missing=False)

    monkeypatch.setattr(mst_grapetree, "_NUMBA", None)
    monkeypatch.setattr(mst_edmonds, "_NUMBA", None)

    v2_fallback = build_grapetree_v2_mst(nodes, loci, include_missing=False)
    ed_fallback = build_edmonds_mst(nodes, loci, include_missing=False)

    assert _undirected_edge_set(v2_fast) == _undirected_edge_set(v2_fallback)
    assert v2_fast == v2_fallback
    assert ed_fast == ed_fallback
