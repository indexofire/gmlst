"""MST output must not depend on the row order of the input table.

Both code paths (the string path in ``mst.py`` and the packed path in
``fast_mst.py``) break ties between equally long edges by node position and by
label. Those orders used to follow the first appearance of each profile in the
input, so shuffling the rows of a table with tied distances could change the
tree. The groups are now ordered canonically (members by label, groups by
their representative's label) in both paths, and these tests pin that down.
"""

from __future__ import annotations

import random
from typing import Any

import numpy as np
import pytest

from gmlst.visual import fast_mst
from gmlst.visual.fast_mst import build_fast_mst
from gmlst.visual.mst import build_mst_from_tsv

ALLELES = ("1", "2", "3")
MISSING = ("-", "N", "LNF", "")


def _tied_tsv(seed: int = 3, samples: int = 48, loci: int = 10) -> str:
    """A small table with many tied distances, missing calls and duplicates.

    Sample labels are random so that file order and label order disagree, and
    every seventh sample is duplicated under a label that sorts *before* the
    original, so the representative of those groups is not the first row.
    """
    rng = random.Random(seed)
    rows: list[list[str]] = []
    for _ in range(samples):
        cells: list[str] = []
        for _ in range(loci):
            draw = rng.random()
            if draw < 0.08:
                cells.append(rng.choice(MISSING))
            elif draw < 0.14:
                cells.append(rng.choice(("~", "INF-")) + rng.choice(ALLELES))
            else:
                cells.append(rng.choice(ALLELES))
        rows.append([f"s{rng.randrange(10**6):06d}", *cells])
    for index in range(0, samples, 7):
        rows.append([f"a{rows[index][0][1:]}", *rows[index][1:]])
    header = "FILE\t" + "\t".join(f"L{i}" for i in range(loci))
    return "\n".join([header, *("\t".join(row) for row in rows)]) + "\n"


def _shuffled(tsv: str, seed: int) -> str:
    lines = tsv.strip().splitlines()
    rng = random.Random(seed)
    body = lines[1:]
    rng.shuffle(body)
    return "\n".join([lines[0], *body]) + "\n"


def _payload(
    nodes: list[dict[str, object]],
    edges: list[dict[str, object]],
    *,
    with_keys: bool = True,
) -> tuple[Any, ...]:
    """Order-sensitive view of the payload: node order, labels, members, edges.

    ``profile_key`` is included when *with_keys* is set: it is a hash in the
    packed path and the joined token string in the string path, so it is
    compared within a path (row-order invariance) but not across paths.
    """
    node_view = [
        (
            str(node["label"]),
            tuple(node["members"]),
            node["profile_key"] if with_keys else "",
        )
        for node in nodes
    ]
    edge_view = [
        (
            int(cast_int(edge["source"])),
            int(cast_int(edge["target"])),
            int(cast_int(edge["weight"])),
            int(cast_int(edge.get("asymmetric_weight", 0))),
            tuple(edge.get("mismatch_loci", ())),
        )
        for edge in edges
    ]
    return tuple(node_view), tuple(edge_view)


def cast_int(value: object) -> int:
    return int(value)  # type: ignore[arg-type]


METHODS = ("grapetree_classic", "grapetree_v2", "edmonds")


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("aggregate_profiles", [True, False])
def test_fast_mst_is_independent_of_row_order(
    method: str, aggregate_profiles: bool
) -> None:
    tsv = _tied_tsv()
    reference = _payload(
        *build_fast_mst(
            tsv,
            include_missing=False,
            aggregate_profiles=aggregate_profiles,
            method=method,  # type: ignore[arg-type]
        )[:2]
    )
    assert len(reference[1]) == len(reference[0]) - 1
    for seed in range(8):
        shuffled = _payload(
            *build_fast_mst(
                _shuffled(tsv, seed),
                include_missing=False,
                aggregate_profiles=aggregate_profiles,
                method=method,  # type: ignore[arg-type]
            )[:2]
        )
        assert shuffled == reference, (
            f"fast path tree changed with row order (seed {seed})"
        )


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("aggregate_profiles", [True, False])
def test_slow_mst_is_independent_of_row_order(
    method: str, aggregate_profiles: bool
) -> None:
    tsv = _tied_tsv()
    assert 48 * 10 < 750_000  # the string path is what build_mst_from_tsv uses here

    def build(text: str) -> tuple[Any, ...]:
        nodes, edges, _fields = build_mst_from_tsv(
            text,
            include_missing=False,
            aggregate_profiles=aggregate_profiles,
            method=method,  # type: ignore[arg-type]
        )
        return _payload(nodes, edges)

    reference = build(tsv)
    for seed in range(8):
        assert build(_shuffled(tsv, seed)) == reference, (
            f"string path tree changed with row order (seed {seed})"
        )


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("aggregate_profiles", [True, False])
def test_fast_and_string_paths_return_the_same_payload(
    method: str, aggregate_profiles: bool
) -> None:
    """Both paths name, order and connect the same nodes in the same way."""
    tsv = _tied_tsv(seed=11)
    nodes_slow, edges_slow, meta_slow = build_mst_from_tsv(
        tsv,
        include_missing=False,
        aggregate_profiles=aggregate_profiles,
        method=method,  # type: ignore[arg-type]
    )
    nodes_fast, edges_fast, meta_fast = build_fast_mst(
        tsv,
        include_missing=False,
        aggregate_profiles=aggregate_profiles,
        method=method,
    )
    assert meta_fast == meta_slow
    assert _payload(nodes_fast, edges_fast, with_keys=False) == _payload(
        nodes_slow, edges_slow, with_keys=False
    )


def test_duplicate_groups_are_named_by_their_smallest_member() -> None:
    """The representative of a group of identical profiles is label-defined."""
    tsv = (
        "FILE\tL0\tL1\tL2\n"
        "zeta\t1\t1\t1\n"
        "Beta\t1\t1\t1\n"
        "alpha\t1\t1\t1\n"
        "other\t2\t2\t2\n"
    )
    for build in (build_mst_from_tsv, build_fast_mst):
        nodes, edges, _fields = build(tsv, method="grapetree_classic")  # type: ignore[call-overload]
        by_label = {str(node["label"]): node for node in nodes}
        grouped = by_label["alpha (+2)"]
        assert list(grouped["members"]) == ["alpha", "Beta", "zeta"]
        assert [str(node["label"]) for node in nodes] == ["alpha (+2)", "other"]
        assert [(str(e["source_label"]), str(e["target_label"])) for e in edges] == [
            ("alpha (+2)", "other")
        ]


@pytest.mark.parametrize("seed", [1, 2, 3, 5, 8, 13, 21, 34, 55, 89])
def test_classic_resolves_ties_like_the_string_path_on_tiny_tables(seed: int) -> None:
    """Heavy ties, few loci: Prim under the Kruskal edge order == Kruskal.

    With two or three alleles per locus most edges share a cost, so a Prim
    that broke ties by node position would diverge from Kruskal here.
    """
    rng = random.Random(seed)
    n, loci = rng.randint(4, 14), rng.randint(1, 5)
    alleles = [str(a) for a in range(1, rng.randint(2, 4))]
    rows = []
    for index in range(n):
        cells = [
            rng.choice(["-", *alleles]) if rng.random() < 0.1 else rng.choice(alleles)
            for _ in range(loci)
        ]
        rows.append([f"s{index:03d}", *cells])
    tsv = "FILE\t" + "\t".join(f"L{k}" for k in range(loci)) + "\n"
    tsv += "\n".join("\t".join(row) for row in rows) + "\n"
    for aggregate_profiles in (True, False):
        nodes_slow, edges_slow, _fields = build_mst_from_tsv(
            tsv,
            aggregate_profiles=aggregate_profiles,
            method="grapetree_classic",
        )
        nodes_fast, edges_fast, _fields = build_fast_mst(
            tsv,
            aggregate_profiles=aggregate_profiles,
            method="grapetree_classic",
        )
        assert _payload(nodes_fast, edges_fast, with_keys=False) == _payload(
            nodes_slow, edges_slow, with_keys=False
        )


def test_ordered_prim_numba_kernel_matches_numpy_fallback() -> None:
    """The compiled ordered Prim and its numpy fallback agree (same function body)."""
    rng = np.random.default_rng(4)
    n = 25
    upper = np.triu(rng.integers(0, 4, size=(n, n)), 1).astype(np.int32)
    rint = upper + upper.T  # symmetric, many equal costs
    trunc = rint - (rng.random((n, n)) < 0.5).astype(np.int32) * (rint > 0)
    packed = ((rint << 1) | (rint - trunc)).astype(np.int32)
    weights = rng.permutation(n).astype(np.float64) / n
    parents_numpy = fast_mst._prim_lex_kernel_impl(packed, weights)
    kernel = fast_mst._get_or_compile_prim_lex_kernel()
    parents_numpy = fast_mst._prim_lex_kernel_impl(packed, weights)
    if kernel is not None:
        assert np.array_equal(np.asarray(kernel(packed, weights)), parents_numpy)
    assert np.array_equal(fast_mst._prim_mst_lex(packed, weights), parents_numpy)
    # every node reaches the root by following parents
    assert int(parents_numpy[0]) == -1
    for child in range(1, n):
        node, steps = child, 0
        while node != 0:
            node = int(parents_numpy[node])
            steps += 1
            assert node >= 0 and steps < n
