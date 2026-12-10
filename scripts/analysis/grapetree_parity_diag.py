#!/usr/bin/env python3
"""Diagnostic comparing classic_vs_MSTree under round vs GrapeTree (+0.01) metrics."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from grapetree_parity_trees import (
    build_group_index,
    canonical_edge_costs,
    compute_oracle_mst,
    gmlst_json_to_edges,
    load_profiles,
    newick_to_edges,
    parse_newick,
    to_group_edges,
)


def _req_int(value: object) -> int:
    if not isinstance(value, int):
        raise TypeError(f"Expected int cost, got {type(value).__name__}")
    return value


def run_diagnostic(
    out_root: Path,
    pairs: list[str],
    max_groups: int,
) -> list[dict[str, Any]]:
    """Re-score completed pairs under both ``round`` and ``grapetree`` metrics."""
    results_dir = out_root / "results"
    records: list[dict[str, Any]] = []

    pair_set = set(pairs)
    for path in sorted(results_dir.glob("*.json")):
        item: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
        if item.get("status") != "ok" or str(item.get("pair")) not in pair_set:
            continue

        tag = f"{item['scenario']}_s{item['seed']}"
        tsv_path = out_root / "datasets" / tag / "profiles.tsv"
        names, matrix = load_profiles(tsv_path)
        sample_to_group, group_matrix, _ = build_group_index(names, matrix)
        n_groups = int(group_matrix.shape[0])

        edges_a = gmlst_json_to_edges(Path(str(item["gmlst_run"]["output"])))
        nwk_text = Path(str(item["grapetree_run"]["output"])).read_text(
            encoding="utf-8"
        )
        edges_b = newick_to_edges(parse_newick(nwk_text))

        ga, _ = to_group_edges(edges_a, sample_to_group, n_groups)
        gb, _ = to_group_edges(edges_b, sample_to_group, n_groups)

        round_a = _req_int(
            canonical_edge_costs(ga, group_matrix, metric="round")["total_cost"]
        )
        round_b = _req_int(
            canonical_edge_costs(gb, group_matrix, metric="round")["total_cost"]
        )
        metrics = item.get("metrics") or {}
        round_oracle_val = metrics.get("oracle_total_cost")
        round_oracle = int(round_oracle_val) if round_oracle_val is not None else None

        gt_a = _req_int(
            canonical_edge_costs(ga, group_matrix, metric="grapetree")["total_cost"]
        )
        gt_b = _req_int(
            canonical_edge_costs(gb, group_matrix, metric="grapetree")["total_cost"]
        )
        gt_oracle: int | None = None
        if n_groups <= max_groups:
            gt_oracle = _req_int(
                compute_oracle_mst(group_matrix, metric="grapetree")[
                    "oracle_total_cost"
                ]
            )

        records.append(
            {
                "tag": tag,
                "scenario": str(item["scenario"]),
                "seed": int(item["seed"]),
                "pair": str(item["pair"]),
                "verdict": str(item["verdict"]),
                "n_groups": n_groups,
                "round": {
                    "a": round_a,
                    "b": round_b,
                    "oracle": round_oracle,
                },
                "grapetree": {
                    "a": gt_a,
                    "b": gt_b,
                    "oracle": gt_oracle,
                },
            }
        )

    diag_path = out_root / "diag" / "classic_metric_diag.json"
    diag_path.parent.mkdir(parents=True, exist_ok=True)
    diag_path.write_text(json.dumps(records, indent=2), encoding="utf-8")
    return records


def _format_table(records: list[dict[str, Any]]) -> str:
    lines = [
        (
            "| Tag | G | Verdict | round (gmlst / GT / oracle) | "
            "grapetree (gmlst / GT / oracle) |"
        ),
        "|---|---:|---|---|---|",
    ]
    for rec in records:
        r = rec["round"]
        g = rec["grapetree"]
        r_or = str(r["oracle"]) if r["oracle"] is not None else "N/A"
        g_or = str(g["oracle"]) if g["oracle"] is not None else "N/A"
        lines.append(
            f"| {rec['tag']} | {rec['n_groups']} | {rec['verdict']} | "
            f"{r['a']} / {r['b']} / {r_or} | "
            f"{g['a']} / {g['b']} / {g_or} |"
        )
    return "\n".join(lines)


def main() -> None:
    """CLI entry point for classic_vs_MSTree metric diagnostic."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--pairs", type=str, default="classic_vs_MSTree")
    parser.add_argument("--max-groups", type=int, default=5000)
    args = parser.parse_args()

    pairs = [p.strip() for p in args.pairs.split(",") if p.strip()]
    records = run_diagnostic(
        out_root=args.out,
        pairs=pairs,
        max_groups=args.max_groups,
    )
    print(_format_table(records), flush=True)
    print(
        f"\nSaved {len(records)} records to "
        f"{args.out / 'diag' / 'classic_metric_diag.json'}",
        flush=True,
    )


if __name__ == "__main__":
    main()
    sys.exit(0)
