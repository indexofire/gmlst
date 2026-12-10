#!/usr/bin/env python3
"""Simulate cgMLST-scale allelic profiles with known clonal-complex phylogeny.

Generates GrapeTree-compatible TSV profiles (missing tokens written as ``-``,
no metadata columns embedded) alongside clade metadata and ground-truth links
between sampled nodes and their nearest sampled ancestors.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np


def _build_clade_founders(
    rng: np.random.Generator,
    n_clades: int,
    n_loci: int,
    clade_divergence: float,
    next_allele: np.ndarray,
) -> np.ndarray:
    """Create *n_clades* diverged founder profiles from a common ancestor."""
    founders = np.ones((n_clades, n_loci), dtype=np.uint32)
    n_mut = max(1, int(round(clade_divergence * n_loci))) if n_loci > 0 else 0
    n_mut = min(n_mut, n_loci)
    for k in range(n_clades):
        if n_mut == 0:
            continue
        loci_idx = rng.choice(n_loci, size=n_mut, replace=False)
        for j in loci_idx:
            next_allele[j] += 1
            founders[k, j] = next_allele[j]
    return founders


def simulate_profiles(
    *,
    n_samples: int,
    n_loci: int,
    missing: float,
    mut_rate: float,
    hidden_frac: float,
    n_clades: int,
    clade_divergence: float,
    seed: int,
) -> tuple[list[str], np.ndarray, list[str], dict[str, str | None]]:
    """Simulate *n_samples* x *n_loci* profiles across *n_clades* clonal complexes.

    Returns ``(sample_ids, matrix, clades, nearest_sampled_ancestor)`` where
    ``matrix`` has shape ``(n_samples, n_loci)`` with ``0`` denoting missing.
    """
    if n_samples < 1:
        raise ValueError("n_samples must be >= 1")
    if n_loci < 1:
        raise ValueError("n_loci must be >= 1")
    if not 0.0 <= missing < 1.0:
        raise ValueError("missing must be in [0.0, 1.0)")
    if not 0.0 <= hidden_frac < 1.0:
        raise ValueError("hidden_frac must be in [0.0, 1.0)")
    if n_clades < 1:
        raise ValueError("n_clades must be >= 1")

    rng = np.random.default_rng(seed)
    effective_clades = min(n_clades, n_samples)
    total_gen = max(n_samples, int(round(n_samples / (1.0 - hidden_frac))))
    total_gen = max(total_gen, effective_clades)

    next_allele = np.ones(n_loci, dtype=np.uint32)
    founders = _build_clade_founders(
        rng, effective_clades, n_loci, clade_divergence, next_allele
    )

    # Distribute generated nodes across clades
    base_per_clade, rem = divmod(total_gen, effective_clades)
    clade_counts = [
        base_per_clade + (1 if k < rem else 0) for k in range(effective_clades)
    ]

    profiles = np.empty((total_gen, n_loci), dtype=np.uint32)
    parent_idx = np.full(total_gen, -1, dtype=np.int32)
    has_child = np.zeros(total_gen, dtype=bool)
    node_clade: list[str] = [""] * total_gen

    cursor = 0
    for k in range(effective_clades):
        count = clade_counts[k]
        clade_label = f"CC{k + 1:02d}"
        clade_start = cursor
        profiles[cursor] = founders[k]
        parent_idx[cursor] = -1
        node_clade[cursor] = clade_label
        cursor += 1

        for offset in range(1, count):
            p = int(rng.integers(clade_start, clade_start + offset))
            parent_idx[cursor] = p
            has_child[p] = True
            node_clade[cursor] = clade_label

            prof = profiles[p].copy()
            k_mut = int(rng.poisson(mut_rate)) if mut_rate > 0 else 0
            if k_mut > 0:
                k_mut = min(k_mut, n_loci)
                gp = int(parent_idx[p])
                loci_idx = rng.choice(n_loci, size=k_mut, replace=False)
                revert_rolls = rng.random(size=k_mut)
                for idx_pos, j in enumerate(loci_idx):
                    if (
                        gp >= 0
                        and revert_rolls[idx_pos] < 0.02
                        and profiles[gp, j] != prof[j]
                    ):
                        prof[j] = profiles[gp, j]
                    else:
                        next_allele[j] += 1
                        prof[j] = next_allele[j]
            profiles[cursor] = prof
            cursor += 1

    # Drop (total_gen - n_samples) hidden internal nodes preferentially
    n_drop = total_gen - n_samples
    keep = np.ones(total_gen, dtype=bool)
    if n_drop > 0:
        internal_nodes = np.flatnonzero(has_child)
        rng.shuffle(internal_nodes)
        if len(internal_nodes) >= n_drop:
            drop_nodes = internal_nodes[:n_drop]
        else:
            leaf_nodes = np.flatnonzero(~has_child)
            rng.shuffle(leaf_nodes)
            need_more = n_drop - len(internal_nodes)
            drop_nodes = np.concatenate([internal_nodes, leaf_nodes[:need_more]])
        keep[drop_nodes] = False

    kept_indices = np.flatnonzero(keep)
    rng.shuffle(kept_indices)

    idx_to_sample = {
        int(orig_idx): f"S{pos + 1:05d}" for pos, orig_idx in enumerate(kept_indices)
    }

    sampled_matrix = profiles[kept_indices].copy()
    if missing > 0.0:
        mask = rng.random(size=sampled_matrix.shape) < missing
        sampled_matrix[mask] = 0
        all_missing_rows = np.flatnonzero(np.sum(sampled_matrix > 0, axis=1) == 0)
        for row_idx in all_missing_rows:
            col_idx = int(rng.integers(0, n_loci))
            sampled_matrix[row_idx, col_idx] = profiles[kept_indices[row_idx], col_idx]

    sample_ids = [idx_to_sample[int(orig_idx)] for orig_idx in kept_indices]
    sampled_clades = [node_clade[int(orig_idx)] for orig_idx in kept_indices]

    nearest_ancestor: dict[str, str | None] = {}
    for orig_idx in kept_indices:
        orig = int(orig_idx)
        sid = idx_to_sample[orig]
        anc = int(parent_idx[orig])
        while anc >= 0 and anc not in idx_to_sample:
            anc = int(parent_idx[anc])
        nearest_ancestor[sid] = idx_to_sample[anc] if anc >= 0 else None

    return sample_ids, sampled_matrix, sampled_clades, nearest_ancestor


def write_dataset(
    *,
    output_dir: Path,
    sample_ids: list[str],
    matrix: np.ndarray,
    clades: list[str],
    nearest_ancestor: dict[str, str | None],
    params: dict[str, object],
) -> Path:
    """Write ``profiles.tsv``, ``meta.tsv``, and ``truth.json`` to *output_dir*."""
    output_dir.mkdir(parents=True, exist_ok=True)
    n_loci = int(matrix.shape[1])
    locus_headers = [f"L{i + 1:04d}" for i in range(n_loci)]

    tsv_path = output_dir / "profiles.tsv"
    with tsv_path.open("w", encoding="utf-8") as fh:
        fh.write("#Strain\t" + "\t".join(locus_headers) + "\n")
        for sid, row in zip(sample_ids, matrix, strict=True):
            cells = ["-" if int(v) == 0 else str(int(v)) for v in row]
            fh.write(sid + "\t" + "\t".join(cells) + "\n")

    meta_path = output_dir / "meta.tsv"
    with meta_path.open("w", encoding="utf-8") as fh:
        fh.write("sample_id\tclade\n")
        for sid, clade in zip(sample_ids, clades, strict=True):
            fh.write(f"{sid}\t{clade}\n")

    truth_payload = {
        "params": params,
        "links": nearest_ancestor,
    }
    (output_dir / "truth.json").write_text(
        json.dumps(truth_payload, indent=2), encoding="utf-8"
    )
    return tsv_path


def main() -> None:
    """CLI entry point for simulated cgMLST profile generation."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-n", "--samples", type=int, default=500)
    parser.add_argument("--loci", type=int, default=500)
    parser.add_argument("--missing", type=float, default=0.0)
    parser.add_argument("--mut-rate", type=float, default=3.0)
    parser.add_argument("--hidden-frac", type=float, default=0.3)
    parser.add_argument("--clades", type=int, default=8)
    parser.add_argument("--clade-divergence", type=float, default=0.15)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("-o", "--output-dir", type=Path, required=True)
    args = parser.parse_args()

    sample_ids, matrix, clades, nearest_ancestor = simulate_profiles(
        n_samples=args.samples,
        n_loci=args.loci,
        missing=args.missing,
        mut_rate=args.mut_rate,
        hidden_frac=args.hidden_frac,
        n_clades=args.clades,
        clade_divergence=args.clade_divergence,
        seed=args.seed,
    )
    params: dict[str, object] = {
        "n": args.samples,
        "loci": args.loci,
        "missing": args.missing,
        "mut_rate": args.mut_rate,
        "hidden_frac": args.hidden_frac,
        "clades": args.clades,
        "clade_divergence": args.clade_divergence,
        "seed": args.seed,
    }
    tsv_path = write_dataset(
        output_dir=args.output_dir,
        sample_ids=sample_ids,
        matrix=matrix,
        clades=clades,
        nearest_ancestor=nearest_ancestor,
        params=params,
    )
    print(f"Wrote {tsv_path} ({len(sample_ids)} samples x {args.loci} loci)")


if __name__ == "__main__":
    main()
