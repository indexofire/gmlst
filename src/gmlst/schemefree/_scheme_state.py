"""Scheme persistence state, profile dataclass, and run-statistics helpers."""

from __future__ import annotations

import base64
import binascii
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from gmlst.schemefree._prediction_pool import PredictionBatchResult
from gmlst.schemefree._scheme_anchor import (
    locus_sort_key,
    max_locus_number,
    trailing_int,
)
from gmlst.schemefree.config import SchemaFreeConfig
from gmlst.schemefree.hasher import HashStrategy
from gmlst.schemefree.io_handler import read_scheme_json


class SampleProfile:
    """Represents a typed sample profile.

    Attributes:
        sample_id: Sample identifier
        profile: Dictionary mapping locus_id -> allele_id
        loci_count: Number of loci typed
    """

    def __init__(
        self,
        sample_id: str,
        profile: dict[str, str],
        loci_count: int,
    ) -> None:
        self.sample_id = sample_id
        self.profile = profile
        self.loci_count = loci_count

    def to_dict(self) -> dict[str, Any]:
        """Convert to dictionary."""
        return {
            "sample_id": self.sample_id,
            "profile": self.profile,
            "loci_count": self.loci_count,
        }

    def __repr__(self) -> str:
        return f"SampleProfile({self.sample_id}: {self.loci_count} loci)"


@dataclass(frozen=True, slots=True)
class LoadedSchemeState:
    """Restored scheme lookup tables and numbering watermarks."""

    locus_alleles: dict[str, dict[str, str]]
    locus_representatives: dict[str, str]
    hash_to_allele: dict[str, str]
    max_locus_num: int
    profiles: dict[str, dict[str, Any]]
    training_info_bytes: bytes | None = None
    scheme_config: dict[str, Any] | None = None


def build_scheme_hash_index(
    locus_alleles: dict[str, dict[str, str]],
) -> dict[str, str]:
    """Build deterministic ``md5 -> allele_id`` lookup favoring lowest locus ID."""
    hash_to_allele: dict[str, str] = {}
    for locus_id in sorted(locus_alleles, key=locus_sort_key):
        for allele_id, seq_hash in locus_alleles[locus_id].items():
            if seq_hash and seq_hash not in hash_to_allele:
                hash_to_allele[seq_hash] = allele_id
    return hash_to_allele


def load_scheme_state(
    input_path: Path,
    hash_strategy: HashStrategy,
) -> LoadedSchemeState:
    """Read a scheme JSON file, reserve allele counters, and return anchor state."""
    scheme = read_scheme_json(input_path)
    locus_alleles = {
        locus_id: dict(alleles) for locus_id, alleles in scheme["loci"].items()
    }
    representatives = scheme.get("representatives", {})
    if not representatives:
        print(
            "Warning: legacy scheme lacks representative sequences; "
            "locus anchoring is disabled. Re-export it with "
            "--save-scheme to enable anchoring.",
            file=sys.stderr,
        )
    for locus_id, alleles in locus_alleles.items():
        highest = max((trailing_int(allele_id) for allele_id in alleles), default=0)
        if highest:
            hash_strategy.reserve_allele_numbers(locus_id, highest)

    raw_cfg = scheme.get("config")
    scheme_cfg: dict[str, Any] = dict(raw_cfg) if isinstance(raw_cfg, dict) else {}
    raw_gp_cfg = scheme_cfg.get("gene_prediction")
    gp_cfg: dict[str, Any] = dict(raw_gp_cfg) if isinstance(raw_gp_cfg, dict) else {}
    training_info_bytes: bytes | None = None
    b64_raw = gp_cfg.get("training_info_b64")
    if isinstance(b64_raw, str) and b64_raw.strip():
        try:
            training_info_bytes = base64.b64decode(b64_raw.strip(), validate=True)
        except (binascii.Error, ValueError) as exc:
            raise ValueError(
                f"Invalid base64 gene_prediction.training_info_b64 in {input_path}"
            ) from exc

    return LoadedSchemeState(
        locus_alleles=locus_alleles,
        locus_representatives=dict(representatives),
        hash_to_allele=build_scheme_hash_index(locus_alleles),
        max_locus_num=max_locus_number(locus_alleles),
        profiles=scheme.get("profiles", {}),
        training_info_bytes=training_info_bytes,
        scheme_config=scheme_cfg,
    )


def config_to_scheme_dict(
    config: SchemaFreeConfig,
    *,
    training_info_bytes: bytes | None = None,
) -> dict[str, Any]:
    """Serialize typing configuration subset stored in scheme JSON files."""
    gene_prediction: dict[str, Any] = {
        "tool": config.gene_prediction.tool,
        "mode": config.gene_prediction.mode,
        "min_gene_len": config.gene_prediction.min_gene_len,
        "max_gene_len": config.gene_prediction.max_gene_len,
        "closed_ends": config.gene_prediction.closed_ends,
        "timeout_sec": config.gene_prediction.timeout_sec,
    }
    if training_info_bytes:
        gene_prediction["training_info_b64"] = base64.b64encode(
            training_info_bytes
        ).decode("ascii")
    return {
        "hash_strategy": config.hash.strategy,
        "clustering": {
            "min_seq_id": config.clustering.min_seq_id,
            "coverage": config.clustering.coverage,
            "min_presence": config.clustering.min_presence,
            "method": config.clustering.method,
            "cov_mode": config.clustering.cov_mode,
            "cluster_mode": config.clustering.cluster_mode,
            "freeze_loci": config.clustering.freeze_loci,
            "timeout_sec": config.clustering.timeout_sec,
        },
        "gene_prediction": gene_prediction,
    }


def run_status(samples_succeeded: int, samples_failed: int) -> str:
    """Summarize batch outcome status from succeeded and failed sample counts."""
    if samples_failed == 0:
        return "success"
    if samples_succeeded == 0:
        return "failed"
    return "partial_failed"


def build_run_stats(
    batch: PredictionBatchResult,
    *,
    samples_total: int,
    samples_failed: int,
    loci_total_discovered: int,
    final_loci: set[str],
    scheme_locus_ids: set[str],
    min_presence_applied: float,
    multicopy_same_calls: int,
    multicopy_conflicting_calls: int,
    seconds_clustering: float,
    seconds_total: float,
    frozen_loci: bool = False,
    unanchored_genes_dropped: int = 0,
) -> dict[str, Any]:
    """Assemble the per-run statistics dictionary stored in ``last_run_stats``."""
    n_ok = len(batch.successful_sample_ids)
    return {
        "samples_total": samples_total,
        "samples_succeeded": n_ok,
        "samples_failed": samples_failed,
        "samples_fastq": batch.assembly_count,
        "samples_fasta": n_ok - batch.assembly_count,
        "genes_predicted": len(batch.all_genes),
        "loci_total_discovered": loci_total_discovered,
        "loci_discovered": len(final_loci),
        "min_presence_applied": min_presence_applied,
        "multicopy_same_calls": multicopy_same_calls,
        "multicopy_conflicting_calls": multicopy_conflicting_calls,
        "scheme_loci_anchored": len(final_loci & scheme_locus_ids),
        "novel_loci": len(final_loci - scheme_locus_ids),
        "frozen_loci": frozen_loci,
        "unanchored_genes_dropped": unanchored_genes_dropped,
        "seconds_assembly": round(batch.assembly_seconds, 6),
        "seconds_prediction": round(batch.prediction_seconds, 6),
        "seconds_clustering": round(seconds_clustering, 6),
        "seconds_total": round(seconds_total, 6),
        "max_workers_used": batch.max_workers,
        "run_status": run_status(n_ok, samples_failed),
    }
