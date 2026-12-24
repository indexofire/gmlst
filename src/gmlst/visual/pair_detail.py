"""Rich pairwise sample comparison combining allele diffs and sequence alignments."""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path
from typing import Any

from gmlst.visual.mst_shared import (
    MstNode,
    _aggregate_profiles,
    _extract_tsv_sample_labels,
    _parse_metadata_text,
    _parse_rows,
    _sample_key_for,
    _sniff_delimiter,
    is_missing,
    normalize_allele,
)
from gmlst.visual.sequence_diff import (
    compare_allele_sequences,
    list_available_schemes,
    parse_allele_fasta_text,
    resolve_scheme_sequences,
)

MAX_ALLELE_FASTA_CHARS = 64 * 1024 * 1024
MAX_INLINE_ALIGN_LOCI = 60

_AGGREGATED_SUFFIX_RE = re.compile(r"\s+\(\+\d+\)$")


def strip_aggregated_suffix(label: str) -> str:
    """Strip a trailing `` (+N)`` aggregated node marker, if present."""
    return _AGGREGATED_SUFFIX_RE.sub("", label.strip())


def _raw_call_notes(raw_value: str) -> list[str]:
    """Return human-readable call quality tags embedded in a raw allele token."""
    token = (raw_value or "").strip()
    if not token:
        return ["missing"]
    upper = token.upper()
    if is_missing(token):
        return [upper if upper != "-" else "missing"]
    notes: list[str] = []
    if token.startswith("~"):
        notes.append("novel-similar (~)")
    if token.endswith("?"):
        notes.append("partial (?)")
    if token.endswith("*"):
        notes.append("multicopy (*)")
    if token.startswith("INF-"):
        notes.append("inferred (INF)")
    return notes


def _extract_raw_rows_for_samples(
    tsv_text: str,
    loci: list[str],
    target_samples: set[str],
) -> dict[str, dict[str, str]]:
    """Read raw (undecorated-preserved) locus tokens for the two selected samples."""
    delimiter = _sniff_delimiter(tsv_text)
    reader = csv.DictReader(io.StringIO(tsv_text), delimiter=delimiter)
    if not reader.fieldnames:
        return {}
    sample_key = _sample_key_for(list(reader.fieldnames))
    found: dict[str, dict[str, str]] = {}
    for row in reader:
        sample = (row.get(sample_key) or "").strip()
        if sample not in target_samples or sample in found:
            continue
        found[sample] = {locus: (row.get(locus) or "").strip() for locus in loci}
        if len(found) == len(target_samples):
            break
    return found


def _match_node(nodes: list[MstNode], requested: str) -> MstNode | None:
    target = requested.strip()
    if not target:
        return None
    for node in nodes:
        if node.label == target:
            return node
    for node in nodes:
        if target in node.members:
            return node
    base = strip_aggregated_suffix(target)
    if base != target:
        for node in nodes:
            if node.label == base or base in node.members:
                return node
    return None


def build_pair_detail_from_tsv(
    tsv_text: str,
    *,
    left_label: str,
    right_label: str,
    include_missing: bool = False,
    multicopy_as_missing: bool = False,
    aggregate_profiles: bool = True,
    metadata_text: str | None = None,
    scheme_id: str = "",
    allele_fasta: str = "",
    focus_locus: str = "",
    cache_root: Path | None = None,
) -> dict[str, Any]:
    """Build pairwise allele and nucleotide sequence differences for two samples."""
    if not tsv_text.strip():
        raise ValueError("No TSV content provided")
    if len(allele_fasta) > MAX_ALLELE_FASTA_CHARS:
        raise ValueError(
            "allele_fasta exceeds maximum allowed size "
            f"({MAX_ALLELE_FASTA_CHARS} chars)"
        )

    sample_labels = (
        _extract_tsv_sample_labels(tsv_text)
        if metadata_text and metadata_text.strip()
        else None
    )
    metadata_by_sample, extra_meta_fields = _parse_metadata_text(
        metadata_text, sample_labels=sample_labels
    )
    nodes, loci, _metadata_fields = _parse_rows(
        tsv_text,
        metadata_by_sample=metadata_by_sample,
        extra_metadata_fields=extra_meta_fields,
        multicopy_as_missing=multicopy_as_missing,
    )
    if aggregate_profiles:
        nodes, _breakdowns = _aggregate_profiles(nodes)

    left_node = _match_node(nodes, left_label)
    right_node = _match_node(nodes, right_label)
    if left_node is None or right_node is None:
        raise ValueError("Requested labels not found in profile input")

    left_rep = left_node.members[0] if left_node.members else left_node.label
    right_rep = right_node.members[0] if right_node.members else right_node.label
    raw_rows = _extract_raw_rows_for_samples(tsv_text, loci, {left_rep, right_rep})
    raw_left_map = raw_rows.get(left_rep, {})
    raw_right_map = raw_rows.get(right_rep, {})

    total_loci = len(loci)
    comparable_loci = 0
    identical_loci = 0
    allele_difference_count = 0
    left_missing_count = 0
    right_missing_count = 0
    both_missing_count = 0
    distance = 0

    differences: list[dict[str, Any]] = []
    needed_sequences: dict[str, set[str]] = {}

    for index, locus in enumerate(loci):
        left_val = left_node.profile[index]
        right_val = right_node.profile[index]
        left_norm = normalize_allele(left_val)
        right_norm = normalize_allele(right_val)
        raw_l = raw_left_map.get(locus, left_val)
        raw_r = raw_right_map.get(locus, right_val)

        l_miss = is_missing(left_val)
        r_miss = is_missing(right_val)

        if l_miss and r_miss:
            both_missing_count += 1
            continue
        if l_miss:
            left_missing_count += 1
            counted = bool(include_missing)
            if counted:
                distance += 1
            differences.append(
                {
                    "locus": locus,
                    "left_raw": raw_l or "-",
                    "right_raw": raw_r or "-",
                    "left_allele": left_norm or "-",
                    "right_allele": right_norm or "-",
                    "left_notes": _raw_call_notes(raw_l),
                    "right_notes": _raw_call_notes(raw_r),
                    "type": "left_missing",
                    "counted_in_distance": counted,
                    "sequence_diff": None,
                }
            )
            continue
        if r_miss:
            right_missing_count += 1
            counted = bool(include_missing)
            if counted:
                distance += 1
            differences.append(
                {
                    "locus": locus,
                    "left_raw": raw_l or "-",
                    "right_raw": raw_r or "-",
                    "left_allele": left_norm or "-",
                    "right_allele": right_norm or "-",
                    "left_notes": _raw_call_notes(raw_l),
                    "right_notes": _raw_call_notes(raw_r),
                    "type": "right_missing",
                    "counted_in_distance": counted,
                    "sequence_diff": None,
                }
            )
            continue

        comparable_loci += 1
        if left_val == right_val:
            identical_loci += 1
            continue

        allele_difference_count += 1
        distance += 1
        needed_sequences.setdefault(locus, set()).update({left_norm, right_norm})
        differences.append(
            {
                "locus": locus,
                "left_raw": raw_l,
                "right_raw": raw_r,
                "left_allele": left_norm,
                "right_allele": right_norm,
                "left_notes": _raw_call_notes(raw_l),
                "right_notes": _raw_call_notes(raw_r),
                "type": "allele_difference",
                "counted_in_distance": True,
                "sequence_diff": None,
            }
        )

    known_loci_set = set(loci)
    fasta_seqs = parse_allele_fasta_text(allele_fasta, known_loci=known_loci_set)
    tsv_scheme_hint = str(
        left_node.metadata.get("SCHEME") or right_node.metadata.get("SCHEME") or ""
    ).strip()

    missing_from_fasta: dict[str, set[str]] = {}
    for locus, ids in needed_sequences.items():
        absent = {aid for aid in ids if (locus, aid) not in fasta_seqs}
        if absent:
            missing_from_fasta[locus] = absent

    scheme_seqs: dict[tuple[str, str], str] = {}
    resolved_scheme_id: str | None = None
    if missing_from_fasta:
        scheme_seqs, resolved_scheme_id = resolve_scheme_sequences(
            missing_from_fasta,
            scheme_id=scheme_id,
            tsv_scheme_hint=tsv_scheme_hint,
            all_loci=loci,
            cache_root=cache_root,
        )

    resolved_loci_count = 0
    unresolved_loci_count = 0
    total_snps = 0
    total_transitions = 0
    total_transversions = 0
    total_indel_events = 0
    total_indel_bases = 0
    total_compared_bp = 0
    used_sources: set[str] = set()
    aligned_count = 0

    for entry in differences:
        if entry["type"] != "allele_difference":
            continue
        locus = str(entry["locus"])
        left_id = str(entry["left_allele"])
        right_id = str(entry["right_allele"])

        src_left = "allele_fasta" if (locus, left_id) in fasta_seqs else "scheme"
        src_right = "allele_fasta" if (locus, right_id) in fasta_seqs else "scheme"
        seq_left = fasta_seqs.get((locus, left_id)) or scheme_seqs.get((locus, left_id))
        seq_right = fasta_seqs.get((locus, right_id)) or scheme_seqs.get(
            (locus, right_id)
        )
        if not seq_left or not seq_right:
            unresolved_loci_count += 1
            continue

        include_alignment = (
            aligned_count < MAX_INLINE_ALIGN_LOCI or locus == focus_locus
        )
        if aligned_count < MAX_INLINE_ALIGN_LOCI:
            aligned_count += 1
        seq_diff = compare_allele_sequences(
            seq_left,
            seq_right,
            include_alignment=include_alignment,
        )
        source_label = (
            "allele_fasta"
            if src_left == "allele_fasta" and src_right == "allele_fasta"
            else (
                f"scheme:{resolved_scheme_id}" if resolved_scheme_id else "allele_fasta"
            )
        )
        seq_diff["source"] = source_label
        used_sources.add(source_label)
        entry["sequence_diff"] = seq_diff

        resolved_loci_count += 1
        total_snps += int(seq_diff["snp_count"])
        total_transitions += int(seq_diff["transitions"])
        total_transversions += int(seq_diff["transversions"])
        total_indel_events += int(seq_diff["indel_events"])
        total_indel_bases += int(seq_diff["indel_bases"])
        total_compared_bp += int(seq_diff["alignment_length"])

    allele_identity_pct = (
        round(100.0 * identical_loci / comparable_loci, 2)
        if comparable_loci > 0
        else 0.0
    )

    return {
        "left_label": left_node.label,
        "right_label": right_node.label,
        "left_sample_id": left_rep,
        "right_sample_id": right_rep,
        "left_members": list(left_node.members),
        "right_members": list(right_node.members),
        "left_meta": dict(left_node.metadata),
        "right_meta": dict(right_node.metadata),
        "include_missing": include_missing,
        "summary": {
            "total_loci": total_loci,
            "comparable_loci": comparable_loci,
            "identical_loci": identical_loci,
            "allele_difference_count": allele_difference_count,
            "left_missing_count": left_missing_count,
            "right_missing_count": right_missing_count,
            "both_missing_count": both_missing_count,
            "distance": distance,
            "allele_identity_pct": allele_identity_pct,
        },
        "sequence_summary": {
            "scheme_used": resolved_scheme_id,
            "sequence_sources": sorted(used_sources),
            "resolved_loci_count": resolved_loci_count,
            "unresolved_loci_count": unresolved_loci_count,
            "total_snps": total_snps,
            "total_transitions": total_transitions,
            "total_transversions": total_transversions,
            "total_indel_events": total_indel_events,
            "total_indel_bases": total_indel_bases,
            "total_compared_bp": total_compared_bp,
            "alignment_truncated": allele_difference_count > MAX_INLINE_ALIGN_LOCI,
        },
        "differences": differences,
        "available_schemes": list_available_schemes(cache_root=cache_root),
    }
