"""Rich pairwise sample comparison combining allele diffs and sequence alignments."""

from __future__ import annotations

import csv
import io
import re
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from gmlst.visual.mst_shared import (
    META_COLUMNS,
    MstNode,
    _build_metadata_lookup,
    _detect_non_allele_columns,
    _lookup_sample_metadata,
    _merge_metadata,
    _metadata_fields_for,
    _parse_metadata_text,
    _sample_key_for,
    _sniff_delimiter,
    _strip_utf8_bom,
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


def _iter_tsv_rows(
    cleaned_text: str,
    delimiter: str,
) -> tuple[list[str], Iterator[list[str]]]:
    """Return ``(header, row_iterator)`` for TSV/CSV text."""
    reader = csv.reader(io.StringIO(cleaned_text), delimiter=delimiter)
    header = next(reader, None)
    if not header:
        raise ValueError("TSV must include a header")
    header[0] = _strip_utf8_bom(header[0])
    return list(header), reader


def _build_single_node(
    sample: str,
    cells: list[str],
    locus_indices: list[int],
    meta_col_indices: list[tuple[int, str]],
    metadata_lookup: Any,
    *,
    multicopy_as_missing: bool,
) -> tuple[MstNode, dict[str, str]]:
    """Build one ``MstNode`` and its raw locus map from a single parsed row."""
    n_cells = len(cells)
    profile = tuple(
        normalize_allele(
            cells[col] if col < n_cells else "",
            multicopy_as_missing=multicopy_as_missing,
        )
        for col in locus_indices
    )
    inline_meta = {
        field: cells[col].strip()
        for col, field in meta_col_indices
        if col < n_cells and cells[col].strip()
    }
    metadata = _merge_metadata(
        inline_meta, _lookup_sample_metadata(sample, metadata_lookup)
    )
    profile_key = "|".join("" if is_missing(value) else value for value in profile)
    node = MstNode(
        label=sample,
        profile=profile,
        metadata=metadata,
        members=(sample,),
        profile_key=profile_key,
    )
    return node, inline_meta


def _aggregate_member_rows(
    member_rows: list[tuple[str, list[str]]],
    loci: list[str],
    locus_indices: list[int],
    meta_col_indices: list[tuple[int, str]],
    metadata_lookup: Any,
    *,
    multicopy_as_missing: bool,
) -> tuple[MstNode, dict[str, str]]:
    """Aggregate identical-profile member rows matching ``_aggregate_profiles``."""
    labels = tuple(sample for sample, _ in member_rows)
    first_sample, first_cells = member_rows[0]
    label = first_sample if len(labels) == 1 else f"{first_sample} (+{len(labels) - 1})"

    member_metas: list[dict[str, str]] = []
    for sample, cells in member_rows:
        n_cells = len(cells)
        inline_meta = {
            field: cells[col].strip()
            for col, field in meta_col_indices
            if col < n_cells and cells[col].strip()
        }
        member_metas.append(
            _merge_metadata(
                inline_meta, _lookup_sample_metadata(sample, metadata_lookup)
            )
        )

    metadata = dict(member_metas[0])
    extra_values: dict[str, list[str]] = {}
    for meta in member_metas:
        for key, value in meta.items():
            if not value:
                continue
            vals = extra_values.setdefault(key, [])
            if value not in vals:
                vals.append(value)
    for key, vals in extra_values.items():
        metadata[key] = " | ".join(vals)
    if len(labels) > 1:
        metadata.setdefault("duplicates", str(len(labels)))

    n_first = len(first_cells)
    first_profile = tuple(
        normalize_allele(
            first_cells[col] if col < n_first else "",
            multicopy_as_missing=multicopy_as_missing,
        )
        for col in locus_indices
    )
    profile_key = "|".join(
        "" if is_missing(value) else value for value in first_profile
    )
    raw_map = {
        locus: (first_cells[col].strip() if col < n_first else "")
        for locus, col in zip(loci, locus_indices, strict=True)
    }
    node = MstNode(
        label=label,
        profile=first_profile,
        metadata=metadata,
        members=labels,
        profile_key=profile_key,
    )
    return node, raw_map


def _row_matches_key_tuple(
    cells: list[str],
    locus_indices: list[int],
    target_key: tuple[str, ...],
    *,
    multicopy_as_missing: bool,
) -> bool:
    """Short-circuiting locus-by-locus check against a normalized profile key tuple."""
    n_cells = len(cells)
    for idx, col in enumerate(locus_indices):
        raw = cells[col] if col < n_cells else ""
        norm = normalize_allele(raw, multicopy_as_missing=multicopy_as_missing)
        val = "" if is_missing(norm) else norm
        if val != target_key[idx]:
            return False
    return True


def _resolve_pair_nodes_streaming(
    tsv_text: str,
    *,
    left_label: str,
    right_label: str,
    multicopy_as_missing: bool,
    aggregate_profiles: bool,
    metadata_text: str | None,
) -> tuple[MstNode, MstNode, list[str], dict[str, str], dict[str, str]]:
    """Extract the two requested samples (plus siblings if aggregated) in O(N+L)."""
    cleaned_text = _strip_utf8_bom(tsv_text)
    delimiter = _sniff_delimiter(cleaned_text)
    use_fast_tab = delimiter == "\t" and '"' not in cleaned_text

    left_req = left_label.strip()
    right_req = right_label.strip()
    left_base = strip_aggregated_suffix(left_req)
    right_base = strip_aggregated_suffix(right_req)
    raw_lines: list[str] = []

    if use_fast_tab:
        raw_lines = cleaned_text.splitlines()
        if not raw_lines:
            raise ValueError("TSV must include a header")
        header_line = raw_lines[0]
        if not header_line.strip():
            raise ValueError("TSV must include a header")
        fieldnames = header_line.split("\t")
        fieldnames[0] = _strip_utf8_bom(fieldnames[0])
    else:
        fieldnames, _ = _iter_tsv_rows(cleaned_text, delimiter)

    sample_key = _sample_key_for(fieldnames)
    col_index_by_name = {name: i for i, name in enumerate(fieldnames)}
    sample_idx = col_index_by_name[sample_key]
    raw_loci = [
        (col_index_by_name[name], name)
        for name in fieldnames
        if name not in META_COLUMNS and name != sample_key
    ]
    # Deduplicate while preserving column order (matching DictReader keys).
    seen_locus_names: set[str] = set()
    unique_raw_loci: list[tuple[int, str]] = []
    for col_idx, name in raw_loci:
        if name not in seen_locus_names:
            seen_locus_names.add(name)
            unique_raw_loci.append((col_idx, name))

    seen_labels: set[str] = set()
    sample_labels: list[str] = []
    preview_rows: list[list[str]] = []
    left_exact_row: tuple[str, list[str]] | None = None
    left_base_row: tuple[str, list[str]] | None = None
    right_exact_row: tuple[str, list[str]] | None = None
    right_base_row: tuple[str, list[str]] | None = None

    wanted_samples = {s for s in (left_req, left_base, right_req, right_base) if s}

    if use_fast_tab:
        for line in raw_lines[1:]:
            if not line:
                continue
            if sample_idx == 0 and len(preview_rows) >= 20:
                tab_pos = line.find("\t")
                sample = (line[:tab_pos] if tab_pos >= 0 else line).strip()
                if not sample:
                    continue
                if sample in seen_labels:
                    raise ValueError(f"Duplicate sample ID: {sample!r}")
                seen_labels.add(sample)
                sample_labels.append(sample)
                if sample not in wanted_samples:
                    continue
                cells = line.split("\t")
            else:
                cells = line.split("\t")
                sample = cells[sample_idx].strip() if sample_idx < len(cells) else ""
                if not sample:
                    continue
                if sample in seen_labels:
                    raise ValueError(f"Duplicate sample ID: {sample!r}")
                seen_labels.add(sample)
                sample_labels.append(sample)
                if len(preview_rows) < 20:
                    preview_rows.append(cells)
                if sample not in wanted_samples:
                    continue
            if left_req and sample == left_req and left_exact_row is None:
                left_exact_row = (sample, cells)
            if left_base and sample == left_base and left_base_row is None:
                left_base_row = (sample, cells)
            if right_req and sample == right_req and right_exact_row is None:
                right_exact_row = (sample, cells)
            if right_base and sample == right_base and right_base_row is None:
                right_base_row = (sample, cells)
    else:
        reader = csv.reader(io.StringIO(cleaned_text), delimiter=delimiter)
        next(reader, None)
        for cells in reader:
            sample = cells[sample_idx].strip() if sample_idx < len(cells) else ""
            if not sample:
                continue
            if sample in seen_labels:
                raise ValueError(f"Duplicate sample ID: {sample!r}")
            seen_labels.add(sample)
            sample_labels.append(sample)
            if len(preview_rows) < 20:
                preview_rows.append(cells)
            if sample not in wanted_samples:
                continue
            if left_req and sample == left_req and left_exact_row is None:
                left_exact_row = (sample, cells)
            if left_base and sample == left_base and left_base_row is None:
                left_base_row = (sample, cells)
            if right_req and sample == right_req and right_exact_row is None:
                right_exact_row = (sample, cells)
            if right_base and sample == right_base and right_base_row is None:
                right_base_row = (sample, cells)

    loci_names = [name for _, name in unique_raw_loci]
    auto_meta: set[str] = set()
    if preview_rows and len(loci_names) > 1:
        preview_dicts = [
            {
                name: (cells[col] if col < len(cells) else "")
                for col, name in unique_raw_loci
            }
            for cells in preview_rows
        ]
        auto_meta = _detect_non_allele_columns(preview_dicts, loci_names)

    loci = [name for _, name in unique_raw_loci if name not in auto_meta]
    locus_indices = [col for col, name in unique_raw_loci if name not in auto_meta]
    if not loci:
        raise ValueError("No locus columns detected in TSV")
    if not sample_labels:
        raise ValueError("No sample rows found")

    left_match = left_exact_row if left_exact_row is not None else left_base_row
    right_match = right_exact_row if right_exact_row is not None else right_base_row
    if left_match is None or right_match is None:
        raise ValueError("Requested labels not found in profile input")

    metadata_by_sample, extra_meta_fields = _parse_metadata_text(
        metadata_text,
        sample_labels=sample_labels
        if (metadata_text and metadata_text.strip())
        else None,
    )
    metadata_fields = _metadata_fields_for(fieldnames, sample_key)
    metadata_fields.extend(
        field for field in extra_meta_fields if field not in metadata_fields
    )
    metadata_fields.extend(field for field in auto_meta if field not in metadata_fields)
    meta_col_indices = [
        (col_index_by_name[field], field)
        for field in metadata_fields
        if field in col_index_by_name
    ]
    metadata_lookup = _build_metadata_lookup(metadata_by_sample)

    left_sample, left_cells = left_match
    right_sample, right_cells = right_match
    left_single, _ = _build_single_node(
        left_sample,
        left_cells,
        locus_indices,
        meta_col_indices,
        metadata_lookup,
        multicopy_as_missing=multicopy_as_missing,
    )
    right_single, _ = _build_single_node(
        right_sample,
        right_cells,
        locus_indices,
        meta_col_indices,
        metadata_lookup,
        multicopy_as_missing=multicopy_as_missing,
    )

    if not aggregate_profiles:
        n_l = len(left_cells)
        n_r = len(right_cells)
        raw_left_map = {
            locus: (left_cells[col].strip() if col < n_l else "")
            for locus, col in zip(loci, locus_indices, strict=True)
        }
        raw_right_map = {
            locus: (right_cells[col].strip() if col < n_r else "")
            for locus, col in zip(loci, locus_indices, strict=True)
        }
        return left_single, right_single, loci, raw_left_map, raw_right_map

    left_key_tuple = tuple("" if is_missing(v) else v for v in left_single.profile)
    right_key_tuple = tuple("" if is_missing(v) else v for v in right_single.profile)
    same_group = left_key_tuple == right_key_tuple

    left_members: list[tuple[str, list[str]]] = []
    right_members: list[tuple[str, list[str]]] = []

    if use_fast_tab:
        row_iter: Any = (line.split("\t") for line in raw_lines[1:] if line)
    else:
        reader2 = csv.reader(io.StringIO(cleaned_text), delimiter=delimiter)
        next(reader2, None)
        row_iter = reader2

    for cells in row_iter:
        sample = cells[sample_idx].strip() if sample_idx < len(cells) else ""
        if not sample:
            continue
        if _row_matches_key_tuple(
            cells,
            locus_indices,
            left_key_tuple,
            multicopy_as_missing=multicopy_as_missing,
        ):
            left_members.append((sample, cells))
            if same_group:
                right_members.append((sample, cells))
                continue
        if not same_group and _row_matches_key_tuple(
            cells,
            locus_indices,
            right_key_tuple,
            multicopy_as_missing=multicopy_as_missing,
        ):
            right_members.append((sample, cells))

    left_node, raw_left_map = _aggregate_member_rows(
        left_members,
        loci,
        locus_indices,
        meta_col_indices,
        metadata_lookup,
        multicopy_as_missing=multicopy_as_missing,
    )
    if same_group:
        return left_node, left_node, loci, raw_left_map, dict(raw_left_map)
    right_node, raw_right_map = _aggregate_member_rows(
        right_members,
        loci,
        locus_indices,
        meta_col_indices,
        metadata_lookup,
        multicopy_as_missing=multicopy_as_missing,
    )
    return left_node, right_node, loci, raw_left_map, raw_right_map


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

    left_node, right_node, loci, raw_left_map, raw_right_map = (
        _resolve_pair_nodes_streaming(
            tsv_text,
            left_label=left_label,
            right_label=right_label,
            multicopy_as_missing=multicopy_as_missing,
            aggregate_profiles=aggregate_profiles,
            metadata_text=metadata_text,
        )
    )

    left_rep = left_node.members[0] if left_node.members else left_node.label
    right_rep = right_node.members[0] if right_node.members else right_node.label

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
