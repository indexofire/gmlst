"""Shared MST types and helpers — profile parsing, distances, and validation."""

from __future__ import annotations

import csv
import io
import logging as _logging
from collections.abc import Collection
from dataclasses import dataclass
from typing import cast

from gmlst.calling.chew_codes import CHEW_MISSING_CATEGORIES, is_chew_token

_logger = _logging.getLogger(__name__)

META_COLUMNS = {
    "FILE",
    "SCHEME",
    "ST",
    "sample_id",
    "SAMPLE",
    "Sample",
    "backend",
    "runtime_seconds",
    "call_policy",
}

MISSING_TOKENS = {"", "-", "0", "N"} | set(CHEW_MISSING_CATEGORIES)

_MAX_SAMPLE_COUNT = 20_000
_MAX_LOCI_COUNT = 5000


@dataclass(frozen=True)
class MstNode:
    """One MST node: a sample (or group of identical-profile samples)."""

    label: str
    profile: tuple[str, ...]
    metadata: dict[str, str]
    members: tuple[str, ...]
    profile_key: str


@dataclass(frozen=True)
class DirectedEdge:
    """A directed tree edge between node indices with both distance flavors."""

    source: int
    target: int
    weight: int
    asymmetric_weight: int
    combined_weight: float
    source_label: str
    target_label: str
    mismatch_loci: tuple[str, ...]
    asymmetric_mismatch_loci: tuple[str, ...]


# Payload-heavy views (matrix, heatmap, comparisons) keep a low cap: their
# JSON grows with every cell and the browser has to parse it.
_MAX_COMBINED_CELLS = 2_000_000
# MST construction uses the packed numpy/numba path, where 10k x 3k is
# ~10 s and the only real cost is the n^2 distance matrix.
_MAX_MST_CELLS = 50_000_000


def _strip_utf8_bom(text: str) -> str:
    """Strip a leading UTF-8 BOM (``\\ufeff``) if present."""
    return text.removeprefix("\ufeff")


def profile_scale(tsv_text: str) -> tuple[int, int]:
    """Return ``(sample_count, loci_count)`` from a profile TSV header.

    Blank lines are not samples, and metadata columns are not loci: counting
    them inflated the guards by one per blank line / metadata column.
    """
    cleaned_text = _strip_utf8_bom(tsv_text)
    lines = cleaned_text.splitlines()
    if not lines:
        return 0, 0
    header_entry = next(
        ((idx, line) for idx, line in enumerate(lines) if line.strip()),
        None,
    )
    if header_entry is None:
        return 0, 0
    header_index, header_line = header_entry
    delimiter = _sniff_delimiter(cleaned_text)
    header_cols = header_line.split(delimiter)
    if header_cols:
        header_cols[0] = _strip_utf8_bom(header_cols[0])
    sample_key = _sample_key_for(header_cols)
    loci_count = sum(
        1 for name in header_cols if name not in META_COLUMNS and name != sample_key
    )
    sample_count = sum(1 for line in lines[header_index + 1 :] if line.strip())
    return sample_count, loci_count


def validate_tsv_scale(
    tsv_text: str,
    *,
    max_cells: int = _MAX_COMBINED_CELLS,
    view: str = "",
) -> None:
    """Reject profile input exceeding sample/locus/combined-cell limits."""
    if not tsv_text.strip():
        return
    sample_count, loci_count = profile_scale(tsv_text)
    if sample_count > _MAX_SAMPLE_COUNT:
        raise ValueError(f"Too many samples: {sample_count} (max {_MAX_SAMPLE_COUNT})")
    if loci_count > _MAX_LOCI_COUNT:
        raise ValueError(f"Too many loci: {loci_count} (max {_MAX_LOCI_COUNT})")
    combined = sample_count * loci_count
    if combined > max_cells:
        hint = f" The {view} view is capped lower than the MST view." if view else ""
        raise ValueError(
            f"Combined scale too large: {sample_count} samples × {loci_count} loci "
            f"= {combined} cells (max {max_cells}). Reduce samples or loci.{hint}"
        )


@dataclass(frozen=True)
class PackedProfiles:
    """Profiles packed into fixed-width integer lanes.

    Each locus occupies ``lane_bits`` bits of one Python big integer, so a
    pairwise Hamming count becomes a handful of C-speed bit operations
    instead of a per-locus Python loop. ``masks`` holds all lane bits set
    where the locus is present (non-missing).
    """

    codes: tuple[int, ...]
    masks: tuple[int, ...]
    lane_bits: int
    lsb_mask: int

    def counts(self, left: int, right: int) -> tuple[int, int]:
        """Return (differing present loci, comparable loci) for a pair."""
        both = self.masks[left] & self.masks[right]
        differing = (self.codes[left] ^ self.codes[right]) & both
        if self.lane_bits == 8:
            folded = differing | (differing >> 4)
            folded |= folded >> 2
            folded |= folded >> 1
        else:
            folded = differing | (differing >> 8)
            folded |= folded >> 4
            folded |= folded >> 2
            folded |= folded >> 1
        return (folded & self.lsb_mask).bit_count(), both.bit_count() // self.lane_bits

    def missing_mismatches(self, left: int, right: int) -> int:
        """Loci present on exactly one side (``include_missing`` counting)."""
        return (self.masks[left] ^ self.masks[right]).bit_count() // self.lane_bits


def pack_profiles(
    nodes: list[MstNode],
    *,
    normalize: bool,
) -> PackedProfiles | None:
    """Pack node profiles into integer lanes for fast pairwise distances.

    Returns ``None`` when the data cannot be packed (a single locus with
    more than 65535 distinct tokens), in which case callers fall back to
    the straightforward per-locus loop.
    """
    if not nodes:
        return None
    loci_count = len(nodes[0].profile)
    if loci_count == 0:
        return None

    token_maps: list[dict[str, int]] = [{} for _ in range(loci_count)]
    for node in nodes:
        for index, value in enumerate(node.profile):
            if is_missing(value):
                continue
            token = normalize_allele(value) if normalize else value
            mapping = token_maps[index]
            if token in mapping:
                continue
            if len(mapping) >= 65535:
                return None
            mapping[token] = len(mapping) + 1

    width = 1 if all(len(mapping) <= 255 for mapping in token_maps) else 2
    lane_bits = width * 8
    lane_mask = (1 << lane_bits) - 1
    codes: list[int] = []
    masks: list[int] = []
    for node in nodes:
        code = 0
        mask = 0
        for index, value in enumerate(node.profile):
            if is_missing(value):
                continue
            token = normalize_allele(value) if normalize else value
            shift = lane_bits * index
            code |= token_maps[index][token] << shift
            mask |= lane_mask << shift
        codes.append(code)
        masks.append(mask)

    pattern = b"\x01" if width == 1 else b"\x01\x00"
    lsb_mask = int.from_bytes(pattern * loci_count, "little")
    return PackedProfiles(
        codes=tuple(codes),
        masks=tuple(masks),
        lane_bits=lane_bits,
        lsb_mask=lsb_mask,
    )


def _resolved_allele_count(profile: tuple[str, ...]) -> int:
    return sum(0 if is_missing(value) else 1 for value in profile)


def normalize_allele(
    value: str | None,
    *,
    multicopy_as_missing: bool = False,
) -> str:
    """Strip call decorations (~, ?, *, INF- prefix) leaving the bare allele id.

    When *multicopy_as_missing* is True, comma-separated multi-allele calls
    (e.g. ``1,2`` or ``23,23``) normalize to ``""`` so they behave like
    chewBBACA ``NIPH``/``NIPHEM`` missing tokens in distance calculations.
    """
    cleaned = (value or "").strip()
    if multicopy_as_missing and "," in cleaned:
        return ""
    if cleaned.startswith("~"):
        cleaned = cleaned[1:]
    if cleaned.endswith("?"):
        cleaned = cleaned[:-1]
    if cleaned.endswith("*"):
        cleaned = cleaned[:-1]
    if cleaned.startswith("INF-"):
        cleaned = cleaned[4:]
    return cleaned


def is_missing(value: str | None) -> bool:
    """Return True when the allele token counts as missing (LNF, NIPH, -, ...)."""
    token = (value or "").strip().upper()
    return token in MISSING_TOKENS


def _profile_difference(
    left: tuple[str, ...],
    right: tuple[str, ...],
    loci: list[str],
    *,
    include_missing: bool,
) -> tuple[int, list[str]]:
    """Symmetric difference: distance plus the mismatching locus names.

    Companion to :func:`profile_distance` for callers that need which loci
    differed (used by MST validation and locus-diff output).
    """
    distance = 0
    mismatch_loci: list[str] = []
    for locus, left_value, right_value in zip(loci, left, right, strict=True):
        left_missing = is_missing(left_value)
        right_missing = is_missing(right_value)
        if left_missing or right_missing:
            if include_missing and left_missing != right_missing:
                distance += 1
                mismatch_loci.append(locus)
            continue
        if left_value != right_value:
            distance += 1
            mismatch_loci.append(locus)
    return distance, mismatch_loci


def _asymmetric_profile_difference(
    source: tuple[str, ...],
    target: tuple[str, ...],
    loci: list[str],
    *,
    include_missing: bool,
) -> tuple[int, list[str]]:
    """Directed difference: asymmetric distance plus mismatching locus names.

    Companion to :func:`asymmetric_profile_distance`; a source-side miss
    always counts, a target-side miss only when ``include_missing``.
    """
    distance = 0
    mismatch_loci: list[str] = []
    for locus, source_value, target_value in zip(loci, source, target, strict=True):
        source_missing = is_missing(source_value)
        target_missing = is_missing(target_value)
        if source_missing and target_missing:
            continue
        if source_missing and not target_missing:
            distance += 1
            mismatch_loci.append(locus)
            continue
        if not source_missing and target_missing:
            if include_missing:
                distance += 1
                mismatch_loci.append(locus)
            continue
        if source_value != target_value:
            distance += 1
            mismatch_loci.append(locus)
    return distance, mismatch_loci


def profile_distance(
    left: tuple[str, ...],
    right: tuple[str, ...],
    *,
    include_missing: bool,
) -> int:
    """Symmetric Hamming-style distance between two profiles.

    Loci missing on either side are ignored unless ``include_missing``
    counts a present/missing mismatch.
    """
    distance = 0
    for left_value, right_value in zip(left, right, strict=True):
        left_missing = is_missing(left_value)
        right_missing = is_missing(right_value)
        if left_missing or right_missing:
            if include_missing and left_missing != right_missing:
                distance += 1
            continue
        if left_value != right_value:
            distance += 1
    return distance


def asymmetric_profile_distance(
    source: tuple[str, ...],
    target: tuple[str, ...],
    *,
    include_missing: bool,
) -> int:
    """Directed distance from source to target.

    A locus missing in the source always costs 1; missing only in the
    target costs 1 just when ``include_missing`` is set (GrapeTree-style
    asymmetry).
    """
    distance = 0
    for source_value, target_value in zip(source, target, strict=True):
        source_missing = is_missing(source_value)
        target_missing = is_missing(target_value)
        if source_missing and target_missing:
            continue
        if source_missing and not target_missing:
            distance += 1
            continue
        if not source_missing and target_missing:
            if include_missing:
                distance += 1
            continue
        if source_value != target_value:
            distance += 1
    return distance


def _sample_key_for(fieldnames: list[str]) -> str:
    if "FILE" in fieldnames:
        return "FILE"
    return fieldnames[0]


def _metadata_fields_for(fieldnames: list[str], sample_key: str) -> list[str]:
    return [name for name in fieldnames if name in META_COLUMNS and name != sample_key]


_COMPRESSED_SUFFIXES = (".gz", ".bz2", ".xz")
_FASTQ_SUFFIXES = (".fastq", ".fq")
_SEQ_SUFFIXES = (
    ".fastq",
    ".fq",
    ".fasta",
    ".fna",
    ".fa",
    ".fas",
    ".fsa",
    ".gbk",
    ".gbff",
    ".gb",
)
_PAIRED_SUFFIXES = ("_r1_001", "_r2_001", "_r1", "_r2", "_1", "_2")
_PREFERRED_META_KEYS = (
    "file",
    "id",
    "sample",
    "sample_id",
    "strain",
    "isolate",
    "name",
)


def _normalize_sample_id(raw: str) -> str:
    """Normalize a sample identifier for metadata joining.

    Strips path prefixes, compression/sequence file extensions, and paired-read
    suffixes (only when a FASTQ extension was stripped) so ``S1`` matches
    ``/path/S1.fna`` or ``S1_1.fastq.gz`` without colliding ``iso_1``/``iso_2``.
    """
    value = raw.strip()
    if not value:
        return ""
    if "/" in value or "\\" in value:
        value = value.rsplit("/", 1)[-1].rsplit("\\", 1)[-1]
    lower = value.lower()
    for comp in _COMPRESSED_SUFFIXES:
        if lower.endswith(comp) and len(value) > len(comp):
            value = value[: -len(comp)]
            lower = value.lower()
            break
    stripped_fastq = False
    for ext in _SEQ_SUFFIXES:
        if lower.endswith(ext) and len(value) > len(ext):
            stripped_fastq = ext in _FASTQ_SUFFIXES
            value = value[: -len(ext)]
            lower = value.lower()
            break
    if stripped_fastq:
        for pair in _PAIRED_SUFFIXES:
            if lower.endswith(pair) and len(value) > len(pair):
                value = value[: -len(pair)]
                break
    return value


@dataclass(frozen=True)
class _MetadataLookup:
    exact: dict[str, dict[str, str]]
    norm: dict[str, dict[str, str]]
    lower_exact: dict[str, dict[str, str]]
    lower_norm: dict[str, dict[str, str]]


def _build_metadata_lookup(
    metadata_by_sample: dict[str, dict[str, str]],
) -> _MetadataLookup:
    """Build exact, extension-stripped, and case-insensitive lookup maps."""
    norm: dict[str, dict[str, str]] = {}
    ambiguous_norm: set[str] = set()
    lower_exact: dict[str, dict[str, str]] = {}
    ambiguous_lower_exact: set[str] = set()
    lower_norm: dict[str, dict[str, str]] = {}
    ambiguous_lower_norm: set[str] = set()

    for key, meta in metadata_by_sample.items():
        nk = _normalize_sample_id(key)
        if nk:
            if nk in norm:
                ambiguous_norm.add(nk)
            else:
                norm[nk] = meta
        lk = key.lower()
        if lk in lower_exact:
            ambiguous_lower_exact.add(lk)
        else:
            lower_exact[lk] = meta
        lnk = nk.lower() if nk else lk
        if lnk in lower_norm:
            ambiguous_lower_norm.add(lnk)
        else:
            lower_norm[lnk] = meta

    for bad in ambiguous_norm:
        norm.pop(bad, None)
    for bad in ambiguous_lower_exact:
        lower_exact.pop(bad, None)
    for bad in ambiguous_lower_norm:
        lower_norm.pop(bad, None)

    return _MetadataLookup(
        exact=metadata_by_sample,
        norm=norm,
        lower_exact=lower_exact,
        lower_norm=lower_norm,
    )


def _lookup_sample_metadata(sample: str, lookup: _MetadataLookup) -> dict[str, str]:
    """Resolve metadata for *sample* using exact -> normalized -> case-folded match."""
    if not lookup.exact:
        return {}
    hit = lookup.exact.get(sample)
    if hit is not None:
        return hit
    norm_key = _normalize_sample_id(sample)
    if norm_key:
        hit = lookup.norm.get(norm_key)
        if hit is not None:
            return hit
    hit = lookup.lower_exact.get(sample.lower())
    if hit is not None:
        return hit
    if norm_key:
        hit = lookup.lower_norm.get(norm_key.lower())
        if hit is not None:
            return hit
    return {}


def _extract_tsv_sample_labels(tsv_text: str) -> list[str]:
    """Quickly extract sample IDs from a profile TSV/CSV header+rows."""
    cleaned = _strip_utf8_bom(tsv_text)
    if not cleaned.strip():
        return []
    delimiter = _sniff_delimiter(cleaned)
    reader = csv.reader(io.StringIO(cleaned), delimiter=delimiter)
    header = next(reader, None)
    if not header:
        return []
    header[0] = _strip_utf8_bom(header[0])
    sample_key = _sample_key_for(header)
    sample_index = header.index(sample_key)
    labels: list[str] = []
    for cells in reader:
        if sample_index < len(cells):
            label = cells[sample_index].strip()
            if label:
                labels.append(label)
    return labels


def _sniff_delimiter(text: str) -> str:
    cleaned = _strip_utf8_bom(text)
    lines = [line for line in cleaned.splitlines()[:10] if line.strip()]
    if not lines:
        return "\t"
    # Prefer tab whenever the header line is tab-delimited so commas inside
    # free-text metadata cells (e.g. "Hangzhou, China") never fool Sniffer.
    if "\t" in lines[0]:
        return "\t"
    sample = "\n".join(lines)
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;").delimiter
    except csv.Error:
        if "," in sample and "\t" not in sample:
            return ","
        return "\t"


def _choose_metadata_sample_key(
    fieldnames: list[str],
    rows: list[dict[str, str]],
    sample_labels: Collection[str] | None,
) -> str:
    if not sample_labels:
        return "ID" if "ID" in fieldnames else fieldnames[0]

    exact_set = {lbl.strip() for lbl in sample_labels if lbl.strip()}
    norm_set = {_normalize_sample_id(lbl) for lbl in exact_set}
    lower_set = {lbl.lower() for lbl in exact_set} | {lbl.lower() for lbl in norm_set}

    def _pref_rank(idx: int, name: str) -> tuple[int, int]:
        low = name.lower()
        if idx == 0:
            return (0, 0)
        if low in _PREFERRED_META_KEYS:
            return (1, _PREFERRED_META_KEYS.index(low))
        return (2, idx)

    best_key = "ID" if "ID" in fieldnames else fieldnames[0]
    best_score: tuple[int, int, int] = (-1, -1, -1)
    for idx, name in enumerate(fieldnames):
        exact_hits = 0
        norm_hits = 0
        for row in rows:
            val = (row.get(name) or "").strip()
            if not val:
                continue
            if val in exact_set:
                exact_hits += 1
                norm_hits += 1
            elif (
                _normalize_sample_id(val) in norm_set
                or _normalize_sample_id(val).lower() in lower_set
            ):
                norm_hits += 1
        if norm_hits <= 0:
            continue
        pref_group, pref_sub = _pref_rank(idx, name)
        score = (norm_hits, exact_hits, -(pref_group * 100 + pref_sub))
        if score > best_score:
            best_score = score
            best_key = name
    return best_key


def _parse_metadata_text(
    metadata_text: str | None,
    *,
    sample_labels: Collection[str] | None = None,
) -> tuple[dict[str, dict[str, str]], list[str]]:
    if metadata_text is None or not metadata_text.strip():
        return {}, []

    cleaned_text = _strip_utf8_bom(metadata_text)
    delimiter = _sniff_delimiter(cleaned_text)
    reader = csv.DictReader(io.StringIO(cleaned_text), delimiter=delimiter)
    if not reader.fieldnames:
        raise ValueError("Metadata must include a header")

    raw_fieldnames = list(reader.fieldnames)
    clean_pairs = [
        (raw, raw.strip()) for raw in raw_fieldnames if raw is not None and raw.strip()
    ]
    if not clean_pairs:
        raise ValueError("Metadata must include a header")
    fieldnames = [clean for _raw, clean in clean_pairs]
    rows: list[dict[str, str]] = []
    for raw_row in reader:
        cleaned_row = {
            clean: (raw_row.get(raw) or "").strip() for raw, clean in clean_pairs
        }
        rows.append(cleaned_row)

    sample_key = _choose_metadata_sample_key(fieldnames, rows, sample_labels)
    metadata_fields = [name for name in fieldnames if name != sample_key]
    metadata_by_sample: dict[str, dict[str, str]] = {}
    for row in rows:
        sample = row.get(sample_key, "")
        if not sample:
            continue
        metadata_by_sample[sample] = {
            field: row[field] for field in metadata_fields if row.get(field)
        }
    return metadata_by_sample, metadata_fields


def _merge_metadata(
    base: dict[str, str],
    extra: dict[str, str],
) -> dict[str, str]:
    merged = dict(base)
    for key, value in extra.items():
        if value:
            merged[key] = value
    return merged


def _is_bare_allele_token(token: str) -> bool:
    """True if *token* (decorations stripped) is a numeric or novel (``n1``) ID."""
    if token.isdigit():
        return True
    return len(token) >= 2 and token[0] in ("n", "N") and token[1:].isdigit()


def _is_allele_like(value: str | None) -> bool:
    """True if *value* plausibly represents an allele call."""
    v = (value or "").strip()
    if not v or is_missing(v):
        return True  # blank or missing-allele token (-, 0, N, LNF, ...)
    if _is_bare_allele_token(v):
        return True
    if v in ("-", "--"):
        return True
    if v.startswith("~") or is_chew_token(v):
        return True
    if v.endswith(("?", "*")):
        return True
    # Comma-separated multi-allele calls (e.g. "1,2", "1,n1", "~1,2*")
    return all(
        _is_bare_allele_token(part.strip().lstrip("~").rstrip("?*"))
        for part in v.split(",")
    )


def _detect_non_allele_columns(
    rows: list[dict[str, str]], loci: list[str], sample_size: int = 20
) -> set[str]:
    """Return locus columns whose values are never allele-like (all free text)."""
    candidates: set[str] = set()
    for locus in loci:
        checked = 0
        allele_like_seen = False
        for row in rows[:sample_size]:
            value = row.get(locus, "")
            if _is_allele_like(value):
                allele_like_seen = True
                break
            checked += 1
        if checked >= min(sample_size, len(rows)) and not allele_like_seen:
            candidates.add(locus)
    return candidates


def _parse_rows(
    tsv_text: str,
    *,
    metadata_by_sample: dict[str, dict[str, str]],
    extra_metadata_fields: list[str],
    multicopy_as_missing: bool = False,
) -> tuple[list[MstNode], list[str], list[str]]:
    cleaned_text = _strip_utf8_bom(tsv_text)
    delimiter = _sniff_delimiter(cleaned_text)
    reader = csv.DictReader(io.StringIO(cleaned_text), delimiter=delimiter)
    if not reader.fieldnames:
        raise ValueError("TSV must include a header")

    fieldnames = list(reader.fieldnames)
    sample_key = _sample_key_for(fieldnames)
    loci = [
        name for name in fieldnames if name not in META_COLUMNS and name != sample_key
    ]

    # Auto-detect metadata columns hiding among locus columns: a column whose
    # values never look like allele calls (all rows are free-text like clade
    # labels, years, or source names) is treated as metadata, not a locus.
    rows = list(reader)
    auto_meta: set[str] = set()  # already consumed; reuse rows below
    if rows and len(loci) > 1:
        auto_meta = _detect_non_allele_columns(rows, loci)
        if auto_meta:
            loci = [name for name in loci if name not in auto_meta]
            _logger.info(
                "Auto-detected metadata columns (non-allele values): %s",
                ", ".join(sorted(auto_meta)),
            )

    metadata_fields = _metadata_fields_for(fieldnames, sample_key)
    metadata_fields.extend(
        field for field in extra_metadata_fields if field not in metadata_fields
    )
    metadata_fields.extend(field for field in auto_meta if field not in metadata_fields)
    if not loci:
        raise ValueError("No locus columns detected in TSV")

    metadata_lookup = _build_metadata_lookup(metadata_by_sample)
    nodes: list[MstNode] = []
    for row in rows:
        sample = (row.get(sample_key) or "").strip()
        if not sample:
            continue
        profile = tuple(
            normalize_allele(
                row.get(locus, ""),
                multicopy_as_missing=multicopy_as_missing,
            )
            for locus in loci
        )
        metadata = {
            field: (row.get(field) or "").strip()
            for field in metadata_fields
            if field in row and (row.get(field) or "").strip()
        }
        metadata = _merge_metadata(
            metadata, _lookup_sample_metadata(sample, metadata_lookup)
        )
        # Missing tokens ("-", "LNF", "NIPH", …) are all "absent" for
        # distance purposes, so the aggregation key must not treat them as
        # different alleles; otherwise 0-distance profiles stay unmerged.
        profile_key = "|".join("" if is_missing(value) else value for value in profile)
        nodes.append(
            MstNode(
                label=sample,
                profile=profile,
                metadata=metadata,
                members=(sample,),
                profile_key=profile_key,
            )
        )

    seen_labels: set[str] = set()
    for node in nodes:
        label = node.label
        if label in seen_labels:
            raise ValueError(f"Duplicate sample ID: {label!r}")
        seen_labels.add(label)

    if not nodes:
        raise ValueError("No sample rows found")
    return nodes, loci, metadata_fields


def _build_meta_breakdown(nodes: list[MstNode]) -> dict[str, dict[str, int]]:
    meta_breakdown: dict[str, dict[str, int]] = {}
    all_keys: set[str] = set()
    for node in nodes:
        all_keys.update(node.metadata)

    for key in all_keys:
        value_counts: dict[str, int] = {}
        for node in nodes:
            value = node.metadata.get(key, "")
            if value:
                value_counts[value] = value_counts.get(value, 0) + 1
        meta_breakdown[key] = value_counts
    return meta_breakdown


def _sorted_members(members: list[MstNode]) -> list[MstNode]:
    """Group members ordered by label (case-insensitive, then exact).

    The first entry is the group's representative: it lends its label to the
    group and fixes the group's position in the canonical node order. Ordering
    by label rather than by input position makes the aggregated nodes -- and
    every label-based tie-break downstream -- independent of the row order of
    the input table.
    """
    return sorted(members, key=lambda node: (node.label.lower(), node.label))


def _aggregate_profiles(
    nodes: list[MstNode],
) -> tuple[list[MstNode], dict[tuple[str, ...], dict[str, dict[str, int]]]]:
    grouped: dict[str, list[MstNode]] = {}
    for node in nodes:
        grouped.setdefault(node.profile_key, []).append(node)

    aggregated: list[MstNode] = []
    meta_breakdowns: dict[tuple[str, ...], dict[str, dict[str, int]]] = {}
    for key in grouped:
        members = _sorted_members(grouped[key])
        first = members[0]
        labels = tuple(node.label for node in members)
        label = (
            first.label if len(labels) == 1 else f"{first.label} (+{len(labels) - 1})"
        )
        metadata = dict(first.metadata)
        extra_values: dict[str, list[str]] = {}
        for member in members:
            for key, value in member.metadata.items():
                if not value:
                    continue
                extra_values.setdefault(key, [])
                if value not in extra_values[key]:
                    extra_values[key].append(value)
        for key, values in extra_values.items():
            metadata[key] = " | ".join(values)
        if len(labels) > 1:
            metadata.setdefault("duplicates", str(len(labels)))
        meta_breakdowns[labels] = _build_meta_breakdown(members)
        aggregated.append(
            MstNode(
                label=label,
                profile=first.profile,
                metadata=metadata,
                members=labels,
                profile_key=first.profile_key,
            )
        )

    aggregated.sort(key=lambda node: (node.label.lower(), node.profile_key))
    return aggregated, meta_breakdowns


def _group_profiles(nodes: list[MstNode]) -> list[list[MstNode]]:
    """Profile groups in canonical order: members by label, groups by their
    representative's label (then profile key), as :func:`_aggregate_profiles`
    orders the aggregated nodes."""
    grouped: dict[str, list[MstNode]] = {}
    for node in nodes:
        grouped.setdefault(node.profile_key, []).append(node)
    ordered = [(key, _sorted_members(members)) for key, members in grouped.items()]
    ordered.sort(key=lambda item: (item[1][0].label.lower(), item[1][0].label, item[0]))
    return [members for _key, members in ordered]


def _build_payload(
    nodes: list[MstNode],
    meta_breakdowns: dict[tuple[str, ...], dict[str, dict[str, int]]] | None = None,
) -> list[dict[str, object]]:
    return [
        {
            "id": index,
            "label": node.label,
            "meta": node.metadata,
            "meta_breakdown": (
                meta_breakdowns.get(node.members)
                if meta_breakdowns is not None and node.members in meta_breakdowns
                else _build_meta_breakdown([node])
            ),
            "profile_key": node.profile_key,
            "member_count": len(node.members),
            "members": list(node.members),
        }
        for index, node in enumerate(nodes)
    ]


def _restore_duplicate_leaves(
    nodes: list[MstNode],
    loci: list[str],
    *,
    include_missing: bool,
    method: str = "edmonds",
) -> tuple[list[MstNode], list[dict[str, object]]]:
    """Build the MST over unique profiles, then re-attach duplicates as leaves.

    Identical profiles are grouped; the chosen backend builds a tree over
    one representative per group, and remaining members hang off their
    representative via zero-weight edges. Payload ids are remapped to the
    expanded node list.
    """
    if method == "grapetree_v2":
        from gmlst.visual.mst_grapetree import build_grapetree_v2_mst as build_fn
    elif method == "grapetree_classic":
        from gmlst.visual.mst_grapetree import build_grapetree_classic_mst as build_fn
    elif method == "edmonds":
        from gmlst.visual.mst_edmonds import build_edmonds_mst as build_fn
    else:
        raise ValueError(f"Unsupported MST method: {method!r}")

    grouped_profiles = _group_profiles(nodes)
    # Pass true profile multiplicities via representative_nodes.members so
    # GrapeTree solvers (v2 harmonic weights, classic eBURST weights) match
    # fast_mst and GrapeTree semantics before zero-weight leaves re-attach.
    representative_nodes = [
        MstNode(
            label=members[0].label,
            profile=members[0].profile,
            metadata=members[0].metadata,
            members=tuple(member.label for member in members),
            profile_key=members[0].profile_key,
        )
        for members in grouped_profiles
    ]

    representative_edges = build_fn(
        representative_nodes,
        loci,
        include_missing=include_missing,
    )

    payload_nodes: list[MstNode] = []
    representative_payload_ids: list[int] = []
    duplicate_edges: list[dict[str, object]] = []

    for members in grouped_profiles:
        representative = members[0]
        representative_payload_id = len(payload_nodes)
        representative_payload_ids.append(representative_payload_id)
        payload_nodes.append(representative)

        for duplicate in members[1:]:
            duplicate_payload_id = len(payload_nodes)
            payload_nodes.append(duplicate)
            duplicate_edges.append(
                {
                    "source": representative_payload_id,
                    "target": duplicate_payload_id,
                    "weight": 0,
                    "asymmetric_weight": 0,
                    "source_label": representative.label,
                    "target_label": duplicate.label,
                    "mismatch_count": 0,
                    "mismatch_loci": [],
                    "asymmetric_mismatch_loci": [],
                }
            )

    payload_edges: list[dict[str, object]] = []
    for edge in representative_edges:
        source = int(cast(int | str, edge["source"]))
        target = int(cast(int | str, edge["target"]))
        payload_edges.append(
            {
                **edge,
                "source": representative_payload_ids[source],
                "target": representative_payload_ids[target],
            }
        )
    payload_edges.extend(duplicate_edges)
    return payload_nodes, payload_edges


def _validate_mst(
    nodes: list[MstNode],
    edges: list[dict[str, object]],
    loci: list[str],
    *,
    include_missing: bool,
) -> None:
    node_count = len(nodes)
    if node_count <= 1:
        if edges:
            raise ValueError("Single-node MST must not contain edges")
        return
    if len(edges) != node_count - 1:
        raise ValueError("MST must contain exactly n-1 edges")

    adjacency: dict[int, list[int]] = {index: [] for index in range(node_count)}
    for edge in edges:
        source = int(cast(int | str, edge["source"]))
        target = int(cast(int | str, edge["target"]))
        if source == target:
            raise ValueError("MST cannot contain self-loops")
        if source not in adjacency or target not in adjacency:
            raise ValueError("MST edge references unknown node")
        adjacency[source].append(target)
        adjacency[target].append(source)

        expected_weight, expected_loci = _profile_difference(
            nodes[source].profile,
            nodes[target].profile,
            loci,
            include_missing=include_missing,
        )
        expected_asymmetric_weight, expected_asymmetric_loci = (
            _asymmetric_profile_difference(
                nodes[source].profile,
                nodes[target].profile,
                loci,
                include_missing=include_missing,
            )
        )
        weight = int(cast(int | str, edge["weight"]))
        asymmetric_weight = int(
            cast(int | str, edge.get("asymmetric_weight", expected_asymmetric_weight))
        )
        mismatch_loci = list(cast(list[str], edge.get("mismatch_loci", [])))
        asymmetric_mismatch_loci = list(
            cast(list[str], edge.get("asymmetric_mismatch_loci", []))
        )
        if weight != expected_weight:
            raise ValueError("MST edge weight does not match profile distance")
        if asymmetric_weight != expected_asymmetric_weight:
            raise ValueError(
                "MST edge asymmetric weight does not match profile distance"
            )
        if mismatch_loci != expected_loci:
            raise ValueError("MST edge mismatch loci do not match profile distance")
        if asymmetric_mismatch_loci != expected_asymmetric_loci:
            raise ValueError(
                "MST edge asymmetric mismatch loci do not match profile distance"
            )

    visited: set[int] = set()
    stack = [0]
    while stack:
        current = stack.pop()
        if current in visited:
            continue
        visited.add(current)
        stack.extend(
            neighbor for neighbor in adjacency[current] if neighbor not in visited
        )

    if len(visited) != node_count:
        raise ValueError("MST must connect all nodes")


def edge_sort_key(edge: DirectedEdge) -> tuple[float, int, str, str, int, int]:
    """Deterministic edge ordering: combined weight, then labels, then indices."""
    return (
        edge.combined_weight,
        edge.asymmetric_weight,
        edge.source_label.lower(),
        edge.target_label.lower(),
        edge.source,
        edge.target,
    )


def build_children_map(edges: list[DirectedEdge]) -> dict[int, list[int]]:
    """Map each node index to its direct children from directed edges."""
    children: dict[int, list[int]] = {}
    for edge in edges:
        children.setdefault(edge.source, []).append(edge.target)
    return children


def collect_descendants(children: dict[int, list[int]], node: int) -> set[int]:
    """Return *node* plus all transitive descendants (iterative DFS)."""
    descendants = {node}
    stack = list(children.get(node, []))
    while stack:
        current = stack.pop()
        if current in descendants:
            continue
        descendants.add(current)
        stack.extend(children.get(current, []))
    return descendants
