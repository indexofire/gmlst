"""Packed fast path for large profile tables (numpy + numba).

The regular pipeline stores every allele as a Python string, which is fine
for a few hundred samples but costs gigabytes at 10k x 3k. This module parses
the table straight into integer codes (one byte per locus, 0 = missing),
computes pairwise distances with a fused numba kernel, and builds the MST with
Prim's algorithm so the 50M-edge list is never materialised.

The public entry point is :func:`build_fast_mst`, which mirrors the return
contract of :func:`gmlst.visual.mst.build_mst_from_tsv`.
"""

from __future__ import annotations

import csv
import hashlib
import io
import logging
import threading
from array import array
from dataclasses import dataclass
from enum import StrEnum
from typing import Any

import numpy as np

from gmlst.visual.mst_edmonds import solve_edmonds_from_codes
from gmlst.visual.mst_grapetree import (
    encode_v2_packed_codes,
    solve_grapetree_v2_from_codes,
)
from gmlst.visual.mst_shared import (
    META_COLUMNS,
    _build_metadata_lookup,
    _detect_non_allele_columns,
    _extract_tsv_sample_labels,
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

#: Inputs at or above this size use the packed + numba path.
FAST_PATH_CELLS = 750_000
#: Inputs with at least this many samples also use the fast path (n^2 work).
FAST_PATH_SAMPLES = 2_500
#: Above this many MST nodes the per-edge mismatch locus lists are omitted
#: from the payload; the UI queries them on demand.
PAYLOAD_LOCI_NODES = 2_000
# Above the cutoff, keep locus lists for the longest edges so the CLI
# summary and the compare panel still have something useful to show.
PAYLOAD_LOCI_TOP_EDGES = 20

_NUMBA_BLOCK = 8


def _import_numba() -> Any:
    try:
        import numba  # noqa: PLC0415 - optional at import time
    except Exception:  # pragma: no cover - only when numba is unavailable
        return None
    return numba


_NUMBA = _import_numba()
_PRANGE: Any = _NUMBA.prange if _NUMBA is not None else range
_logger = logging.getLogger(__name__)
_NUMBA_WARNING_EMITTED = False


@dataclass(frozen=True)
class PackedTable:
    """Profiles packed into integer codes.

    ``codes[i, k]`` is the allele code of sample *i* at locus *k*; ``0``
    means the call is missing. ``tokens[k]`` maps codes back to the
    normalised token (index 0 is the empty missing token).
    """

    labels: list[str]
    loci: list[str]
    codes: np.ndarray
    metadata: list[dict[str, str]]
    profile_keys: list[str]
    tokens: list[tuple[str, ...]]
    metadata_fields: list[str]


def _register_token(
    tokens: list[str],
    by_raw: dict[str, int],
    by_normalised: dict[str, int],
    raw: str,
    *,
    multicopy_as_missing: bool = False,
) -> int:
    """Return the code for *raw*, adding it to the locus tables on first use.

    Call decorations are stripped before the lookup, so ``105`` and ``~105``
    share one code — otherwise identical profiles would not aggregate.
    """
    token = raw.strip()
    if is_missing(token):
        by_raw[raw] = 0
        return 0
    normalised = normalize_allele(token, multicopy_as_missing=multicopy_as_missing)
    # Decoration-only calls ("~", "?", ...) normalise to an empty token and
    # count as missing everywhere else in the pipeline; keep them code 0 so
    # aggregation and distances match the string-based path.
    if not normalised or is_missing(normalised):
        by_raw[raw] = 0
        return 0
    code = by_normalised.get(normalised)
    if code is None:
        code = len(tokens)
        if code > 65535:
            raise ValueError(
                "Too many distinct alleles at one locus for the packed "
                f"parser (>65535): {normalised!r}"
            )
        by_normalised[normalised] = code
        tokens.append(normalised)
    by_raw[raw] = code
    return code


def parse_packed_table(
    tsv_text: str,
    metadata_text: str | None,
    *,
    multicopy_as_missing: bool = False,
) -> PackedTable:
    """Parse profile TSV text into integer codes without keeping strings."""
    if not tsv_text.strip():
        raise ValueError("No TSV content provided")

    sample_labels = (
        _extract_tsv_sample_labels(tsv_text)
        if metadata_text and metadata_text.strip()
        else None
    )
    metadata_by_sample, extra_metadata_fields = _parse_metadata_text(
        metadata_text, sample_labels=sample_labels
    )
    metadata_lookup = _build_metadata_lookup(metadata_by_sample)
    cleaned_text = _strip_utf8_bom(tsv_text)
    delimiter = _sniff_delimiter(cleaned_text)
    reader = csv.reader(io.StringIO(cleaned_text), delimiter=delimiter)
    header = next(reader, None)
    if not header:
        raise ValueError("TSV must include a header")
    header[0] = _strip_utf8_bom(header[0])
    sample_key = _sample_key_for(header)
    sample_index = header.index(sample_key)
    locus_indexes = [
        index
        for index, name in enumerate(header)
        if name not in META_COLUMNS and index != sample_index
    ]
    metadata_fields = _metadata_fields_for(header, sample_key)
    metadata_fields.extend(
        field for field in extra_metadata_fields if field not in metadata_fields
    )

    # Auto-detect free-text columns hiding among the loci, using a bounded
    # sample so a 10k-row table is never materialised as dicts. Blank lines
    # are skipped like csv.DictReader does in the string path. A single locus
    # is never reclassified (same rule as _parse_rows).
    peek: list[list[str]] = []
    for cells in reader:
        if not cells or not any(cell.strip() for cell in cells):
            continue
        peek.append(cells)
        if len(peek) >= 20:
            break
    if len(locus_indexes) > 1:
        peek_dicts = [dict(zip(header, cells, strict=False)) for cells in peek]
        auto_meta = _detect_non_allele_columns(
            peek_dicts, [header[index] for index in locus_indexes]
        )
    else:
        auto_meta = set()
    if auto_meta:
        locus_indexes = [
            index for index in locus_indexes if header[index] not in auto_meta
        ]
        metadata_fields.extend(
            name for name in sorted(auto_meta) if name not in metadata_fields
        )
    if not locus_indexes:
        raise ValueError("No locus columns detected in TSV")

    meta_indexes = [
        (name, header.index(name))
        for name in metadata_fields
        if name in header and header.index(name) != sample_index
    ]

    locus_count = len(locus_indexes)
    tokens: list[list[str]] = [[""] for _ in range(locus_count)]
    mappings: list[dict[str, int]] = [{} for _ in range(locus_count)]
    normalised_maps: list[dict[str, int]] = [{} for _ in range(locus_count)]
    columns: list[array] = [array("H") for _ in range(locus_count)]

    labels: list[str] = []
    metadata: list[dict[str, str]] = []
    seen: set[str] = set()

    def consume(cells: list[str]) -> None:
        if not cells or not any(cell.strip() for cell in cells):
            return
        label = cells[sample_index].strip() if sample_index < len(cells) else ""
        if not label:
            return
        if label in seen:
            raise ValueError(f"Duplicate sample ID: {label!r}")
        seen.add(label)
        row_metadata = {
            name: cells[index].strip()
            for name, index in meta_indexes
            if index < len(cells) and cells[index].strip()
        }
        row_metadata = _merge_metadata(
            row_metadata,
            _lookup_sample_metadata(label, metadata_lookup),
        )
        labels.append(label)
        metadata.append(row_metadata)

        for locus in range(locus_count):
            index = locus_indexes[locus]
            raw = cells[index] if index < len(cells) else ""
            code = mappings[locus].get(raw)
            if code is None:
                code = _register_token(
                    tokens[locus],
                    mappings[locus],
                    normalised_maps[locus],
                    raw,
                    multicopy_as_missing=multicopy_as_missing,
                )
            columns[locus].append(code)

    for cells in peek:
        consume(cells)
    for cells in reader:
        consume(cells)

    if not labels:
        raise ValueError("No sample rows found")

    max_code = max(len(locus) - 1 for locus in tokens)
    dtype = np.uint8 if max_code <= 255 else np.uint16
    codes = np.empty((len(labels), locus_count), dtype=dtype)
    for locus in range(locus_count):
        codes[:, locus] = np.frombuffer(columns[locus], dtype=np.uint16).astype(
            dtype, copy=False
        )

    profile_keys = [
        hashlib.blake2b(codes[index].tobytes(), digest_size=16).hexdigest()
        for index in range(len(labels))
    ]

    return PackedTable(
        labels=labels,
        loci=[header[index] for index in locus_indexes],
        codes=codes,
        metadata=metadata,
        profile_keys=profile_keys,
        tokens=[tuple(locus) for locus in tokens],
        metadata_fields=metadata_fields,
    )


def _pairwise_distance_kernel_impl(
    codes: np.ndarray,
    out: np.ndarray,
    block: int,
) -> None:
    n, locus_count = codes.shape
    blocks = (n + block - 1) // block
    for block_index in _PRANGE(blocks):
        start = block_index * block
        stop = min(start + block, n)
        for left in range(start, stop):
            left_codes = codes[left]
            for right in range(left + 1, n):
                right_codes = codes[right]
                differences = 0
                comparable = 0
                for locus in range(locus_count):
                    a = left_codes[locus]
                    b = right_codes[locus]
                    if a and b:
                        comparable += 1
                        if a != b:
                            differences += 1
                if comparable > 0:
                    value = (differences + 0.01) * locus_count / (comparable + 0.01)
                else:
                    value = float(locus_count)
                out[left, right] = value
                out[right, left] = value


def _numba_kernel(numba: Any) -> Any:
    global _PRANGE
    _PRANGE = numba.prange
    return numba.njit(parallel=True, cache=True, boundscheck=False, nogil=True)(
        _pairwise_distance_kernel_impl
    )


def _packed_pairwise_distance_kernel_impl(
    codes: np.ndarray,
    out: np.ndarray,
    block: int,
) -> None:
    n, locus_count = codes.shape
    blocks = (n + block - 1) // block
    for block_index in _PRANGE(blocks):
        start = block_index * block
        stop = min(start + block, n)
        for left in range(start, stop):
            left_codes = codes[left]
            for right in range(left + 1, n):
                right_codes = codes[right]
                differences = 0
                comparable = 0
                for locus in range(locus_count):
                    a = left_codes[locus]
                    b = right_codes[locus]
                    if a and b:
                        comparable += 1
                        if a != b:
                            differences += 1
                if comparable > 0:
                    value = (differences + 0.01) * locus_count / (comparable + 0.01)
                else:
                    value = float(locus_count)
                rounded = np.int32(np.rint(value))
                trunc = np.int32(value)
                packed = np.int32((rounded << 1) | (rounded - trunc))
                out[left, right] = packed
                out[right, left] = packed


def _packed_numba_kernel(numba: Any) -> Any:
    """Fused float64 distance kernel packing ``(rint << 1) | (rint - trunc)``."""
    global _PRANGE
    _PRANGE = numba.prange
    return numba.njit(parallel=True, cache=True, boundscheck=False, nogil=True)(
        _packed_pairwise_distance_kernel_impl
    )


def _prim_mst_kernel_impl(
    cost: np.ndarray,
    weights: np.ndarray,
    has_weights: bool,
) -> np.ndarray:
    """Compiled Prim MST core matching exact lowest-index tie-breaking."""
    n = cost.shape[0]
    parent = np.full(n, -1, dtype=np.int32)
    if n <= 1:
        return parent
    in_tree = np.zeros(n, dtype=np.bool_)
    best = np.full(n, np.inf, dtype=np.float64)
    best[0] = 0.0
    for _ in range(n):
        min_val = np.inf
        node = -1
        for i in range(n):
            if not in_tree[i] and best[i] < min_val:
                min_val = best[i]
                node = i
        if node < 0:
            for i in range(n):
                if not in_tree[i]:
                    node = i
                    break
        if node < 0:
            break
        in_tree[node] = True
        best[node] = np.inf
        w_node = weights[node] if has_weights else 0.0
        for j in range(n):
            if not in_tree[j]:
                val = float(cost[node, j])
                if has_weights:
                    val += (w_node + weights[j]) * 0.5
                if val < best[j]:
                    best[j] = val
                    parent[j] = node
    return parent


def _prim_numba_kernel(numba: Any) -> Any:
    return numba.njit(cache=True, boundscheck=False, nogil=True)(_prim_mst_kernel_impl)


class _KernelState(StrEnum):
    UNINITIALIZED = "uninitialized"
    READY = "ready"
    COMPILE_FAILED = "compile_failed"


_KERNEL_LOCK = threading.Lock()
_KERNEL_STATES: dict[tuple[str, int | str], tuple[_KernelState, Any]] = {}


def _get_or_compile_prim_kernel(dtype_name: str) -> Any:
    """Thread-safe lookup/compile for the numba Prim MST kernel."""
    state_key: tuple[str, int | str] = ("prim", dtype_name)
    with _KERNEL_LOCK:
        entry = _KERNEL_STATES.get(state_key)
        if entry is not None:
            state, kernel = entry
            return kernel if state is _KernelState.READY else None
        try:
            kernel = _prim_numba_kernel(_NUMBA)
        except Exception:  # pragma: no cover - depends on the numba build
            _KERNEL_STATES[state_key] = (_KernelState.COMPILE_FAILED, None)
            _emit_numba_warning_locked()
            return None
        _KERNEL_STATES[state_key] = (_KernelState.READY, kernel)
        return kernel


def _emit_numba_warning_locked() -> None:
    global _NUMBA_WARNING_EMITTED
    if not _NUMBA_WARNING_EMITTED:
        _logger.warning(
            "numba distance kernel unavailable; using the slower numpy fallback",
            exc_info=True,
        )
        _NUMBA_WARNING_EMITTED = True


def _log_numba_fallback() -> None:
    with _KERNEL_LOCK:
        _emit_numba_warning_locked()


def _get_or_compile_kernel(itemsize: int, *, packed: bool = False) -> Any:
    """Thread-safe lookup/compile for the numba distance kernel."""
    state_key = ("packed_int32" if packed else "float32", itemsize)
    with _KERNEL_LOCK:
        entry = _KERNEL_STATES.get(state_key)
        if entry is not None:
            state, kernel = entry
            return kernel if state is _KernelState.READY else None
        try:
            kernel = _packed_numba_kernel(_NUMBA) if packed else _numba_kernel(_NUMBA)
        except Exception:  # pragma: no cover - depends on the numba build
            _KERNEL_STATES[state_key] = (_KernelState.COMPILE_FAILED, None)
            _emit_numba_warning_locked()
            return None
        _KERNEL_STATES[state_key] = (_KernelState.READY, kernel)
        return kernel


def _packed_distance_matrix(codes: np.ndarray) -> np.ndarray:
    """Exact float64-rounded and truncated distances packed into ``int32``.

    Each entry stores ``(rint(d) << 1) | (rint(d) - int(d))`` where ``d`` is
    computed in ``float64``. Because ``rint(d) - int(d)`` is always 0 or 1
    for non-negative distances, one 4-byte matrix preserves both exact
    ``float64`` truncation (for eBURST histograms) and exact ``float64``
    banker's rounding (for Prim costs) without doubling memory.
    """
    n = int(codes.shape[0])
    out = np.zeros((n, n), dtype=np.int32)
    if n <= 1:
        return out
    if _NUMBA is not None:
        key = int(codes.dtype.itemsize)
        kernel = _get_or_compile_kernel(key, packed=True)
        if kernel is not None:
            try:
                kernel(codes, out, _NUMBA_BLOCK)
                return out
            except Exception:  # pragma: no cover - depends on the numba build
                _log_numba_fallback()
                out.fill(0)

    locus_count = int(codes.shape[1])
    for row in range(n - 1):
        left_codes = codes[row]
        others = codes[row + 1 :]
        both = (left_codes[None, :] != 0) & (others != 0)
        differences = ((left_codes[None, :] != others) & both).sum(axis=1)
        comparable = both.sum(axis=1)
        values = np.where(
            comparable > 0,
            (differences + 0.01) * locus_count / (comparable + 0.01),
            float(locus_count),
        )
        rounded = np.rint(values).astype(np.int32)
        trunc = values.astype(np.int32)
        packed = (rounded << 1) | (rounded - trunc)
        out[row, row + 1 :] = packed
        out[row + 1 :, row] = packed
    return out


def _distance_matrix(codes: np.ndarray) -> np.ndarray:
    """Pairwise missing-aware Hamming-style distance matrix (float32)."""
    n = int(codes.shape[0])
    out = np.zeros((n, n), dtype=np.float32)
    if n <= 1:
        return out
    if _NUMBA is not None:
        key = int(codes.dtype.itemsize)
        kernel = _get_or_compile_kernel(key)
        if kernel is not None:
            try:
                kernel(codes, out, _NUMBA_BLOCK)
                return out
            except Exception:  # pragma: no cover - depends on the numba build
                _log_numba_fallback()
                out.fill(0.0)

    # Fallback without numba: row-by-row numpy. Much slower but correct.
    locus_count = int(codes.shape[1])
    for row in range(n - 1):
        left_codes = codes[row]
        others = codes[row + 1 :]
        both = (left_codes[None, :] != 0) & (others != 0)
        differences = ((left_codes[None, :] != others) & both).sum(axis=1)
        comparable = both.sum(axis=1)
        values = np.where(
            comparable > 0,
            (differences + 0.01) * locus_count / (comparable + 0.01),
            float(locus_count),
        )
        out[row, row + 1 :] = values
        out[row + 1 :, row] = values
    return out


def _eburst_weights(
    dist: np.ndarray,
    group_sizes: list[int],
    max_bins: int = 32,
    *,
    packed: bool = False,
) -> np.ndarray:
    """eBURST-style ranks from capped distance histograms (``float64``).

    Mirrors ``mst_grapetree._eburst_weights``: distance ``d`` feeds bin
    ``d + 1`` (bin 0 is the group size), distances are truncated like
    ``int()``, the diagonal is excluded, and distances above the cap fold
    into the last bin instead of being dropped. Histograms are built one row
    at a time so a 15k-node matrix never needs a second int32 copy.

    When *packed* is True, *dist* is an ``int32`` matrix from
    :func:`_packed_distance_matrix` storing ``(rint << 1) | (rint - trunc)``.
    """
    n = int(dist.shape[0])
    if n <= 1:
        return np.zeros(n, dtype=np.float64)
    max_distance = int(int(dist.max()) >> 1) if packed else int(float(dist.max()))
    bins = int(min(max_bins, max_distance))
    counts = np.zeros((bins + 2, n), dtype=np.int32)
    for index in range(n):
        if packed:
            row = dist[index]
            values = (row >> 1) - (row & 1)
        else:
            values = dist[index].astype(np.int32)
        np.minimum(values, bins, out=values)
        # The matrix diagonal is 0; send it past the cap so it is ignored.
        values[index] = bins + 1
        histogram = np.bincount(values + 1, minlength=bins + 3)
        counts[1 : bins + 2, index] = histogram[1 : bins + 2]
    counts[0] = np.asarray(group_sizes, dtype=np.int32)
    keys = [-counts[0]]
    keys.extend(-counts[bin_index] for bin_index in range(bins + 1, 0, -1))
    order = np.lexsort(tuple(keys))
    weights = np.empty(n, dtype=np.float64)
    weights[order] = np.arange(n, dtype=np.float64) / float(n)
    return weights


def _prim_mst(
    cost: np.ndarray,
    weights: np.ndarray | None = None,
) -> np.ndarray:
    """Prim's MST over a dense cost matrix; returns the parent of each node.

    When *weights* (1D ``float64`` eBURST ranks) is provided, per-row costs
    are evaluated in ``float64`` as
    ``cost[node].astype(np.float64) + (weights[node] + weights) * 0.5`` so
    dense 4-byte matrices keep eBURST tie-breaking exact at large distances.
    """
    n = int(cost.shape[0])
    if n <= 1:
        return np.full(n, -1, dtype=np.int32)
    if _NUMBA is not None:
        kernel = _get_or_compile_prim_kernel(str(cost.dtype))
        if kernel is not None:
            try:
                has_weights = weights is not None
                weights_arr = (
                    np.ascontiguousarray(weights, dtype=np.float64)
                    if weights is not None
                    else np.empty(0, dtype=np.float64)
                )
                return np.asarray(
                    kernel(cost, weights_arr, has_weights), dtype=np.int32
                )
            except Exception:  # pragma: no cover - depends on the numba build
                _log_numba_fallback()

    parent = np.full(n, -1, dtype=np.int32)
    in_tree = np.zeros(n, dtype=bool)
    best = np.full(n, np.inf, dtype=np.float64)
    best[0] = 0.0
    for _ in range(n):
        node = int(np.argmin(best))
        in_tree[node] = True
        best[node] = np.inf
        if weights is not None:
            row = cost[node].astype(np.float64) + (weights[node] + weights) * 0.5
        else:
            row = cost[node].astype(np.float64, copy=False)
        better = (~in_tree) & (row < best)
        best[better] = row[better]
        parent[better] = node
    return parent


def _group_profiles(table: PackedTable) -> dict[str, list[int]]:
    groups: dict[str, list[int]] = {}
    for index, key in enumerate(table.profile_keys):
        groups.setdefault(key, []).append(index)
    return groups


def _merge_group_metadata(
    members: list[dict[str, str]],
) -> tuple[dict[str, str], dict[str, dict[str, int]]]:
    merged = dict(members[0])
    extras: dict[str, list[str]] = {}
    for metadata in members:
        for key, value in metadata.items():
            if not value:
                continue
            values = extras.setdefault(key, [])
            if value not in values:
                values.append(value)
    for key, values in extras.items():
        merged[key] = " | ".join(values)
    breakdown: dict[str, dict[str, int]] = {}
    for metadata in members:
        for key, value in metadata.items():
            if not value:
                continue
            counts = breakdown.setdefault(key, {})
            counts[value] = counts.get(value, 0) + 1
    return merged, breakdown


def _payload_node(
    *,
    label: str,
    metadata: dict[str, str],
    breakdown: dict[str, dict[str, int]],
    profile_key: str,
    members: list[str],
) -> dict[str, object]:
    return {
        "id": 0,
        "label": label,
        "meta": metadata,
        "meta_breakdown": breakdown,
        "profile_key": profile_key,
        "member_count": len(members),
        "members": members,
    }


def _edge_payload(
    table: PackedTable,
    source: int,
    target: int,
    source_label: str,
    target_label: str,
    *,
    include_missing: bool,
    with_loci: bool,
) -> dict[str, object]:
    codes = table.codes
    source_codes = codes[source]
    target_codes = codes[target]
    source_missing = source_codes == 0
    target_missing = target_codes == 0
    both_present = ~source_missing & ~target_missing
    differing = both_present & (source_codes != target_codes)
    one_missing = source_missing ^ target_missing
    weight = int(differing.sum())
    if include_missing:
        weight += int(one_missing.sum())

    asymmetric = (~target_missing & (source_missing | differing)) | (
        include_missing & ~source_missing & target_missing
    )
    asymmetric_weight = int(asymmetric.sum())

    mismatch_loci: list[str] = []
    asymmetric_loci: list[str] = []
    if with_loci:
        # The payload carries locus *names* in locus order, matching
        # _profile_difference; allele tokens are not useful to the UI.
        symmetric = differing | one_missing if include_missing else differing
        for locus in np.flatnonzero(symmetric):
            mismatch_loci.append(table.loci[int(locus)])
        for locus in np.flatnonzero(asymmetric):
            asymmetric_loci.append(table.loci[int(locus)])

    return {
        "source": source,
        "target": target,
        "weight": weight,
        "asymmetric_weight": asymmetric_weight,
        "source_label": source_label,
        "target_label": target_label,
        "mismatch_count": weight,
        "mismatch_loci": mismatch_loci,
        "asymmetric_mismatch_loci": asymmetric_loci,
    }


def build_fast_mst(
    tsv_text: str,
    *,
    metadata_text: str | None = None,
    include_missing: bool = False,
    multicopy_as_missing: bool = False,
    aggregate_profiles: bool = True,
    max_nodes: int | None = None,
    method: str = "grapetree_classic",
) -> tuple[list[dict[str, object]], list[dict[str, object]], list[str]]:
    """Build the MST for a large profile table using the packed path."""
    if method not in ("grapetree_classic", "grapetree_v2", "edmonds"):
        raise ValueError(f"Unsupported fast MST method: {method!r}")

    table = parse_packed_table(
        tsv_text,
        metadata_text,
        multicopy_as_missing=multicopy_as_missing,
    )
    groups = _group_profiles(table)
    group_keys = list(groups.keys())
    group_members = [groups[key] for key in group_keys]
    representative_indexes = [members[0] for members in group_members]
    codes = table.codes[representative_indexes]

    node_count = len(group_members) if aggregate_profiles else len(table.labels)
    if max_nodes is not None and node_count > max_nodes:
        raise ValueError(
            f"too many nodes for MST method {method!r}: "
            f"{node_count} > {max_nodes}; use a cheaper method or fewer samples"
        )

    with_loci = len(group_members) <= PAYLOAD_LOCI_NODES

    nodes: list[dict[str, object]] = []
    if aggregate_profiles:
        records: list[tuple[str, str, int, dict[str, object]]] = []
        for group_index, members in enumerate(group_members):
            labels = [table.labels[index] for index in members]
            label = (
                labels[0] if len(labels) == 1 else f"{labels[0]} (+{len(labels) - 1})"
            )
            merged, breakdown = _merge_group_metadata(
                [table.metadata[index] for index in members]
            )
            if len(labels) > 1:
                merged.setdefault("duplicates", str(len(labels)))
            node = _payload_node(
                label=label,
                metadata=merged,
                breakdown=breakdown,
                profile_key=group_keys[group_index],
                members=labels,
            )
            records.append((label.lower(), group_keys[group_index], group_index, node))
        records.sort(key=lambda item: (item[0], item[1]))
        nodes = [record[3] for record in records]
        payload_index = {record[2]: position for position, record in enumerate(records)}
    else:
        payload_index = {}
        for group_index, members in enumerate(group_members):
            representative_id = len(nodes)
            payload_index[group_index] = representative_id
            first = members[0]
            nodes.append(
                _payload_node(
                    label=table.labels[first],
                    metadata=table.metadata[first],
                    breakdown={
                        key: {value: 1}
                        for key, value in table.metadata[first].items()
                        if value
                    },
                    profile_key=group_keys[group_index],
                    members=[table.labels[first]],
                )
            )
            for duplicate in members[1:]:
                nodes.append(
                    _payload_node(
                        label=table.labels[duplicate],
                        metadata=table.metadata[duplicate],
                        breakdown={
                            key: {value: 1}
                            for key, value in table.metadata[duplicate].items()
                            if value
                        },
                        profile_key=group_keys[group_index],
                        members=[table.labels[duplicate]],
                    )
                )

    for index, node in enumerate(nodes):
        node["id"] = index

    # Each spec is (source_group_index, target_group_index, sort_cost).
    edge_specs: list[tuple[int, int, float]] = []
    if len(group_members) > 1:
        if method == "grapetree_classic":
            packed_dist = _packed_distance_matrix(codes)
            weights = _eburst_weights(
                packed_dist,
                [len(members) for members in group_members],
                packed=True,
            )
            np.right_shift(packed_dist, 1, out=packed_dist)
            parents = _prim_mst(packed_dist, weights=weights)
            for child in range(1, len(group_members)):
                parent = int(parents[child])
                if parent < 0:
                    continue
                edge_cost = (
                    float(packed_dist[parent, child])
                    + (float(weights[parent]) + float(weights[child])) / 2.0
                )
                edge_specs.append((parent, child, edge_cost))
        elif method == "grapetree_v2":
            v2_codes = encode_v2_packed_codes(codes, table.tokens)
            edge_specs = solve_grapetree_v2_from_codes(
                v2_codes,
                [len(members) for members in group_members],
                include_missing=include_missing,
            )
        else:
            rep_labels = (
                [
                    str(nodes[payload_index[group_index]]["label"])
                    for group_index in range(len(group_members))
                ]
                if aggregate_profiles
                else [table.labels[members[0]] for members in group_members]
            )
            ed_specs = solve_edmonds_from_codes(
                codes.astype(np.int32, copy=False),
                rep_labels,
                include_missing=include_missing,
            )
            edge_specs = [(src, tgt, float(comb)) for src, tgt, comb in ed_specs]

    top_edge_indices = (
        set()
        if with_loci
        else {
            idx
            for idx, _spec in sorted(
                enumerate(edge_specs), key=lambda item: -item[1][2]
            )[:PAYLOAD_LOCI_TOP_EDGES]
        }
    )
    rep_edges_with_cost: list[tuple[float, dict[str, object]]] = []
    for idx, (src_group, tgt_group, sort_cost) in enumerate(edge_specs):
        source_id = payload_index[src_group]
        target_id = payload_index[tgt_group]
        edge = _edge_payload(
            table,
            representative_indexes[src_group],
            representative_indexes[tgt_group],
            str(nodes[source_id]["label"]),
            str(nodes[target_id]["label"]),
            include_missing=include_missing,
            with_loci=with_loci or idx in top_edge_indices,
        )
        edge["source"] = source_id
        edge["target"] = target_id
        rep_edges_with_cost.append((sort_cost, edge))

    if method in ("grapetree_v2", "edmonds"):
        rep_edges_with_cost.sort(
            key=lambda item: (
                item[0],
                int(item[1]["asymmetric_weight"]),  # type: ignore[arg-type] - int payload field
                str(item[1]["source_label"]).lower(),
                str(item[1]["target_label"]).lower(),
                int(item[1]["source"]),  # type: ignore[arg-type] - int payload field
                int(item[1]["target"]),  # type: ignore[arg-type] - int payload field
            )
        )
    edges = [edge for _cost, edge in rep_edges_with_cost]

    if not aggregate_profiles:
        for group_index, members in enumerate(group_members):
            representative_id = payload_index[group_index]
            for offset, duplicate in enumerate(members[1:], start=1):
                duplicate_id = representative_id + offset
                edges.append(
                    {
                        "source": representative_id,
                        "target": duplicate_id,
                        "weight": 0,
                        "asymmetric_weight": 0,
                        "source_label": table.labels[members[0]],
                        "target_label": table.labels[duplicate],
                        "mismatch_count": 0,
                        "mismatch_loci": [],
                        "asymmetric_mismatch_loci": [],
                    }
                )

    if len(nodes) > 1 and len(edges) != len(nodes) - 1:
        raise ValueError("MST must contain exactly n-1 edges")
    return nodes, edges, table.metadata_fields
