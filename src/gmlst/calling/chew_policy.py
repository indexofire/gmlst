"""chewBBACA-compatible classification of locus calls.

Converts per-locus :class:`~gmlst.calling.allele.LocusCall` results into
chewBBACA-style category codes so cgMLST output matches the familiar
schema-genome caller vocabulary:

* ``NIPHEM`` / ``NIPH`` — multiple exact / non-exact hits for the locus
* ``LNF`` — locus not found
* ``LOTSC`` — allele landed on a contig shorter than the allele itself
* ``PLOT5`` / ``PLOT3`` — allele truncated at a contig tip
* ``ASM`` / ``ALM`` — allele much smaller / larger than the locus mode size
* ``<allele_id>`` — exact match; ``INF-<allele_id>`` / ``INF`` — inferred

An optional CDS gate checks that the called allele is among the
pyrodigal-predicted CDSs; failing calls fall back to structural checks
(contig position, size, sequence containment) before being demoted to
``LNF``.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import tempfile
import threading
from collections import Counter, OrderedDict
from collections.abc import Mapping
from pathlib import Path

from gmlst.calling.allele import LocusCall
from gmlst.calling.chew_codes import ChewCategory, format_inferred_allele
from gmlst.fasta_io import iter_fasta_records, iter_fasta_sequences
from gmlst.scheme_load_cache import memoized, register_memo

# Per-locus length statistics (min, mode, max) are tiny (~150 KB even for
# 3,000-locus cgMLST) and expensive to rebuild per sample. Full allele
# sequences/hashes are NEVER preloaded into RAM; only called alleles are
# fetched on demand and bounded in an LRU cache.
_ChewMetadataKey = tuple[tuple[str, str, int, int], ...]
_ChewStatsMap = dict[str, tuple[int, int, int]]
_CHEW_METADATA_CACHE: OrderedDict[_ChewMetadataKey, _ChewStatsMap] = OrderedDict()
register_memo("chew_metadata", _CHEW_METADATA_CACHE)

_AlleleSeqKey = tuple[str, int, int, str]
_CHEW_ALLELE_SEQ_CACHE: OrderedDict[_AlleleSeqKey, str | None] = OrderedDict()
_CHEW_ALLELE_SEQ_MAX = 8192
_CHEW_LOCK = threading.Lock()
register_memo("chew_allele_seq", _CHEW_ALLELE_SEQ_CACHE)


def classify_chew_style_calls(
    *,
    locus_calls: dict[str, LocusCall],
    allele_files: dict[str, Path],
    size_threshold: float = 0.2,
    cds_dna_hashes: set[str] | None = None,
    cds_sequences: list[str] | None = None,
    enforce_cds_gate: bool = True,
) -> dict[str, str]:
    """Classify every locus call into a chewBBACA-style category code.

    Classification precedence per locus: multiple hits → ``NIPHEM``
    (exact best hit) or ``NIPH``; missing → ``LNF``. Exact calls with an
    allele id return the allele id. Contig-position defects yield
    ``LOTSC`` / ``PLOT5`` / ``PLOT3``; size outliers yield ``ASM`` /
    ``ALM``; closest/novel calls yield ``INF-<allele_id>`` (or ``INF``).
    When the CDS gate is enforced and the called allele is absent from
    the predicted CDS set, only structural defects or the sequence
    containment fallback can still yield ``INF-*`` — otherwise the locus
    is demoted to ``LNF``.

    Parameters
    ----------
    locus_calls:
        Per-locus calls produced by the calling pipeline.
    allele_files:
        ``{locus: allele FASTA}`` used for length statistics, hashes,
        and sequences.
    size_threshold:
        Relative deviation from the locus mode allele length that
        triggers ``ASM`` / ``ALM`` (default 0.2 = 20%).
    cds_dna_hashes:
        SHA-256 hashes of predicted CDS DNA sequences (gate evidence).
    cds_sequences:
        Raw predicted CDS sequences for the containment fallback.
    enforce_cds_gate:
        Whether calls failing the CDS gate are demoted.

    Returns
    -------
    dict[str, str]
        ``{locus: classification}`` for every input locus call.
    """
    stats, allele_hashes, allele_sequences = _load_chew_metadata(allele_files)
    classified: dict[str, str] = {}
    for locus, call in locus_calls.items():
        classified[locus] = _classify_locus(
            locus=locus,
            call=call,
            stats=stats,
            size_threshold=size_threshold,
            allele_hashes=allele_hashes,
            cds_dna_hashes=cds_dna_hashes,
            allele_sequences=allele_sequences,
            cds_sequences=cds_sequences,
            enforce_cds_gate=enforce_cds_gate,
        )
    return classified


def _classify_locus(
    *,
    locus: str,
    call: LocusCall,
    stats: dict[str, tuple[int, int, int]],
    size_threshold: float,
    allele_hashes: Mapping[tuple[str, str], str],
    cds_dna_hashes: set[str] | None,
    allele_sequences: Mapping[tuple[str, str], str],
    cds_sequences: list[str] | None,
    enforce_cds_gate: bool,
) -> str:
    if call.multiple_hits:
        return ChewCategory.NIPHEM if call.call_type == "exact" else ChewCategory.NIPH
    if call.call_type == "missing":
        return ChewCategory.LNF

    if (
        enforce_cds_gate
        and cds_dna_hashes is not None
        and not _passes_cds_gate(
            locus=locus,
            call=call,
            allele_hashes=allele_hashes,
            cds_dna_hashes=cds_dna_hashes,
        )
    ):
        pos_class = _contig_position_classification(call)
        if pos_class is not None:
            return pos_class

        size_class = _size_classification(
            call=call,
            locus=locus,
            stats=stats,
            size_threshold=size_threshold,
        )
        if size_class is not None:
            return size_class

        if _passes_cds_sequence_fallback(
            locus=locus,
            call=call,
            allele_sequences=allele_sequences,
            cds_sequences=cds_sequences,
        ):
            return format_inferred_allele(call.allele_id)

        return ChewCategory.LNF

    if call.call_type == "exact" and call.allele_id:
        return call.allele_id

    pos_class = _contig_position_classification(call)
    if pos_class is not None:
        return pos_class

    size_class = _size_classification(
        call=call,
        locus=locus,
        stats=stats,
        size_threshold=size_threshold,
    )
    if size_class is not None:
        return size_class

    if call.call_type in {"closest", "novel"}:
        return format_inferred_allele(call.allele_id)
    if call.call_type == "partial":
        return ChewCategory.LNF
    if call.allele_id:
        return call.allele_id
    return ChewCategory.LNF


def _contig_position_classification(call: LocusCall) -> str | None:
    match = call.best_match
    if match is None:
        return None

    contig_len = match.query_contig_length
    contig_start = match.query_start
    contig_end = match.query_end
    allele_len = match.allele_length
    allele_start = match.allele_start
    allele_end = match.allele_end

    if (
        contig_len is None
        or contig_start is None
        or contig_end is None
        or allele_len is None
        or allele_start is None
        or allele_end is None
    ):
        return None

    if contig_len < allele_len:
        return "LOTSC"

    contig_left_rest = contig_start
    contig_right_rest = contig_len - contig_end
    allele_left_rest = allele_start
    allele_right_rest = allele_len - allele_end

    strand = match.strand
    if strand == "+":
        if contig_left_rest < allele_left_rest:
            return "PLOT5"
        if contig_right_rest < allele_right_rest:
            return "PLOT3"
    else:
        if contig_right_rest < allele_left_rest:
            return "PLOT5"
        if contig_left_rest < allele_right_rest:
            return "PLOT3"
    return None


def _size_classification(
    *,
    call: LocusCall,
    locus: str,
    stats: dict[str, tuple[int, int, int]],
    size_threshold: float,
) -> str | None:
    if locus not in stats:
        return None

    seq_len: int | None = None
    match = call.best_match
    if match is not None and isinstance(match.allele_length, int):
        seq_len = match.allele_length
    elif call.novel_sequence:
        seq_len = len(call.novel_sequence)
    if seq_len is None:
        return None

    mode_len = stats[locus][1]
    low = mode_len - int(mode_len * size_threshold)
    high = mode_len + int(mode_len * size_threshold)
    if seq_len < low:
        return "ASM"
    if seq_len > high:
        return "ALM"
    return None


def _lookup_allele_sequence(
    allele_files: dict[str, Path],
    locus: str,
    allele_id: str,
) -> str | None:
    """Fetch one ``(locus, allele_id)`` sequence on demand with bounded LRU cache."""
    path = allele_files.get(locus)
    if path is None:
        return None
    try:
        st = path.stat()
    except OSError:
        return None
    cache_key: _AlleleSeqKey = (str(path), st.st_size, st.st_mtime_ns, allele_id)
    with _CHEW_LOCK:
        if cache_key in _CHEW_ALLELE_SEQ_CACHE:
            _CHEW_ALLELE_SEQ_CACHE.move_to_end(cache_key)
            return _CHEW_ALLELE_SEQ_CACHE[cache_key]

    found: str | None = None
    for header, sequence in iter_fasta_records(path):
        if _resolve_allele_id(locus, header) == allele_id:
            found = sequence.upper()
            break

    with _CHEW_LOCK:
        _CHEW_ALLELE_SEQ_CACHE[cache_key] = found
        _CHEW_ALLELE_SEQ_CACHE.move_to_end(cache_key)
        while len(_CHEW_ALLELE_SEQ_CACHE) > _CHEW_ALLELE_SEQ_MAX:
            _CHEW_ALLELE_SEQ_CACHE.popitem(last=False)
    return found


class _LazyAlleleSequenceMap(Mapping[tuple[str, str], str]):
    """On-demand ``{(locus, allele_id): sequence}`` lookup avoiding full-DB RAM."""

    def __init__(self, allele_files: dict[str, Path]) -> None:
        self._allele_files = allele_files

    def get(
        self,
        key: tuple[str, str],
        default: str | None = None,
    ) -> str | None:
        locus, allele_id = key
        seq = _lookup_allele_sequence(self._allele_files, locus, allele_id)
        return default if seq is None else seq

    def __getitem__(self, key: tuple[str, str]) -> str:
        val = self.get(key)
        if val is None:
            raise KeyError(key)
        return val

    def __iter__(self):
        return iter(())

    def __len__(self) -> int:
        return 0


class _LazyAlleleHashMap(Mapping[tuple[str, str], str]):
    """On-demand ``{(locus, allele_id): sha256_hex}`` lookup avoiding full-DB RAM."""

    def __init__(self, allele_files: dict[str, Path]) -> None:
        self._allele_files = allele_files

    def get(
        self,
        key: tuple[str, str],
        default: str | None = None,
    ) -> str | None:
        locus, allele_id = key
        seq = _lookup_allele_sequence(self._allele_files, locus, allele_id)
        if seq is None:
            return default
        return hashlib.sha256(seq.encode("ascii")).hexdigest()

    def __getitem__(self, key: tuple[str, str]) -> str:
        val = self.get(key)
        if val is None:
            raise KeyError(key)
        return val

    def __iter__(self):
        return iter(())

    def __len__(self) -> int:
        return 0


def _stats_fingerprint(key: _ChewMetadataKey) -> str:
    h = hashlib.blake2b(digest_size=16)
    for locus, path_str, size, mtime_ns in key:
        h.update(f"{locus}\0{Path(path_str).name}\0{size}\0{mtime_ns}\n".encode())
    return h.hexdigest()


def _stats_cache_path(allele_files: dict[str, Path]) -> Path | None:
    if len(allele_files) < 50:
        return None
    sample_path = next(iter(allele_files.values()), None)
    if sample_path is None:
        return None
    return sample_path.parent / "pre_computed" / "chew_length_stats.json"


def _load_persisted_stats(
    cache_path: Path,
    fingerprint: str,
) -> _ChewStatsMap | None:
    if not cache_path.is_file():
        return None
    try:
        payload = json.loads(cache_path.read_text(encoding="utf-8"))
        if payload.get("fingerprint") != fingerprint:
            return None
        raw = payload.get("stats")
        if not isinstance(raw, dict):
            return None
        return {
            str(loc): (int(vals[0]), int(vals[1]), int(vals[2]))
            for loc, vals in raw.items()
        }
    except (OSError, ValueError, KeyError, TypeError, IndexError):
        return None


def _save_persisted_stats(
    cache_path: Path,
    fingerprint: str,
    stats: _ChewStatsMap,
) -> None:
    try:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        fd, tmp_name = tempfile.mkstemp(
            prefix=".chew_length_stats_",
            suffix=".json",
            dir=cache_path.parent,
        )
        tmp_path = Path(tmp_name)
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                json.dump({"fingerprint": fingerprint, "stats": stats}, fh)
            os.replace(tmp_path, cache_path)
        except BaseException:
            tmp_path.unlink(missing_ok=True)
            raise
    except OSError:
        # Read-only scheme directory: keep stats in memory only.
        with contextlib.suppress(OSError):
            pass


def _load_chew_metadata(
    allele_files: dict[str, Path],
) -> tuple[
    dict[str, tuple[int, int, int]],
    Mapping[tuple[str, str], str],
    Mapping[tuple[str, str], str],
]:
    """Load per-locus length stats (memoized + persisted) and lazy allele maps."""
    key = tuple(
        sorted(
            (
                locus,
                str(path),
                path.stat().st_size,
                path.stat().st_mtime_ns,
            )
            for locus, path in allele_files.items()
        )
    )

    def _build() -> _ChewStatsMap:
        cache_path = _stats_cache_path(allele_files)
        fp = _stats_fingerprint(key) if cache_path is not None else ""
        if cache_path is not None:
            loaded = _load_persisted_stats(cache_path, fp)
            if loaded is not None:
                return loaded

        stats: _ChewStatsMap = {}
        for locus, allele_file in allele_files.items():
            lengths = [len(seq) for _, seq in iter_fasta_records(allele_file)]
            if lengths:
                stats[locus] = (min(lengths), _mode(lengths), max(lengths))

        if cache_path is not None:
            _save_persisted_stats(cache_path, fp, stats)
        return stats

    stats = memoized(_CHEW_METADATA_CACHE, key, _build)
    return stats, _LazyAlleleHashMap(allele_files), _LazyAlleleSequenceMap(allele_files)


def _load_locus_length_stats(
    allele_files: dict[str, Path],
) -> dict[str, tuple[int, int, int]]:
    stats: dict[str, tuple[int, int, int]] = {}
    for locus, allele_file in allele_files.items():
        lengths = _read_fasta_lengths(allele_file)
        if not lengths:
            continue
        stats[locus] = (min(lengths), _mode(lengths), max(lengths))
    return stats


def _resolve_allele_id(locus: str, header: str) -> str:
    """Strip the locus prefix from a FASTA header if present."""
    if "_" in header:
        maybe_locus, maybe_id = header.rsplit("_", 1)
        if maybe_locus == locus:
            return maybe_id
    return header


def _load_allele_data(
    allele_files: dict[str, Path],
    *,
    as_hash: bool = False,
) -> dict[tuple[str, str], str]:
    """Load allele sequences or hashes from FASTA files."""
    result: dict[tuple[str, str], str] = {}
    for locus, allele_file in allele_files.items():
        for header, sequence in iter_fasta_records(allele_file):
            allele_id = _resolve_allele_id(locus, header)
            if as_hash:
                result[(locus, allele_id)] = hashlib.sha256(
                    sequence.upper().encode("ascii")
                ).hexdigest()
            else:
                result[(locus, allele_id)] = sequence.upper()
    return result


def _passes_cds_gate(
    *,
    locus: str,
    call: LocusCall,
    allele_hashes: Mapping[tuple[str, str], str],
    cds_dna_hashes: set[str],
) -> bool:
    if call.allele_id is None:
        return False
    # Fast path: exact matches from clustered Stage 0/1 already carry sequence
    match = call.best_match
    if call.call_type == "exact" and match is not None and match.sequence:
        seq_hash = hashlib.sha256(match.sequence.upper().encode("ascii")).hexdigest()
        return seq_hash in cds_dna_hashes
    allele_hash = allele_hashes.get((locus, call.allele_id))
    if allele_hash is None:
        return False
    return allele_hash in cds_dna_hashes


def _passes_cds_sequence_fallback(
    *,
    locus: str,
    call: LocusCall,
    allele_sequences: Mapping[tuple[str, str], str],
    cds_sequences: list[str] | None,
) -> bool:
    if cds_sequences is None or call.allele_id is None:
        return False
    match = call.best_match
    if call.call_type == "exact" and match is not None and match.sequence:
        allele_seq = match.sequence.upper()
    else:
        allele_seq = allele_sequences.get((locus, call.allele_id))
    if not allele_seq:
        return False
    for cds_seq in cds_sequences:
        if allele_seq in cds_seq or cds_seq in allele_seq:
            return True
    return False


def _read_fasta_lengths(path: Path) -> list[int]:
    return [len(sequence) for sequence in iter_fasta_sequences(path)]


def _mode(values: list[int]) -> int:
    counts = Counter(values)
    best = max(counts.items(), key=lambda item: (item[1], -item[0]))
    return best[0]
