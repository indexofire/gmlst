"""Exact-hash allele pre-resolution for cgMLST.

Builds a scheme-level index mapping the SHA-256 digest of every known
allele sequence to its ``(locus, allele_id)`` pairs, then matches the
digests of a sample's predicted CDS sequences against it for zero-cost
exact calls. Both scheme indexes and per-sample CDS predictions are
cached on disk and invalidated by content fingerprints.
"""

from __future__ import annotations

import hashlib
import json
import logging
from collections import OrderedDict
from collections.abc import Callable
from pathlib import Path

from gmlst.database.atomic import atomic_write_text
from gmlst.metadata_io import read_json_metadata
from gmlst.scheme_load_cache import _MEMO_LOCK, memo_store, register_memo

ExactHashIndex = dict[str, list[tuple[str, str]]]
_IndexMemoKey = tuple[str, int, int, str]

# Shared per-process: results are immutable after build and never mutated.
# Guarded by scheme_load_cache._MEMO_LOCK so reads synchronize with
# memo_store() and clear_scheme_load_memos().
_INDEX_LOAD_MEMO: OrderedDict[_IndexMemoKey, ExactHashIndex] = OrderedDict()
register_memo("exact_hash_index", _INDEX_LOAD_MEMO)


def load_or_build_exact_hash_indexes_impl(
    *,
    allele_files: dict[str, Path],
    allele_sequences: dict[str, dict[str, str]],
    scheme_precomputed_dir_fn: Callable[[dict[str, Path]], Path],
    allele_files_fingerprint_fn: Callable[[dict[str, Path]], str],
    build_allele_hash_index_fn: Callable[[dict[str, dict[str, str]]], ExactHashIndex],
    logger: logging.Logger,
    persist: bool = True,
    max_per_locus: int = 0,
) -> ExactHashIndex:
    """Return the scheme DNA-hash index, rebuilding and persisting if stale.

    Loads the cached index from the scheme's ``pre_computed`` directory when
    its recorded fingerprint matches the current allele files; otherwise
    rebuilds the index from *allele_sequences*, writes ``dna_hash_index.json``
    and ``exact_hash_meta.json`` atomically, and records the new fingerprint.
    When *persist* is ``False``, *max_per_locus* is positive, or *allele_files*
    is empty, the index is built strictly in memory so capped subsets cannot
    poison the on-disk full-scheme cache. Corrupt caches are logged and rebuilt,
    and read-only cache directories (``OSError``) degrade to an in-memory index.
    Successful loads are memoized per process keyed by index-file identity
    plus the allele fingerprint; rebuilds refresh that identity.
    """
    if not allele_files or not persist or max_per_locus > 0:
        return build_allele_hash_index_fn(allele_sequences)

    try:
        precomputed_dir = scheme_precomputed_dir_fn(allele_files)
    except OSError as exc:
        logger.warning(
            "Cannot access precomputed exact-hash directory; "
            "continuing with in-memory index: %s",
            exc,
        )
        return build_allele_hash_index_fn(allele_sequences)

    meta_file = precomputed_dir / "exact_hash_meta.json"
    dna_file = precomputed_dir / "dna_hash_index.json"
    current_fingerprint = allele_files_fingerprint_fn(allele_files)

    def memo_key() -> _IndexMemoKey | None:
        try:
            stat = dna_file.stat()
        except OSError:
            return None
        return (str(dna_file), stat.st_mtime_ns, stat.st_size, current_fingerprint)

    def load_cached() -> ExactHashIndex | None:
        if not (meta_file.exists() and dna_file.exists()):
            return None
        try:
            cached_meta = read_json_metadata(meta_file, default={})
            if (
                not isinstance(cached_meta, dict)
                or cached_meta.get("fingerprint") != current_fingerprint
            ):
                return None
            raw_index = json.loads(dna_file.read_text())
            if not isinstance(raw_index, dict):
                raise ValueError("exact-hash index payload is not a JSON object")
            dna_index = {
                str(digest): [(str(locus), str(allele_id)) for locus, allele_id in hits]
                for digest, hits in raw_index.items()
            }
        except (
            OSError,
            json.JSONDecodeError,
            KeyError,
            ValueError,
            TypeError,
            AttributeError,
        ):
            logger.warning(
                "Failed to load precomputed index from %s, rebuilding",
                precomputed_dir,
                exc_info=True,
            )
            return None
        logger.info("Loaded precomputed exact-hash index from %s", precomputed_dir)
        return dna_index

    key = memo_key()
    if key is not None:
        with _MEMO_LOCK:
            cached_index = _INDEX_LOAD_MEMO.get(key)
            if cached_index is not None:
                _INDEX_LOAD_MEMO.move_to_end(key)
                return cached_index

    dna_index = load_cached()
    if dna_index is None:
        dna_index = build_allele_hash_index_fn(allele_sequences)
        try:
            atomic_write_text(dna_file, json.dumps(dna_index))
            atomic_write_text(
                meta_file, json.dumps({"fingerprint": current_fingerprint})
            )
        except OSError as exc:
            logger.warning(
                "Failed to persist precomputed exact-hash index to %s; "
                "continuing with in-memory index: %s",
                precomputed_dir,
                exc,
            )
            key = None
        else:
            logger.info("Wrote precomputed exact-hash index to %s", precomputed_dir)
            key = memo_key()
    if key is not None:
        memo_store(_INDEX_LOAD_MEMO, key, dna_index)
    return dna_index


def scheme_precomputed_dir_impl(allele_files: dict[str, Path]) -> Path:
    """Return (creating) ``pre_computed`` dir beside the allele files."""
    if not allele_files:
        raise ValueError("Cannot resolve pre_computed directory for empty allele_files")
    first_file = next(iter(allele_files.values()))
    precomputed_dir = first_file.parent / "pre_computed"
    precomputed_dir.mkdir(parents=True, exist_ok=True)
    return precomputed_dir


def allele_files_fingerprint_impl(allele_files: dict[str, Path]) -> str:
    """Hash sorted locus names, file names, sizes, and mtimes of allele files."""
    hasher = hashlib.sha256()
    for locus, path in sorted(allele_files.items()):
        stat = path.stat()
        hasher.update(locus.encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(path.name.encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(str(stat.st_size).encode("ascii"))
        hasher.update(b"\0")
        hasher.update(str(stat.st_mtime_ns).encode("ascii"))
        hasher.update(b"\0")
    return hasher.hexdigest()


def build_allele_hash_index_impl(
    allele_sequences: dict[str, dict[str, str]],
) -> dict[str, list[tuple[str, str]]]:
    """Map each allele sequence digest to its ``(locus, allele_id)`` hits."""
    index: dict[str, list[tuple[str, str]]] = {}
    for locus, alleles in allele_sequences.items():
        for allele_id, sequence in alleles.items():
            digest = hashlib.sha256(sequence.upper().encode("ascii")).hexdigest()
            index.setdefault(digest, []).append((locus, allele_id))
    return index


def resolve_exact_cds_matches_impl(
    sample_path: Path,
    hash_index: dict[str, list[tuple[str, str]]],
    *,
    sample_cache_root: Path | None = None,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
    load_or_build_sample_cds_hashes_fn,
    allele_match_cls,
) -> dict[str, object]:
    """Resolve loci whose CDS hashes match exactly one known allele.

    Returns a ``locus -> AlleleMatch`` mapping scored at 100% identity and
    full coverage. Loci with zero or multiple distinct matching alleles are
    skipped (left for alignment-based calling).
    """
    hashed_sequences = load_or_build_sample_cds_hashes_fn(
        sample_path,
        cache_root=sample_cache_root,
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
    )

    by_locus: dict[str, set[str]] = {}
    for digest in hashed_sequences:
        hits = hash_index.get(digest)
        if not hits:
            continue
        for locus, allele_id in hits:
            by_locus.setdefault(locus, set()).add(allele_id)

    resolved: dict[str, object] = {}
    for locus, allele_ids in by_locus.items():
        if len(allele_ids) != 1:
            continue
        allele_id = next(iter(allele_ids))
        resolved[locus] = allele_match_cls(
            locus=locus,
            allele_id=allele_id,
            identity=100.0,
            coverage=1.0,
            score=100.0,
        )
    return resolved


def predict_cds_sequences_impl(
    sample_path: Path,
    *,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
    predict_cds_genes_fn,
) -> list[str]:
    """Predict CDS genes for a sample and return uppercased sequences."""
    predicted = predict_cds_genes_fn(
        sample_path,
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
    )
    return [gene.sequence.upper() for gene in predicted]


def load_or_build_sample_cds_hashes_impl(
    sample_path: Path,
    *,
    cache_root: Path | None,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
    load_or_build_sample_cds_data_fn,
) -> list[str]:
    """Return the cached-or-predicted CDS hash records for a sample."""
    records, _sequences = load_or_build_sample_cds_data_fn(
        sample_path,
        cache_root=cache_root,
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
    )
    return records


def load_or_build_sample_cds_sequences_impl(
    sample_path: Path,
    *,
    cache_root: Path | None,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
    load_or_build_sample_cds_data_fn,
) -> list[str]:
    """Return the cached-or-predicted CDS sequences for a sample."""
    _records, sequences = load_or_build_sample_cds_data_fn(
        sample_path,
        cache_root=cache_root,
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
    )
    return sequences


def load_or_build_sample_cds_data_impl(
    sample_path: Path,
    *,
    cache_root: Path | None,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
    predict_cds_sequences_fn,
    hash_cds_fn,
    sample_cds_cache_config_fn,
    logger,
) -> tuple[list[str], list[str]]:
    """Return ``(hash_records, sequences)`` for a sample's predicted CDSs.

    When *cache_root* is ``None`` the prediction runs directly. Otherwise a
    JSON cache under ``<cache_root>/_sample_cds_hashes/`` keyed by the
    resolved sample path is reused while the file fingerprint (size+mtime)
    and CDS config (mode, training file stat, closed-ends) are unchanged;
    stale or corrupt caches trigger a fresh prediction and rewrite.
    """
    if cache_root is None:
        sequences = predict_cds_sequences_fn(
            sample_path,
            cds_prediction_mode=cds_prediction_mode,
            cds_training_file=cds_training_file,
            cds_closed_ends=cds_closed_ends,
        )
        return [hash_cds_fn(sequence) for sequence in sequences], sequences

    sample_cache_dir = cache_root / "_sample_cds_hashes"
    sample_key = hashlib.sha256(str(sample_path.resolve()).encode("utf-8")).hexdigest()
    cache_file = sample_cache_dir / f"{sample_key}.json"
    stat = sample_path.stat()
    fingerprint = f"{stat.st_size}:{stat.st_mtime_ns}"
    cds_config = sample_cds_cache_config_fn(
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
    )

    try:
        if cache_file.exists():
            cached = json.loads(cache_file.read_text())
            if (
                isinstance(cached, dict)
                and cached.get("fingerprint") == fingerprint
                and cached.get("cds_config") == cds_config
            ):
                records = cached.get("records", [])
                sequences = cached.get("sequences", [])
                if isinstance(records, list) and isinstance(sequences, list):
                    logger.info("Loaded sample CDS hash cache for %s", sample_path.name)
                    normalized_records = [str(record) for record in records]
                    normalized_sequences = [
                        str(sequence).upper() for sequence in sequences
                    ]
                    if len(normalized_sequences) == len(normalized_records):
                        return normalized_records, normalized_sequences
    except (
        OSError,
        json.JSONDecodeError,
        KeyError,
        ValueError,
        TypeError,
        AttributeError,
    ):
        logger.warning(
            "Failed to load precomputed index from %s, rebuilding",
            cache_file,
            exc_info=True,
        )

    sequences = predict_cds_sequences_fn(
        sample_path,
        cds_prediction_mode=cds_prediction_mode,
        cds_training_file=cds_training_file,
        cds_closed_ends=cds_closed_ends,
    )
    records = [hash_cds_fn(sequence) for sequence in sequences]
    try:
        atomic_write_text(
            cache_file,
            json.dumps(
                {
                    "fingerprint": fingerprint,
                    "cds_config": cds_config,
                    "records": records,
                    "sequences": sequences,
                }
            ),
        )
    except OSError as exc:
        logger.warning(
            "Failed to persist sample CDS hash cache to %s; "
            "continuing without caching: %s",
            cache_file,
            exc,
        )
    else:
        logger.info("Wrote sample CDS hash cache for %s", sample_path.name)
    return records, sequences


def sample_cds_cache_config_impl(
    *,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
) -> str:
    """Build the CDS cache-invalidation key from prediction settings.

    Combines the prediction mode, closed-ends flag, and the training file's
    resolved path/size/mtime so any change invalidates cached CDS hashes.
    """
    training_marker = ""
    if cds_training_file is not None:
        if cds_training_file.exists() and cds_training_file.is_file():
            stat = cds_training_file.stat()
            training_marker = (
                f"{cds_training_file.resolve()}:{stat.st_size}:{stat.st_mtime_ns}"
            )
        else:
            training_marker = str(cds_training_file)
    return f"{cds_prediction_mode}|{int(cds_closed_ends)}|{training_marker}"


def hash_cds_impl(sequence: str) -> str:
    """Return the SHA-256 hex digest of the uppercased CDS sequence."""
    dna = sequence.upper()
    return hashlib.sha256(dna.encode("ascii")).hexdigest()
