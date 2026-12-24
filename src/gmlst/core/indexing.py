"""Persistent aligner index management for typing backends.

Covers locating, staleness-checking, purging, and (re)building backend
indexes (blastn, minimap2, kma, minibwa, nucmer, strobealign) over scheme
allele FASTAs, plus
the minimap2 representative-allele index used by the cgMLST prefilter.
Indexes are reused across runs and only rebuilt when allele inputs are
newer than the index artifacts or a content fingerprint changes.
"""

from __future__ import annotations

import fcntl
import hashlib
import json
import logging
import os
import tempfile
from collections.abc import Callable, Iterator
from contextlib import contextmanager, suppress
from pathlib import Path
from typing import Any

from gmlst.metadata_io import read_json_metadata

_INDEX_LOCK_NAME = ".index.lock"
_INDEX_META_NAME = "index_meta.json"
_KMA_REQUIRED_FILES = (
    "kma_db.name",
    "kma_db.length.b",
    "kma_db.seq.b",
    "kma_db.comp.b",
)


def _atomic_write_text(path: Path, content: str) -> None:
    """Write *content* as UTF-8 text atomically via a temp sibling + rename."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=path.parent, prefix=f"{path.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            fh.write(content)
        os.replace(tmp_name, path)
    except BaseException:
        with suppress(OSError):
            # Temp file may already have been replaced or removed; keep original error.
            os.unlink(tmp_name)
        raise


@contextmanager
def _index_build_lock(index_dir: Path) -> Iterator[bool]:
    """Acquire an exclusive advisory lock on ``index_dir/.index.lock``.

    Yields ``True`` when the lock was acquired and ``False`` when *index_dir*
    cannot be opened for locking (for example, a read-only prebuilt cache).
    """
    try:
        index_dir.mkdir(parents=True, exist_ok=True)
        lock_path = index_dir / _INDEX_LOCK_NAME
        lock_file = lock_path.open("a+", encoding="utf-8")
    except OSError:
        yield False
        return
    try:
        fcntl.flock(lock_file.fileno(), fcntl.LOCK_EX)
        try:
            yield True
        finally:
            fcntl.flock(lock_file.fileno(), fcntl.LOCK_UN)
    finally:
        lock_file.close()


def _allele_fastas_fingerprint(
    allele_stats: list[tuple[Path, os.stat_result]],
) -> str:
    """Hash sorted allele FASTA paths, names, sizes, and mtime_ns values."""
    hasher = hashlib.sha256()
    for path, stat in sorted(allele_stats, key=lambda item: str(item[0])):
        hasher.update(str(path.resolve()).encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(path.name.encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(str(stat.st_size).encode("ascii"))
        hasher.update(b"\0")
        hasher.update(str(stat.st_mtime_ns).encode("ascii"))
        hasher.update(b"\0")
    return hasher.hexdigest()


def _count_missing_trailing_newlines(non_empty_sorted_paths: list[Path]) -> int:
    """Count non-final non-empty files lacking a trailing ``\\n`` byte."""
    extra = 0
    for path in non_empty_sorted_paths[:-1]:
        with path.open("rb") as fh:
            fh.seek(-1, os.SEEK_END)
            if fh.read(1) != b"\n":
                extra += 1
    return extra


def _required_backend_artifacts(
    *,
    backend: str,
    index_dir: Path,
    any_input_nonempty: bool,
) -> list[Path] | None:
    """Return required existing artifacts for *backend*, or ``None`` if incomplete."""
    if backend in {"blastn", "minimap2", "kma", "minibwa", "nucmer", "strobealign"}:
        merged = index_dir / "alleles.fasta"
        if not merged.is_file():
            return None
        if any_input_nonempty and merged.stat().st_size == 0:
            return None
        if backend in {"minibwa", "nucmer", "strobealign"}:
            return [merged]
        if backend == "blastn":
            nhr_files = [
                p
                for p in index_dir.glob("*.nhr")
                if p.is_file() and p.stat().st_size > 0
            ]
            return [merged, *nhr_files] if nhr_files else None
        if backend == "minimap2":
            mmi_files = [
                p
                for p in index_dir.glob("*.mmi")
                if p.is_file() and p.stat().st_size > 0
            ]
            return [merged, *mmi_files] if mmi_files else None
        kma_files = [index_dir / name for name in _KMA_REQUIRED_FILES]
        if any((not p.is_file()) or p.stat().st_size == 0 for p in kma_files):
            return None
        return [merged, *kma_files]

    if not index_dir.is_dir():
        return None
    artifacts = [
        p
        for p in index_dir.iterdir()
        if p.is_file() and p.name not in {_INDEX_LOCK_NAME, _INDEX_META_NAME}
    ]
    return artifacts if artifacts else None


def _write_index_metadata(
    *,
    index_dir: Path,
    backend: str,
    allele_fastas: list[Path],
) -> None:
    """Persist index fingerprint metadata after a successful index build."""
    if not allele_fastas or not index_dir.is_dir():
        return
    try:
        allele_stats = [(path, path.stat()) for path in allele_fastas]
        merged = index_dir / "alleles.fasta"
        merged_size = merged.stat().st_size if merged.is_file() else None
        payload = {
            "backend": backend,
            "fingerprint": _allele_fastas_fingerprint(allele_stats),
            "merged_size": merged_size,
        }
        _atomic_write_text(index_dir / _INDEX_META_NAME, json.dumps(payload))
    except OSError:
        # Index build already succeeded; metadata is an optimization/guard only.
        return


def index_is_empty_impl(index_dir: Path) -> bool:
    """Return True when *index_dir* is missing or contains no index entries."""
    if not index_dir.exists():
        return True
    return not any(entry.name != _INDEX_LOCK_NAME for entry in index_dir.iterdir())


def find_index_impl(index_dir: Path, backend: str) -> Path | None:
    """Locate an existing index artifact for *backend* in *index_dir*.

    Returns the backend-specific path (blastn prefix, nucmer FASTA, or the
    directory itself for minimap2/kma), or ``None`` when no artifact exists.
    """
    patterns = {
        "blastn": "*.nhr",
        "minimap2": "*.mmi",
        "nucmer": "alleles.fasta",
        "kma": "*.name",
        "minibwa": "alleles.fasta",
        "strobealign": "alleles.fasta",
    }
    pattern = patterns.get(backend)
    if pattern is None:
        candidates = [
            p
            for p in index_dir.glob("*")
            if p.name not in {_INDEX_LOCK_NAME, _INDEX_META_NAME}
        ]
    else:
        candidates = list(index_dir.glob(pattern))
    if candidates:
        if backend == "blastn":
            return candidates[0].with_suffix("")
        if backend in {"minibwa", "nucmer", "strobealign"}:
            return candidates[0]
        return index_dir
    return None


def purge_backend_index_impl(*, index_dir: Path, backend: str) -> None:
    """Delete all index artifacts (and merged FASTA) for *backend*."""
    patterns: dict[str, list[str]] = {
        "blastn": ["alleles.fasta", "*.n*", _INDEX_META_NAME],
        "minimap2": ["alleles.fasta", "*.mmi", _INDEX_META_NAME],
        "kma": ["alleles.fasta", "kma_db*", _INDEX_META_NAME],
        "nucmer": ["alleles.fasta", _INDEX_META_NAME],
        "strobealign": [
            "alleles.fasta",
            "fastq_reps.fasta",
            "fastq_exact_hashes.sqlite",
            ".fastq_reps.meta.json",
            ".fastq_reps.fasta.strobealign_index.json",
            "*.sti",
            "*.mbw",
            "*.l2b",
            _INDEX_META_NAME,
        ],
        "minibwa": [
            "alleles.fasta",
            "fastq_reps.fasta",
            "fastq_exact_hashes.sqlite",
            ".fastq_reps.meta.json",
            "fastq_reps.mbw",
            "fastq_reps.l2b",
            "*.mbw",
            "*.l2b",
            _INDEX_META_NAME,
        ],
    }
    for pattern in patterns.get(backend, []):
        for path in index_dir.glob(pattern):
            if path.is_file():
                with suppress(FileNotFoundError):
                    # race: file may be deleted between glob and unlink
                    path.unlink()


def is_index_stale_impl(
    *,
    backend: str,
    index_dir: Path,
    allele_fastas: list[Path],
) -> bool:
    """Return True when backend index artifacts are missing or outdated.

    Requires ``alleles.fasta`` plus all backend-specific artifacts to exist
    and be non-empty, validates persisted fingerprint metadata (or falls back
    to newline-aware merged-size comparison for plain non-``.gz`` inputs),
    and verifies that the oldest required artifact is at least as new as the
    newest allele FASTA.
    """
    if not allele_fastas:
        return False

    allele_stats = [(path, path.stat()) for path in allele_fastas]
    latest_allele_mtime_ns = max(stat.st_mtime_ns for _, stat in allele_stats)
    any_input_nonempty = any(stat.st_size > 0 for _, stat in allele_stats)

    required = _required_backend_artifacts(
        backend=backend,
        index_dir=index_dir,
        any_input_nonempty=any_input_nonempty,
    )
    if required is None:
        return True

    merged = index_dir / "alleles.fasta"
    meta_path = index_dir / _INDEX_META_NAME
    has_valid_meta = False
    if meta_path.is_file():
        cached_meta = read_json_metadata(meta_path, default={})
        expected_fp = _allele_fastas_fingerprint(allele_stats)
        if (
            not isinstance(cached_meta, dict)
            or cached_meta.get("backend") != backend
            or cached_meta.get("fingerprint") != expected_fp
        ):
            return True
        recorded_merged_size = cached_meta.get("merged_size")
        if (
            isinstance(recorded_merged_size, int)
            and merged.is_file()
            and merged.stat().st_size != recorded_merged_size
        ):
            return True
        has_valid_meta = True

    if (
        not has_valid_meta
        and merged.is_file()
        and not any(path.suffix.lower() == ".gz" for path, _ in allele_stats)
    ):
        merged_size = merged.stat().st_size
        raw_sum = sum(stat.st_size for _, stat in allele_stats)
        if merged_size != raw_sum:
            non_empty_sorted = [
                path
                for path, stat in sorted(allele_stats, key=lambda item: item[0])
                if stat.st_size > 0
            ]
            max_extra_newlines = max(0, len(non_empty_sorted) - 1)
            if merged_size < raw_sum or merged_size > raw_sum + max_extra_newlines:
                return True
            expected_size = raw_sum + _count_missing_trailing_newlines(non_empty_sorted)
            if merged_size != expected_size:
                return True

    oldest_index_mtime_ns = min(path.stat().st_mtime_ns for path in required)
    return oldest_index_mtime_ns < latest_allele_mtime_ns


def ensure_full_index_impl(
    *,
    aligner: Any,
    backend: str,
    scheme_name: str,
    allele_fastas: list[Path],
    index_dir: Path,
    force_reindex: bool,
    logger: logging.Logger,
    index_is_empty_fn: Callable[[Path], bool],
    purge_backend_index_fn: Callable[..., None],
    find_index_fn: Callable[[Path, str], Path | None],
    is_index_stale_fn: Callable[..., bool],
) -> Path:
    """Return a usable full-scheme index path, rebuilding when necessary.

    Serializes builds per *index_dir* with an advisory file lock, then
    re-checks existence and staleness inside the lock. Always purges prior
    or partial backend artifacts before invoking ``aligner.index(...)``.
    """
    with _index_build_lock(index_dir):
        is_empty = index_is_empty_fn(index_dir)
        if not force_reindex and not is_empty:
            index_path = find_index_fn(index_dir, backend)
            if index_path is not None and not is_index_stale_fn(
                backend=backend,
                index_dir=index_dir,
                allele_fastas=allele_fastas,
            ):
                return index_path
            if index_path is not None:
                logger.info(
                    "Rebuilding stale '%s' index for scheme '%s' …",
                    backend,
                    scheme_name,
                )
            else:
                logger.info(
                    "Rebuilding incomplete '%s' index for scheme '%s' …",
                    backend,
                    scheme_name,
                )
            purge_backend_index_fn(index_dir=index_dir, backend=backend)
        else:
            if force_reindex or not is_empty:
                purge_backend_index_fn(index_dir=index_dir, backend=backend)
            logger.info("Building '%s' index for scheme '%s' …", backend, scheme_name)

        built_path: Path = aligner.index(allele_fastas, index_dir)
        _write_index_metadata(
            index_dir=index_dir,
            backend=backend,
            allele_fastas=allele_fastas,
        )
        return built_path


def representative_fingerprint_impl(
    representatives: dict[tuple[str, str], str],
    *,
    allele_order_key_fn: Callable[[str], tuple[int, int | str]],
    hasher: Any,
) -> str:
    """Hash the deterministically ordered representative set as fingerprint."""
    for (locus, allele_id), sequence in sorted(
        representatives.items(),
        key=lambda item: (item[0][0], allele_order_key_fn(item[0][1])),
    ):
        hasher.update(locus.encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(allele_id.encode("utf-8"))
        hasher.update(b"\0")
        hasher.update(sequence.encode("utf-8"))
        hasher.update(b"\0")
    return str(hasher.hexdigest())


def load_or_build_minimap2_representative_index_impl(
    *,
    aligner: Any,
    index_dir: Path,
    representatives: dict[tuple[str, str], str],
    force_reindex: bool,
    representative_fingerprint_fn: Callable[..., str],
    is_index_stale_fn: Callable[..., bool],
    purge_backend_index_fn: Callable[..., None],
    allele_order_key_fn: Callable[[str], tuple[int, int | str]],
    logger: logging.Logger,
) -> Path:
    """Load or rebuild the persistent minimap2 representative index.

    Serializes rebuilds per *index_dir* with an advisory file lock and writes
    ``representatives.fasta`` and ``representative_meta.json`` atomically.
    Rebuilds when the recorded representative fingerprint changes, the
    source FASTA or metadata is missing or corrupt, the ``.mmi``/merged FASTA
    is stale, or *force_reindex* is set; otherwise reuses the existing index.
    """
    if not representatives:
        logger.warning(
            "Skipping minimap2 representative index build at %s: "
            "no representative alleles",
            index_dir,
        )
        return index_dir

    source_fasta = index_dir / "representatives.fasta"
    meta_file = index_dir / "representative_meta.json"
    fingerprint = representative_fingerprint_fn(
        representatives,
        allele_order_key_fn=allele_order_key_fn,
        hasher=hashlib.sha256(),
    )

    with _index_build_lock(index_dir):
        needs_rebuild = force_reindex
        if not needs_rebuild:
            if not source_fasta.is_file() or not meta_file.is_file():
                needs_rebuild = True
            else:
                cached_meta = read_json_metadata(meta_file, default={})
                needs_rebuild = (
                    not isinstance(cached_meta, dict)
                    or cached_meta.get("fingerprint") != fingerprint
                )
                if not needs_rebuild:
                    needs_rebuild = is_index_stale_fn(
                        index_dir=index_dir,
                        backend="minimap2",
                        allele_fastas=[source_fasta],
                    )

        if needs_rebuild:
            lines = [
                f">{locus}_{allele_id}\n{sequence}\n"
                for (locus, allele_id), sequence in sorted(
                    representatives.items(),
                    key=lambda item: (item[0][0], allele_order_key_fn(item[0][1])),
                )
            ]
            _atomic_write_text(source_fasta, "".join(lines))
            purge_backend_index_fn(index_dir=index_dir, backend="minimap2")
            aligner.index([source_fasta], index_dir)
            # Stamp metadata only after the index build succeeds so an interrupted
            # build is never mistaken for a fresh cached index on the next run.
            _atomic_write_text(meta_file, json.dumps({"fingerprint": fingerprint}))
            logger.info(
                "Built persistent minimap2 representative index at %s",
                index_dir,
            )
        else:
            logger.info(
                "Reusing persistent minimap2 representative index from %s",
                index_dir,
            )
    return index_dir
