"""Representative FASTA and on-disk SQLite exact-hash indexes for minimap2 FASTQ."""

from __future__ import annotations

import hashlib
import os
import sqlite3
import tempfile
import threading
from collections import Counter
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import Any

from gmlst.aligners.base import split_allele_id
from gmlst.fasta_io import iter_fasta_records

_REP_LOCK = threading.Lock()
MAX_IN_MEMORY_ALLELES_BYTES = 64 * 1024 * 1024  # 64 MB -> use SQLite hash index
_HASH_DIGEST_BYTES = 12
_MAX_CACHED_LENGTHS_PER_LOCUS = 32


def _seq_hash(seq: str) -> bytes:
    return hashlib.blake2b(seq.encode("ascii"), digest_size=_HASH_DIGEST_BYTES).digest()


def _iter_source_fastas(sources: list[Path]) -> list[Path]:
    return [p for p in sources if p.is_file()]


def load_rep_fasta_subset(
    rep_fasta: Path,
    loci: list[str],
) -> tuple[dict[str, str], dict[str, str]]:
    """Read ``(rep_seqs, rep_ids)`` for *loci* from an existing ``fastq_reps.fasta``."""
    loci_set = set(loci)
    if not loci_set:
        return {}, {}
    rep_seqs: dict[str, str] = {}
    rep_ids: dict[str, str] = {}
    cur_name: str | None = None
    chunks: list[str] = []
    with rep_fasta.open("r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line[0] == ">":
                if cur_name is not None:
                    rep_seqs[cur_name] = "".join(chunks).upper()
                parts = line[1:].split(None, 2)
                name = parts[0] if parts else ""
                if name in loci_set:
                    cur_name = name
                    chunks = []
                    if len(parts) > 1:
                        rep_ids[name] = parts[1]
                else:
                    cur_name = None
                continue
            if cur_name is not None:
                chunks.append(line)
    if cur_name is not None:
        rep_seqs[cur_name] = "".join(chunks).upper()
    return rep_seqs, rep_ids


def ensure_fastq_rep_fasta(
    alleles_source: Path | list[Path],
    loci: list[str],
    *,
    index_dir: Path | None = None,
) -> tuple[Path, dict[str, str], dict[str, str]]:
    """Build or reuse ``fastq_reps.fasta`` in O(num_loci) memory.

    Returns ``(rep_fasta_path, rep_seqs_by_locus, rep_ids_by_locus)`` with one
    modal-length representative sequence for each locus present in *loci*.
    """
    sources = (
        [alleles_source]
        if isinstance(alleles_source, Path)
        else _iter_source_fastas(alleles_source)
    )
    out_dir = index_dir if index_dir is not None else sources[0].parent
    out_dir.mkdir(parents=True, exist_ok=True)
    rep_fasta = out_dir / "fastq_reps.fasta"
    latest_src_ns = max((p.stat().st_mtime_ns for p in sources), default=0)

    with _REP_LOCK:
        needs_build = (
            not rep_fasta.is_file() or rep_fasta.stat().st_mtime_ns < latest_src_ns
        )
        if needs_build:
            len_counts: dict[str, Counter[int]] = {}
            first_by_len: dict[str, dict[int, tuple[str, str]]] = {}
            for src in sources:
                for header, seq in iter_fasta_records(src):
                    locus, allele_id = split_allele_id(header)
                    if not allele_id:
                        continue
                    seq_len = len(seq)
                    len_counts.setdefault(locus, Counter())[seq_len] += 1
                    per_len = first_by_len.setdefault(locus, {})
                    if (
                        seq_len not in per_len
                        and len(per_len) < _MAX_CACHED_LENGTHS_PER_LOCUS
                    ):
                        per_len[seq_len] = (allele_id, seq)

            chosen: dict[str, tuple[str, str]] = {}
            missing_modal: dict[str, int] = {}
            for locus, cnt in len_counts.items():
                modal_len = cnt.most_common(1)[0][0]
                cached = first_by_len[locus].get(modal_len)
                if cached is not None:
                    chosen[locus] = cached
                else:
                    missing_modal[locus] = modal_len
            first_by_len.clear()
            len_counts.clear()

            remaining = len(missing_modal)
            if remaining > 0:
                for src in sources:
                    if remaining <= 0:
                        break
                    for header, seq in iter_fasta_records(src):
                        locus, allele_id = split_allele_id(header)
                        if not allele_id:
                            continue
                        target_len = missing_modal.get(locus)
                        if target_len is not None and len(seq) == target_len:
                            chosen[locus] = (allele_id, seq)
                            del missing_modal[locus]
                            remaining -= 1
                            if remaining <= 0:
                                break

            fd, tmp_name = tempfile.mkstemp(
                prefix=".fastq_reps_", suffix=".fasta", dir=out_dir
            )
            tmp_path = Path(tmp_name)
            try:
                with os.fdopen(fd, "w", encoding="utf-8") as fh:
                    for locus in sorted(chosen):
                        aid, seq = chosen[locus]
                        fh.write(f">{locus} {aid}\n{seq}\n")
                os.replace(tmp_path, rep_fasta)
            except BaseException:
                tmp_path.unlink(missing_ok=True)
                raise

    rep_seqs, rep_ids = load_rep_fasta_subset(rep_fasta, loci)
    return rep_fasta, rep_seqs, rep_ids


def ensure_fastq_exact_hash_db(
    alleles_source: Path | list[Path],
    *,
    index_dir: Path | None = None,
) -> Path:
    """Build or reuse ``fastq_exact_hashes.sqlite`` for low-RAM cgMLST lookup."""
    sources = (
        [alleles_source]
        if isinstance(alleles_source, Path)
        else _iter_source_fastas(alleles_source)
    )
    out_dir = index_dir if index_dir is not None else sources[0].parent
    out_dir.mkdir(parents=True, exist_ok=True)
    db_path = out_dir / "fastq_exact_hashes.sqlite"
    latest_src_ns = max((p.stat().st_mtime_ns for p in sources), default=0)

    with _REP_LOCK:
        needs_build = (
            not db_path.is_file() or db_path.stat().st_mtime_ns < latest_src_ns
        )
        if needs_build:
            fd, tmp_name = tempfile.mkstemp(
                prefix=".fastq_hashes_", suffix=".sqlite", dir=out_dir
            )
            os.close(fd)
            tmp_path = Path(tmp_name)
            try:
                conn = sqlite3.connect(str(tmp_path))
                try:
                    conn.execute("PRAGMA synchronous = OFF")
                    conn.execute("PRAGMA journal_mode = OFF")
                    conn.execute("PRAGMA temp_store = MEMORY")
                    conn.execute("PRAGMA cache_size = -65536")
                    conn.execute(
                        "CREATE TABLE alleles ("
                        "locus TEXT NOT NULL, "
                        "h BLOB NOT NULL, "
                        "allele_id TEXT NOT NULL, "
                        "PRIMARY KEY (locus, h)"
                        ") WITHOUT ROWID"
                    )
                    batch: list[tuple[str, bytes, str]] = []
                    for src in sources:
                        for header, seq in iter_fasta_records(src):
                            locus, allele_id = split_allele_id(header)
                            if not allele_id:
                                continue
                            batch.append((locus, _seq_hash(seq), allele_id))
                            if len(batch) >= 50_000:
                                conn.executemany(
                                    "INSERT OR IGNORE INTO alleles VALUES (?, ?, ?)",
                                    batch,
                                )
                                batch.clear()
                    if batch:
                        conn.executemany(
                            "INSERT OR IGNORE INTO alleles VALUES (?, ?, ?)",
                            batch,
                        )
                    conn.commit()
                finally:
                    conn.close()
                os.replace(tmp_path, db_path)
            except BaseException:
                tmp_path.unlink(missing_ok=True)
                raise
    return db_path


class SqliteLocusLookup(Mapping[str, str]):
    """Read-only per-locus exact-hash view backed by ``fastq_exact_hashes.sqlite``."""

    def __init__(self, conn: sqlite3.Connection, locus: str) -> None:
        self._conn = conn
        self._locus = locus

    def __getitem__(self, seq: str) -> str:
        row = self._conn.execute(
            "SELECT allele_id FROM alleles WHERE locus = ? AND h = ?",
            (self._locus, _seq_hash(seq)),
        ).fetchone()
        if row is None:
            raise KeyError(seq)
        return str(row[0])

    def get(self, key: str, default: Any = None) -> Any:
        row = self._conn.execute(
            "SELECT allele_id FROM alleles WHERE locus = ? AND h = ?",
            (self._locus, _seq_hash(key)),
        ).fetchone()
        return str(row[0]) if row is not None else default

    def __iter__(self) -> Iterator[str]:
        return iter(())

    def __len__(self) -> int:
        return 0
