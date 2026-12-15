"""minimap2 FASTQ short-read alignment and consensus allele calling.

Strategy
--------
1. Build (and cache inside ``index_dir``) a compact per-locus modal
   representative FASTA ``fastq_reps.fasta`` containing one reference allele
   per locus from ``alleles.fasta``.  Mapping reads against a single
   representative per locus avoids multi-mapping read splitting across
   thousands of near-identical alleles.
2. Stream ``minimap2 -ax sr --sam-hit-only -k 15 -w 5 --end-bonus 20
   --secondary=no`` directly into an in-memory per-locus pileup with 5'/3'
   soft-clip boundary projection (preventing boundary base dropout when a
   sample's allele differs near base 0 or ``L - 1``).
3. Reconstruct the majority consensus (and secondary consensus at
   heterozygous sites for mixed-strain detection) and resolve alleles via
   O(1) exact lookup against ``alleles.fasta``, falling back to closest-allele
   similarity scoring for novel or partially covered loci.
"""

from __future__ import annotations

import hashlib
import os
import re
import sqlite3
import subprocess
import tempfile
import threading
import time
from collections import Counter
from collections.abc import Mapping
from difflib import SequenceMatcher
from pathlib import Path

import numpy as np

from gmlst.aligners._kma_consensus import load_allele_lookup
from gmlst.aligners.base import (
    AlignmentResult,
    AlleleMatch,
    build_alignment_result,
    split_allele_id,
)
from gmlst.fasta_io import iter_fasta_records
from gmlst.readers.sample import SampleInput

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_CIGAR_BYTES_RE = re.compile(rb"(\d+)([MIDNSHP=X])")
_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
_BASE_LUT = np.full(256, -1, dtype=np.int8)
for _b_ch, _b_val in (
    (b"A", 0),
    (b"a", 0),
    (b"C", 1),
    (b"c", 1),
    (b"G", 2),
    (b"g", 2),
    (b"T", 3),
    (b"t", 3),
):
    _BASE_LUT[_b_ch[0]] = _b_val
_BASES = "ACGT"
_MIN_BASE_QUAL_ORD = 48  # Phred Q15 (ASCII 33 + 15)
_HET_MIN_READS = 5
_HET_MIN_FRAC = 0.25
_REP_LOCK = threading.Lock()
_MAX_IN_MEMORY_ALLELES_BYTES = 64 * 1024 * 1024  # 64 MB -> use SQLite hash index
_HASH_DIGEST_BYTES = 12


def _seq_hash(seq: str) -> bytes:
    return hashlib.blake2b(seq.encode("ascii"), digest_size=_HASH_DIGEST_BYTES).digest()


def _iter_source_fastas(sources: list[Path]) -> list[Path]:
    return [p for p in sources if p.is_file()]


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
            for src in sources:
                for header, seq in iter_fasta_records(src):
                    locus, allele_id = split_allele_id(header.split()[0])
                    if not allele_id:
                        continue
                    len_counts.setdefault(locus, Counter())[len(seq)] += 1

            modal_lens = {
                locus: cnt.most_common(1)[0][0] for locus, cnt in len_counts.items()
            }
            chosen: dict[str, tuple[str, str]] = {}
            remaining = len(modal_lens)
            for src in sources:
                if remaining <= 0:
                    break
                for header, seq in iter_fasta_records(src):
                    locus, allele_id = split_allele_id(header.split()[0])
                    if not allele_id or locus in chosen:
                        continue
                    if len(seq) == modal_lens.get(locus):
                        chosen[locus] = (allele_id, seq.upper())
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

    loci_set = set(loci)
    rep_seqs: dict[str, str] = {}
    rep_ids: dict[str, str] = {}
    for header, seq in iter_fasta_records(rep_fasta):
        parts = header.split()
        name = parts[0]
        if name in loci_set:
            rep_seqs[name] = seq.upper()
            if len(parts) > 1:
                rep_ids[name] = parts[1]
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
                            locus, allele_id = split_allele_id(header.split()[0])
                            if not allele_id:
                                continue
                            batch.append((locus, _seq_hash(seq.upper()), allele_id))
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


class _SqliteLocusLookup(Mapping[str, str]):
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

    def __iter__(self):
        return iter(())

    def __len__(self) -> int:
        return 0


def _find_closest_allele(
    consensus: str, aid_map: dict[str, str]
) -> tuple[str, float] | None:
    """Return ``(allele_id, identity_pct)`` for the closest allele in *aid_map*."""
    if not consensus or not aid_map:
        return None
    cons_len = len(consensus)
    best_aid: str | None = None
    best_id = -1.0

    same_len = [(aid, seq) for aid, seq in aid_map.items() if len(seq) == cons_len]
    if same_len:
        for aid, seq in same_len:
            matches = sum(a == b for a, b in zip(consensus, seq, strict=True))
            ident = matches * 100.0 / cons_len
            if ident > best_id:
                best_id = ident
                best_aid = aid
        if best_aid is not None:
            return best_aid, best_id

    # Fallback when consensus length differs (indel / partial): compare closest lengths
    length_sorted = sorted(
        aid_map.items(), key=lambda item: abs(len(item[1]) - cons_len)
    )
    for aid, seq in length_sorted[:64]:
        ident = SequenceMatcher(None, consensus, seq).ratio() * 100.0
        if ident > best_id:
            best_id = ident
            best_aid = aid
    if best_aid is None:
        return None
    return best_aid, best_id


def _build_locus_matches(
    *,
    locus: str,
    loc_counts: list[list[int]] | np.ndarray,
    loc_ins: dict[int, Counter[str]],
    seq_to_id: Mapping[str, str],
    id_to_seq: dict[str, str],
) -> list[AlleleMatch]:
    """Convert per-position pileup counts for *locus* into :class:`AlleleMatch` rows."""
    if isinstance(loc_counts, np.ndarray):
        rows: list[list[int]] = loc_counts.tolist()
    else:
        rows = loc_counts
    loc_len = len(rows)
    if loc_len == 0:
        return []

    major_parts: list[str] = []
    minor_parts: list[str] = []
    total_depth = 0
    covered = 0
    het_sites = 0

    for pos, counts in enumerate(rows):
        if pos in loc_ins:
            top_ins, top_cnt = loc_ins[pos].most_common(1)[0]
            pos_cov = sum(counts)
            if pos_cov > 0 and top_cnt > pos_cov * 0.5:
                major_parts.append(top_ins)
                minor_parts.append(top_ins)

        tot = counts[0] + counts[1] + counts[2] + counts[3] + counts[4]
        total_depth += tot
        if tot == 0:
            major_parts.append("N")
            minor_parts.append("N")
            continue
        covered += 1

        # Rank A/C/G/T for heterozygosity check
        acgt = sorted(
            ((counts[i], i) for i in range(4)),
            key=lambda item: item[0],
            reverse=True,
        )
        best_idx = max(range(5), key=lambda k: counts[k])
        if best_idx < 4:
            major_base = _BASES[best_idx]
            major_parts.append(major_base)
            second_cnt, second_idx = acgt[1]
            if second_cnt >= _HET_MIN_READS and second_cnt / tot >= _HET_MIN_FRAC:
                het_sites += 1
                minor_parts.append(_BASES[second_idx])
            else:
                minor_parts.append(major_base)

    if covered == 0:
        return []

    mean_depth = total_depth / loc_len
    cov_frac = covered / loc_len
    major_seq = "".join(major_parts)
    major_aid = seq_to_id.get(major_seq)

    if het_sites > 0:
        minor_seq = "".join(minor_parts)
        minor_aid = seq_to_id.get(minor_seq)
        if major_aid is not None and minor_aid is not None and major_aid != minor_aid:
            return [
                AlleleMatch(
                    locus=locus,
                    allele_id=major_aid,
                    identity=100.0,
                    coverage=1.0,
                    score=100.0 * mean_depth,
                    depth=mean_depth,
                    alignment_length=len(major_seq),
                    sequence=major_seq,
                ),
                AlleleMatch(
                    locus=locus,
                    allele_id=minor_aid,
                    identity=100.0,
                    coverage=1.0,
                    score=99.0 * mean_depth,
                    depth=mean_depth,
                    alignment_length=len(minor_seq),
                    sequence=minor_seq,
                ),
            ]

    if major_aid is not None:
        return [
            AlleleMatch(
                locus=locus,
                allele_id=major_aid,
                identity=100.0,
                coverage=1.0,
                score=100.0 * mean_depth,
                depth=mean_depth,
                alignment_length=len(major_seq),
                sequence=major_seq,
            )
        ]

    closest = _find_closest_allele(major_seq, id_to_seq)
    if closest is None:
        return []
    closest_aid, closest_id = closest
    return [
        AlleleMatch(
            locus=locus,
            allele_id=closest_aid,
            identity=closest_id,
            coverage=cov_frac,
            score=closest_id * cov_frac * mean_depth,
            depth=mean_depth,
            alignment_length=len(major_seq),
            sequence=major_seq,
        )
    ]


def _accumulate_span(
    loc_cnt: np.ndarray,
    rstart: int,
    seq_bytes: bytes,
    qual_bytes: bytes,
    qstart: int,
    length: int,
    has_qual: bool,
) -> None:
    """Vectorized base-count accumulation for one aligned read span."""
    loc_len = loc_cnt.shape[0]
    lo = 0 if rstart >= 0 else -rstart
    hi = min(length, loc_len - rstart)
    n = hi - lo
    if n <= 0:
        return
    rp0 = rstart + lo
    qp0 = qstart + lo
    bases = np.frombuffer(seq_bytes, dtype=np.uint8, count=n, offset=qp0)
    bi = _BASE_LUT[bases]
    if has_qual:
        quals = np.frombuffer(qual_bytes, dtype=np.uint8, count=n, offset=qp0)
        valid = (bi >= 0) & (quals >= _MIN_BASE_QUAL_ORD)
    else:
        valid = bi >= 0
    if not valid.any():
        return
    idx = np.flatnonzero(valid)
    loc_cnt[rp0 + idx, bi[idx]] += 1


def _stream_minimap2_pileup(
    *,
    sample: Path | tuple[Path, Path],
    rep_fasta: Path,
    rep_seqs: dict[str, str],
    threads: int,
    minimap2_bin: str,
) -> tuple[dict[str, np.ndarray], dict[str, dict[int, Counter[str]]]]:
    """Run ``minimap2 -ax sr`` against *rep_fasta* and accumulate per-locus pileups."""
    counts: dict[str, np.ndarray] = {
        locus: np.zeros((len(seq), 5), dtype=np.int32)
        for locus, seq in rep_seqs.items()
    }
    counts_by_bytes: dict[bytes, tuple[str, np.ndarray]] = {
        locus.encode("utf-8"): (locus, arr) for locus, arr in counts.items()
    }
    ins_counts: dict[str, dict[int, Counter[str]]] = {locus: {} for locus in rep_seqs}

    cmd = [
        minimap2_bin,
        "-ax",
        "sr",
        "--sam-hit-only",
        "-k",
        "15",
        "-w",
        "5",
        "--end-bonus",
        "20",
        "-t",
        str(max(1, threads)),
        "--secondary=no",
        str(rep_fasta),
    ]
    if isinstance(sample, tuple):
        cmd.extend([str(sample[0]), str(sample[1])])
    else:
        cmd.append(str(sample))

    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        bufsize=1 << 20,
    )
    assert proc.stdout is not None
    cigar_findall = _CIGAR_BYTES_RE.findall
    try:
        for raw_line in proc.stdout:
            line = raw_line.encode("utf-8") if isinstance(raw_line, str) else raw_line
            if not line or line[0] == 64:  # '@'
                continue
            cols = line.split(b"\t", 11)
            if len(cols) < 11:
                continue
            flag = int(cols[1])
            if flag & 0x904:  # unmapped | secondary | supplementary
                continue
            entry = counts_by_bytes.get(cols[2])
            if entry is None:
                continue
            rname, loc_cnt = entry
            pos = int(cols[3]) - 1
            cigar = cols[5]
            seq_bytes = cols[9]
            qual_bytes = cols[10]
            has_qual = qual_bytes != b"*" and len(qual_bytes) == len(seq_bytes)
            loc_len = loc_cnt.shape[0]
            ops = [(int(length_b), op_b) for length_b, op_b in cigar_findall(cigar)]
            rpos = pos
            qpos = 0
            last_idx = len(ops) - 1

            for op_idx, (length, op) in enumerate(ops):
                if op in (b"M", b"=", b"X"):
                    _accumulate_span(
                        loc_cnt,
                        rpos,
                        seq_bytes,
                        qual_bytes,
                        qpos,
                        length,
                        has_qual,
                    )
                    rpos += length
                    qpos += length
                elif op == b"I":
                    if 0 < rpos < loc_len:
                        ins_seq = (
                            seq_bytes[qpos : qpos + length].decode("ascii").upper()
                        )
                        ins_counts[rname].setdefault(rpos, Counter())[ins_seq] += 1
                    qpos += length
                elif op == b"D":
                    lo = max(0, rpos)
                    hi = min(loc_len, rpos + length)
                    if hi > lo:
                        loc_cnt[lo:hi, 4] += 1
                    rpos += length
                elif op == b"S":
                    if op_idx == 0 and rpos > 0:
                        back = min(length, rpos)
                        _accumulate_span(
                            loc_cnt,
                            rpos - back,
                            seq_bytes,
                            qual_bytes,
                            qpos + length - back,
                            back,
                            has_qual,
                        )
                    elif op_idx == last_idx and rpos < loc_len:
                        fwd = min(length, loc_len - rpos)
                        _accumulate_span(
                            loc_cnt,
                            rpos,
                            seq_bytes,
                            qual_bytes,
                            qpos,
                            fwd,
                            has_qual,
                        )
                    qpos += length
    finally:
        proc.stdout.close()
        stderr_bytes = proc.stderr.read() if proc.stderr is not None else b""
        if proc.stderr is not None:
            proc.stderr.close()
        rc = proc.wait()

    if rc != 0:
        stderr_text = (
            stderr_bytes
            if isinstance(stderr_bytes, str)
            else stderr_bytes.decode("utf-8", errors="replace")
        )
        raise RuntimeError(
            f"minimap2 FASTQ alignment failed (exit {rc}): {stderr_text.strip()}"
        )
    return counts, ins_counts


def _seq_diverges(seq_a: str, seq_b: str, min_diff_frac: float = 0.03) -> bool:
    if len(seq_a) != len(seq_b):
        return True
    if not seq_a:
        return False
    diffs = sum(a != b for a, b in zip(seq_a, seq_b, strict=True))
    return (diffs / len(seq_a)) >= min_diff_frac


def align_fastq_minimap2(
    sample: Path | tuple[Path, Path],
    index_path: Path,
    loci: list[str],
    *,
    threads: int = 1,
    minimap2_bin: str = "minimap2",
) -> AlignmentResult:
    """Align single-end or paired-end FASTQ reads with minimap2 and call alleles.

    Pass 1 maps reads against one modal representative per locus (avoiding
    inter-allele read splitting).  When any locus fails to obtain an exact
    match and its closest known allele diverges from the Pass-1 representative
    (e.g. a secondary phylogenetic lineage such as *L. monocytogenes* ``dat``),
    a targeted Pass 2 re-aligns only those loci against their closest allele.
    """
    sample_path = sample[0] if isinstance(sample, tuple) else sample
    sample_id = SampleInput.from_path(sample_path).sample_id
    t0 = time.perf_counter()

    alleles_fasta = index_path / "alleles.fasta"
    db_path = index_path / "fastq_exact_hashes.sqlite"
    use_sqlite = db_path.is_file() or (
        alleles_fasta.is_file()
        and alleles_fasta.stat().st_size > _MAX_IN_MEMORY_ALLELES_BYTES
    )

    if use_sqlite:
        rep_fasta = index_path / "fastq_reps.fasta"
        if rep_fasta.is_file():
            loci_set = set(loci)
            rep_seqs: dict[str, str] = {}
            rep_ids: dict[str, str] = {}
            for header, seq in iter_fasta_records(rep_fasta):
                parts = header.split()
                if parts[0] in loci_set:
                    rep_seqs[parts[0]] = seq.upper()
                    if len(parts) > 1:
                        rep_ids[parts[0]] = parts[1]
        else:
            rep_fasta, rep_seqs, rep_ids = ensure_fastq_rep_fasta(
                alleles_fasta, loci, index_dir=index_path
            )
        if not db_path.is_file():
            db_path = ensure_fastq_exact_hash_db(alleles_fasta, index_dir=index_path)

        counts, ins_counts = _stream_minimap2_pileup(
            sample=sample,
            rep_fasta=rep_fasta,
            rep_seqs=rep_seqs,
            threads=threads,
            minimap2_bin=minimap2_bin,
        )
        conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        try:
            matches: list[AlleleMatch] = []
            for locus in loci:
                loc_cnt = counts.get(locus)
                if loc_cnt is None:
                    continue
                rep_aid = rep_ids.get(locus, "1")
                loc_matches = _build_locus_matches(
                    locus=locus,
                    loc_counts=loc_cnt,
                    loc_ins=ins_counts[locus],
                    seq_to_id=_SqliteLocusLookup(conn, locus),
                    id_to_seq={rep_aid: rep_seqs[locus]},
                )
                matches.extend(loc_matches)
        finally:
            conn.close()

        return build_alignment_result(
            sample_id=sample_id,
            backend="minimap2",
            matches=matches,
            fragments=[],
            loci=loci,
            runtime_seconds=time.perf_counter() - t0,
        )

    rep_fasta, rep_seqs, _rep_ids = ensure_fastq_rep_fasta(
        alleles_fasta, loci, index_dir=index_path
    )
    seq_to_id, id_to_seq = load_allele_lookup(alleles_fasta)

    counts, ins_counts = _stream_minimap2_pileup(
        sample=sample,
        rep_fasta=rep_fasta,
        rep_seqs=rep_seqs,
        threads=threads,
        minimap2_bin=minimap2_bin,
    )

    matches_by_locus: dict[str, list[AlleleMatch]] = {}
    retry_reps: dict[str, str] = {}
    for locus in loci:
        loc_cnt = counts.get(locus)
        if loc_cnt is None:
            continue
        loc_matches = _build_locus_matches(
            locus=locus,
            loc_counts=loc_cnt,
            loc_ins=ins_counts[locus],
            seq_to_id=seq_to_id.get(locus, {}),
            id_to_seq=id_to_seq.get(locus, {}),
        )
        matches_by_locus[locus] = loc_matches
        if loc_matches and not any(
            m.identity == 100.0 and m.coverage >= 1.0 for m in loc_matches
        ):
            best_m = max(loc_matches, key=lambda m: (m.identity, m.coverage))
            cand_seq = id_to_seq.get(locus, {}).get(best_m.allele_id, "")
            if cand_seq and _seq_diverges(cand_seq, rep_seqs[locus]):
                retry_reps[locus] = cand_seq

    if retry_reps:
        with tempfile.TemporaryDirectory(prefix="gmlst_mm2_fq_p2_") as tmp_dir:
            p2_fa = Path(tmp_dir) / "retry_reps.fasta"
            with p2_fa.open("w", encoding="utf-8") as fh:
                for locus, seq in retry_reps.items():
                    fh.write(f">{locus}\n{seq}\n")
            p2_counts, p2_ins = _stream_minimap2_pileup(
                sample=sample,
                rep_fasta=p2_fa,
                rep_seqs=retry_reps,
                threads=threads,
                minimap2_bin=minimap2_bin,
            )
        for locus in retry_reps:
            p2_matches = _build_locus_matches(
                locus=locus,
                loc_counts=p2_counts[locus],
                loc_ins=p2_ins[locus],
                seq_to_id=seq_to_id.get(locus, {}),
                id_to_seq=id_to_seq.get(locus, {}),
            )
            if p2_matches:
                old_matches = matches_by_locus.get(locus, [])
                old_rank = max(
                    ((m.identity, m.coverage, m.depth or 0.0) for m in old_matches),
                    default=(0.0, 0.0, 0.0),
                )
                new_rank = max(
                    (m.identity, m.coverage, m.depth or 0.0) for m in p2_matches
                )
                if new_rank > old_rank:
                    matches_by_locus[locus] = p2_matches

    matches: list[AlleleMatch] = [
        m for locus in loci for m in matches_by_locus.get(locus, [])
    ]
    return build_alignment_result(
        sample_id=sample_id,
        backend="minimap2",
        matches=matches,
        fragments=[],
        loci=loci,
        runtime_seconds=time.perf_counter() - t0,
    )
