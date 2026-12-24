"""Vectorized minimap2 SAM streaming pileup and consensus allele builder."""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
from collections import Counter
from collections.abc import Callable, Mapping
from contextlib import suppress
from difflib import SequenceMatcher
from pathlib import Path
from typing import IO, Any

import numpy as np

from gmlst.aligners.base import AlleleMatch

_CIGAR_BYTES_RE = re.compile(rb"(\d+)([MIDNSHP=X])")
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
_BASE_BYTES = np.frombuffer(b"ACGT", dtype=np.uint8)
_MIN_BASE_QUAL_ORD = 48  # Phred Q15 (ASCII 33 + 15)
_HET_MIN_READS = 5
_HET_MIN_FRAC = 0.25
_MAX_PHASE_TIED_SITES = 4
_CLOSEST_ALLELE_CHUNK = 4096
_NEARBY_LEN_MAX_DIFF = 15
_NEARBY_LEN_TOP_N = 32
_BUCKET_MAX_POS = 100_000  # 500k int32 slots = 2 MB/bucket (<= 4 MB bincount temp)
_BUCKET_FLUSH_BASES = 262_144
_GLOBAL_FLUSH_BASES = 2_000_000  # <= ~4 MB span buffer across all buckets
_CIGAR_CACHE_MAX = 4096

# ASCII byte codes for SAM CIGAR operations
_OP_M = 77  # 'M'
_OP_EQ = 61  # '='
_OP_X = 88  # 'X'
_OP_I = 73  # 'I'
_OP_D = 68  # 'D'
_OP_N = 78  # 'N'
_OP_S = 83  # 'S'
_QUERY_CONSUMING_OPS = frozenset((_OP_M, _OP_EQ, _OP_X, _OP_I, _OP_S))
_STDERR_TAIL_BYTES = 65_536
_PROC_TERM_TIMEOUT_S = 5.0


def _read_stderr_tail(
    stderr_file: IO[bytes], max_bytes: int = _STDERR_TAIL_BYTES
) -> bytes:
    """Read at most the trailing *max_bytes* bytes from *stderr_file*."""
    stderr_file.seek(0, os.SEEK_END)
    size = stderr_file.tell()
    stderr_file.seek(max(0, size - max_bytes))
    return stderr_file.read()


def _terminate_process(proc: Any) -> None:
    """Terminate and reap a child process cleanly without hanging."""
    poll_fn = getattr(proc, "poll", None)
    is_running = True if not callable(poll_fn) else poll_fn() is None
    if is_running:
        terminate_fn = getattr(proc, "terminate", None)
        if callable(terminate_fn):
            with suppress(OSError):
                # Process may have exited between poll() and terminate().
                terminate_fn()
    wait_fn = getattr(proc, "wait", None)
    if callable(wait_fn):
        try:
            wait_fn(timeout=_PROC_TERM_TIMEOUT_S)
        except TypeError:
            # Minimal test doubles implement wait() without a timeout parameter.
            wait_fn()
        except subprocess.TimeoutExpired:
            kill_fn = getattr(proc, "kill", None)
            if callable(kill_fn):
                with suppress(OSError):
                    # Process may have exited just before SIGKILL.
                    kill_fn()
            with suppress(OSError, subprocess.TimeoutExpired):
                # Best-effort reap after SIGKILL.
                wait_fn(timeout=_PROC_TERM_TIMEOUT_S)


def find_closest_allele(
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
        if consensus.isascii():
            cons_arr = np.frombuffer(consensus.encode("ascii"), dtype=np.uint8)
            best_matches = -1
            for start in range(0, len(same_len), _CLOSEST_ALLELE_CHUNK):
                chunk = same_len[start : start + _CLOSEST_ALLELE_CHUNK]
                if len(chunk) == 1:
                    aid, seq = chunk[0]
                    if seq == consensus:
                        return aid, 100.0
                    if seq.isascii():
                        seq_arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
                        matches = int(np.count_nonzero(cons_arr == seq_arr))
                    else:
                        matches = sum(
                            a == b for a, b in zip(consensus, seq, strict=True)
                        )
                    if matches > best_matches:
                        best_matches = matches
                        best_aid = aid
                    continue
                if all(seq.isascii() for _, seq in chunk):
                    joined = "".join(seq for _, seq in chunk).encode("ascii")
                    mat = np.frombuffer(joined, dtype=np.uint8).reshape(
                        len(chunk), cons_len
                    )
                    match_counts = np.count_nonzero(mat == cons_arr, axis=1)
                    idx = int(np.argmax(match_counts))
                    top_m = int(match_counts[idx])
                    if top_m > best_matches:
                        best_matches = top_m
                        best_aid = chunk[idx][0]
                        if best_matches == cons_len:
                            return best_aid, 100.0
                else:
                    for aid, seq in chunk:
                        matches = sum(
                            a == b for a, b in zip(consensus, seq, strict=True)
                        )
                        if matches > best_matches:
                            best_matches = matches
                            best_aid = aid
                            if best_matches == cons_len:
                                return best_aid, 100.0
            if best_aid is not None:
                best_id = best_matches * 100.0 / cons_len
        else:
            best_matches = -1
            for aid, seq in same_len:
                matches = sum(a == b for a, b in zip(consensus, seq, strict=True))
                if matches > best_matches:
                    best_matches = matches
                    best_aid = aid
                    if best_matches == cons_len:
                        return best_aid, 100.0
            if best_aid is not None:
                best_id = best_matches * 100.0 / cons_len

        # When same-length alleles do not yield an exact 100% match, also
        # compare nearby-length alleles so a 1-bp indel allele with ~99.8%
        # identity beats a divergent same-length allele.
        nearby = [
            (aid, seq)
            for aid, seq in aid_map.items()
            if 0 < abs(len(seq) - cons_len) <= _NEARBY_LEN_MAX_DIFF
        ]
        nearby.sort(key=lambda item: abs(len(item[1]) - cons_len))
        for aid, seq in nearby[:_NEARBY_LEN_TOP_N]:
            upper = 200.0 * min(cons_len, len(seq)) / (cons_len + len(seq))
            if upper <= best_id:
                continue
            ident = (
                SequenceMatcher(None, consensus, seq, autojunk=False).ratio() * 100.0
            )
            if ident > best_id:
                best_id = ident
                best_aid = aid
        if best_aid is not None:
            return best_aid, best_id

    length_sorted = sorted(
        aid_map.items(), key=lambda item: abs(len(item[1]) - cons_len)
    )
    for aid, seq in length_sorted[:64]:
        upper = 200.0 * min(cons_len, len(seq)) / (cons_len + len(seq))
        if upper <= best_id:
            continue
        ident = SequenceMatcher(None, consensus, seq, autojunk=False).ratio() * 100.0
        if ident > best_id:
            best_id = ident
            best_aid = aid
    if best_aid is None:
        return None
    return best_aid, best_id


def _materialize_consensus(
    base_bytes: np.ndarray,
    keep: np.ndarray | None,
    ins_events: list[tuple[int, str]],
) -> str:
    """Convert uint8 consensus bytes plus optional deletions/insertions to str."""
    if not ins_events:
        if keep is None:
            return base_bytes.tobytes().decode("ascii")
        return base_bytes[keep].tobytes().decode("ascii")

    parts: list[str] = []
    prev = 0
    for pos, ins_str in ins_events:
        if pos > prev:
            seg = base_bytes[prev:pos]
            if keep is not None:
                seg = seg[keep[prev:pos]]
            if seg.size:
                parts.append(seg.tobytes().decode("ascii"))
        parts.append(ins_str)
        prev = pos
    if prev < base_bytes.size:
        seg = base_bytes[prev:]
        if keep is not None:
            seg = seg[keep[prev:]]
        if seg.size:
            parts.append(seg.tobytes().decode("ascii"))
    return "".join(parts)


def build_locus_matches(
    *,
    locus: str,
    loc_counts: list[list[int]] | np.ndarray,
    loc_ins: dict[int, Counter[str]],
    seq_to_id: Mapping[str, str],
    id_to_seq: dict[str, str],
) -> list[AlleleMatch]:
    """Convert per-position pileup counts for *locus* into :class:`AlleleMatch` rows."""
    arr = (
        loc_counts
        if isinstance(loc_counts, np.ndarray)
        else np.asarray(loc_counts, dtype=np.int32)
    )
    loc_len = int(arr.shape[0]) if arr.ndim >= 1 else 0
    if loc_len == 0:
        return []

    tot = arr.sum(axis=1, dtype=np.int64)
    covered = int(np.count_nonzero(tot))
    if covered == 0:
        return []

    total_depth = int(tot.sum())
    mean_depth = total_depth / loc_len
    cov_frac = covered / loc_len

    best_idx = np.argmax(arr, axis=1)
    nonzero = tot > 0
    is_base = nonzero & (best_idx < 4)

    major_bytes = np.full(loc_len, 78, dtype=np.uint8)  # 78 == ord("N")
    major_bytes[is_base] = _BASE_BYTES[best_idx[is_base]]

    has_del = bool(np.any(nonzero & (best_idx == 4)))
    keep = ((~nonzero) | (best_idx < 4)) if has_del else None

    ins_events: list[tuple[int, str]] = []
    if loc_ins:
        for pos in sorted(loc_ins):
            if 0 <= pos < loc_len:
                pos_cov = int(tot[pos])
                if pos_cov > 0 and loc_ins[pos]:
                    top_ins, top_cnt = loc_ins[pos].most_common(1)[0]
                    if top_cnt > pos_cov * 0.5:
                        ins_events.append((pos, top_ins))

    major_seq = _materialize_consensus(major_bytes, keep, ins_events)
    major_aid = seq_to_id.get(major_seq)

    # Identify heterozygous positions using a vectorized necessary condition:
    # sum of the 3 non-major ACGT bases >= _HET_MIN_READS and >= 25% of tot.
    best_cnt = arr[np.arange(loc_len), best_idx]
    rem = (tot - arr[:, 4]) - best_cnt
    het_cand_mask = is_base & (rem >= _HET_MIN_READS) & (rem >= tot * _HET_MIN_FRAC)
    het_updates: list[tuple[int, int, bool]] = []
    if het_cand_mask.any():
        for pos_i in np.flatnonzero(het_cand_mask):
            p = int(pos_i)
            b = int(best_idx[p])
            t = int(tot[p])
            second_cnt = -1
            second_idx = 0
            for j in range(4):
                if j == b:
                    continue
                cnt_j = int(arr[p, j])
                if cnt_j > second_cnt:
                    second_cnt = cnt_j
                    second_idx = j
            if second_cnt >= _HET_MIN_READS and second_cnt / t >= _HET_MIN_FRAC:
                is_tied = second_cnt == int(arr[p, b])
                het_updates.append((p, int(_BASE_BYTES[second_idx]), is_tied))

    if het_updates:
        minor_bytes = major_bytes.copy()
        for p, mb, _is_tied in het_updates:
            minor_bytes[p] = mb
        minor_seq = _materialize_consensus(minor_bytes, keep, ins_events)
        minor_aid = seq_to_id.get(minor_seq)
        if major_aid is not None and minor_aid is not None and major_aid != minor_aid:
            return [
                AlleleMatch(
                    locus=locus,
                    allele_id=major_aid,
                    identity=100.0,
                    coverage=cov_frac,
                    score=100.0 * cov_frac * mean_depth,
                    depth=mean_depth,
                    alignment_length=len(major_seq),
                    sequence=major_seq,
                ),
                AlleleMatch(
                    locus=locus,
                    allele_id=minor_aid,
                    identity=100.0,
                    coverage=cov_frac,
                    score=99.0 * cov_frac * mean_depth,
                    depth=mean_depth,
                    alignment_length=len(minor_seq),
                    sequence=minor_seq,
                ),
            ]

        tied_positions = [p for p, _mb, is_tied in het_updates if is_tied]
        if tied_positions and len(het_updates) >= 2:
            # Exact 50/50 ties have arbitrary alphabetical tie-breaking from
            # np.argmax. When multiple het sites exist, probe alternative phase
            # assignments of tied sites for a known allele pair; if none match,
            # mask tied sites to 'N' instead of fabricating a chimeric allele.
            all_tied = len(tied_positions) == len(het_updates)
            free_tied = tied_positions[1:] if all_tied else tied_positions
            if len(free_tied) <= _MAX_PHASE_TIED_SITES:
                for mask in range(1, 1 << len(free_tied)):
                    cand_a = major_bytes.copy()
                    cand_b = minor_bytes.copy()
                    for bit_idx, pos in enumerate(free_tied):
                        if mask & (1 << bit_idx):
                            cand_a[pos], cand_b[pos] = cand_b[pos], cand_a[pos]
                    seq_a = _materialize_consensus(cand_a, keep, ins_events)
                    aid_a = seq_to_id.get(seq_a)
                    if aid_a is None:
                        continue
                    seq_b = _materialize_consensus(cand_b, keep, ins_events)
                    aid_b = seq_to_id.get(seq_b)
                    if aid_b is not None and aid_a != aid_b:
                        return [
                            AlleleMatch(
                                locus=locus,
                                allele_id=aid_a,
                                identity=100.0,
                                coverage=cov_frac,
                                score=100.0 * cov_frac * mean_depth,
                                depth=mean_depth,
                                alignment_length=len(seq_a),
                                sequence=seq_a,
                            ),
                            AlleleMatch(
                                locus=locus,
                                allele_id=aid_b,
                                identity=100.0,
                                coverage=cov_frac,
                                score=99.0 * cov_frac * mean_depth,
                                depth=mean_depth,
                                alignment_length=len(seq_b),
                                sequence=seq_b,
                            ),
                        ]

            for pos in tied_positions:
                major_bytes[pos] = 78  # ord("N")
            major_seq = _materialize_consensus(major_bytes, keep, ins_events)
            major_aid = seq_to_id.get(major_seq)

    if major_aid is not None:
        return [
            AlleleMatch(
                locus=locus,
                allele_id=major_aid,
                identity=100.0,
                coverage=cov_frac,
                score=100.0 * cov_frac * mean_depth,
                depth=mean_depth,
                alignment_length=len(major_seq),
                sequence=major_seq,
            )
        ]

    closest = find_closest_allele(major_seq, id_to_seq)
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
    if qp0 < 0 or qp0 + n > len(seq_bytes):
        return
    if has_qual and qp0 + n > len(qual_bytes):
        has_qual = False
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


def _pack_locus_buckets(
    rep_seqs: dict[str, str],
) -> tuple[
    list[np.ndarray],
    dict[str, np.ndarray],
    dict[bytes, tuple[str, int, int, int, np.ndarray]],
]:
    """Pack per-locus count arrays into contiguous fixed-budget bucket buffers."""
    bucket_specs: list[list[tuple[str, int]]] = []
    cur_spec: list[tuple[str, int]] = []
    cur_pos = 0
    for locus, seq in rep_seqs.items():
        loc_len = len(seq)
        if cur_spec and cur_pos + loc_len > _BUCKET_MAX_POS:
            bucket_specs.append(cur_spec)
            cur_spec = [(locus, loc_len)]
            cur_pos = loc_len
        else:
            cur_spec.append((locus, loc_len))
            cur_pos += loc_len
    if cur_spec:
        bucket_specs.append(cur_spec)

    bucket_flats: list[np.ndarray] = []
    counts: dict[str, np.ndarray] = {}
    locus_info: dict[bytes, tuple[str, int, int, int, np.ndarray]] = {}
    for bid, spec in enumerate(bucket_specs):
        total_pos = sum(loc_len for _, loc_len in spec)
        flat = np.zeros(total_pos * 5, dtype=np.int32)
        bucket_flats.append(flat)
        rel_pos = 0
        for locus, loc_len in spec:
            view = flat[rel_pos * 5 : (rel_pos + loc_len) * 5].reshape(loc_len, 5)
            counts[locus] = view
            locus_info[locus.encode("utf-8")] = (locus, bid, rel_pos, loc_len, view)
            rel_pos += loc_len
    return bucket_flats, counts, locus_info


def _flush_bucket(
    flat: np.ndarray,
    seq_chunks: list[bytes],
    qual_chunks: list[bytes],
    starts: list[int],
    lengths: list[int],
    tot_bases: int,
) -> None:
    """Vectorized bincount flush of buffered quality-checked read spans."""
    if not starts:
        return
    sb = np.frombuffer(b"".join(seq_chunks), dtype=np.uint8)
    qb = np.frombuffer(b"".join(qual_chunks), dtype=np.uint8)
    bi = _BASE_LUT[sb]
    valid = (bi >= 0) & (qb >= _MIN_BASE_QUAL_ORD)
    if valid.any():
        lens = np.array(lengths, dtype=np.int32)
        ends = np.cumsum(lens)
        rpos = np.arange(tot_bases, dtype=np.int32) + np.repeat(
            np.array(starts, dtype=np.int32) - (ends - lens), lens
        )
        fidx = rpos[valid] * 5 + bi[valid]
        bc = np.bincount(fidx)
        flat[: bc.size] += bc
    seq_chunks.clear()
    qual_chunks.clear()
    starts.clear()
    lengths.clear()


def _stream_sam_pileup(
    *,
    cmd: list[str],
    rep_seqs: dict[str, str],
    popen_fn: Callable[..., Any],
    tool_name: str,
) -> tuple[dict[str, np.ndarray], dict[str, dict[int, Counter[str]]]]:
    """Stream SAM from one alignment subprocess into per-locus pileup counts."""
    bucket_flats, counts, locus_info = _pack_locus_buckets(rep_seqs)
    n_buckets = len(bucket_flats)
    b_seq: list[list[bytes]] = [[] for _ in range(n_buckets)]
    b_qual: list[list[bytes]] = [[] for _ in range(n_buckets)]
    b_starts: list[list[int]] = [[] for _ in range(n_buckets)]
    b_lens: list[list[int]] = [[] for _ in range(n_buckets)]
    b_tot = [0] * n_buckets
    buffered_bases = 0
    ins_counts: dict[str, dict[int, Counter[str]]] = {}

    def _queue_span(
        bid: int,
        rel_pos: int,
        loc_len: int,
        loc_cnt: np.ndarray,
        rstart: int,
        seq_bytes: bytes,
        qual_bytes: bytes,
        qstart: int,
        length: int,
        has_qual: bool,
    ) -> None:
        nonlocal buffered_bases
        lo = 0 if rstart >= 0 else -rstart
        hi = min(length, loc_len - rstart)
        n = hi - lo
        if n <= 0:
            return
        qp0 = qstart + lo
        qp1 = qp0 + n
        if qp0 < 0 or qp1 > len(seq_bytes):
            return
        if has_qual and qp1 > len(qual_bytes):
            has_qual = False
        if not has_qual:
            _accumulate_span(
                loc_cnt, rstart, seq_bytes, qual_bytes, qstart, length, False
            )
            return
        if qp0 == 0 and n == len(seq_bytes) and n == len(qual_bytes):
            b_seq[bid].append(seq_bytes)
            b_qual[bid].append(qual_bytes)
        else:
            b_seq[bid].append(seq_bytes[qp0:qp1])
            b_qual[bid].append(qual_bytes[qp0:qp1])
        b_starts[bid].append(rel_pos + rstart + lo)
        b_lens[bid].append(n)
        b_tot[bid] += n
        buffered_bases += n
        if b_tot[bid] >= _BUCKET_FLUSH_BASES:
            flushed = b_tot[bid]
            _flush_bucket(
                bucket_flats[bid],
                b_seq[bid],
                b_qual[bid],
                b_starts[bid],
                b_lens[bid],
                flushed,
            )
            b_tot[bid] = 0
            buffered_bases -= flushed
        elif buffered_bases >= _GLOBAL_FLUSH_BASES:
            # Flush the largest bucket so total span buffer stays bounded.
            max_bid = max(range(n_buckets), key=b_tot.__getitem__)
            flushed = b_tot[max_bid]
            if flushed > 0:
                _flush_bucket(
                    bucket_flats[max_bid],
                    b_seq[max_bid],
                    b_qual[max_bid],
                    b_starts[max_bid],
                    b_lens[max_bid],
                    flushed,
                )
                b_tot[max_bid] = 0
                buffered_bases -= flushed

    tmp_root = os.getenv("GMLST_TMPDIR") or None
    if tmp_root is not None and not Path(tmp_root).is_dir():
        tmp_root = None

    cigar_findall = _CIGAR_BYTES_RE.findall
    cigar_cache: dict[bytes, tuple[tuple[tuple[int, int], ...], int]] = {}
    info_get = locus_info.get
    stderr_bytes: bytes | str = b""
    rc = 0
    aborted = False

    with tempfile.TemporaryFile(mode="w+b", dir=tmp_root) as stderr_file:
        proc = popen_fn(
            cmd,
            stdout=subprocess.PIPE,
            stderr=stderr_file,
            bufsize=1 << 20,
        )
        assert proc.stdout is not None
        try:
            for raw_line in proc.stdout:
                line = (
                    raw_line.encode("utf-8") if isinstance(raw_line, str) else raw_line
                )
                if not line or line[0] == 64:  # '@'
                    continue
                cols = line.split(b"\t", 11)
                if len(cols) < 11:
                    continue
                if int(cols[1]) & 0x904:  # unmapped | secondary | supplementary
                    continue
                entry = info_get(cols[2])
                if entry is None:
                    continue
                rname, bid, rel_pos, loc_len, loc_cnt = entry
                pos = int(cols[3]) - 1
                cigar = cols[5]
                seq_bytes = cols[9]
                if not cigar or cigar == b"*" or not seq_bytes or seq_bytes == b"*":
                    continue
                qual_bytes = cols[10]
                if len(cols) == 11:
                    qual_bytes = qual_bytes.rstrip(b"\r\n")
                has_qual = qual_bytes != b"*" and len(qual_bytes) == len(seq_bytes)

                cached_cigar = cigar_cache.get(cigar)
                if cached_cigar is None:
                    ops = tuple(
                        (int(length_b), op_b[0])
                        for length_b, op_b in cigar_findall(cigar)
                    )
                    q_span = sum(
                        op_len
                        for op_len, op_code in ops
                        if op_code in _QUERY_CONSUMING_OPS
                    )
                    cached_cigar = (ops, q_span)
                    if len(cigar_cache) >= _CIGAR_CACHE_MAX:
                        cigar_cache.clear()
                    cigar_cache[cigar] = cached_cigar
                ops, q_span = cached_cigar
                if not ops or len(seq_bytes) < q_span:
                    continue

                if len(ops) == 1:
                    length, op = ops[0]
                    if op in (_OP_M, _OP_EQ, _OP_X):
                        _queue_span(
                            bid,
                            rel_pos,
                            loc_len,
                            loc_cnt,
                            pos,
                            seq_bytes,
                            qual_bytes,
                            0,
                            length,
                            has_qual,
                        )
                        continue

                rpos = pos
                qpos = 0
                last_idx = len(ops) - 1
                for op_idx, (length, op) in enumerate(ops):
                    if op in (_OP_M, _OP_EQ, _OP_X):
                        _queue_span(
                            bid,
                            rel_pos,
                            loc_len,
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
                    elif op == _OP_I:
                        if 0 < rpos < loc_len and qpos + length <= len(seq_bytes):
                            ins_seq = (
                                seq_bytes[qpos : qpos + length]
                                .decode("ascii", errors="replace")
                                .upper()
                            )
                            ins_counts.setdefault(rname, {}).setdefault(
                                rpos, Counter()
                            )[ins_seq] += 1
                        qpos += length
                    elif op == _OP_D:
                        lo = max(0, rpos)
                        hi = min(loc_len, rpos + length)
                        if hi > lo:
                            loc_cnt[lo:hi, 4] += 1
                        rpos += length
                    elif op == _OP_N:
                        rpos += length
                    elif op == _OP_S:
                        if op_idx == 0 and rpos > 0:
                            back = min(length, rpos)
                            _queue_span(
                                bid,
                                rel_pos,
                                loc_len,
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
                            _queue_span(
                                bid,
                                rel_pos,
                                loc_len,
                                loc_cnt,
                                rpos,
                                seq_bytes,
                                qual_bytes,
                                qpos,
                                fwd,
                                has_qual,
                            )
                        qpos += length
        except BaseException:
            aborted = True
            raise
        finally:
            with suppress(OSError):
                # Pipe may already be closed on process exit.
                proc.stdout.close()
            if aborted:
                if proc.stderr is not None:
                    with suppress(OSError):
                        # Avoid blocking on stderr.read() during aborted teardown.
                        proc.stderr.close()
                _terminate_process(proc)
            else:
                if proc.stderr is not None:
                    try:
                        stderr_bytes = proc.stderr.read()
                    finally:
                        with suppress(OSError):
                            # Ignore close errors after draining mock stderr.
                            proc.stderr.close()
                rc = proc.wait()
                if rc != 0 and not stderr_bytes:
                    stderr_bytes = _read_stderr_tail(stderr_file)

    if rc != 0:
        stderr_text = (
            stderr_bytes
            if isinstance(stderr_bytes, str)
            else stderr_bytes.decode("utf-8", errors="replace")
        )
        raise RuntimeError(
            f"{tool_name} FASTQ alignment failed (exit {rc}): {stderr_text.strip()}"
        )

    for bid in range(n_buckets):
        if b_tot[bid] > 0:
            _flush_bucket(
                bucket_flats[bid],
                b_seq[bid],
                b_qual[bid],
                b_starts[bid],
                b_lens[bid],
                b_tot[bid],
            )
            b_tot[bid] = 0
    return counts, ins_counts


def stream_minimap2_pileup(
    *,
    sample: Path | tuple[Path, Path],
    rep_fasta: Path,
    rep_seqs: dict[str, str],
    threads: int,
    minimap2_bin: str,
    popen_fn: Callable[..., Any] = subprocess.Popen,
) -> tuple[dict[str, np.ndarray], dict[str, dict[int, Counter[str]]]]:
    """Run ``minimap2 -ax sr`` against *rep_fasta* and accumulate per-locus pileups."""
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
    return _stream_sam_pileup(
        cmd=cmd,
        rep_seqs=rep_seqs,
        popen_fn=popen_fn,
        tool_name="minimap2",
    )


def stream_strobealign_pileup(
    *,
    sample: Path | tuple[Path, Path],
    rep_fasta: Path,
    rep_seqs: dict[str, str],
    threads: int,
    strobealign_bin: str = "strobealign",
    read_length: int | None = None,
    use_index: bool = False,
    secondary_max: int | None = None,
    mcs: str | None = None,
    eqx: bool = False,
    profile: str | None = None,
    popen_fn: Callable[..., Any] = subprocess.Popen,
) -> tuple[dict[str, np.ndarray], dict[str, dict[int, Counter[str]]]]:
    """Run ``strobealign`` against *rep_fasta* and accumulate per-locus pileups."""
    cmd = [strobealign_bin]
    if use_index:
        cmd.append("--use-index")
    cmd.extend(["-t", str(max(1, threads)), "-U"])
    if read_length is not None:
        cmd.extend(["-r", str(read_length)])
    if profile is not None:
        cmd.extend(["-P", profile])
    if mcs is not None:
        cmd.extend(["--mcs", mcs])
    if secondary_max is not None:
        cmd.extend(["-N", str(secondary_max)])
    if eqx:
        cmd.append("--eqx")
    cmd.append(str(rep_fasta))
    if isinstance(sample, tuple):
        cmd.extend([str(sample[0]), str(sample[1])])
    else:
        cmd.append(str(sample))
    return _stream_sam_pileup(
        cmd=cmd,
        rep_seqs=rep_seqs,
        popen_fn=popen_fn,
        tool_name="strobealign",
    )


def stream_minibwa_pileup(
    *,
    sample: Path | tuple[Path, Path],
    index_prefix: Path,
    rep_seqs: dict[str, str],
    threads: int,
    minibwa_bin: str = "minibwa",
    preset: str = "adap",
    secondary_max: int | None = None,
    eqx: bool = False,
    popen_fn: Callable[..., Any] = subprocess.Popen,
) -> tuple[dict[str, np.ndarray], dict[str, dict[int, Counter[str]]]]:
    """Run ``minibwa map`` against a prebuilt FM-index and accumulate pileups."""
    cmd = [minibwa_bin, "map", "-t", str(max(1, threads)), "-u", "-x", preset]
    if secondary_max is not None:
        cmd.append(f"--outn={secondary_max}")
    if eqx:
        cmd.append("--eqx")
    cmd.append(str(index_prefix))
    if isinstance(sample, tuple):
        cmd.extend([str(sample[0]), str(sample[1])])
    else:
        cmd.append(str(sample))
    return _stream_sam_pileup(
        cmd=cmd,
        rep_seqs=rep_seqs,
        popen_fn=popen_fn,
        tool_name="minibwa",
    )
