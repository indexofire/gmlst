"""Vectorized minimap2 SAM streaming pileup and consensus allele builder."""

from __future__ import annotations

import re
import subprocess
from collections import Counter
from collections.abc import Callable, Mapping
from difflib import SequenceMatcher
from pathlib import Path
from typing import Any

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
_BASES = "ACGT"
_MIN_BASE_QUAL_ORD = 48  # Phred Q15 (ASCII 33 + 15)
_HET_MIN_READS = 5
_HET_MIN_FRAC = 0.25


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
        for aid, seq in same_len:
            matches = sum(a == b for a, b in zip(consensus, seq, strict=True))
            ident = matches * 100.0 / cons_len
            if ident > best_id:
                best_id = ident
                best_aid = aid
        if best_aid is not None:
            return best_aid, best_id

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


def build_locus_matches(
    *,
    locus: str,
    loc_counts: list[list[int]] | np.ndarray,
    loc_ins: dict[int, Counter[str]],
    seq_to_id: Mapping[str, str],
    id_to_seq: dict[str, str],
) -> list[AlleleMatch]:
    """Convert per-position pileup counts for *locus* into :class:`AlleleMatch` rows."""
    rows: list[list[int]] = (
        loc_counts.tolist() if isinstance(loc_counts, np.ndarray) else loc_counts
    )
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

    proc = popen_fn(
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
                        loc_cnt, rpos, seq_bytes, qual_bytes, qpos, length, has_qual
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
                            loc_cnt, rpos, seq_bytes, qual_bytes, qpos, fwd, has_qual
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
