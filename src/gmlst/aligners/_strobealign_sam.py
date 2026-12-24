"""Fast streaming SAM parsing for the strobealign assembly backend."""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
from collections.abc import Callable, Iterable, Iterator
from contextlib import suppress
from pathlib import Path
from typing import Any

from gmlst._gseek_parsers import split_cached
from gmlst.aligners._minimap2_fastq_pileup import (
    _read_stderr_tail,
    _terminate_process,
)
from gmlst.aligners.base import AlleleMatch

_CIGAR_RE = re.compile(rb"(\d+)([MIDNSHP=X])")
_CIGAR_CACHE_MAX = 4096
_MAX_FRAGMENTS_PER_LOCUS = 100

# (query_consumed, ref_consumed, aligned_columns, leading_soft, trailing_soft,
#  leading_hard, trailing_hard, eq_matches, eq_mismatches)
_CigarSummary = tuple[int, int, int, int, int, int, int, int, int]


def _summarize_cigar(cigar: bytes) -> _CigarSummary:
    query_consumed = ref_consumed = aligned = 0
    lead_soft = trail_soft = lead_hard = trail_hard = 0
    eq_matches = eq_mismatches = 0
    in_leading = True
    pos = 0
    for match in _CIGAR_RE.finditer(cigar):
        if match.start() != pos:
            raise ValueError("invalid CIGAR")
        pos = match.end()
        length = int(match.group(1))
        op = match.group(2)
        if op in (b"M", b"=", b"X"):
            query_consumed += length
            ref_consumed += length
            aligned += length
            if op == b"=":
                eq_matches += length
            elif op == b"X":
                eq_mismatches += length
            in_leading = False
            trail_soft = trail_hard = 0
        elif op == b"I":
            query_consumed += length
            in_leading = False
            trail_soft = trail_hard = 0
        elif op in (b"D", b"N"):
            ref_consumed += length
            in_leading = False
            trail_soft = trail_hard = 0
        elif op == b"S":
            query_consumed += length
            if in_leading:
                lead_soft += length
            trail_soft += length
        elif op == b"H":
            if in_leading:
                lead_hard += length
            trail_hard += length
        elif op == b"P":
            in_leading = False
            trail_soft = trail_hard = 0
    if pos != len(cigar):
        raise ValueError("invalid CIGAR")
    return (
        query_consumed,
        ref_consumed,
        aligned,
        lead_soft,
        trail_soft,
        lead_hard,
        trail_hard,
        eq_matches,
        eq_mismatches,
    )


def iter_sam_command(
    cmd: list[str],
    *,
    popen_fn: Callable[..., Any] = subprocess.Popen,
    tool_name: str = "strobealign",
) -> Iterator[bytes]:
    """Yield raw SAM stdout lines, raising on non-zero exit with stderr tail."""
    tmp_root = os.getenv("GMLST_TMPDIR") or None
    if tmp_root is not None and not Path(tmp_root).is_dir():
        tmp_root = None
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
            yield from proc.stdout
        except BaseException:
            aborted = True
            raise
        finally:
            with suppress(OSError):
                proc.stdout.close()
            if aborted:
                if proc.stderr is not None:
                    with suppress(OSError):
                        proc.stderr.close()
                _terminate_process(proc)
            else:
                if proc.stderr is not None:
                    try:
                        stderr_bytes = proc.stderr.read()
                    finally:
                        with suppress(OSError):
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
            f"{tool_name} alignment failed (exit {rc}): {stderr_text.strip()}"
        )


def parse_strobealign_sam(
    lines: Iterable[bytes | str],
    loci: list[str],
    *,
    secondary_mode: str = "no",
    target_lengths: dict[str, int] | None = None,
) -> list[AlleleMatch]:
    """Parse streaming strobealign SAM rows into raw :class:`AlleleMatch` hits.

    Strobealign maps allele query sequences against the sample assembly target.
    ``query_contig``/``query_start``/``query_end`` carry the sample contig
    coordinates; ``allele_start``/``allele_end``/``allele_length`` carry the
    allele coordinates, matching the PAF/MUMmer FASTA conventions.
    """
    loci_set = set(loci)
    cigar_cache: dict[bytes, _CigarSummary] = {}
    frags: list[AlleleMatch] = []

    for raw_line in lines:
        line = (
            raw_line.encode("utf-8") if isinstance(raw_line, str) else raw_line
        ).rstrip(b"\r\n")
        if not line:
            continue
        if line[0] == 64:  # '@' header: record @SQ target lengths when present
            if target_lengths is not None and line.startswith(b"@SQ\t"):
                name = length = None
                for field in line.split(b"\t")[1:]:
                    if field.startswith(b"SN:"):
                        name = field[3:].decode("utf-8", errors="replace")
                    elif field.startswith(b"LN:"):
                        with suppress(ValueError):
                            length = int(field[3:])
                if name is not None and length is not None:
                    target_lengths[name] = length
            continue

        cols = line.split(b"\t", 11)
        if len(cols) < 11:
            continue
        try:
            flag = int(cols[1])
        except ValueError:
            continue
        if flag & 0x4:
            continue
        target_id = cols[2]
        if target_id == b"*":
            continue
        if secondary_mode == "no" and (flag & 0x100):
            continue
        try:
            pos = int(cols[3])
        except ValueError:
            continue
        cigar = cols[5]
        if not cigar or cigar == b"*":
            continue
        seq = cols[9]
        if not seq or seq == b"*":
            continue

        query_id = cols[0].decode("utf-8", errors="replace")
        locus, allele_id = split_cached(query_id)
        if locus not in loci_set:
            continue

        summary = cigar_cache.get(cigar)
        if summary is None:
            try:
                summary = _summarize_cigar(cigar)
            except ValueError:
                continue
            if len(cigar_cache) >= _CIGAR_CACHE_MAX:
                cigar_cache.clear()
            cigar_cache[cigar] = summary
        (
            _qcons,
            ref_consumed,
            aligned_cols,
            lead_soft,
            trail_soft,
            lead_hard,
            trail_hard,
            eq_matches,
            eq_mismatches,
        ) = summary
        query_length = len(seq) + lead_hard + trail_hard
        if flag & 0x10:
            qstart = trail_hard + trail_soft
            qend = query_length - (lead_soft + lead_hard)
        else:
            qstart = lead_hard + lead_soft
            qend = query_length - (trail_soft + trail_hard)
        qstart = max(0, min(qstart, query_length))
        qend = max(qstart, min(qend, query_length))
        coverage = ((qend - qstart) / query_length) if query_length > 0 else 0.0

        nm: int | None = None
        as_score: float | None = None
        if len(cols) > 11:
            for tag in cols[11].split(b"\t"):
                if tag.startswith(b"NM:i:"):
                    try:
                        nm = int(tag[5:])
                    except ValueError:
                        nm = None
                elif tag.startswith(b"AS:i:"):
                    try:
                        as_score = float(tag[5:])
                    except ValueError:
                        as_score = None

        if aligned_cols > 0 and nm is not None:
            identity = 100.0 * max(0, aligned_cols - nm) / aligned_cols
        elif aligned_cols > 0 and (eq_matches or eq_mismatches):
            identity = 100.0 * eq_matches / aligned_cols
        else:
            identity = 0.0
        target_start = pos - 1 if pos > 0 else 0
        target_end = target_start + ref_consumed
        contig = target_id.decode("utf-8", errors="replace")
        frags.append(
            AlleleMatch(
                locus=locus,
                allele_id=allele_id,
                identity=identity,
                coverage=coverage,
                strand="-" if flag & 0x10 else "+",
                alignment_length=aligned_cols,
                score=(as_score if as_score is not None else identity * coverage),
                query_contig=contig,
                query_contig_length=(
                    target_lengths.get(contig) if target_lengths is not None else None
                ),
                query_start=target_start,
                query_end=target_end,
                allele_length=query_length,
                allele_start=qstart,
                allele_end=qend,
            )
        )
    return frags


def cap_and_select_fragments(
    frags: list[AlleleMatch],
) -> tuple[list[AlleleMatch], list[AlleleMatch]]:
    """Return ``(best_per_allele, capped_fragments)`` preserving first-seen order."""
    best: dict[tuple[str, str], AlleleMatch] = {}
    grouped: dict[str, list[AlleleMatch]] = {}
    for frag in frags:
        key = (frag.locus, frag.allele_id)
        prev = best.get(key)
        if (
            prev is None
            or frag.identity > prev.identity
            or (frag.identity == prev.identity and frag.coverage > prev.coverage)
        ):
            best[key] = frag
        grouped.setdefault(frag.locus, []).append(frag)
    capped: list[AlleleMatch] = []
    for locus_frags in grouped.values():
        locus_frags.sort(key=lambda f: (f.identity, f.alignment_length), reverse=True)
        capped.extend(locus_frags[:_MAX_FRAGMENTS_PER_LOCUS])
    return list(best.values()), capped
