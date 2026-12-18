"""WP-J P1.2 regression and behavioral tests for aligner backends and fast parsers."""

from __future__ import annotations

import contextlib
import gzip
import io
import os
import shutil
import sqlite3
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import pytest
from gseek.model import AlignmentRecord
from gseek.types import Strand

from gmlst._gseek_parsers import (
    _revcomp,
    parse_kma_res_fast,
    parse_minimap2_paf_fast,
)
from gmlst.aligners import _kma_consensus as kc
from gmlst.aligners import _minimap2_fastq as mm2_fq
from gmlst.aligners import _minimap2_fastq_index as mm2_idx
from gmlst.aligners import _minimap2_fastq_pileup as mm2_pileup
from gmlst.aligners import blastn as blastn_mod
from gmlst.aligners import get_aligner
from gmlst.aligners import kma as kma_mod
from gmlst.aligners import minimap2 as mm2_mod
from gmlst.aligners import nucmer as nucmer_mod
from gmlst.aligners.base import AlleleMatch
from gmlst.aligners.blastn import BlastnAligner
from gmlst.aligners.kma import KmaAligner
from gmlst.aligners.minimap2 import Minimap2Aligner
from gmlst.aligners.nucmer import NucmerAligner

# ---------------------------------------------------------------------------
# 1. minimap2 FASTQ index invalidation & SQLite URI escaping
# ---------------------------------------------------------------------------


class _StaticSamProc:
    """Minimal mock subprocess returning fixed SAM text."""

    def __init__(self, payload: str | bytes, rc: int = 0, stderr: str = "") -> None:
        self.stdout: Any = (
            io.BytesIO(payload) if isinstance(payload, bytes) else io.StringIO(payload)
        )
        self.stderr: Any = io.StringIO(stderr) if stderr else None
        self._rc = rc

    def wait(self, timeout: float | None = None) -> int:
        return self._rc


def test_fastq_sqlite_rebuilds_when_alleles_fasta_updates(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    alleles_fa = index_dir / "alleles.fasta"
    seq1 = "ACGT" * 10
    seq2 = "TGCA" * 10
    seq3 = "GGCC" * 10
    alleles_fa.write_text(f">abc_1\n{seq1}\n", encoding="utf-8")

    # Prebuild v1 rep FASTA + SQLite DB so use_sqlite=True is active.
    rep_fa, rep_seqs, _ = mm2_idx.ensure_fastq_rep_fasta(
        alleles_fa, ["abc"], index_dir=index_dir
    )
    db_path = mm2_idx.ensure_fastq_exact_hash_db(alleles_fa, index_dir=index_dir)
    assert rep_seqs == {"abc": seq1}

    # Overwrite alleles.fasta with a new allele (different size; force newer mtime too).
    alleles_fa.write_text(
        f">abc_1\n{seq1}\n>abc_2\n{seq2}\n>abc_3\n{seq3}\n",
        encoding="utf-8",
    )
    future_ns = (
        max(rep_fa.stat().st_mtime_ns, db_path.stat().st_mtime_ns) + 2_000_000_000
    )
    os.utime(alleles_fa, ns=(future_ns, future_ns))

    sam_lines = [
        f"r{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{seq3}\t{'I' * 40}" for i in range(10)
    ]
    monkeypatch.setattr(
        mm2_fq.subprocess,
        "Popen",
        lambda *_a, **_k: _StaticSamProc("\n".join(sam_lines) + "\n"),
    )

    fq = tmp_path / "sample_R1.fastq"
    fq.write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")
    res = mm2_fq.align_fastq_minimap2(fq, index_dir, ["abc"], threads=1)
    assert len(res.matches) == 1
    assert res.matches[0].allele_id == "3"
    assert res.matches[0].identity == 100.0
    assert res.matches[0].coverage == 1.0


def test_fastq_index_detects_same_mtime_size_change_and_corrupt_db(
    tmp_path: Path,
) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    alleles_fa = index_dir / "alleles.fasta"
    seq1 = "ACGT" * 10
    seq2 = "CGTA" * 10
    alleles_fa.write_text(f">loc_1\n{seq1}\n", encoding="utf-8")
    fixed_ns = alleles_fa.stat().st_mtime_ns

    mm2_idx.ensure_fastq_rep_fasta(alleles_fa, ["loc"], index_dir=index_dir)
    db_path = mm2_idx.ensure_fastq_exact_hash_db(alleles_fa, index_dir=index_dir)

    # Rewrite alleles.fasta with additional alleles while preserving the exact mtime.
    alleles_fa.write_text(
        f">loc_1\n{seq1}\n>loc_2\n{seq2}\n>loc_3\n{seq2}\n",
        encoding="utf-8",
    )
    os.utime(alleles_fa, ns=(fixed_ns, fixed_ns))

    _rep_fa, rep_seqs, _ = mm2_idx.ensure_fastq_rep_fasta(
        alleles_fa, ["loc"], index_dir=index_dir
    )
    db_path = mm2_idx.ensure_fastq_exact_hash_db(alleles_fa, index_dir=index_dir)
    assert rep_seqs == {"loc": seq1}

    conn = sqlite3.connect(mm2_idx.sqlite_readonly_uri(db_path), uri=True)
    try:
        lookup = mm2_idx.SqliteLocusLookup(conn, "loc")
        assert bool(lookup) is True
        assert bool(mm2_idx.SqliteLocusLookup(conn, "missing")) is False
        assert lookup.get(seq2) == "2"
    finally:
        conn.close()

    # Corrupt DB (0 bytes) must be rebuilt cleanly even if newer than alleles.fasta.
    db_path.write_bytes(b"")
    db_path = mm2_idx.ensure_fastq_exact_hash_db(alleles_fa, index_dir=index_dir)
    conn = sqlite3.connect(mm2_idx.sqlite_readonly_uri(db_path), uri=True)
    try:
        assert mm2_idx.SqliteLocusLookup(conn, "loc").get(seq1) == "1"
    finally:
        conn.close()


def test_fastq_sqlite_uri_escapes_special_characters_and_prebuilt_missing_rep_raises(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    special_dir = tmp_path / "scheme#1?v=2%20test space"
    special_dir.mkdir(parents=True)
    alleles_fa = special_dir / "alleles.fasta"
    seq1 = "ACGT" * 10
    alleles_fa.write_text(f">abc_7\n{seq1}\n", encoding="utf-8")

    # Prebuild rep FASTA + SQLite DB, then remove alleles.fasta for prebuilt mode.
    mm2_idx.ensure_fastq_rep_fasta(alleles_fa, ["abc"], index_dir=special_dir)
    mm2_idx.ensure_fastq_exact_hash_db(alleles_fa, index_dir=special_dir)
    alleles_fa.unlink()

    sam_lines = [
        f"r{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{seq1}\t{'I' * 40}" for i in range(8)
    ]
    monkeypatch.setattr(
        mm2_fq.subprocess,
        "Popen",
        lambda *_a, **_k: _StaticSamProc("\n".join(sam_lines) + "\n"),
    )
    fq = tmp_path / "reads_R1.fastq"
    fq.write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")

    res = mm2_fq.align_fastq_minimap2(fq, special_dir, ["abc"], threads=1)
    assert len(res.matches) == 1
    assert res.matches[0].allele_id == "7"
    assert res.matches[0].identity == 100.0

    # Removing fastq_reps.fasta without alleles.fasta must raise FileNotFoundError.
    (special_dir / "fastq_reps.fasta").unlink()
    with pytest.raises(FileNotFoundError, match="fastq_reps.fasta"):
        mm2_fq.align_fastq_minimap2(fq, special_dir, ["abc"], threads=1)


def test_fastq_index_guards_empty_or_missing_sources(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        mm2_idx.ensure_fastq_rep_fasta([], ["abc"])
    with pytest.raises(FileNotFoundError):
        mm2_idx.ensure_fastq_exact_hash_db([])
    with pytest.raises(FileNotFoundError):
        mm2_idx.ensure_fastq_rep_fasta(tmp_path / "missing.fasta", ["abc"])


def test_fastq_index_does_not_clobber_fresher_multifile_index_with_older_merged_fasta(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    seq_old = "AAAA" * 10
    seq_new = "CCCC" * 10

    old_merged = index_dir / "alleles.fasta"
    old_merged.write_text(f">abc_1\n{seq_old}\n", encoding="utf-8")
    old_ns = old_merged.stat().st_mtime_ns - 10_000_000_000
    os.utime(old_merged, ns=(old_ns, old_ns))

    tfa = tmp_path / "abc.tfa"
    tfa.write_text(f">abc_2\n{seq_new}\n", encoding="utf-8")
    mm2_idx.ensure_fastq_rep_fasta([tfa], ["abc"], index_dir=index_dir)
    mm2_idx.ensure_fastq_exact_hash_db([tfa], index_dir=index_dir)

    sam_lines = [
        f"r{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{seq_new}\t{'I' * 40}" for i in range(6)
    ]
    monkeypatch.setattr(
        mm2_fq.subprocess,
        "Popen",
        lambda *_a, **_k: _StaticSamProc("\n".join(sam_lines) + "\n"),
    )
    fq = tmp_path / "s_R1.fastq"
    fq.write_text("@r\nCCCC\n+\nIIII\n", encoding="utf-8")
    res = mm2_fq.align_fastq_minimap2(fq, index_dir, ["abc"], threads=1)
    assert len(res.matches) == 1
    assert res.matches[0].allele_id == "2"


# ---------------------------------------------------------------------------
# 2. _minimap2_fastq_pileup: stderr deadlock, exception termination, SEQ/CIGAR
# ---------------------------------------------------------------------------


def test_stream_minimap2_pileup_large_stderr_no_deadlock_and_nonzero_exit(
    tmp_path: Path,
) -> None:
    # Child writes 256 KiB (> 64 KiB pipe buffer) to stderr BEFORE stdout.
    sam_ok = "r1\\t0\\tloc1\\t1\\t60\\t8M\\t*\\t0\\t0\\tACGTACGT\\tIIIIIIII\\n"
    ok_script = (
        "import sys; "
        "sys.stderr.write('W' * (256 * 1024)); sys.stderr.flush(); "
        f"sys.stdout.write('{sam_ok}'); "
        "sys.stdout.flush()"
    )
    rep_fa = tmp_path / "reps.fa"
    rep_fa.write_text(">loc1\nACGTACGT\n", encoding="utf-8")
    fq = tmp_path / "reads.fq"
    fq.write_text("@r\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")

    def _spawn_ok(_cmd: list[str], **kwargs: Any) -> subprocess.Popen[bytes]:
        return subprocess.Popen([sys.executable, "-c", ok_script], **kwargs)

    counts, _ = mm2_pileup.stream_minimap2_pileup(
        sample=fq,
        rep_fasta=rep_fa,
        rep_seqs={"loc1": "ACGTACGT"},
        threads=1,
        minimap2_bin="minimap2",
        popen_fn=_spawn_ok,
    )
    assert counts["loc1"][0].tolist() == [1, 0, 0, 0, 0]

    fail_script = (
        "import sys; sys.stderr.write('fatal minimap2 error'); "
        "sys.stderr.flush(); sys.exit(2)"
    )

    def _spawn_fail(_cmd: list[str], **kwargs: Any) -> subprocess.Popen[bytes]:
        return subprocess.Popen([sys.executable, "-c", fail_script], **kwargs)

    with pytest.raises(RuntimeError, match="exit 2.*fatal minimap2 error"):
        mm2_pileup.stream_minimap2_pileup(
            sample=fq,
            rep_fasta=rep_fa,
            rep_seqs={"loc1": "ACGTACGT"},
            threads=1,
            minimap2_bin="minimap2",
            popen_fn=_spawn_fail,
        )


def test_stream_minimap2_pileup_terminates_child_cleanly_on_exception(
    tmp_path: Path,
) -> None:
    # Child emits 1 line then sleeps 60s; exception mid-loop must terminate promptly.
    sam_line = "r1\\t0\\tloc1\\t1\\t60\\t8M\\t*\\t0\\t0\\tACGTACGT\\tIIIIIIII\\n"
    hang_script = (
        "import sys, time; "
        f"sys.stdout.write('{sam_line}'); "
        "sys.stdout.flush(); "
        "time.sleep(60)"
    )
    spawned: list[subprocess.Popen[bytes]] = []

    class _ExplodingStdout:
        def __init__(self, inner: Any) -> None:
            self._inner = inner
            self._seen = 0

        def __iter__(self) -> _ExplodingStdout:
            return self

        def __next__(self) -> bytes:
            line = next(self._inner)
            self._seen += 1
            if self._seen == 1:
                raise RuntimeError("injected stream failure")
            return line

        def close(self) -> None:
            self._inner.close()

    class _WrappedProc:
        def __init__(self, real: subprocess.Popen[bytes]) -> None:
            self._real = real
            self.stdout = _ExplodingStdout(real.stdout)
            self.stderr = real.stderr

        def poll(self) -> int | None:
            return self._real.poll()

        def terminate(self) -> None:
            self._real.terminate()

        def kill(self) -> None:
            self._real.kill()

        def wait(self, timeout: float | None = None) -> int:
            return self._real.wait(timeout=timeout)

    def _spawn(_cmd: list[str], **kwargs: Any) -> _WrappedProc:
        proc = subprocess.Popen([sys.executable, "-c", hang_script], **kwargs)
        spawned.append(proc)
        return _WrappedProc(proc)

    t0 = time.monotonic()
    with pytest.raises(RuntimeError, match="injected stream failure"):
        mm2_pileup.stream_minimap2_pileup(
            sample=tmp_path / "reads.fq",
            rep_fasta=tmp_path / "reps.fa",
            rep_seqs={"loc1": "ACGTACGT"},
            threads=1,
            minimap2_bin="minimap2",
            popen_fn=_spawn,
        )
    elapsed = time.monotonic() - t0
    assert elapsed < 5.0
    assert spawned and spawned[0].poll() is not None


def test_terminate_process_escalates_to_kill_on_timeout() -> None:
    events: list[str] = []

    class _StubbornProc:
        def __init__(self) -> None:
            self._killed = False

        def poll(self) -> int | None:
            return None

        def terminate(self) -> None:
            events.append("terminate")

        def kill(self) -> None:
            events.append("kill")
            self._killed = True

        def wait(self, timeout: float | None = None) -> int:
            events.append("wait")
            if not self._killed:
                raise subprocess.TimeoutExpired(cmd="minimap2", timeout=timeout or 1.0)
            return -9

    mm2_pileup._terminate_process(_StubbornProc())
    assert events == ["terminate", "wait", "kill", "wait"]


def test_stream_minimap2_pileup_validates_seq_length_handles_n_op_and_bucket_flushes(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    rep_seqs = {"loc1": "A" * 20, "loc2": "C" * 10}
    sam_lines = [
        # SEQ == "*" -> skipped cleanly
        "r_star\t0\tloc1\t1\t60\t10M\t*\t0\t0\t*\t*",
        # Truncated SEQ (has_qual=True) -> skipped cleanly without IndexError
        "r_trunc_q\t0\tloc1\t1\t60\t10M\t*\t0\t0\tACGT\tIIII",
        # Truncated SEQ (has_qual=False) -> skipped cleanly without ValueError
        "r_trunc_nq\t0\tloc1\t1\t60\t10M\t*\t0\t0\tACGT\t*",
        # CIGAR == "*" -> skipped cleanly
        "r_nocig\t0\tloc1\t1\t60\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        # N CIGAR op: 5M10N5M -> pos 0..4 A, pos 5..14 skipped, pos 15..19 T
        "r_n\t0\tloc1\t1\t60\t5M10N5M\t*\t0\t0\tAAAAATTTTT\tIIIIIIIIII",
        # Valid hit on loc2 to test multi-bucket packing + mid-stream flush
        "r_b2\t0\tloc2\t1\t60\t10M\t*\t0\t0\tCCCCCCCCCC\tIIIIIIIIII",
    ]
    payload = ("\n".join(sam_lines) + "\n").encode("utf-8")

    # Force 2 buckets and immediate mid-stream flushes.
    monkeypatch.setattr(mm2_pileup, "_BUCKET_MAX_POS", 20)
    monkeypatch.setattr(mm2_pileup, "_BUCKET_FLUSH_BASES", 5)
    monkeypatch.setattr(mm2_pileup, "_GLOBAL_FLUSH_BASES", 8)

    captured_cmd: list[str] = []

    def _fake_popen(cmd: list[str], **_kwargs: Any) -> _StaticSamProc:
        captured_cmd[:] = cmd
        return _StaticSamProc(payload)

    r1 = tmp_path / "s_R1.fq"
    r2 = tmp_path / "s_R2.fq"
    counts, _ = mm2_pileup.stream_minimap2_pileup(
        sample=(r1, r2),
        rep_fasta=tmp_path / "reps.fa",
        rep_seqs=rep_seqs,
        threads=2,
        minimap2_bin="minimap2",
        popen_fn=_fake_popen,
    )
    assert captured_cmd[-2:] == [str(r1), str(r2)]
    # loc1: pos 0..4 have A=1, pos 5..14 have 0, pos 15..19 have T=1
    for p in range(5):
        assert counts["loc1"][p].tolist() == [1, 0, 0, 0, 0]
    for p in range(5, 15):
        assert counts["loc1"][p].tolist() == [0, 0, 0, 0, 0]
    for p in range(15, 20):
        assert counts["loc1"][p].tolist() == [0, 0, 0, 1, 0]
    assert counts["loc2"][0].tolist() == [0, 1, 0, 0, 0]

    # Direct defensive check on _accumulate_span with out-of-bounds qstart/length.
    mm2_pileup._accumulate_span(counts["loc2"], 0, b"AC", b"II", 0, 10, True)
    mm2_pileup._accumulate_span(counts["loc2"], 0, b"AC", b"*", -2, 2, False)


# ---------------------------------------------------------------------------
# 3. KmaAligner fallback branch & refine_kma_matches >64 MB subset streaming
# ---------------------------------------------------------------------------


def test_kma_incomplete_db_triggers_fallback_with_indel_guards_and_refinement(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    glpf_1 = "ACGT" * 20
    glpf_2 = "ACGT" * 19 + "ACGG"
    alleles_fa = index_dir / "alleles.fasta"
    alleles_fa.write_text(f">glpF_1\n{glpf_1}\n>glpF_2\n{glpf_2}\n", encoding="utf-8")
    # Incomplete DB (missing .length.b / .seq.b / .comp.b) -> must NOT use prebuilt DB.
    (index_dir / "kma_db.name").write_text("glpF_1\n", encoding="utf-8")

    sample = tmp_path / "sample.fq"
    sample.write_text("@r\nACGT\n+\nIIII\n", encoding="utf-8")

    guard_called: list[list[Path]] = []
    monkeypatch.setattr(
        kma_mod,
        "_check_kma_index_memory_guard",
        lambda paths: guard_called.append(list(paths)),
    )
    monkeypatch.setattr(
        kma_mod,
        "run_adapter_plan",
        lambda *_a, **_k: (_ for _ in ()).throw(
            AssertionError("Incomplete KMA DB must not use prebuilt-DB branch")
        ),
    )

    def _fake_iter_align(**kwargs: Any) -> list[AlignmentRecord]:
        work_dir = Path(kwargs["work_dir"])
        sub = work_dir / "gseek-kma-fake"
        sub.mkdir(parents=True, exist_ok=True)
        (sub / "out.res").write_text("#Template\n", encoding="utf-8")
        # glpF_2 consensus matches glpF_1 exactly -> refine remaps to 1.
        (sub / "out.fsa").write_text(
            f">glpF_2\n{glpf_1}\n>dapE_554\n{'AAAA' * 20}\n", encoding="utf-8"
        )
        return [
            AlignmentRecord(
                query_id="sample",
                target_id="glpF_2",
                target_length=80,
                identity=98.75,
                target_coverage=1.0,
                query_coverage=1.0,
                score=60000.0,
                depth=120.0,
                tags={"query_identity": "98.75"},
            ),
            # Insertion allele: Template_Coverage=100.5%, Query_Coverage=99.5%.
            AlignmentRecord(
                query_id="sample",
                target_id="dapE_554",
                target_length=80,
                identity=100.0,
                target_coverage=1.005,
                query_coverage=0.995,
                score=40000.0,
                depth=50.0,
                tags={"query_identity": "99.5"},
            ),
        ]

    monkeypatch.setattr(kma_mod.gseek, "iter_align", _fake_iter_align)

    result = KmaAligner(threads=1).align(sample, index_dir, ["glpF", "dapE"], "fastq")
    assert guard_called == [[alleles_fa]]
    by_locus = {m.locus: m for m in result.matches}
    # Remapped by refine_kma_matches from glpF_2 -> glpF_1!
    assert by_locus["glpF"].allele_id == "1"
    assert by_locus["glpF"].identity == 100.0
    assert by_locus["glpF"].coverage == 1.0
    # Indel guard prevented dapE_554 from being treated as exact 100%/1.0!
    assert by_locus["dapE"].allele_id == "554"
    assert by_locus["dapE"].identity == pytest.approx(99.5)
    assert by_locus["dapE"].coverage == pytest.approx(0.995)
    assert by_locus["dapE"].is_exact is False


def test_kma_fallback_without_res_artifact_still_filters_ghost_secondary_hit(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    (index_dir / "alleles.fasta").write_text(
        ">abc_1\nACGTACGT\n>abc_2\nACGTTCGT\n", encoding="utf-8"
    )
    sample = tmp_path / "s.fq"
    sample.write_text("@r\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")

    monkeypatch.setattr(
        kma_mod.gseek,
        "iter_align",
        lambda **_k: [
            AlignmentRecord(
                query_id="s",
                target_id="abc_1",
                target_length=8,
                identity=100.0,
                target_coverage=1.0,
                query_coverage=1.0,
                score=90000.0,
                depth=200.0,
                tags={"query_identity": "100.0"},
            ),
            AlignmentRecord(
                query_id="s",
                target_id="abc_2",
                target_length=8,
                identity=100.0,
                target_coverage=1.0,
                query_coverage=1.0,
                score=5000.0,
                depth=10.0,  # < 10.5% of 200x -> ghost secondary
                tags={"query_identity": "100.0"},
            ),
        ],
    )
    res = KmaAligner(threads=1).align(sample, index_dir, ["abc"], "fastq")
    assert [m.allele_id for m in res.matches] == ["1"]


def test_kma_fallback_matches_prebuilt_on_live_insertion_sample(tmp_path: Path) -> None:
    if shutil.which("kma") is None:
        pytest.skip("kma binary not on PATH")

    # 300 bp non-repetitive allele with a 2-bp insertion in the sample assembly.
    allele_seq = (
        "ATGCGTTACGATCGTACGTAGCTAGGCTACGTACGTATCGATGCTAGCTGATCGATCGTACG"
        "CGTAGCTAGCATCGATCGTAGCTAGCTAGCATCGATCGTACGTAGCTAGCTGATCGATCGTA"
        "TGCATGCATGCTAGCTAGCTACGATCGATCGTAGCTAGCTAGCATCGATCGTACGTAGCTAG"
        "GCTAGCTAGCATCGATCGTACGTAGCTAGCATCGATCGTAGCTAGCTGATCGATCGTACGTA"
        "CTAGCTAGCATCGATCGTACGTAGCTAGCATCGATCGTAGCTAGCTAGCATCGATCGTACGT"
    )
    sample_seq = allele_seq[:150] + "AA" + allele_seq[150:]

    allele_file = tmp_path / "abc.tfa"
    allele_file.write_text(f">abc_1\n{allele_seq}\n", encoding="utf-8")
    sample_fna = tmp_path / "ins_sample.fna"
    sample_fna.write_text(f">ctg1\n{sample_seq}\n", encoding="utf-8")

    prebuilt_dir = tmp_path / "prebuilt_idx"
    aligner = KmaAligner(threads=1)
    aligner.index([allele_file], prebuilt_dir)
    prebuilt_res = aligner.align(sample_fna, prebuilt_dir, ["abc"], "fasta")

    fallback_dir = tmp_path / "fallback_idx"
    fallback_dir.mkdir()
    (fallback_dir / "alleles.fasta").write_text(
        f">abc_1\n{allele_seq}\n", encoding="utf-8"
    )
    fallback_res = aligner.align(sample_fna, fallback_dir, ["abc"], "fasta")

    assert len(prebuilt_res.matches) == 1
    assert len(fallback_res.matches) == 1
    pre_m, fb_m = prebuilt_res.matches[0], fallback_res.matches[0]
    assert pre_m.is_exact is False
    assert fb_m.is_exact is False
    assert fb_m.identity == pytest.approx(pre_m.identity)
    assert fb_m.coverage == pytest.approx(pre_m.coverage)


def test_refine_kma_matches_streams_needed_loci_on_oversized_fasta(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    alleles_fa = tmp_path / "cgmlst_alleles.fasta"
    seq_a1 = "ACGT" * 20
    seq_a2 = "ACGT" * 19 + "ACGG"
    records = [f">locA_1\n{seq_a1}\n", f">locA_2\n{seq_a2}\n"]
    # Pad FASTA with 40 other loci so total size exceeds our monkeypatched 512-byte cap.
    for i in range(40):
        records.append(f">other{i}_1\n{'TGCA' * 20}\n")
    alleles_fa.write_text("".join(records), encoding="utf-8")
    assert alleles_fa.stat().st_size > 2000

    res_path = tmp_path / "out.res"
    res_path.write_text("", encoding="utf-8")
    res_path.with_suffix(".fsa").write_text(f">locA_2\n{seq_a1}\n", encoding="utf-8")

    monkeypatch.setattr(kc, "_MAX_IN_MEMORY_ALLELES_BYTES", 512)
    with kc._CACHE_LOCK:
        kc._ALLELE_LOOKUP_CACHE.clear()
        kc._ALLELE_LOOKUP_CACHE_BYTES = 0

    matches = [
        AlleleMatch(
            locus="locA",
            allele_id="2",
            identity=98.75,
            coverage=1.0,
            score=50000.0,
            depth=100.0,
            alignment_length=80,
        )
    ]
    refined = kc.refine_kma_matches(
        matches,
        res_path=res_path,
        alleles_fasta=alleles_fa,
        loci=["locA"] + [f"other{i}" for i in range(40)],
        input_type="fastq",
    )
    assert len(refined) == 1
    assert refined[0].allele_id == "1"
    assert refined[0].identity == 100.0
    assert refined[0].coverage == 1.0

    # When needed_loci exceeds the byte budget, abort gracefully & filter ghosts.
    monkeypatch.setattr(kc, "_MAX_IN_MEMORY_ALLELES_BYTES", 64)
    res_path.with_suffix(".fsa").write_text(
        f">locA_1\n{seq_a1}\n>locA_2\n{seq_a2}\n", encoding="utf-8"
    )
    over_budget_matches = [
        AlleleMatch(
            locus="locA",
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            score=90000.0,
            depth=200.0,
            alignment_length=80,
        ),
        AlleleMatch(
            locus="locA",
            allele_id="2",
            identity=98.75,
            coverage=1.0,
            score=3000.0,
            depth=5.0,  # ghost secondary (< 10.5% of 200x)
            alignment_length=80,
        ),
    ]
    refined_over = kc.refine_kma_matches(
        over_budget_matches,
        res_path=res_path,
        alleles_fasta=alleles_fa,
        loci=["locA"],
        input_type="fastq",
    )
    assert [m.allele_id for m in refined_over] == ["1"]


# ---------------------------------------------------------------------------
# 4. NucmerAligner behavioral tests (strand, coords, fragments, score, index)
# ---------------------------------------------------------------------------


def test_nucmer_index_remerges_stale_fasta_and_guards_inputs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = NucmerAligner(threads=1)
    assert aligner.name == "nucmer"
    assert aligner.supports_fastq is False

    # check_dependencies verifies both nucmer and show-coords
    checked: list[str] = []
    monkeypatch.setattr(nucmer_mod, "require_tool", lambda tool: checked.append(tool))
    aligner.check_dependencies()
    assert checked == ["nucmer", "show-coords"]

    # index() must re-merge updated allele FASTAs instead of keeping stale alleles.fasta
    idx_dir = tmp_path / "idx"
    fa1 = tmp_path / "loc.tfa"
    fa1.write_text(">loc_1\nACGTACGT\n", encoding="utf-8")
    merged = aligner.index([fa1], idx_dir)
    assert ">loc_1" in merged.read_text(encoding="utf-8")

    fa1.write_text(">loc_1\nACGTACGT\n>loc_2\nTGCATGCA\n", encoding="utf-8")
    merged2 = aligner.index([fa1], idx_dir)
    assert merged2 == merged
    assert ">loc_2" in merged2.read_text(encoding="utf-8")

    sample = tmp_path / "GCF_001.1.fna"
    sample.write_text(">c1\nACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="paired"):
        aligner.align((sample, sample), idx_dir, ["loc"], "fasta")
    with pytest.raises(ValueError, match="FASTQ"):
        aligner.align(sample, idx_dir, ["loc"], "fastq")

    # Empty loci short-circuits without gseek and preserves multi-dot sample_id.
    monkeypatch.setattr(
        nucmer_mod.gseek,
        "iter_align",
        lambda **_k: (_ for _ in ()).throw(
            AssertionError("nucmer must not run when loci is empty")
        ),
    )
    empty_res = aligner.align(sample, idx_dir, [], "fasta")
    assert empty_res.sample_id == "GCF_001.1"
    assert empty_res.matches == []
    assert empty_res.fragments == []
    assert empty_res.failed_loci == []


def test_nucmer_align_preserves_strand_coords_fragments_score_and_dir_index(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    allele_plus = "ATGCGTAACCGGTTAA"
    allele_minus = "CCGGAATTCCGGAATT"
    flank = "GCTAGCTAGC"
    contig = flank + allele_plus + flank + _revcomp(allele_minus) + flank
    p_start = len(flank)
    p_end = p_start + len(allele_plus)
    m_start = p_end + len(flank)
    m_end = m_start + len(allele_minus)

    sample = tmp_path / "GCF_001.1.fna"
    sample.write_text(f">ctg1\n{contig}\n", encoding="utf-8")
    idx_dir = tmp_path / "idx"
    idx_dir.mkdir()
    alleles_fa = idx_dir / "alleles.fasta"
    alleles_fa.write_text(
        f">locP_1\n{allele_plus}\n>locM_2\n{allele_minus}\n", encoding="utf-8"
    )

    seen_queries: list[Path] = []

    def _fake_iter_align(**kwargs: Any) -> list[AlignmentRecord]:
        seen_queries.append(Path(kwargs["query"]))
        return [
            AlignmentRecord(
                query_id="locP_1",
                target_id="ctg1",
                query_length=len(allele_plus),
                target_length=len(contig),
                query_start=0,
                query_end=len(allele_plus),
                target_start=p_start,
                target_end=p_end,
                strand=Strand.PLUS,
                identity=100.0,
                aligned_length=len(allele_plus),
                query_coverage=1.0,
            ),
            AlignmentRecord(
                query_id="locM_2",
                target_id="ctg1",
                query_length=len(allele_minus),
                target_length=len(contig),
                query_start=0,
                query_end=len(allele_minus),
                target_start=m_start,
                target_end=m_end,
                strand=Strand.MINUS,
                identity=100.0,
                aligned_length=len(allele_minus),
                query_coverage=1.0,
            ),
        ]

    monkeypatch.setattr(nucmer_mod.gseek, "iter_align", _fake_iter_align)

    aligner = NucmerAligner(threads=1)
    # Pass directory path (as chunked_align.py does)
    res = aligner.align(sample, idx_dir, ["locP", "locM", "missingLoc"], "fasta")
    assert seen_queries == [alleles_fa]
    assert res.sample_id == "GCF_001.1"
    assert res.failed_loci == ["missingLoc"]

    by_locus = {m.locus: m for m in res.matches}
    assert by_locus["locP"].strand == "+"
    assert by_locus["locP"].query_contig == "ctg1"
    assert by_locus["locP"].query_contig_length == len(contig)
    assert by_locus["locP"].query_start == p_start
    assert by_locus["locP"].query_end == p_end
    assert by_locus["locP"].allele_start == 0
    assert by_locus["locP"].allele_end == len(allele_plus)
    assert by_locus["locP"].score == pytest.approx(100.0)

    assert by_locus["locM"].strand == "-"
    assert by_locus["locM"].query_start == m_start
    assert by_locus["locM"].query_end == m_end
    assert by_locus["locM"].score == pytest.approx(100.0)

    frag_by_locus = {f.locus: f for f in res.fragments}
    assert frag_by_locus["locP"].sequence == allele_plus
    assert frag_by_locus["locM"].sequence == allele_minus


def test_nucmer_live_alignment_plus_and_minus_strands(tmp_path: Path) -> None:
    if shutil.which("nucmer") is None or shutil.which("show-coords") is None:
        pytest.skip("nucmer/show-coords not on PATH")

    flank = "AGTCGTAGCTAGCTGATCGATCGATCGATCGTAGCTAGCTAGCTGATCG"
    allele_plus = "ATGCAAGTCCGGTTAACCGGTTAACCGGAATTCCGGAATTCCGGTTAA"
    allele_minus = "TTAACCGGAATTCCGGTTAACCGGTTAACCGGTTAACCGGAATTCCGG"
    contig = flank + allele_plus + flank + _revcomp(allele_minus) + flank

    fa_p = tmp_path / "locP.tfa"
    fa_m = tmp_path / "locM.tfa"
    fa_p.write_text(f">locP_1\n{allele_plus}\n", encoding="utf-8")
    fa_m.write_text(f">locM_2\n{allele_minus}\n", encoding="utf-8")
    sample = tmp_path / "GCF_002.3.fna"
    sample.write_text(f">ctg1\n{contig}\n", encoding="utf-8")

    aligner = NucmerAligner(threads=1)
    idx_dir = tmp_path / "nucmer_idx"
    merged = aligner.index([fa_p, fa_m], idx_dir)
    # Test both file path (returned by index()) and directory path.
    for idx_arg in (merged, idx_dir):
        res = aligner.align(sample, idx_arg, ["locP", "locM"], "fasta")
        assert res.sample_id == "GCF_002.3"
        by_locus = {m.locus: m for m in res.matches}
        assert by_locus["locP"].strand == "+"
        assert by_locus["locP"].score == pytest.approx(100.0)
        assert by_locus["locM"].strand == "-"
        assert by_locus["locM"].score == pytest.approx(100.0)
        exact_frags = {
            f.locus: f
            for f in res.fragments
            if f.identity == 100.0 and f.coverage == 1.0
        }
        assert exact_frags["locP"].sequence == allele_plus
        assert exact_frags["locM"].sequence == allele_minus


# ---------------------------------------------------------------------------
# 5. BlastnAligner guards, multi-dot sample_id, empty loci, directory index_path
# ---------------------------------------------------------------------------


def test_blastn_guards_sample_id_empty_loci_and_dir_index_path(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = BlastnAligner(threads=1)
    checked: list[str] = []
    monkeypatch.setattr(blastn_mod, "require_tool", lambda tool: checked.append(tool))
    aligner.check_dependencies()
    assert checked == ["blastn", "makeblastdb"]

    with pytest.raises(ValueError, match="Unknown backend"):
        get_aligner("unknown_backend")

    sample = tmp_path / "GCF_001.1.fna"
    sample.write_text(">c1\nACGT\n", encoding="utf-8")
    idx_dir = tmp_path / "idx"
    idx_dir.mkdir()
    alleles_fa = idx_dir / "alleles.fasta"
    alleles_fa.write_text(">abc_1\nACGT\n", encoding="utf-8")

    with pytest.raises(ValueError, match="paired"):
        aligner.align((sample, sample), idx_dir, ["abc"], "fasta")
    with pytest.raises(ValueError, match="FASTQ"):
        aligner.align(sample, idx_dir, ["abc"], "fastq")

    # Empty loci short-circuits without invoking run_adapter_plan.
    monkeypatch.setattr(
        blastn_mod,
        "run_adapter_plan",
        lambda *_a, **_k: (_ for _ in ()).throw(
            AssertionError("blastn must not run when loci is empty")
        ),
    )
    empty_res = aligner.align(sample, idx_dir, [], "fasta")
    assert empty_res.sample_id == "GCF_001.1"
    assert empty_res.matches == []
    assert empty_res.failed_loci == []

    # Directory, prefix, and direct FASTA index_path must all resolve to alleles.fasta.
    captured_queries: list[Path] = []
    empty_tsv = tmp_path / "empty.tsv"
    empty_tsv.write_text("", encoding="utf-8")

    @contextlib.contextmanager
    def _fake_plan(_adapter: Any, request: Any, _resolver: Any) -> Any:
        captured_queries.append(request.query[0])
        yield empty_tsv

    monkeypatch.setattr(blastn_mod, "run_adapter_plan", _fake_plan)

    for idx_arg in (idx_dir, idx_dir / "alleles", alleles_fa):
        res = aligner.align(sample, idx_arg, ["abc"], "fasta")
        assert res.sample_id == "GCF_001.1"
    assert captured_queries == [alleles_fa, alleles_fa, alleles_fa]

    # Non-standard extension with multiple dots also preserves full stem.
    nonstd = tmp_path / "GCF_009.2.tfa.gz"
    with gzip.open(nonstd, "wt", encoding="utf-8") as fh:
        fh.write(">c1\nACGT\n")
    res_nonstd = aligner.align(nonstd, idx_dir, ["abc"], "fasta")
    assert res_nonstd.sample_id == "GCF_009.2"


# ---------------------------------------------------------------------------
# 6. _gseek_parsers: IUPAC _revcomp, PAF swapped coords, KMA malformed rows
# ---------------------------------------------------------------------------


def test_revcomp_full_iupac_and_paf_swapped_qcoords(tmp_path: Path) -> None:
    fwd = "ACGTURYKMSWBDHVNacgturykmswbdhvn"
    expected_comp = "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn"
    assert _revcomp(fwd) == expected_comp[::-1]
    # Involution holds for all standard DNA IUPAC codes (excluding U -> A -> T).
    dna_iupac = "ACGTRYKMSWBDHVNacgtrykmswbdhvn"
    assert _revcomp(_revcomp(dna_iupac)) == dna_iupac

    # Minus-strand fragment with IUPAC codes gets full IUPAC reverse complement,
    # and swapped qstart > qend still computes positive coverage.
    contig = "ATGCRYSWKMBDHVN"
    sample = tmp_path / "s.fna"
    sample.write_text(f">ctg1\n{contig}\n", encoding="utf-8")
    paf = tmp_path / "hits.paf"
    paf.write_text(
        f"abc_1\t{len(contig)}\t{len(contig)}\t0\t-\tctg1\t{len(contig)}\t{len(contig)}\t0\t{len(contig)}\t{len(contig)}\t60\tNM:i:0\n",
        encoding="utf-8",
    )
    matches, frags = parse_minimap2_paf_fast(paf, ["abc"], sample)
    assert len(matches) == 1
    assert matches[0].coverage == pytest.approx(1.0)
    assert matches[0].allele_start == 0
    assert matches[0].allele_end == len(contig)
    assert frags[0].sequence == _revcomp(contig)


def test_parse_kma_res_fast_guards_short_and_malformed_rows(tmp_path: Path) -> None:
    res = tmp_path / "malformed.res"
    res.write_text(
        "premature_1\t100\t1\t50\t100\t100\t100\t100\t10\n"
        "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
        "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
        "abc_1\t100\n"
        "\t100\t1\t50\t100\t100\t100\t100\t10\t1\t0\n"
        "abc_2\tnotnum\t1\t50\t100\t100\t100\t100\t10\t1\t0\n"
        "abc_3\t500\t1\t100\t99.0\t100.0\t\t\t25.0\t1\t0\n"
        "abc_4\t600\t1\t100\t100.0\t100.4\t99.6\t99.6\t30.0\t1\t0\n",
        encoding="utf-8",
    )
    fastq_matches = parse_kma_res_fast(res, ["abc"], "fastq")
    assert [m.allele_id for m in fastq_matches] == ["3", "4"]
    assert fastq_matches[0].identity == pytest.approx(99.0)
    assert fastq_matches[0].coverage == pytest.approx(1.0)
    assert fastq_matches[0].depth == pytest.approx(25.0)
    assert fastq_matches[1].identity == pytest.approx(99.6)
    assert fastq_matches[1].coverage == pytest.approx(0.996)

    # Row missing Depth (8 cols) is skipped in fastq mode but valid in fasta mode.
    no_depth = tmp_path / "no_depth.res"
    no_depth.write_text(
        "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
        "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\n"
        "abc_5\t500\t1\t100\t100.0\t100.0\t100.0\t100.0\n",
        encoding="utf-8",
    )
    assert parse_kma_res_fast(no_depth, ["abc"], "fastq") == []
    fasta_matches = parse_kma_res_fast(no_depth, ["abc"], "fasta")
    assert len(fasta_matches) == 1
    assert fasta_matches[0].allele_id == "5"
    assert fasta_matches[0].depth is None


def test_minimap2_index_merges_and_builds_mmi(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fa = tmp_path / "abc.tfa"
    fa.write_text(">abc_1\nACGTACGT\n", encoding="utf-8")
    idx_dir = tmp_path / "mm2_idx"

    cmds: list[list[str]] = []
    monkeypatch.setattr(mm2_mod, "require_tool", lambda _t: None)

    def _fake_run_cmd(cmd: list[str]) -> None:
        cmds.append(cmd)
        out_mmi = Path(cmd[cmd.index("-d") + 1])
        out_mmi.write_bytes(b"mmi")

    monkeypatch.setattr(mm2_mod, "run_cmd", _fake_run_cmd)
    out = Minimap2Aligner(threads=1).index([fa], idx_dir)
    assert out == idx_dir
    assert (idx_dir / "alleles.fasta").is_file()
    assert (idx_dir / "alleles.asm5.mmi").is_file()
    assert cmds and cmds[0][0] == "minimap2"
