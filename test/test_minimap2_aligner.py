"""Tests for minimap2 aligner (FASTA and FASTQ modes)."""

import contextlib
from pathlib import Path
from typing import NoReturn

import pytest
from gseek.adapter import PlanContext

from gmlst.aligners import minimap2 as minimap2_mod


def _capture_minimap2_argv(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
    aligner: minimap2_mod.Minimap2Aligner,
) -> list[str]:
    genome = tmp_path / "genome.fna"
    genome.write_text(">contig1\nATGC\n")
    index_dir = tmp_path / "index"
    index_dir.mkdir(exist_ok=True)
    (index_dir / "alleles.fasta").write_text(">abc_1\nATGC\n")

    captured: list[str] = []
    empty_paf = tmp_path / "empty.paf"
    empty_paf.write_text("", encoding="utf-8")

    @contextlib.contextmanager
    def _fake_run_plan(adapter, request, _resolver):
        work = tmp_path / "plan_work"
        work.mkdir(exist_ok=True)
        plan = adapter.plan_align(
            request, None, PlanContext(workspace=work, threads=request.threads)
        )
        captured[:] = list(plan.commands[0].argv)
        yield empty_paf

    monkeypatch.setattr(minimap2_mod, "run_adapter_plan", _fake_run_plan)
    aligner.align(genome, index_dir, ["abc"], "fasta")
    return captured


def test_align_fasta_respects_emit_cigar_flag(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1, fasta_emit_cigar=False)
    cmd = _capture_minimap2_argv(monkeypatch, tmp_path, aligner)
    assert "-c" not in cmd


def test_align_fasta_applies_fast_speed_profile(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1, fasta_speed_profile="fast")
    cmd = _capture_minimap2_argv(monkeypatch, tmp_path, aligner)
    assert "-w" in cmd
    assert "15" in cmd


def test_align_fasta_applies_ultrafast_speed_profile(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1, fasta_speed_profile="ultrafast")
    cmd = _capture_minimap2_argv(monkeypatch, tmp_path, aligner)
    assert "-f" in cmd
    assert "0.001" in cmd


def test_supports_fastq_returns_true() -> None:
    aligner = minimap2_mod.Minimap2Aligner(threads=1)
    assert aligner.supports_fastq is True


def test_align_fastq_consensus_and_soft_clip_boundary(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import io

    from gmlst.aligners import _minimap2_fastq as mm2_fq

    index_dir = tmp_path / "index"
    index_dir.mkdir()
    # Rep is allele 1; sample has allele 2 differing at last base (pos 39)
    a1 = "ACGT" * 9 + "ACGA"
    a2 = "ACGT" * 9 + "ACGT"
    (index_dir / "alleles.fasta").write_text(f">abc_1\n{a1}\n>abc_2\n{a2}\n")

    r1 = tmp_path / "sample_R1.fastq"
    r1.write_text("@r1\n" + a2 + "\n+\n" + "I" * len(a2) + "\n")

    # Simulate minimap2 soft-clipping the mismatching last base (39M1S)
    sam_row = f"r1\t0\tabc\t1\t60\t39M1S\t*\t0\t0\t{a2}\t{'I' * len(a2)}\n"
    sam_payload = "\n".join([sam_row.strip()] * 15) + "\n"

    class _FakeProc:
        def __init__(self) -> None:
            self.stdout = io.StringIO(sam_payload)
            self.stderr = io.StringIO("")

        def wait(self) -> int:
            return 0

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", lambda *_a, **_k: _FakeProc())

    aligner = minimap2_mod.Minimap2Aligner(threads=1)
    result = aligner.align(r1, index_dir, ["abc"], "fastq")

    assert result.backend == "minimap2"
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "abc"
    assert hit.allele_id == "2"
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
    assert hit.depth == 15.0


def test_align_fastq_detects_mixed_known_alleles(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import io

    from gmlst.aligners import _minimap2_fastq as mm2_fq

    index_dir = tmp_path / "index"
    index_dir.mkdir()
    a1 = "ACGT" * 10
    a2 = "ACGT" * 5 + "TTGT" + "ACGT" * 4
    (index_dir / "alleles.fasta").write_text(f">abc_1\n{a1}\n>abc_2\n{a2}\n")

    r1 = tmp_path / "mixed_R1.fastq"
    r1.write_text("@r1\n" + a1 + "\n+\n" + "I" * len(a1) + "\n")

    sam_lines = [
        f"r1_{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{a1}\t{'I' * 40}" for i in range(20)
    ] + [f"r2_{i}\t0\tabc\t1\t60\t40M\t*\t0\t0\t{a2}\t{'I' * 40}" for i in range(15)]
    sam_payload = "\n".join(sam_lines) + "\n"

    class _FakeProc:
        def __init__(self) -> None:
            self.stdout = io.StringIO(sam_payload)
            self.stderr = io.StringIO("")

        def wait(self) -> int:
            return 0

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", lambda *_a, **_k: _FakeProc())

    result = minimap2_mod.Minimap2Aligner(threads=1).align(
        r1, index_dir, ["abc"], "fastq"
    )
    allele_ids = sorted(m.allele_id for m in result.matches)
    assert allele_ids == ["1", "2"]
    assert all(m.identity == 100.0 and m.coverage == 1.0 for m in result.matches)


def test_align_fastq_divergent_lineage_triggers_targeted_pass2(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import io

    from gmlst.aligners import _minimap2_fastq as mm2_fq

    index_dir = tmp_path / "index"
    index_dir.mkdir()
    # dat_1 (Pass-1 rep) and dat_3 diverge by 10/80 = 12.5% (>= 3%)
    dat_1 = "ACGT" * 20
    dat_3 = "TGCA" * 2 + "ACGT" * 16 + "TGCA" * 2
    # Pass-1 consensus drops/mismatches 1 base near boundary -> closest allele is dat_3
    dat_3_p1 = "TGCA" * 2 + "ACGT" * 16 + "TGCA" + "TGCG"
    (index_dir / "alleles.fasta").write_text(f">dat_1\n{dat_1}\n>dat_3\n{dat_3}\n")

    r1 = tmp_path / "div_R1.fastq"
    r1.write_text("@r1\n" + dat_3 + "\n+\n" + "I" * len(dat_3) + "\n")

    seen_refs: list[str] = []

    class _FakeProc:
        def __init__(self, payload: str) -> None:
            self.stdout = io.StringIO(payload)
            self.stderr = io.StringIO("")

        def wait(self) -> int:
            return 0

    def _fake_popen(cmd: list[str], **_kwargs: object) -> _FakeProc:
        ref_path = Path(cmd[-2])
        ref_text = ref_path.read_text()
        seen_refs.append(ref_text)
        seq = dat_3_p1 if len(seen_refs) == 1 else dat_3
        sam_lines = [
            f"r_{i}\t0\tdat\t1\t60\t80M\t*\t0\t0\t{seq}\t{'I' * 80}" for i in range(20)
        ]
        return _FakeProc("\n".join(sam_lines) + "\n")

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", _fake_popen)

    result = minimap2_mod.Minimap2Aligner(threads=1).align(
        r1, index_dir, ["dat"], "fastq"
    )
    assert len(seen_refs) == 2
    assert dat_1 in seen_refs[0]
    assert dat_3 in seen_refs[1]
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "dat"
    assert hit.allele_id == "3"
    assert hit.identity == 100.0
    assert hit.coverage == 1.0


def test_fastq_rep_fasta_single_pass_and_preserves_rep_ids(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gmlst.aligners import _minimap2_fastq_index as fq_idx

    alleles_fa = tmp_path / "alleles.fasta"
    seq_short = "ACGT" * 5
    seq_modal_1 = "ACGT" * 10
    seq_modal_2 = "TGCA" * 10
    alleles_fa.write_text(
        f">locA_1\n{seq_short}\n"
        f">locA_7\n{seq_modal_1}\n"
        f">locA_9\n{seq_modal_2}\n"
        f">locB_42\n{seq_modal_2}\n",
        encoding="utf-8",
    )

    real_iter = fq_idx.iter_fasta_records
    scan_calls = 0

    def _counting_iter(path: Path):
        nonlocal scan_calls
        scan_calls += 1
        return real_iter(path)

    monkeypatch.setattr(fq_idx, "iter_fasta_records", _counting_iter)

    rep_fasta, rep_seqs, rep_ids = fq_idx.ensure_fastq_rep_fasta(
        alleles_fa, ["locA"], index_dir=tmp_path
    )
    assert scan_calls == 1
    assert rep_fasta.is_file()
    assert rep_seqs == {"locA": seq_modal_1}
    assert rep_ids == {"locA": "7"}

    # Subset reader preserves rep_ids and ignores unrequested loci
    sub_seqs, sub_ids = fq_idx.load_rep_fasta_subset(rep_fasta, ["locB"])
    assert sub_seqs == {"locB": seq_modal_2}
    assert sub_ids == {"locB": "42"}


def test_build_locus_matches_vectorized_indels_het_and_missing() -> None:
    from collections import Counter

    import numpy as np

    from gmlst.aligners._minimap2_fastq_pileup import build_locus_matches

    # 6 ref positions:
    # pos 0: A=30
    # pos 1: C=20, T=10 (het >=5 and >=25%), plus insertion "GG" (25 > 15) before pos 1
    # pos 2: Del=25, A=5 (deleted from consensus)
    # pos 3: zero coverage -> 'N'
    # pos 4: tie A=10, C=10 -> major 'A', minor 'C' (het)
    # pos 5: G=30
    counts = np.array(
        [
            [30, 0, 0, 0, 0],
            [0, 20, 0, 10, 0],
            [5, 0, 0, 0, 25],
            [0, 0, 0, 0, 0],
            [10, 10, 0, 0, 0],
            [0, 0, 30, 0, 0],
        ],
        dtype=np.int32,
    )
    ins = {1: Counter({"GG": 25})}
    expected_major = "AGGCNAG"
    expected_minor = "AGGTNCG"
    matches = build_locus_matches(
        locus="testloc",
        loc_counts=counts,
        loc_ins=ins,
        seq_to_id={expected_major: "10", expected_minor: "11"},
        id_to_seq={"10": expected_major, "11": expected_minor},
    )
    assert [m.allele_id for m in matches] == ["10", "11"]
    assert matches[0].sequence == expected_major
    assert matches[1].sequence == expected_minor
    assert matches[0].coverage == pytest.approx(5 / 6)
    assert matches[1].coverage == pytest.approx(5 / 6)


def test_find_closest_allele_prefers_nearby_indel_over_divergent_same_length() -> None:
    from gmlst.aligners._minimap2_fastq_pileup import find_closest_allele

    consensus = "ACGT" * 125  # 500 bp
    # Same-length allele with 25 substitutions -> 95.0% identity
    divergent_same_len = "TTTT" * 6 + "T" + consensus[25:]
    # 1-bp deletion allele -> ~99.9% identity
    nearby_indel = consensus[:250] + consensus[251:]

    aid, ident = find_closest_allele(
        consensus,
        {"1": divergent_same_len, "2": nearby_indel},
    ) or (None, 0.0)
    assert aid == "2"
    assert ident > 99.5

    # Exact 100% same-length match still wins immediately
    exact_aid, exact_id = find_closest_allele(
        consensus,
        {"1": divergent_same_len, "2": nearby_indel, "3": consensus},
    ) or (None, 0.0)
    assert exact_aid == "3"
    assert exact_id == 100.0


def test_build_locus_matches_50_50_multi_het_recovers_pair_and_avoids_chimera() -> None:
    import numpy as np

    from gmlst.aligners._minimap2_fastq_pileup import build_locus_matches

    # 8-bp locus with 50/50 ties at pos 1 (A/G) and pos 5 (C/T):
    # True alleles are A..T ("1") and G..C ("2"). Alphabetical argmax alone
    # would assemble chimeric A..C and G..T.
    counts = np.array(
        [
            [0, 40, 0, 0, 0],  # pos 0: C
            [20, 0, 20, 0, 0],  # pos 1: 50/50 A/G
            [40, 0, 0, 0, 0],  # pos 2: A
            [0, 0, 40, 0, 0],  # pos 3: G
            [0, 0, 0, 40, 0],  # pos 4: T
            [0, 20, 0, 20, 0],  # pos 5: 50/50 C/T
            [40, 0, 0, 0, 0],  # pos 6: A
            [0, 40, 0, 0, 0],  # pos 7: C
        ],
        dtype=np.int32,
    )
    allele_1 = "CAAGTTAC"  # A at 1, T at 5
    allele_2 = "CGAGTCAC"  # G at 1, C at 5
    chimera = "CAAGTCAC"  # A at 1, C at 5 (bogus alphabetical chimera)

    # Known pair recovery: finds both true alleles even though argmax chose A..C
    matches = build_locus_matches(
        locus="hetloc",
        loc_counts=counts,
        loc_ins={},
        seq_to_id={allele_1: "1", allele_2: "2"},
        id_to_seq={"1": allele_1, "2": allele_2},
    )
    assert sorted(m.allele_id for m in matches) == ["1", "2"]
    assert all(m.identity == 100.0 and m.coverage == 1.0 for m in matches)

    # Unresolvable 50/50 multi-het tie (no complementary pair in DB): must NOT
    # fabricate an ACGT chimera or falsely exact-match the chimeric sequence.
    unresolved = build_locus_matches(
        locus="hetloc",
        loc_counts=counts,
        loc_ins={},
        seq_to_id={allele_1: "1", chimera: "99"},
        id_to_seq={"1": allele_1, "99": chimera},
    )
    assert len(unresolved) == 1
    assert unresolved[0].sequence == "CNAGTNAC"
    assert unresolved[0].identity < 100.0


def test_stream_minimap2_pileup_batched_cigar_quals_and_indels(
    tmp_path: Path,
) -> None:
    import io

    from gmlst.aligners._minimap2_fastq_pileup import stream_minimap2_pileup

    rep_seqs = {"loc1": "ACGTACGTAC", "loc2": "TTTTGGGGCC"}
    # Read 1: exact 10M with high qual (11-column tagless line ending in \n)
    # Read 2: 10M with low qual at pos 0 ('!' = Q0 < Q15) -> pos 0 filtered out
    # Read 3: 5M2I3M2D -> insertion at rpos=5, deletion at rpos=8..10
    # Read 4: qual='*' (has_qual=False fallback) on loc2
    # Read 5: secondary flag 0x100 -> ignored
    sam_lines = [
        "@SQ\tSN:loc1\tLN:10",
        "r1\t0\tloc1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII",
        "r2\t0\tloc1\t1\t60\t10M\t*\t0\t0\tTCGTACGTAC\t!IIIIIIIII\tNM:i:1",
        "r3\t0\tloc1\t1\t60\t5M2I3M2D\t*\t0\t0\tACGTAGGCGT\tIIIIIIIIII\tNM:i:0",
        "r4\t0\tloc2\t1\t60\t10M\t*\t0\t0\tTTTTGGGGCC\t*",
        "r5\t256\tloc2\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\tIIIIIIIIII",
    ]
    payload = ("\n".join(sam_lines) + "\n").encode("utf-8")

    class _FakeProc:
        def __init__(self) -> None:
            self.stdout = io.BytesIO(payload)
            self.stderr = io.BytesIO(b"")

        def wait(self) -> int:
            return 0

    counts, ins_counts = stream_minimap2_pileup(
        sample=tmp_path / "reads.fq",
        rep_fasta=tmp_path / "reps.fa",
        rep_seqs=rep_seqs,
        threads=1,
        minimap2_bin="minimap2",
        popen_fn=lambda *_a, **_k: _FakeProc(),
    )
    # pos 0 of loc1: r1(A) + r3(A) = 2 (r2's T was Q0 and filtered out!)
    assert counts["loc1"][0].tolist() == [2, 0, 0, 0, 0]
    # pos 1 of loc1: r1(C) + r2(C) + r3(C) = 3
    assert counts["loc1"][1].tolist() == [0, 3, 0, 0, 0]
    # pos 8, 9 of loc1: 2 bases + 1 deletion from r3
    assert int(counts["loc1"][8, 4]) == 1
    assert int(counts["loc1"][9, 4]) == 1
    assert ins_counts["loc1"][5]["GG"] == 1
    # loc2: r4 counted despite '*' qual; r5 secondary ignored
    assert counts["loc2"][0].tolist() == [0, 0, 0, 1, 0]
    assert "loc2" not in ins_counts


def test_align_fastq_sqlite_lookup_get_and_empty_loci(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import sqlite3

    from gmlst.aligners import _minimap2_fastq as mm2_fq
    from gmlst.aligners._minimap2_fastq_index import (
        SqliteLocusLookup,
        ensure_fastq_exact_hash_db,
    )

    alleles_fa = tmp_path / "alleles.fasta"
    seq1 = "ACGT" * 10
    alleles_fa.write_text(f">abc_5\n{seq1}\n", encoding="utf-8")
    db_path = ensure_fastq_exact_hash_db(alleles_fa, index_dir=tmp_path)

    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        lookup = SqliteLocusLookup(conn, "abc")
        assert lookup.get(seq1) == "5"
        assert lookup.get("AAAA" * 10) is None
        assert lookup.get("AAAA" * 10, "missing") == "missing"
    finally:
        conn.close()

    def _fail_popen(*_a: object, **_k: object) -> object:
        raise AssertionError("minimap2 should not be spawned for empty loci")

    monkeypatch.setattr(mm2_fq.subprocess, "Popen", _fail_popen)
    fq = tmp_path / "empty_R1.fastq"
    fq.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    res = minimap2_mod.Minimap2Aligner(threads=1).align(fq, tmp_path, [], "fastq")
    assert res.matches == []
    assert res.failed_loci == []


def test_fastq_refinement_passes_skip_fasta_only_minimap2_passes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import logging

    from gmlst.aligners.base import AlignmentResult
    from gmlst.calling.allele import LocusCall
    from gmlst.core.refinement_passes import (
        refine_capped_non_exact_loci,
        refine_evidence_fallback,
        refine_minimap2_hash_prefilter,
    )
    from gmlst.core.types import CgmlstModeOverrides
    from gmlst.readers.sample import SampleInput

    fq_sample = SampleInput(
        sample_id="s1", path=Path("/tmp/s1_R1.fastq.gz"), input_type="fastq"
    )
    calls = {
        "loc1": LocusCall(
            locus="loc1", allele_id=None, call_type="missing", confidence=0.0
        ),
        "loc2": LocusCall(
            locus="loc2", allele_id="1", call_type="closest", confidence=0.98
        ),
    }

    class _DummyScheme:
        loci = ["loc1", "loc2"]
        allele_files = {"loc1": Path("/tmp/loc1.tfa"), "loc2": Path("/tmp/loc2.tfa")}

    def _fail(*_a: object, **_k: object) -> NoReturn:
        raise AssertionError("FASTA-only refinement must not run on FASTQ samples")

    overrides = CgmlstModeOverrides(
        exact_hash_prefilter=True,
        minimap2_hash_prefilter=True,
        minimap2_hash_locus_top_n=None,
        minimap2_hash_refine_max_loci=500,
        minimap2_fasta_emit_cigar=True,
        minimap2_fasta_speed_profile="default",
        minimap2_representative_main_alignment=False,
        minimap2_bsr_confirm_max_loci=None,
        minimap2_ultrafast_second_pass_max_loci=None,
        evidence_fallback_backend="blastn",
        evidence_fallback_max_loci=500,
    )
    logger = logging.getLogger("test_fastq_refinement")

    out = refine_minimap2_hash_prefilter(
        locus_calls=calls,
        aln=AlignmentResult(sample_id="s1", backend="minimap2"),
        aligner=object(),
        sample=fq_sample,
        sample_source=fq_sample.path,
        scheme=_DummyScheme(),
        mode_overrides=overrides,
        use_minimap2_hash_prefilter=True,
        backend="minimap2",
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=10.0,
        align_targeted_loci_fn=_fail,
        recompute_all_loci_with_additional_alignment_fn=_fail,
        select_candidate_locus_fastas_fn=_fail,
        minimap2_hash_refine_max_loci_fn=lambda: 500,
        logger=logger,
    )
    assert out is calls

    monkeypatch.setenv("GMLST_CGMLST_CANDIDATE_MAX_ALLELES", "50")
    refine_capped_non_exact_loci(
        locus_calls=calls,
        aln=AlignmentResult(sample_id="s1", backend="minimap2"),
        aligner=object(),
        sample=fq_sample,
        sample_source=fq_sample.path,
        scheme=_DummyScheme(),
        backend="minimap2",
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=10.0,
        align_targeted_loci_fn=_fail,
        merge_calls_from_alignment_fn=_fail,
        select_candidate_locus_fastas_fn=_fail,
        logger=logger,
    )

    class _NoFastqAligner:
        supports_fastq = False

        def check_dependencies(self) -> None:
            raise AssertionError(
                "check_dependencies must not run when aligner lacks FASTQ support"
            )

    refine_evidence_fallback(
        locus_calls=calls,
        scheme_type="cgmlst",
        backend="minimap2",
        sample=fq_sample,
        sample_source=fq_sample.path,
        scheme=_DummyScheme(),
        mode_overrides=overrides,
        threads=1,
        count_same_copy=False,
        min_identity=95.0,
        min_coverage=0.95,
        effective_min_depth=10.0,
        cache=object(),  # type: ignore[arg-type]  # unused when fallback is skipped
        scheme_name="dummy",
        provider="pubmlst",
        allele_fastas=[],
        force_reindex=False,
        cgmlst_evidence_fallback_backend_fn=lambda: "blastn",
        cgmlst_evidence_fallback_max_loci_fn=lambda: 500,
        low_confidence_loci_fn=lambda c: set(c.keys()),
        get_aligner_fn=lambda *_a, **_k: _NoFastqAligner(),
        align_evidence_fallback_loci_fn=_fail,
        merge_calls_from_alignment_fn=_fail,
        logger=logger,
    )
