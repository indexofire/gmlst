"""Fragment-join soundness: genomic geometry of the pieces and hash verification.

A join of partial hits is only evidence for an allele when the pieces lie where
the allele would (same contig and strand: adjacent; across contigs: at the
contig boundaries of an assembly break) and, for pieces of different alleles,
when the tiled sequence is exactly a scheme allele.
"""

from __future__ import annotations

import random
from pathlib import Path

from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import call_best_allele
from gmlst.calling.fragment_join import join_locus_fragments
from gmlst.core import cluster_typing as CT

_rng = random.Random(7)
ALLELE = "".join(_rng.choice("ACGT") for _ in range(400))
LOCUS = "L1"


def _fragment(
    seq: str,
    allele_start: int,
    *,
    allele_id: str = "1",
    allele_length: int = len(ALLELE),
    strand: str = "+",
    contig: str = "ctgA",
    contig_start: int | None = 0,
    contig_length: int | None = 1000,
    identity: float = 100.0,
) -> AlleleMatch:
    return AlleleMatch(
        locus=LOCUS,
        allele_id=allele_id,
        identity=identity,
        coverage=len(seq) / allele_length,
        strand=strand,
        score=identity,
        alignment_length=len(seq),
        sequence=seq,
        query_contig=contig,
        query_contig_length=contig_length,
        query_start=contig_start,
        query_end=None if contig_start is None else contig_start + len(seq),
        allele_length=allele_length,
        allele_start=allele_start,
        allele_end=allele_start + len(seq),
    )


def _join(frags: list[AlleleMatch], lookup=None):
    return join_locus_fragments(
        frags,
        min_identity=95.0,
        min_coverage=0.95,
        min_join_overlap=10,
        allele_hash_lookup=lookup,
    )


def test_same_contig_adjacent_pieces_join_but_distant_pieces_do_not() -> None:
    five = _fragment(ALLELE[:250], 0, contig_start=100)
    three_adjacent = _fragment(ALLELE[150:], 150, contig_start=250)
    three_far = _fragment(ALLELE[150:], 150, contig_start=250 + 1600)

    joined = _join([five, three_adjacent])
    assert joined is not None and joined.kind == "reconstructed"
    assert joined.synthetic is not None
    assert joined.synthetic.sequence == ALLELE
    assert joined.synthetic.identity == 100.0 and not joined.verified
    # the genome has 1.6 kb that the allele does not: a different gene
    assert _join([five, three_far]) is None


def test_plus_strand_split_needs_contig_end_then_contig_start() -> None:
    five = _fragment(
        ALLELE[:250], 0, contig="ctgA", contig_start=750, contig_length=1000
    )
    three = _fragment(
        ALLELE[150:], 150, contig="ctgB", contig_start=0, contig_length=1000
    )
    assert _join([five, three]) is not None
    # the 5' piece stops in the middle of its contig: not an assembly break
    assert (
        _join([_fragment(ALLELE[:250], 0, contig="ctgA", contig_start=300), three])
        is None
    )
    # a few dozen bases of misassembled flank at the junction are tolerated
    assert (
        _join([five, _fragment(ALLELE[150:], 150, contig="ctgB", contig_start=40)])
        is not None
    )


def test_minus_strand_split_needs_contig_start_then_contig_end() -> None:
    five = _fragment(
        ALLELE[:250], 0, strand="-", contig="ctgA", contig_start=0, contig_length=1000
    )
    three = _fragment(
        ALLELE[150:],
        150,
        strand="-",
        contig="ctgB",
        contig_start=750,
        contig_length=1000,
    )
    assert _join([five, three]) is not None
    assert (
        _join(
            [
                _fragment(ALLELE[:250], 0, strand="-", contig="ctgA", contig_start=500),
                three,
            ]
        )
        is None
    )


def test_tiled_sequence_is_verified_against_the_scheme() -> None:
    five = _fragment(ALLELE[:250], 0, contig="ctgA", contig_start=750)
    three = _fragment(ALLELE[150:], 150, contig="ctgB", contig_start=0)
    table = {(LOCUS, ALLELE): ("7", "9")}
    lookup = lambda locus, seq: table.get((locus, seq))  # noqa: E731

    joined = _join([five, three], lookup)
    assert joined is not None and joined.verified
    assert joined.allele_ids == ("7", "9")
    assert joined.synthetic is not None
    assert (
        joined.synthetic.allele_id,
        joined.synthetic.identity,
        joined.synthetic.coverage,
    ) == (
        "7",
        100.0,
        1.0,
    )
    assert (joined.synthetic.allele_start, joined.synthetic.allele_end) == (
        0,
        len(ALLELE),
    )

    call = call_best_allele(
        [],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=[five, three],
        allele_hash_lookup=lookup,
    )
    assert call.call_type == "exact"
    assert call.allele_id == "7"
    assert sorted(call.allele_ids) == ["7", "9"] and call.multiple_hits
    assert call.fragments is not None and len(call.fragments) == 2


def test_pieces_of_different_alleles_join_only_when_verified() -> None:
    # a split gene's pieces often hit different representatives of the locus
    allele_b = ALLELE[:200] + ("A" if ALLELE[200] != "A" else "C") + ALLELE[201:]
    five = _fragment(ALLELE[:250], 0, allele_id="1", contig="ctgA", contig_start=750)
    three = _fragment(
        allele_b[150:],
        150,
        allele_id="2",
        allele_length=len(allele_b),
        contig="ctgB",
        contig_start=0,
    )
    lookup = lambda locus, seq: ("7",) if seq == ALLELE else None  # noqa: E731

    assert _join([five, three]) is None  # no lookup: nothing is evidence
    joined = _join([five, three], lookup)
    # the SNP sits inside the overlap: any tiling is off-register and cannot
    # hash to an allele
    assert joined is None

    # same piece sequences (both from the genome) with different allele labels
    three_same = _fragment(
        ALLELE[150:], 150, allele_id="2", contig="ctgB", contig_start=0
    )
    joined = _join([five, three_same], lookup)
    assert joined is not None and joined.verified and joined.allele_id == "7"


def test_unrelated_pieces_at_contig_boundaries_are_not_joined() -> None:
    other = "".join(
        random.Random(11).choice("ACGT") for _ in range(250)
    )  # periodic is fine here
    five = _fragment(ALLELE[:250], 0, contig="ctgA", contig_start=750)
    three = _fragment(other, 150, contig="ctgB", contig_start=0)
    assert (
        _join([five, three], lambda locus, seq: ("7",) if seq == ALLELE else None)
        is None
    )


def test_mode_ladder_covers_every_alignment_backend_but_kma() -> None:
    assert {
        "minimap2",
        "minibwa",
        "strobealign",
        "blastn",
        "nucmer",
    } == CT._LADDER_BACKENDS
    assert "kma" not in CT._LADDER_BACKENDS


def test_ultrafast_skips_stage0_only_for_minimap2(tmp_path: Path) -> None:
    reps = tmp_path / "alleles.fasta"
    reps.write_text(">x_1\n" + "A" * 50 + "\n", encoding="utf-8")
    common = dict(
        scheme_type="cgmlst", n_loci=3000, cgmlst_mode="ultrafast", reps_fasta=reps
    )
    assert CT._should_run_stage0_cds(backend="minimap2", **common) is False
    for backend in ("minibwa", "strobealign", "blastn", "nucmer", "kma"):
        assert CT._should_run_stage0_cds(backend=backend, **common) is True
    assert (
        CT._should_run_stage0_cds(
            backend="minimap2", **{**common, "cgmlst_mode": "fast"}
        )
        is True
    )


def test_fragment_cap_keeps_every_distinct_placement() -> None:
    from gmlst.aligners._strobealign_sam import cap_and_select_fragments

    def _placement(contig_start: int, allele_id: str) -> AlleleMatch:
        return _fragment(
            ALLELE[:250],
            0,
            allele_id=allele_id,
            contig="ctgA",
            contig_start=contig_start,
        )

    # 120 alleles share the 5' piece; one allele has the 3' piece
    frags = [_placement(750, str(i)) for i in range(120)] + [
        _fragment(ALLELE[150:], 150, allele_id="9", contig="ctgB", contig_start=0)
    ]
    _best, capped = cap_and_select_fragments(frags)
    placements = {(f.query_contig, f.query_start, f.query_end) for f in capped}
    assert ("ctgB", 0, 250) in placements
    assert ("ctgA", 750, 1000) in placements
    assert len(capped) <= 100


def test_minibwa_builds_the_sample_index_once_per_sample(
    tmp_path: Path, monkeypatch
) -> None:
    from gmlst.aligners import minibwa as mb

    sample = tmp_path / "g.fna"
    sample.write_text(">c\n" + "ACGT" * 100 + "\n", encoding="utf-8")
    index_calls: list[list[str]] = []

    def _fake_run(cmd, **_kwargs):
        index_calls.append(cmd)
        if cmd[1] == "index":
            Path(cmd[-1]).parent.mkdir(parents=True, exist_ok=True)
            Path(cmd[-1] + ".mbw").write_bytes(b"x")  # minibwa writes <prefix>.mbw/.l2b

        class _R:
            returncode = 0
            stderr = ""

        return _R()

    monkeypatch.setattr(mb.shutil, "which", lambda _n: "/usr/bin/minibwa")
    monkeypatch.setattr(mb.subprocess, "run", _fake_run)
    aligner = mb.MinibwaAligner(threads=1)
    first = aligner._sample_index_prefix(sample)
    second = aligner._sample_index_prefix(sample)
    assert first is not None and first == second
    assert sum(1 for c in index_calls if c[1] == "index") == 1
    aligner._discard_sample_indexes()
    assert not first.parent.exists()


def test_disjoint_adjacent_pieces_join_only_when_verified() -> None:
    # an aligner that soft-clips the unaligned part of a read leaves exactly
    # adjacent pieces: no overlap to check, so only the hash can settle them
    rng = random.Random(5)
    long_allele = "".join(rng.choice("ACGT") for _ in range(1000))
    lookup = lambda locus, seq: ("7",) if seq == long_allele else None  # noqa: E731
    five = _fragment(
        long_allele[:465],
        0,
        allele_length=1000,
        contig="ctgA",
        contig_start=23781 - 465,
        contig_length=23781,
    )
    three = _fragment(
        long_allele[465:], 465, allele_length=1000, contig="ctgB", contig_start=0
    )
    unverified = _join([five, three])
    assert unverified is not None and unverified.kind == "joint"
    verified = _join([five, three], lookup)
    assert verified is not None and verified.verified
    assert verified.synthetic is not None
    assert (verified.synthetic.allele_id, verified.synthetic.sequence) == (
        "7",
        long_allele,
    )
    # a gap the allele does not have is not tiled, even with a lookup
    gapped = _fragment(
        long_allele[480:], 480, allele_length=1000, contig="ctgB", contig_start=0
    )
    result = _join([five, gapped], lookup)
    assert result is not None and not result.verified


def test_strobealign_clipped_segments_are_allele_oriented() -> None:
    from gmlst._gseek_parsers import split_cached
    from gmlst.aligners._strobealign_sam import (
        clipped_segments,
        parse_rescue_name,
        rescue_read_name,
    )

    read = "".join(random.Random(3).choice("ACGT") for _ in range(1000))
    comp = str.maketrans("ACGT", "TGCA")
    rc = read.translate(comp)[::-1]
    # forward: 465S then 535M; SEQ is the read itself
    line = f"loc_1\t0\tctg\t1\t60\t465S535M\t*\t0\t0\t{read}\t*\tNM:i:0"
    cols = line.split("\t")
    cols = [c.encode() for c in cols]
    (seg,) = clipped_segments(cols, {})
    assert seg[:4] == ("loc", "1", 0, 465)
    assert seg[4].decode() == read[:465]
    # reverse: 535M then 465S; SEQ is the reverse complement of the read
    line = f"loc_1\t16\tctg\t1\t60\t535M465S\t*\t0\t0\t{rc}\t*\tNM:i:0"
    cols = [c.encode() for c in line.split("\t")]
    (seg,) = clipped_segments(cols, {})
    assert seg[:4] == ("loc", "1", 0, 465)
    assert seg[4].decode() == read[:465]
    # short clips are ignored
    line = f"loc_1\t0\tctg\t1\t60\t20S980M\t*\t0\t0\t{read}\t*\tNM:i:0"
    assert clipped_segments([c.encode() for c in line.split("\t")], {}) == []
    name = rescue_read_name("loc_1", "7", 465)
    locus, allele_part = split_cached(name)
    assert locus == "loc_1"
    assert parse_rescue_name(allele_part) == ("7", 465)


def _split_copy(
    seq: str,
    *,
    allele_id: str,
    contigs: tuple[str, str],
    contig_length: int = 1000,
) -> list[AlleleMatch]:
    """A gene copy broken over an assembly gap: 5' piece at the end of one
    contig, 3' piece at the start of the next (50 bp overlap)."""
    five = _fragment(
        seq[:250],
        0,
        allele_id=allele_id,
        contig=contigs[0],
        contig_length=contig_length,
        contig_start=contig_length - 250,
    )
    three = _fragment(
        seq[200:], 200, allele_id=allele_id, contig=contigs[1], contig_start=0
    )
    return [five, three]


def test_split_copies_with_different_alleles_report_conflicting_multi_copy() -> None:
    copy_a = ALLELE
    copy_b = ALLELE[:100] + ("A" if ALLELE[100] != "A" else "C") + ALLELE[101:]
    lookup = lambda locus, seq: {copy_a: ("72",), copy_b: ("4367",)}.get(seq)  # noqa: E731
    pieces = [
        *_split_copy(copy_a, allele_id="72", contigs=("ctgA", "ctgB")),
        *_split_copy(copy_b, allele_id="4367", contigs=("ctgC", "ctgD")),
    ]
    joined = _join(pieces, lookup)
    assert joined is not None and joined.verified
    assert {*joined.allele_ids, *(m.allele_id for m in joined.extra)} == {
        "72",
        "4367",
    }
    # one copy of each allele: the pieces pair up two by two
    assert joined.synthetic is not None and joined.synthetic.copy_count == 1
    assert all(m.copy_count == 1 for m in joined.extra)

    call = call_best_allele(
        [],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=pieces,
        allele_hash_lookup=lookup,
    )
    assert call.call_type == "exact"
    assert call.multiple_hits and sorted(call.allele_ids) == ["4367", "72"]
    assert call.fragments is not None and len(call.fragments) == 4


def test_split_copies_with_the_same_allele_report_the_copy_count() -> None:
    lookup = lambda locus, seq: ("5",) if seq == ALLELE else None  # noqa: E731
    pieces = [
        *_split_copy(ALLELE, allele_id="5", contigs=("ctgA", "ctgB")),
        *_split_copy(ALLELE, allele_id="5", contigs=("ctgC", "ctgD")),
    ]
    joined = _join(pieces, lookup)
    assert joined is not None and joined.verified and joined.allele_id == "5"
    assert joined.extra == [] and joined.synthetic is not None
    assert joined.synthetic.copy_count == 2

    call = call_best_allele(
        [],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=pieces,
        allele_hash_lookup=lookup,
    )
    assert call.call_type == "exact" and call.allele_id == "5"
    assert not call.multiple_hits and call.copy_count == 2


def test_split_second_copy_counts_next_to_an_intact_first_copy() -> None:
    lookup = lambda locus, seq: ("5",) if seq == ALLELE else None  # noqa: E731
    intact = _fragment(ALLELE, 0, allele_id="5", contig="ctgZ", contig_start=100)
    pieces = _split_copy(ALLELE, allele_id="5", contigs=("ctgA", "ctgB"))
    call = call_best_allele(
        [intact],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=[*pieces, intact],
        allele_hash_lookup=lookup,
    )
    assert call.call_type == "exact" and call.allele_id == "5"
    assert not call.multiple_hits and call.copy_count == 2

    copy_b = ALLELE[:100] + ("A" if ALLELE[100] != "A" else "C") + ALLELE[101:]
    lookup_b = lambda locus, seq: {ALLELE: ("5",), copy_b: ("6",)}.get(seq)  # noqa: E731
    pieces = _split_copy(copy_b, allele_id="6", contigs=("ctgA", "ctgB"))
    call = call_best_allele(
        [intact],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=[*pieces, intact],
        allele_hash_lookup=lookup_b,
    )
    assert call.call_type == "exact" and call.multiple_hits
    assert sorted(call.allele_ids) == ["5", "6"]
    assert call.allele_id == call.allele_ids[0]

    # overlapping pieces settle their junction by sequence, so the split copy
    # counts even without a lookup ...
    call = call_best_allele(
        [intact], min_identity=95.0, min_coverage=0.95, fragments=[*pieces, intact]
    )
    assert call.multiple_hits and sorted(call.allele_ids) == ["5", "6"]

    # ... but exactly adjacent pieces (no overlap) are evidence only when the
    # concatenation hashes to a scheme allele
    adjacent = [
        _fragment(copy_b[:200], 0, allele_id="6", contig="ctgA", contig_start=800),
        _fragment(copy_b[200:], 200, allele_id="6", contig="ctgB", contig_start=0),
    ]
    call = call_best_allele(
        [intact], min_identity=95.0, min_coverage=0.95, fragments=[*adjacent, intact]
    )
    assert call.allele_id == "5" and not call.multiple_hits and call.copy_count == 1
    call = call_best_allele(
        [intact],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=[*adjacent, intact],
        allele_hash_lookup=lookup_b,
    )
    assert call.multiple_hits and sorted(call.allele_ids) == ["5", "6"]


def test_contig_break_in_a_tandem_repeat_reports_both_consistent_alleles() -> None:
    # allele 4367 = allele 72 plus one extra 9-bp repeat unit at the junction;
    # the assembly breaks inside the repeat, so the 3' piece may start before
    # or after the extra unit and both alleles are consistent with the pieces
    unit = "TATACTATT"
    a72 = ALLELE[:250] + unit + ALLELE[250:]
    a4367 = ALLELE[:250] + unit + unit + ALLELE[250:]
    lookup = lambda locus, seq: {a72: ("72",), a4367: ("4367",)}.get(seq)  # noqa: E731
    five = _fragment(a72[:259], 0, allele_id="72", contig="ctgA", contig_start=741)
    three_short = _fragment(
        a4367[259:], 259, allele_id="4367", contig="ctgB", contig_start=3
    )
    three_long = _fragment(
        a72[247:], 247, allele_id="72", contig="ctgB", contig_start=0
    )
    assert len(three_long.sequence) == len(three_short.sequence) + 3

    joined = _join([five, three_long], lookup)
    assert joined is not None and joined.allele_id == "72" and joined.extra == []
    joined = _join([five, three_short], lookup)
    assert joined is not None and joined.allele_id == "4367" and joined.extra == []

    # both 3' pieces (different alignments of the same contig tip): the repeat
    # count is not settled by the assembly, so both alleles are reported
    joined = _join([five, three_short, three_long], lookup)
    assert joined is not None and joined.verified
    assert {*joined.allele_ids, *(m.allele_id for m in joined.extra)} == {
        "72",
        "4367",
    }
    call = call_best_allele(
        [],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=[five, three_short, three_long],
        allele_hash_lookup=lookup,
    )
    assert call.call_type == "exact" and call.multiple_hits
    assert sorted(call.allele_ids) == ["4367", "72"]
    assert call.copy_count == 1


def test_contig_flanks_and_the_scheme_settle_a_clipped_junction() -> None:
    # the aligner clipped the 5' piece before a 9-bp repeat unit that the
    # contig carries on; the hash of the bare pieces would "verify" the allele
    # without the unit, which the genome does not have
    unit = "TATACTATT"
    a72 = ALLELE[:250] + unit + ALLELE[250:]
    a4367 = ALLELE[:250] + unit + unit + ALLELE[250:]
    contigs = {
        "ctgA": "C" * 750 + ALLELE[:250] + unit,
        "ctgB": ALLELE[250:] + "G" * 600,
    }
    five = _fragment(
        ALLELE[:250],
        0,
        allele_id="1",
        contig="ctgA",
        contig_start=750,
        contig_length=len(contigs["ctgA"]),
    )
    three = _fragment(
        ALLELE[250:400],
        250,
        allele_id="1",
        contig="ctgB",
        contig_start=0,
        contig_length=len(contigs["ctgB"]),
    )
    lookup = lambda locus, seq: ("1",) if seq == ALLELE else None  # noqa: E731
    alleles = lambda locus: [("1", ALLELE), ("72", a72), ("4367", a4367)]  # noqa: E731
    genome = lambda contig, start, end: contigs[contig][max(start, 0) : end]  # noqa: E731

    bare = join_locus_fragments(
        [five, three], min_identity=95.0, min_coverage=0.95, allele_hash_lookup=lookup
    )
    assert bare is not None and bare.allele_ids == ("1",)

    joined = join_locus_fragments(
        [five, three],
        min_identity=95.0,
        min_coverage=0.95,
        allele_hash_lookup=lookup,
        locus_alleles=alleles,
        contig_sequence=genome,
    )
    assert joined is not None and joined.verified
    assert set(joined.allele_ids) == {"72", "4367"}
    call = call_best_allele(
        [],
        min_identity=95.0,
        min_coverage=0.95,
        fragments=[five, three],
        allele_hash_lookup=lookup,
        locus_alleles=alleles,
        contig_sequence=genome,
    )
    assert call.call_type == "exact" and call.multiple_hits
    assert sorted(call.allele_ids) == ["4367", "72"]


def test_misassembled_flank_at_a_junction_falls_back_to_the_pieces() -> None:
    # the contig carries 8 bases beyond the 5' piece that no allele has (a
    # messy contig end): the break is then taken to start where the piece ends
    tail = "GGGGGGGG"
    contigs = {
        "ctgA": "C" * 700 + ALLELE[:300] + tail,
        "ctgB": ALLELE[250:] + "G" * 600,
    }
    five = _fragment(
        ALLELE[:300],
        0,
        allele_id="1",
        contig="ctgA",
        contig_start=700,
        contig_length=len(contigs["ctgA"]),
    )
    three = _fragment(
        ALLELE[250:400], 250, allele_id="1", contig="ctgB", contig_start=0
    )
    lookup = lambda locus, seq: ("1",) if seq == ALLELE else None  # noqa: E731
    alleles = lambda locus: [("1", ALLELE)]  # noqa: E731
    genome = lambda contig, start, end: contigs[contig][max(start, 0) : end]  # noqa: E731
    joined = join_locus_fragments(
        [five, three],
        min_identity=95.0,
        min_coverage=0.95,
        allele_hash_lookup=lookup,
        locus_alleles=alleles,
        contig_sequence=genome,
    )
    assert joined is not None and joined.verified and joined.allele_ids == ("1",)

    # with a wrong base inside the piece itself nothing is consistent
    wrong = "A" if ALLELE[300] != "A" else "C"
    contigs["ctgA"] = "C" * 700 + ALLELE[:300] + wrong + tail
    five = _fragment(
        ALLELE[:301],
        0,
        allele_id="1",
        contig="ctgA",
        contig_start=700,
        contig_length=len(contigs["ctgA"]),
    )
    joined = join_locus_fragments(
        [five, three],
        min_identity=95.0,
        min_coverage=0.95,
        allele_hash_lookup=lookup,
        locus_alleles=alleles,
        contig_sequence=genome,
    )
    assert joined is None or not joined.verified
