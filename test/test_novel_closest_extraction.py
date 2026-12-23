"""Tests for --novel-allele sequence extraction on closest/novel (~X) calls."""

from __future__ import annotations

import logging
import random
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest

from gmlst._gseek_parsers import (
    _revcomp,
    extract_contig_match_sequence,
    parse_minimap2_paf_fast,
)
from gmlst.aligners.base import AlleleMatch
from gmlst.aligners.minimap2 import Minimap2Aligner
from gmlst.calling.allele import call_all_loci, call_best_allele
from gmlst.novel.reader import NovelDataReader
from gmlst.novel.service import collect_novel_typing_results
from gmlst.novel.writer import NovelAlleleWriter, NovelProfileWriter


def _mutate_base(seq: str, pos: int) -> str:
    alt = {"A": "T", "T": "C", "C": "G", "G": "A"}[seq[pos]]
    return seq[:pos] + alt + seq[pos + 1 :]


def test_extract_contig_match_sequence_extends_soft_clips_both_strands() -> None:
    allele = "ATGCTAGCTAGCATCGATCGATCGATCGATCGATCGATCGATCGATCGATCG"
    # Embed allele on '+' strand inside flanking sequence and simulate a 2bp 5' clip.
    flank = "GGGGGGGGGG"
    contig_plus = flank + allele + flank
    m_plus = AlleleMatch(
        locus="adk",
        allele_id="1",
        identity=96.0,
        coverage=0.96,
        strand="+",
        query_contig="c1",
        query_start=len(flank) + 2,
        query_end=len(flank) + len(allele),
        allele_length=len(allele),
        allele_start=2,
        allele_end=len(allele),
    )
    assert (
        extract_contig_match_sequence({"c1": contig_plus}, m_plus, extend_clips=True)
        == allele
    )
    assert (
        extract_contig_match_sequence({"c1": contig_plus}, m_plus, extend_clips=False)
        == allele[2:]
    )

    # Embed reverse-complemented allele on '-' strand and simulate a 2bp 5' clip
    # (which sits at the right end of the contig alignment on '-' strand).
    contig_minus = flank + _revcomp(allele) + flank
    m_minus = AlleleMatch(
        locus="adk",
        allele_id="1",
        identity=96.0,
        coverage=0.96,
        strand="-",
        query_contig="c2",
        query_start=len(flank),
        query_end=len(flank) + len(allele) - 2,
        allele_length=len(allele),
        allele_start=2,
        allele_end=len(allele),
    )
    assert (
        extract_contig_match_sequence({"c2": contig_minus}, m_minus, extend_clips=True)
        == allele
    )

    # Out-of-bounds extension safely falls back to the aligned span.
    m_edge = AlleleMatch(
        locus="adk",
        allele_id="1",
        identity=96.0,
        coverage=0.96,
        strand="+",
        query_contig="c3",
        query_start=0,
        query_end=len(allele) - 2,
        allele_length=len(allele),
        allele_start=2,
        allele_end=len(allele),
    )
    assert (
        extract_contig_match_sequence({"c3": allele[2:]}, m_edge, extend_clips=True)
        == allele[2:]
    )


def test_parse_minimap2_paf_fast_populates_match_sequences(tmp_path: Path) -> None:
    allele = "ACGT" * 25
    mutated = _mutate_base(allele, 0)
    flank = "TTTTT"
    sample_fa = tmp_path / "sample.fna"
    sample_fa.write_text(f">ctg1\n{flank}{mutated}{flank}\n", encoding="utf-8")

    paf = tmp_path / "out.paf"
    # Simulate 1bp 5' soft-clip at the mutated first base.
    qlen = len(allele)
    tlen = len(flank) * 2 + qlen
    tstart = len(flank) + 1
    tend = len(flank) + qlen
    paf.write_text(
        f"adk_1\t{qlen}\t1\t{qlen}\t+\tctg1\t{tlen}\t{tstart}\t{tend}\t"
        f"{qlen - 1}\t{qlen - 1}\t60\n",
        encoding="utf-8",
    )

    matches, fragments = parse_minimap2_paf_fast(paf, ["adk"], sample_fa)
    assert len(matches) == 1
    assert matches[0].sequence == mutated
    assert len(fragments) == 1
    assert fragments[0].sequence == mutated[1:]


def test_call_best_allele_populates_novel_sequence_for_closest_and_not_partial() -> (
    None
):
    seq = "ATGC" * 50
    closest_match = AlleleMatch(
        locus="adk",
        allele_id="3",
        identity=99.0,
        coverage=1.0,
        score=99.0,
        alignment_length=len(seq),
        sequence=seq[:10] + "--" + seq[10:],
    )
    closest_call = call_best_allele([closest_match])
    assert closest_call.call_type == "closest"
    assert closest_call.novel_sequence == seq

    partial_match = AlleleMatch(
        locus="adk",
        allele_id="3",
        identity=98.0,
        coverage=0.75,
        score=73.5,
        alignment_length=150,
        sequence=seq[:150],
    )
    partial_call = call_best_allele([partial_match])
    assert partial_call.call_type == "partial"
    assert partial_call.novel_sequence is None


def test_collect_novel_typing_results_saves_closest_and_assigns_profile_id(
    tmp_path: Path,
) -> None:
    allele_writer = NovelAlleleWriter(tmp_path)
    profile_writer = NovelProfileWriter(tmp_path, ["adk", "gyrB"])
    seq = "ATGCTAGCTAGCATCG"
    result = SimpleNamespace(
        sample_id="iso1",
        st=None,
        is_complete=True,
        has_conflicting_multicopy=False,
        locus_calls={
            "adk": SimpleNamespace(
                call_type="closest", allele_id="7", novel_sequence=seq
            ),
            "gyrB": SimpleNamespace(
                call_type="exact", allele_id="2", novel_sequence=None
            ),
        },
    )
    collect_novel_typing_results(
        results=[result],
        allele_writer=allele_writer,
        profile_writer=profile_writer,
        logger=logging.getLogger("test.novel.closest"),
    )
    written = allele_writer.write()
    assert "adk" in written
    profile_path = profile_writer.write()
    assert profile_path is not None

    alleles_by_locus, profiles = NovelDataReader(tmp_path).read_all()
    assert list(alleles_by_locus) == ["adk"]
    assert alleles_by_locus["adk"][0].allele_id == "n1"
    assert alleles_by_locus["adk"][0].sequence == seq
    assert len(profiles) == 1
    assert profiles[0].allele_calls == {"adk": "n1", "gyrB": "2"}


@pytest.mark.skipif(shutil.which("minimap2") is None, reason="minimap2 not installed")
def test_minimap2_e2e_novel_allele_saves_closest_skips_exact_and_partial(
    tmp_path: Path,
) -> None:
    # Build deterministic, non-repetitive 450 bp allele sequences.
    rng = random.Random(42)
    bases = "ACGT"
    loc_exact = "".join(rng.choice(bases) for _ in range(450))
    loc_closest_ref = "".join(rng.choice(bases) for _ in range(450))
    loc_minus_ref = "".join(rng.choice(bases) for _ in range(450))
    loc_partial_ref = "".join(rng.choice(bases) for _ in range(450))

    # Introduce 2 internal SNPs on loc_closest (+ strand) and a 5'-terminal + internal
    # SNP on loc_minus (- strand), while truncating loc_partial to 70% length.
    loc_closest_mut = _mutate_base(_mutate_base(loc_closest_ref, 120), 300)
    loc_minus_mut = _mutate_base(_mutate_base(loc_minus_ref, 0), 210)
    loc_partial_trunc = loc_partial_ref[:315]

    alleles_fa = tmp_path / "alleles.fasta"
    alleles_fa.write_text(
        f">locA_1\n{loc_exact}\n"
        f">locB_1\n{loc_closest_ref}\n"
        f">locC_1\n{loc_minus_ref}\n"
        f">locD_1\n{loc_partial_ref}\n",
        encoding="utf-8",
    )
    spacer = "".join(rng.choice(bases) for _ in range(200))
    sample_fa = tmp_path / "sample.fna"
    sample_fa.write_text(
        f">c1\n{spacer}{loc_exact}{spacer}{loc_closest_mut}{spacer}"
        f"{_revcomp(loc_minus_mut)}{spacer}\n"
        f">c2\n{loc_partial_trunc}\n",
        encoding="utf-8",
    )

    loci = ["locA", "locB", "locC", "locD"]
    aln = Minimap2Aligner(threads=1).align(sample_fa, alleles_fa, loci, "fasta")
    calls = call_all_loci(aln, loci)

    assert calls["locA"].call_type == "exact"
    assert calls["locA"].novel_sequence is None
    assert calls["locB"].call_type == "closest"
    assert calls["locB"].novel_sequence == loc_closest_mut
    assert calls["locC"].call_type == "closest"
    assert calls["locC"].novel_sequence == loc_minus_mut
    assert calls["locD"].call_type == "partial"
    assert calls["locD"].novel_sequence is None

    novel_dir = tmp_path / "novel_out"
    writer = NovelAlleleWriter(novel_dir)
    result = SimpleNamespace(
        sample_id="sample",
        st=None,
        is_complete=False,
        has_conflicting_multicopy=False,
        locus_calls=calls,
    )
    collect_novel_typing_results(
        results=[result],
        allele_writer=writer,
        profile_writer=None,
        logger=logging.getLogger("test.novel.e2e"),
    )
    written = writer.write()
    assert set(written) == {"locB", "locC"}
    alleles_by_locus, _ = NovelDataReader(novel_dir).read_all()
    assert alleles_by_locus["locB"][0].sequence == loc_closest_mut
    assert alleles_by_locus["locC"][0].sequence == loc_minus_mut
