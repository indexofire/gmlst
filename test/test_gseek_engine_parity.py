"""Real-tool parity for the gseek engine: legacy vs gseek on a tiny scheme.

Every backend must report the same ``AlleleMatch`` rows under
``GMLST_ENGINE=legacy`` and ``GMLST_ENGINE=gseek`` when the binaries are on
PATH. Each backend is skipped when its tool chain is missing, so the default
suite stays hermetic.
"""

from __future__ import annotations

import logging
import random
import shutil
from dataclasses import dataclass
from pathlib import Path

import pytest

from gmlst.aligners import get_aligner
from gmlst.aligners.base import AlignmentResult

_REQUIRED_TOOLS = {
    "blastn": ("blastn", "makeblastdb"),
    "minimap2": ("minimap2",),
    "kma": ("kma",),
    "nucmer": ("nucmer", "show-coords"),
}
_LOCI = ["abcZ", "recA"]
_COMP = str.maketrans("ACGT", "TGCA")
_FLANK = 1500
_READ_LEN = 75
_READ_STRIDE = 7


@dataclass(frozen=True)
class _Scheme:
    """Two loci with two alleles each, an assembly and tiled reads."""

    allele_fastas: tuple[Path, ...]
    assembly: Path
    reads: Path


def _sequence(seed: int, length: int) -> str:
    # One RNG per sequence: re-seeding per base would yield a homopolymer.
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _mutate(sequence: str, positions: list[int]) -> str:
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    bases = list(sequence)
    for position in positions:
        bases[position] = swap[bases[position]]
    return "".join(bases)


@pytest.fixture(scope="module")
def scheme(tmp_path_factory: pytest.TempPathFactory) -> _Scheme:
    """abcZ_1 on the + strand and recA_2 on the - strand of one contig."""
    root = tmp_path_factory.mktemp("gseek_parity_scheme")
    abcz_1 = _sequence(1, 400)
    abcz_2 = _mutate(abcz_1, [50, 120, 201, 260, 333])
    reca_1 = _sequence(2, 350)
    reca_2 = _mutate(reca_1, [30, 180, 299])
    abcz = root / "abcZ.tfa"
    abcz.write_text(f">abcZ_1\n{abcz_1}\n>abcZ_2\n{abcz_2}\n")
    reca = root / "recA.tfa"
    reca.write_text(f">recA_1\n{reca_1}\n>recA_2\n{reca_2}\n")

    flank = _sequence(3, _FLANK)
    reca_2_reverse = reca_2.translate(_COMP)[::-1]
    contig = f"{flank}{abcz_1}{flank}{reca_2_reverse}{flank}"
    assembly = root / "genome.fna"
    assembly.write_text(f">contig1\n{contig}\n")
    reads = root / "reads.fq"
    reads.write_text(
        "".join(
            f"@r{start}\n{contig[start : start + _READ_LEN]}\n+\n{'I' * _READ_LEN}\n"
            for start in range(0, len(contig) - _READ_LEN, _READ_STRIDE)
        )
    )
    return _Scheme(allele_fastas=(abcz, reca), assembly=assembly, reads=reads)


def _rows(result: AlignmentResult) -> list[tuple[str, str, float, float, str]]:
    """Comparable view: identity/coverage rounded to what both engines report."""
    return sorted(
        (
            match.locus,
            match.allele_id,
            round(match.identity, 3),
            round(match.coverage, 4),
            match.strand,
        )
        for match in result.matches
    )


def _run(backend: str, scheme: _Scheme, work: Path) -> AlignmentResult:
    aligner = get_aligner(backend, threads=2)
    if backend == "kma":
        sample, input_type = scheme.reads, "fastq"
    else:
        sample, input_type = scheme.assembly, "fasta"
    index_path = aligner.index(list(scheme.allele_fastas), work)
    return aligner.align(sample, index_path, _LOCI, input_type)


@pytest.mark.parametrize("backend", sorted(_REQUIRED_TOOLS))
def test_gseek_engine_reports_the_legacy_rows(
    backend: str,
    scheme: _Scheme,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Given one scheme and sample, When both engines run, Then the rows agree."""
    if not all(shutil.which(tool) for tool in _REQUIRED_TOOLS[backend]):
        pytest.skip(f"{backend} tool chain not on PATH")
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    rows = {}
    depths = {}
    for engine in ("legacy", "gseek"):
        monkeypatch.setenv("GMLST_ENGINE", engine)
        work = tmp_path / engine
        work.mkdir()
        result = _run(backend, scheme, work)
        rows[engine] = _rows(result)
        depths[engine] = sorted(
            (m.locus, m.allele_id, m.depth)
            for m in result.matches
            if m.depth is not None
        )
    assert rows["legacy"], "the legacy engine found no allele"
    assert rows["gseek"] == rows["legacy"]
    assert depths["gseek"] == depths["legacy"]


@pytest.mark.parametrize("backend", sorted(_REQUIRED_TOOLS))
def test_best_call_is_the_designed_allele(
    backend: str,
    scheme: _Scheme,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Both engines pick abcZ_1 and recA_2 as exact full-length matches.

    recA_2 sits on the minus strand: the read/contig aligners report it, KMA
    works on k-mers and always reports "+", and gmlst's nucmer path does not
    report strand in either engine (a documented simplification).
    """
    if not all(shutil.which(tool) for tool in _REQUIRED_TOOLS[backend]):
        pytest.skip(f"{backend} tool chain not on PATH")
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    rec_a_strand = "-" if backend in {"blastn", "minimap2"} else "+"
    for engine in ("legacy", "gseek"):
        monkeypatch.setenv("GMLST_ENGINE", engine)
        work = tmp_path / engine
        work.mkdir()
        result = _run(backend, scheme, work)
        for locus, allele, strand in (
            ("abcZ", "1", "+"),
            ("recA", "2", rec_a_strand),
        ):
            best = result.matches_for(locus)[0]
            assert best.allele_id == allele, (engine, locus, best)
            assert best.identity == pytest.approx(100.0), (engine, locus, best)
            assert best.coverage == pytest.approx(1.0), (engine, locus, best)
            assert best.strand == strand, (engine, locus)
            assert best.is_exact


@pytest.mark.parametrize("backend", ("blastn", "minimap2", "kma"))
def test_shadow_mode_reports_no_mismatch_warnings(
    backend: str,
    scheme: _Scheme,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
) -> None:
    """Shadow mode compares legacy vs optimized gseek with zero mismatch warnings."""
    if not all(shutil.which(tool) for tool in _REQUIRED_TOOLS[backend]):
        pytest.skip(f"{backend} tool chain not on PATH")
    monkeypatch.setenv("GSEEK_CACHE_DIR", str(tmp_path / "gseek-cache"))
    monkeypatch.setenv("GMLST_ENGINE", "shadow")
    work = tmp_path / "shadow"
    work.mkdir()
    with caplog.at_level(logging.WARNING):
        result = _run(backend, scheme, work)
    assert result.matches
    warnings = "\n".join(rec.getMessage() for rec in caplog.records)
    assert "results differ" not in warnings
    assert "gseek path failed" not in warnings
