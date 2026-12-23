"""Parity and regression tests for direct gseek parsers and parallel typing context."""

from __future__ import annotations

import random
import shutil
from pathlib import Path
from typing import Any

import pytest

from gmlst._gseek_parsers import (
    parse_blast_tsv_fast,
    parse_kma_res_fast,
    parse_minimap2_paf_fast,
)
from gmlst.aligners.base import AlleleMatch
from gmlst.aligners.blastn import _parse_blast_output
from gmlst.aligners.kma import _parse_kma_res
from gmlst.aligners.minimap2 import _parse_paf
from gmlst.commands.typing_runner import execute_typing_run
from gmlst.core import run_typing
from gmlst.database.cache import DatabaseCache
from gmlst.fasta_io import iter_fasta_records


def _match_tuple(m: AlleleMatch) -> tuple[Any, ...]:
    return (
        m.locus,
        m.allele_id,
        round(m.identity, 6),
        round(m.coverage, 6),
        m.strand,
        m.alignment_length,
        round(m.score, 6),
        m.depth,
        m.sequence,
        m.copy_count,
        m.query_contig,
        m.query_contig_length,
        m.query_start,
        m.query_end,
    )


def test_parse_minimap2_paf_fast_matches_legacy_parser(tmp_path: Path) -> None:
    contig_seq = "ACGTACGTACGT" + "TTGGCCAATTGGCCAA" + "GCTAGCTAGCTA"
    sample = tmp_path / "sample.fna"
    sample.write_text(f">ctg1\n{contig_seq}\n", encoding="utf-8")

    # Mix: NM:i: as first tag (tag 12), NM:i: buried after cg:Z:, minus strand,
    # multi-HSP per allele (tie + improvement), and >100 rows for capping.
    rows = [
        f"abcZ_1\t16\t0\t16\t+\tctg1\t{len(contig_seq)}\t12\t28\t16\t16\t60\tNM:i:0\tms:i:32\tcg:Z:16M",
        f"abcZ_1\t16\t0\t15\t+\tctg1\t{len(contig_seq)}\t12\t27\t15\t15\t60\tNM:i:0\tcg:Z:15M",
        f"abcZ_2\t16\t0\t16\t-\tctg1\t{len(contig_seq)}\t12\t28\t15\t16\t60\ttp:A:P\tAS:i:28\tNM:i:1\tcg:Z:16M",
        f"abcZ_2\t16\t0\t16\t-\tctg1\t{len(contig_seq)}\t12\t28\t14\t16\t60\tNM:i:2\tcg:Z:16M",
        f"ignored_1\t16\t0\t16\t+\tctg1\t{len(contig_seq)}\t0\t16\t16\t16\t60\tNM:i:0",
    ]
    for idx in range(3, 120):
        rows.append(
            f"recA_{idx}\t12\t0\t12\t+\tctg1\t{len(contig_seq)}\t0\t12\t11\t12\t60\tNM:i:1\tcg:Z:12M"
        )
    paf = tmp_path / "hits.paf"
    paf.write_text("\n".join(rows) + "\n", encoding="utf-8")

    loci = ["abcZ", "recA"]
    contigs = dict(iter_fasta_records(sample))
    leg_best, leg_cap = _parse_paf(paf, loci, contigs)
    fast_best, fast_cap = parse_minimap2_paf_fast(paf, loci, sample)

    assert [_match_tuple(m) for m in fast_best] == [_match_tuple(m) for m in leg_best]
    assert [_match_tuple(m) for m in fast_cap] == [_match_tuple(m) for m in leg_cap]
    # Both best matches and capped fragments carry sliced/revcomp sequences.
    assert all(m.sequence is not None for m in fast_best)
    minus_best = [m for m in fast_best if m.locus == "abcZ" and m.allele_id == "2"]
    assert minus_best and minus_best[0].sequence == "TTGGCCAATTGGCCAA"
    minus_frags = [f for f in fast_cap if f.locus == "abcZ" and f.allele_id == "2"]
    assert minus_frags and minus_frags[0].sequence == "TTGGCCAATTGGCCAA"


def test_parse_minimap2_paf_fast_dv_and_blen_fallback_without_nm(
    tmp_path: Path,
) -> None:
    sample = tmp_path / "sample.fna"
    sample.write_text(">ctg1\n" + "A" * 200 + "\n", encoding="utf-8")
    rows = [
        # Non-CIGAR PAF with dv:f:0.0050 -> 99.5% identity (not bogus 100%)
        "abcZ_1\t100\t0\t100\t+\tctg1\t200\t0\t100\t85\t100\t60\ttp:A:P\tdv:f:0.0050",
        # Non-CIGAR PAF without NM:i: or dv:f: -> nmatch / blen = 90.0%
        "abcZ_2\t100\t0\t100\t+\tctg1\t200\t0\t100\t90\t100\t60\ttp:A:P",
    ]
    paf = tmp_path / "no_nm.paf"
    paf.write_text("\n".join(rows) + "\n", encoding="utf-8")

    best, _ = parse_minimap2_paf_fast(paf, ["abcZ"], sample)
    by_id = {m.allele_id: m for m in best}
    assert by_id["1"].identity == pytest.approx(99.5)
    assert by_id["2"].identity == pytest.approx(90.0)


@pytest.mark.parametrize("count_same_copy", [False, True])
def test_parse_blast_tsv_fast_matches_legacy_parser(
    tmp_path: Path, count_same_copy: bool
) -> None:
    rows = [
        "abcZ_1\tctg1\t100.0\t100\t100\t1\t100\t10\t109\t1e-50\t185.0\t" + ("A" * 100),
        "abcZ_1\tctg2\t100.0\t100\t100\t1\t100\t209\t110\t1e-50\t185.0\t" + ("A" * 100),
        "abcZ_2\tctg1\t98.0\t100\t100\t1\t100\t109\t10\t1e-45\t174.0\t" + ("C" * 100),
        "other_1\tctg1\t100.0\t100\t100\t1\t100\t1\t100\t1e-50\t185.0\t" + ("G" * 100),
    ]
    for idx in range(1, 115):
        rows.append(
            f"recA_{idx}\tctg1\t99.0\t99\t100\t1\t99\t1\t99\t1e-40\t170.0\t{'T' * 99}"
        )
    tsv = tmp_path / "hits.tsv"
    tsv.write_text("\n".join(rows) + "\n", encoding="utf-8")

    loci = ["abcZ", "recA"]
    leg_best, leg_cap = _parse_blast_output(tsv, loci, count_same_copy=count_same_copy)
    fast_best, fast_cap = parse_blast_tsv_fast(
        tsv, loci, count_same_copy=count_same_copy
    )

    assert [_match_tuple(m) for m in fast_best] == [_match_tuple(m) for m in leg_best]
    assert [_match_tuple(m) for m in fast_cap] == [_match_tuple(m) for m in leg_cap]
    if count_same_copy:
        abcz1 = next(m for m in fast_best if m.locus == "abcZ" and m.allele_id == "1")
        assert abcz1.copy_count == 2


@pytest.mark.parametrize("input_type", ["fasta", "fastq"])
def test_parse_kma_res_fast_matches_legacy_parser(
    tmp_path: Path, input_type: str
) -> None:
    res = tmp_path / "out.res"
    res.write_text(
        "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
        "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
        "abcZ_1\t1000\t10\t500\t100.00\t100.00\t100.00\t100.00\t42.50\t100\t1e-26\n"
        "recA_2\t 980\t10\t450\t 99.50\t 99.80\t 99.50\t 99.80\t35.10\t 90\t1e-20\n"
        "skip_1\t 500\t10\t300\t 95.00\t 90.00\t 95.00\t 90.00\t10.00\t 50\t1e-10\n",
        encoding="utf-8",
    )
    loci = ["abcZ", "recA"]
    leg = _parse_kma_res(res, loci, input_type)  # type: ignore[arg-type]
    fast = parse_kma_res_fast(res, loci, input_type)  # type: ignore[arg-type]

    assert [_match_tuple(m) for m in fast] == [_match_tuple(m) for m in leg]


def test_bound_executor_caches_adapter_probe_per_resolver() -> None:
    pytest.importorskip("gseek")
    from gseek.execution import ToolProbe, ToolResolver

    from gmlst import _gseek_adapters as ga

    probe_calls = 0

    class _DummyAdapter:
        def probe(self, resolver: ToolResolver, **kwargs: Any) -> Any:
            nonlocal probe_calls
            probe_calls += 1

            class _Result:
                tools = (
                    ToolProbe(
                        name="minimap2",
                        path=Path("/usr/bin/minimap2"),
                        version="2.26",
                    ),
                )

            return _Result()

    resolver = ToolResolver()
    adapter = _DummyAdapter()
    first = ga.bound_executor(adapter, resolver)  # type: ignore[arg-type]
    second = ga.bound_executor(adapter, resolver)  # type: ignore[arg-type]
    assert first is second
    assert probe_calls == 1


def test_execute_typing_run_shared_context_matches_serial(
    tmp_path: Path,
) -> None:
    if not shutil.which("minimap2"):
        pytest.skip("minimap2 not on PATH")

    cache_root = tmp_path / "cache"
    scheme_dir = DatabaseCache(cache_root).scheme_dir("demo_1", "pubmlst")
    scheme_dir.mkdir(parents=True)

    def _rand_seq(seed: int, length: int) -> str:
        rng = random.Random(seed)
        return "".join(rng.choice("ACGT") for _ in range(length))

    seq_a = _rand_seq(11, 400)
    seq_b = _rand_seq(22, 350)
    (scheme_dir / "locA.tfa").write_text(f">locA_1\n{seq_a}\n", encoding="utf-8")
    (scheme_dir / "locB.tfa").write_text(f">locB_2\n{seq_b}\n", encoding="utf-8")
    (scheme_dir / "demo_1.txt").write_text(
        "ST\tlocA\tlocB\n7\t1\t2\n", encoding="utf-8"
    )
    (scheme_dir / ".meta.json").write_text(
        '{"scheme": "demo_1", "provider": "pubmlst", "loci": ["locA", "locB"]}',
        encoding="utf-8",
    )

    flank = _rand_seq(33, 1500)
    samples: list[Path] = []
    for idx in range(4):
        s_path = tmp_path / f"sample_{idx}.fna"
        s_path.write_text(
            f">ctg1\n{flank}{seq_a}{flank}{seq_b}{flank}\n", encoding="utf-8"
        )
        samples.append(s_path)

    common = {
        "run_typing_fn": run_typing,
        "prepared_samples": samples,
        "scheme_name": "demo_1",
        "backend": "minimap2",
        "provider": "pubmlst",
        "scheme_type": "mlst",
        "cgmlst_mode": "fast",
        "cache_root": cache_root,
        "min_identity": 95.0,
        "min_coverage": 0.95,
        "min_depth": 10.0,
        "force_reindex": False,
        "threads": 1,
        "count_same_copy": False,
        "prefilter_enabled": True,
        "prefilter_k": 31,
        "prefilter_top_n": 20,
        "prefilter_min_loci_fraction": 0.3,
        "cds_coordinates_out": None,
        "call_policy": "default",
        "chew_cds_gate": True,
        "quiet": True,
    }

    serial_ids: list[str] = []
    serial_res = execute_typing_run(
        **common,
        max_workers=1,
        on_result=lambda r: serial_ids.append(r.sample_id),
    )

    parallel_ids: list[str] = []
    parallel_res = execute_typing_run(
        **common,
        max_workers=4,
        on_result=lambda r: parallel_ids.append(r.sample_id),
    )

    assert parallel_ids == serial_ids == [f"sample_{idx}" for idx in range(4)]
    assert [(r.sample_id, r.st, r.allele_ids()) for r in parallel_res] == [
        (r.sample_id, r.st, r.allele_ids()) for r in serial_res
    ]
    assert all(r.st == 7 for r in parallel_res)
