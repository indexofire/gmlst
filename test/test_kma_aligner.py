from __future__ import annotations

import contextlib
import subprocess
import tempfile
from collections.abc import Callable
from pathlib import Path

import pytest
from gseek.adapter import PlanContext

from gmlst.aligners import kma as kma_mod
from gmlst.aligners.kma import KmaAligner
from gmlst.readers.sample import SampleInput


def _write_dummy_kma_db(index_dir: Path, name_text: str) -> None:
    """Create the four non-empty KMA DB artifacts required for prebuilt-DB detection."""
    (index_dir / "kma_db.name").write_text(name_text, encoding="utf-8")
    (index_dir / "kma_db.length.b").write_bytes(b"\x01")
    (index_dir / "kma_db.seq.b").write_bytes(b"\x01")
    (index_dir / "kma_db.comp.b").write_bytes(b"\x01")


def _patch_kma_align(
    monkeypatch: pytest.MonkeyPatch,
    fake_run: Callable[..., object],
) -> None:
    """Intercept ``run_adapter_plan`` in ``kma.py`` using the real gseek KMA plan."""

    @contextlib.contextmanager
    def _fake_plan(adapter, request, _resolver):
        with tempfile.TemporaryDirectory(prefix="test-kma-") as tmp:
            plan = adapter.plan_align(
                request, None, PlanContext(workspace=Path(tmp), threads=request.threads)
            )
            fake_run(list(plan.commands[0].argv))
            yield plan.result_files[0]

    monkeypatch.setattr(kma_mod, "run_adapter_plan", _fake_plan)


def test_kma_dependency_message_when_missing(monkeypatch) -> None:
    monkeypatch.setattr("gmlst.aligners.kma.shutil.which", lambda _bin: None)
    aligner = KmaAligner()
    with pytest.raises(RuntimeError) as exc:
        aligner.check_dependencies()
    assert "git clone https://github.com/genomicepidemiology/kma.git" in str(exc.value)


def test_kma_index_runs_build_command(monkeypatch, tmp_path: Path) -> None:
    allele = tmp_path / "abc.tfa"
    allele.write_text(">abc_1\nATGCATGC\n")

    calls: list[list[str]] = []

    def _fake_run(cmd, **kwargs):
        calls.append(cmd)
        if cmd[:2] == ["kma", "index"]:
            prefix = Path(cmd[cmd.index("-o") + 1])
            (prefix.with_suffix(".name")).write_text("abc_1\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr("gmlst.aligners.kma.subprocess.run", _fake_run)

    aligner = KmaAligner()
    idx_path = aligner.index([allele], tmp_path / "idx")

    assert idx_path == tmp_path / "idx"
    assert calls
    assert calls[0][:2] == ["kma", "index"]


def test_kma_align_parses_res(monkeypatch, tmp_path: Path) -> None:
    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    called_cmd: list[str] = []

    def _fake_run(cmd, **kwargs):
        called_cmd[:] = cmd
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "abc_12\t350\t1\t450\t99.8\t100.0\t99.8\t100.0\t42.0\t0.99\t0.0\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    aligner = KmaAligner(threads=4)
    result = aligner.align(sample, index_dir, ["abc", "def"], "fastq")

    assert result.backend == "kma"
    assert result.sample_id == "sample"
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "abc"
    assert hit.allele_id == "12"
    assert hit.identity == 99.8
    assert hit.coverage == 1.0
    assert hit.depth == 42.0
    assert "def" in result.failed_loci
    assert "-1t1" not in called_cmd
    assert "-ill" in called_cmd
    assert "-asm" not in called_cmd


def test_kma_align_fasta_ignores_depth_threshold_field(
    monkeypatch, tmp_path: Path
) -> None:
    sample = tmp_path / "sample.fna"
    sample.write_text(">s\nATGCATGC\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    called_cmd: list[str] = []

    def _fake_run(cmd, **kwargs):
        called_cmd[:] = cmd
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "abc_12\t350\t1\t450\t100.0\t100.0\t100.0\t100.0\t1.0\t0.99\t0.0\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    aligner = KmaAligner(threads=2)
    result = aligner.align(sample, index_dir, ["abc"], "fasta")

    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "abc"
    assert hit.allele_id == "12"
    assert hit.depth is None
    assert "-asm" in called_cmd
    assert "-ill" not in called_cmd


def test_kma_align_fastq_mem_mode_adds_flag(monkeypatch, tmp_path: Path) -> None:
    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    called_cmd: list[str] = []

    def _fake_run(cmd, **kwargs):
        called_cmd[:] = cmd
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "abc_1\t350\t1\t450\t99.8\t100.0\t99.8\t100.0\t42.0\t0.99\t0.0\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    aligner = KmaAligner(threads=1, fastq_mem_mode=True)
    _ = aligner.align(sample, index_dir, ["abc"], "fastq")

    assert "-ill" in called_cmd
    assert "-mem_mode" in called_cmd


def test_kma_align_fastq_pair_preserves_normalized_sample_id(
    monkeypatch, tmp_path: Path
) -> None:
    r1 = tmp_path / "sample_R1.fastq.gz"
    r2 = tmp_path / "sample_R2.fastq.gz"
    r1.write_text("@r1\nATGC\n+\n####\n")
    r2.write_text("@r2\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    def _fake_run(cmd, **kwargs):
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "abc_1\t350\t1\t450\t99.8\t100.0\t99.8\t100.0\t42.0\t0.99\t0.0\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    sample = SampleInput.from_fastq_pair(r1, r2, "sample")
    aligner = KmaAligner(threads=1)
    result = aligner.align((sample.path, sample.mate_path), index_dir, ["abc"], "fastq")

    assert result.sample_id == "sample"


def test_kma_parse_res_guards_against_insertion_over_100_coverage(
    monkeypatch, tmp_path: Path
) -> None:
    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "dapE_1\n")

    def _fake_run(cmd, **kwargs):
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
            "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "dapE_1\t76954\t134\t462\t100.00\t100.00\t100.00\t100.00\t163.56\t76551\t1e-26\n"
            "dapE_554\t16266\t146\t462\t100.00\t100.43\t99.57\t99.57\t38.60\t15832\t1e-26\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    result = KmaAligner(threads=1).align(sample, index_dir, ["dapE"], "fastq")
    by_id = {m.allele_id: m for m in result.matches}
    assert by_id["1"].identity == 100.0
    assert by_id["1"].coverage == 1.0
    # Insertion allele must not masquerade as 100%/100%
    assert by_id["554"].identity == pytest.approx(99.57)
    assert by_id["554"].coverage == pytest.approx(0.9957)


def test_kma_refine_remaps_fsa_exact_allele_and_rescues_boundary(
    monkeypatch, tmp_path: Path
) -> None:
    import gzip

    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    glpf_1 = "ACGT" * 20
    glpf_57 = "ACGT" * 19 + "ACGG"
    arcc_10 = "TGCA" * 20
    (index_dir / "alleles.fasta").write_text(
        f">glpF_1\n{glpf_1}\n>glpF_57\n{glpf_57}\n>arcC_10\n{arcc_10}\n"
    )
    _write_dummy_kma_db(index_dir, "glpF_1\n")

    def _fake_run(cmd, **kwargs):
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
            "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "glpF_57\t60000\t50\t80\t98.75\t100.00\t98.75\t100.00\t120.0\t60000\t1e-26\n"
            "arcC_10\t50000\t40\t80\t98.75\t98.75\t100.00\t101.27\t90.0\t50000\t1e-26\n"
        )
        # glpF_57 consensus is exact glpF_1; arcC_10 consensus misses last 1 base
        out_prefix.with_suffix(".fsa").write_text(
            f">glpF_57\n{glpf_1}\n>arcC_10\n{arcc_10[:-1]}\n"
        )
        with gzip.open(out_prefix.with_suffix(".frag.gz"), "wt") as fh:
            for _ in range(10):
                fh.write(f"{arcc_10}\t1\t0\t0\t80\tarcC_10\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    result = KmaAligner(threads=1).align(sample, index_dir, ["glpF", "arcC"], "fastq")
    by_locus = {m.locus: m for m in result.matches}
    assert by_locus["glpF"].allele_id == "1"
    assert by_locus["glpF"].identity == 100.0
    assert by_locus["glpF"].coverage == 1.0
    assert by_locus["arcC"].allele_id == "10"
    assert by_locus["arcC"].identity == 100.0
    assert by_locus["arcC"].coverage == 1.0


def test_kma_refine_resolves_lowercase_unconfirmed_bases_via_frag(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import gzip

    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    prefix = "ACGT" * 18 + "ATGA"
    arcc_3 = prefix + "AGGT"
    arcc_1124 = prefix + "TCAA"
    (index_dir / "alleles.fasta").write_text(
        f">arcC_3\n{arcc_3}\n>arcC_1124\n{arcc_1124}\n"
    )
    _write_dummy_kma_db(index_dir, "arcC_3\n")

    def _fake_run(cmd, **kwargs):
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        # KMA reports 100%/100% for arcC_1124 despite lowercase template-fill tail
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
            "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "arcC_1124\t60000\t50\t80\t100.00\t100.00\t100.00\t100.00\t120.0\t60000\t1e-26\n"
        )
        out_prefix.with_suffix(".fsa").write_text(f">arcC_1124\n{prefix}tcaa\n")
        with gzip.open(out_prefix.with_suffix(".frag.gz"), "wt") as fh:
            for _ in range(25):
                fh.write(f"{arcc_3}\t1\t0\t0\t80\tarcC_1124\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    result = KmaAligner(threads=1).align(sample, index_dir, ["arcC"], "fastq")
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "arcC"
    assert hit.allele_id == "3"
    assert hit.identity == 100.0
    assert hit.coverage == 1.0


def test_kma_refine_filters_ghost_secondary_hit_but_keeps_true_mixture(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    abc_1 = "ACGT" * 20
    abc_2 = "ACGT" * 19 + "ACGG"
    def_1 = "TGCA" * 20
    def_2 = "TGCA" * 19 + "TGCC"
    (index_dir / "alleles.fasta").write_text(
        f">abc_1\n{abc_1}\n>abc_2\n{abc_2}\n>def_1\n{def_1}\n>def_2\n{def_2}\n"
    )
    _write_dummy_kma_db(index_dir, "abc_1\n")

    def _fake_run(cmd, **kwargs):
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
            "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "abc_1\t90000\t50\t80\t100.00\t100.00\t100.00\t100.00\t200.0\t90000\t1e-26\n"
            "abc_2\t8000\t50\t80\t100.00\t100.00\t100.00\t100.00\t15.0\t8000\t1e-26\n"
            "def_1\t90000\t50\t80\t100.00\t100.00\t100.00\t100.00\t200.0\t90000\t1e-26\n"
            "def_2\t15000\t50\t80\t100.00\t100.00\t100.00\t100.00\t30.0\t15000\t1e-26\n"
        )
        out_prefix.with_suffix(".fsa").write_text(
            f">abc_1\n{abc_1}\n>abc_2\n{abc_2}\n>def_1\n{def_1}\n>def_2\n{def_2}\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    result = KmaAligner(threads=1).align(sample, index_dir, ["abc", "def"], "fastq")
    abc_ids = [m.allele_id for m in result.matches if m.locus == "abc"]
    def_ids = sorted(m.allele_id for m in result.matches if m.locus == "def")
    assert abc_ids == ["1"]
    assert def_ids == ["1", "2"]


def test_kma_refine_rescues_high_depth_hit_despite_low_depth_exact_hit(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    import gzip

    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nATGC\n+\n####\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    aroc_5 = "ACGT" * 10 + "C" + "ACGT" * 9 + "ACG"
    aroc_617 = "ACGT" * 10 + "T" + "ACGT" * 9 + "ACG"
    (index_dir / "alleles.fasta").write_text(
        f">aroC_5\n{aroc_5}\n>aroC_617\n{aroc_617}\n"
    )
    _write_dummy_kma_db(index_dir, "aroC_5\n")

    def _fake_run(cmd, **kwargs):
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        # Low-depth aroC_5 (6.5x) + high-depth aroC_617 (125x) with 1 lowercase base
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\t"
            "Template_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "aroC_5\t3200\t50\t80\t100.00\t100.00\t100.00\t100.00\t6.55\t3000\t1e-26\n"
            "aroC_617\t63000\t50\t80\t98.75\t100.00\t98.75\t100.00\t125.26\t62000\t1e-26\n"
        )
        out_prefix.with_suffix(".fsa").write_text(
            f">aroC_5\n{aroc_5.lower()}\n>aroC_617\n{'ACGT' * 10}c{'ACGT' * 9}ACG\n"
        )
        with gzip.open(out_prefix.with_suffix(".frag.gz"), "wt") as fh:
            for _ in range(40):
                fh.write(f"{aroc_5}\t1\t0\t0\t80\taroC_617\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)

    result = KmaAligner(threads=1).align(sample, index_dir, ["aroC"], "fastq")
    assert len(result.matches) == 1
    hit = result.matches[0]
    assert hit.locus == "aroC"
    assert hit.allele_id == "5"
    assert hit.identity == 100.0
    assert hit.coverage == 1.0
    assert hit.depth == pytest.approx(131.81)


@pytest.mark.parametrize(
    ("scheme_type", "n_loci", "expected_mem_mode"),
    [
        ("mlst", 6, False),
        ("mlst", 7, False),
        ("mlst", 8, False),
        ("cgmlst", 100, True),
        ("wgmlst", 100, True),
    ],
)
def test_pipeline_kma_mem_mode_disabled_for_all_mlst_locus_counts(
    monkeypatch, tmp_path: Path, scheme_type: str, n_loci: int, expected_mem_mode: bool
) -> None:
    from types import SimpleNamespace

    from gmlst.core import pipeline

    loci = [f"loc{i}" for i in range(n_loci)]
    allele_files = {}
    for loc in loci:
        fa = tmp_path / f"{loc}.tfa"
        fa.write_text(f">{loc}_1\nACGTACGT\n")
        allele_files[loc] = fa
    dummy_scheme = SimpleNamespace(loci=loci, allele_files=allele_files)

    class DummyCache:
        def __init__(self, _root):
            self.root = tmp_path

        def ensure_scheme(self, *_a, **_k):
            return dummy_scheme

        def index_dir(self, *_a, **_k):
            return tmp_path / "idx"

    captured_kwargs: dict[str, object] = {}

    class DummyAligner:
        supports_fastq = True

        def check_dependencies(self):
            pass

        def index(self, _fastas, index_dir: Path) -> Path:
            return index_dir

    def fake_get_aligner(_backend, **kwargs):
        captured_kwargs.update(kwargs)
        return DummyAligner()

    monkeypatch.setenv("GMLST_CGMLST_KMA_FASTQ_MEM_MODE", "1")
    fq = tmp_path / "sample_R1.fastq"
    fq.write_text("@r1\nACGT\n+\nIIII\n")

    import gmlst.core as core_mod

    monkeypatch.setattr(core_mod, "DatabaseCache", DummyCache)
    monkeypatch.setattr(core_mod, "get_aligner", fake_get_aligner)

    ctx, _samples = pipeline._setup_typing_config(
        core_mod,
        sample_paths=[fq],
        scheme_name="dummy",
        backend="kma",
        provider="pubmlst",
        scheme_type=scheme_type,
        cgmlst_mode="fast",
        cache_root=tmp_path,
        min_identity=95.0,
        min_coverage=0.95,
        min_depth=10.0,
        min_join_overlap=10,
        force_reindex=False,
        threads=1,
        count_same_copy=False,
        prefilter_enabled=False,
        prefilter_k=31,
        prefilter_top_n=20,
        prefilter_min_loci_fraction=0.3,
        cds_coordinates_out=None,
        call_policy="default",
        chew_cds_gate=False,
    )
    assert ctx.kma_fastq_mem_mode is expected_mem_mode
    assert captured_kwargs["fastq_mem_mode"] is expected_mem_mode


def test_kma_index_memory_guard_blocks_oversized_scheme(
    monkeypatch, tmp_path: Path
) -> None:
    from gmlst.aligners import kma as kma_mod

    fake_fa = tmp_path / "big.tfa"
    fake_fa.write_text(">a_1\nACGT\n", encoding="utf-8")

    # Simulate a 12 GiB allele FASTA on a 32 GiB host (~66 GiB > 25.6 GiB budget)
    orig_stat = Path.stat

    class _FakeStat:
        st_size = 12 * 1024**3

    monkeypatch.setattr(
        Path,
        "stat",
        lambda self, *a, **k: (
            _FakeStat() if self == fake_fa else orig_stat(self, *a, **k)
        ),
    )
    monkeypatch.setattr(kma_mod, "_host_available_ram_bytes", lambda: 32 * 1024**3)
    monkeypatch.delenv("GMLST_KMA_ALLOW_LARGE_INDEX", raising=False)

    with pytest.raises(MemoryError, match="backend minimap2"):
        kma_mod._check_kma_index_memory_guard([fake_fa])

    # Explicit override env var permits proceeding
    monkeypatch.setenv("GMLST_KMA_ALLOW_LARGE_INDEX", "1")
    kma_mod._check_kma_index_memory_guard([fake_fa])


def test_kma_refine_skips_allele_fasta_load_when_all_hits_exact_uppercase(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gmlst.aligners import _kma_consensus as kc
    from gmlst.aligners.base import AlleleMatch

    alleles_fa = tmp_path / "alleles.fasta"
    seq1 = "ACGT" * 20
    seq2 = "ACGT" * 19 + "ACGG"
    alleles_fa.write_text(f">abc_1\n{seq1}\n>abc_2\n{seq2}\n", encoding="utf-8")

    res_path = tmp_path / "out.res"
    res_path.write_text("", encoding="utf-8")
    res_path.with_suffix(".fsa").write_text(
        f">abc_1\n{seq1}\n>abc_2\n{seq2}\n>unused_99\n{'AAAA' * 20}\n",
        encoding="utf-8",
    )

    def _fail_load(*_a: object, **_k: object) -> object:
        raise AssertionError("alleles.fasta should not be loaded for all-exact hits")

    monkeypatch.setattr(kc, "load_allele_lookup_for_loci", _fail_load)
    monkeypatch.setattr(kc, "load_allele_lookup", _fail_load)

    matches = [
        AlleleMatch(
            locus="abc",
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            score=90000.0,
            depth=200.0,
            alignment_length=80,
        ),
        AlleleMatch(
            locus="abc",
            allele_id="2",
            identity=100.0,
            coverage=1.0,
            score=5000.0,
            depth=10.0,  # < 10.5% of 200x -> ghost secondary hit
            alignment_length=80,
        ),
    ]
    refined = kc.refine_kma_matches(
        matches,
        res_path=res_path,
        alleles_fasta=alleles_fa,
        loci=["abc"],
        input_type="fastq",
    )
    assert [m.allele_id for m in refined] == ["1"]


def test_kma_streaming_frag_kmer_counter_linear_and_indexed(tmp_path: Path) -> None:
    import gzip

    from gmlst.aligners import _kma_consensus as kc

    frag_path = tmp_path / "out.frag.gz"
    kmer_a = b"ACGTACGTACGTACGTACGTACGTACGTACG"  # 31 bp
    kmer_a_rc = kc._revcomp(kmer_a.decode("ascii")).encode("ascii")
    kmer_b = b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"  # 31 bp
    kmer_b_rc = kc._revcomp(kmer_b.decode("ascii")).encode("ascii")

    # Build > 32 unique 31-mers for locMany to exercise the indexed streaming path.
    bases = "ACGT"
    many_pairs: list[tuple[bytes, bytes]] = []
    for i in range(40):
        prefix = "".join(bases[(i >> (2 * j)) & 3] for j in range(4))
        km = (prefix + "ACGT" * 6 + "ACG").encode("ascii")
        assert len(km) == 31
        many_pairs.append((km, kc._revcomp(km.decode("ascii")).encode("ascii")))

    target_km_many = many_pairs[7][0]
    with gzip.open(frag_path, "wb") as fh:
        # Linear locus: 2 fwd reads + 1 RC read (repeated within the same read)
        fh.write(b"NN" + kmer_a + b"NN\t1\t0\t0\t35\tlocLin_1\n")
        fh.write(b"NN" + kmer_a + b"NN\t1\t0\t0\t35\tlocLin_1\n")
        fh.write(kmer_a_rc + b"AA" + kmer_a_rc + b"\t1\t0\t0\t64\tlocLin_2\n")
        # Unrelated locus read should be ignored
        fh.write(kmer_b + b"\t1\t0\t0\t31\tother_1\n")
        # Indexed locus: 3 reads containing many_pairs[7] (including repeated in 1 read)
        fh.write(b"AA" + target_km_many + b"TT\t1\t0\t0\t35\tlocMany_1\n")
        fh.write(
            target_km_many + b"CC" + target_km_many + b"\t1\t0\t0\t64\tlocMany_1\n"
        )
        fh.write(b"GG" + many_pairs[7][1] + b"CC\t1\t0\t0\t35\tlocMany_3\n")

    counts = kc._count_frag_kmers_streaming(
        frag_path,
        {
            "locLin": [(kmer_a, kmer_a_rc), (kmer_b, kmer_b_rc)],
            "locMany": many_pairs,
        },
    )
    assert counts["locLin"] == [3, 0]
    assert counts["locMany"][7] == 3
    assert sum(counts["locMany"]) == 3


def test_kma_allele_lookup_subset_streaming_and_bounded_cache(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gmlst.aligners import _kma_consensus as kc

    alleles_fa = tmp_path / "scheme.fasta"
    alleles_fa.write_text(
        ">locA_1\nACGTACGT\n>locB_1\nTGCATGCA\n>locC_1\nGGGGCCCC\n",
        encoding="utf-8",
    )

    monkeypatch.setattr(kc, "_SUBSET_LOAD_MIN_BYTES", 1)
    with kc._CACHE_LOCK:
        kc._ALLELE_LOOKUP_CACHE.clear()
        kc._ALLELE_LOOKUP_CACHE_BYTES = 0

    seq_to_id, id_to_seq = kc.load_allele_lookup_for_loci(alleles_fa, {"locB"})
    assert set(seq_to_id.keys()) == {"locB"}
    assert id_to_seq == {"locB": {"1": "TGCATGCA"}}
    # Subset load must not pin the uncached file into the global cache
    assert len(kc._ALLELE_LOOKUP_CACHE) == 0


def test_kma_align_empty_loci_short_circuits(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    sample = tmp_path / "sample.fq"
    sample.write_text("@r1\nACGT\n+\nIIII\n", encoding="utf-8")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    def _fail_plan(*_a: object, **_k: object) -> object:
        raise AssertionError("KMA should not run when loci is empty")

    monkeypatch.setattr(kma_mod, "run_adapter_plan", _fail_plan)
    res = KmaAligner(threads=1).align(sample, index_dir, [], "fastq")
    assert res.matches == []
    assert res.failed_loci == []


# --- KMA -asm crash protection: signal-killed child -> retry with a new shred grid ---


def test_kma_fasta_window_plans_stay_wider_than_an_allele() -> None:
    plans = kma_mod._kma_fasta_window_plans(50_000, 1_500, 2_000)
    assert plans[0] == (50_000, 1_500)
    assert len(plans) == 4
    assert plans[1][0] == 25_000 and plans[1][1] == 1_500
    assert plans[2] == (25_000, 3_000)
    assert plans[3][0] < 25_000 and plans[3][1] == 3_000
    for window, overlap in plans:
        assert window >= 10_000
        assert window > 2_000 + 2 * overlap

    # long alleles (wgMLST-like) keep every fallback window wide enough
    big = kma_mod._kma_fasta_window_plans(50_000, 12_000, 11_500)
    assert all(window >= 11_500 + 2 * overlap + 1_000 for window, overlap in big)
    assert len({*big}) == len(big)


def _window_lengths_of(query_path: Path) -> list[int]:
    lengths: list[int] = []
    current = 0
    for line in query_path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if current:
                lengths.append(current)
            current = 0
        else:
            current += len(line.strip())
    if current:
        lengths.append(current)
    return lengths


def test_kma_align_fasta_retries_with_smaller_window_after_signal_crash(
    monkeypatch, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    from gseek.errors import ExecutionError

    # a contig long enough to be shredded into several 50 kb windows
    sample = tmp_path / "sample.fna"
    sample.write_text(">ctg\n" + ("ACGT" * 40_000) + "\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    seen_windows: list[list[int]] = []

    def _fake_run(cmd, **kwargs):
        seen_windows.append(_window_lengths_of(Path(cmd[cmd.index("-i") + 1])))
        if len(seen_windows) == 1:
            raise ExecutionError(
                "command failed with exit code -11: kma",
                returncode=-11,
                argv=tuple(cmd),
            )
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
            "abc_12\t350\t1\t16\t100.0\t100.0\t100.0\t100.0\t1.0\t0.99\t0.0\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)
    with caplog.at_level("WARNING", logger="gmlst.aligners.kma"):
        result = KmaAligner(threads=1).align(sample, index_dir, ["abc"], "fasta")

    assert len(seen_windows) == 2
    assert max(seen_windows[0]) == 50_000
    assert max(seen_windows[1]) == 25_000
    assert result.matches[0].locus == "abc"
    assert any(
        "retrying with 25000 bp windows" in rec.message for rec in caplog.records
    )


def test_kma_align_fasta_propagates_ordinary_failures_without_retry(
    monkeypatch, tmp_path: Path
) -> None:
    from gseek.errors import ExecutionError

    sample = tmp_path / "sample.fna"
    sample.write_text(">ctg\n" + ("ACGT" * 20_000) + "\n")
    index_dir = tmp_path / "idx"
    index_dir.mkdir()
    _write_dummy_kma_db(index_dir, "abc_1\n")

    calls = 0

    def _fake_run(cmd, **kwargs):
        nonlocal calls
        calls += 1
        raise ExecutionError("command failed with exit code 1: kma", returncode=1)

    _patch_kma_align(monkeypatch, _fake_run)
    with pytest.raises(ExecutionError):
        KmaAligner(threads=1).align(sample, index_dir, ["abc"], "fasta")
    assert calls == 1


def test_kma_align_fallback_branch_retries_after_signal_crash(
    monkeypatch, tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    from gseek.errors import ExecutionError

    sample = tmp_path / "sample.fna"
    sample.write_text(">ctg\n" + ("ACGT" * 30_000) + "\n")
    alleles = tmp_path / "alleles.fasta"
    alleles.write_text(">abc_1\nATGC\n")

    seen_windows: list[int] = []

    def _fake_iter_align(**kwargs):
        query = kwargs["query"]
        seen_windows.append(max(_window_lengths_of(Path(query))))
        if len(seen_windows) == 1:
            raise ExecutionError(
                "command failed with exit code -11: kma", returncode=-11
            )
        return iter(())

    monkeypatch.setattr(kma_mod.gseek, "iter_align", _fake_iter_align)
    monkeypatch.setattr(kma_mod, "_check_kma_index_memory_guard", lambda paths: None)
    with caplog.at_level("WARNING", logger="gmlst.aligners.kma"):
        result = KmaAligner(threads=1).align(sample, alleles, ["abc"], "fasta")

    assert seen_windows == [50_000, 25_000]
    assert result.matches == []
    assert result.failed_loci == ["abc"]


def test_kma_align_reuses_successful_window_plan_for_same_sample(
    monkeypatch, tmp_path: Path
) -> None:
    """Stage-2 rescue re-aligns the sample: it must start from the plan that worked."""
    from gseek.errors import ExecutionError

    sample = tmp_path / "sample.fna"
    sample.write_text(">ctg\n" + ("ACGT" * 40_000) + "\n")
    index_a = tmp_path / "idx_a"
    index_b = tmp_path / "idx_b"
    index_a.mkdir()
    index_b.mkdir()
    _write_dummy_kma_db(index_a, "abc_1\n")
    _write_dummy_kma_db(index_b, "def_1\n")

    seen_windows: list[int] = []

    def _fake_run(cmd, **kwargs):
        seen_windows.append(max(_window_lengths_of(Path(cmd[cmd.index("-i") + 1]))))
        out_prefix = Path(cmd[cmd.index("-o") + 1])
        out_prefix.with_suffix(".res").write_text(
            "#Template\tScore\tExpected\tTemplate_length\tTemplate_Identity\tTemplate_Coverage\tQuery_Identity\tQuery_Coverage\tDepth\tq_value\tp_value\n"
        )
        return subprocess.CompletedProcess(cmd, 0, "", "")

    _patch_kma_align(monkeypatch, _fake_run)
    aligner = KmaAligner(threads=1)
    aligner._window_plan_memo[sample] = 1  # as if the 50 kb plan had crashed before
    aligner.align(sample, index_a, ["abc"], "fasta")
    aligner.align(sample, index_b, ["def"], "fasta")
    assert seen_windows == [25_000, 25_000]

    # an ordinary failure drops the memo so the next call starts from the default plan
    def _failing_run(cmd, **kwargs):
        raise ExecutionError("command failed with exit code 1: kma", returncode=1)

    _patch_kma_align(monkeypatch, _failing_run)
    with pytest.raises(ExecutionError):
        aligner.align(sample, index_b, ["def"], "fasta")
    assert sample not in aligner._window_plan_memo
