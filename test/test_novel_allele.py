"""Test cases for novel allele detection and custom scheme creation.

This module tests the novel allele/profile writers, service routing,
and format behavior for ``gmlst typing`` / ``gmlst scheme create``.
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from types import SimpleNamespace

import pytest
from click.testing import CliRunner

from gmlst.cli import main
from gmlst.database.cache import DatabaseCache
from gmlst.database.schema import Scheme
from gmlst.novel.reader import NovelAllele, NovelDataReader, NovelProfile
from gmlst.novel.service import (
    collect_novel_typing_results,
    create_novel_writers,
    write_novel_outputs,
)
from gmlst.novel.writer import NovelAlleleWriter, NovelProfileWriter


class TestNovelAlleleDetection:
    """Test --novel-allele flag behavior."""

    def test_novel_allele_fasta_generation(self, tmp_path: Path) -> None:
        """Test that novel alleles are saved to locus_novel.fasta files."""
        writer = NovelAlleleWriter(tmp_path)
        assert writer.add_novel_allele("dnaN", "sample_001", "ATGCATGC") == "n1"
        written = writer.write()

        fasta = tmp_path / "dnaN_novel.fasta"
        assert written == {"dnaN": fasta}
        assert fasta.read_text() == ">dnaN_n1 sample=sample_001\nATGCATGC\n"

    def test_novel_allele_numbering(self, tmp_path: Path) -> None:
        """Test that novel alleles get per-locus sequential numbering (n1, n2...)."""
        writer = NovelAlleleWriter(tmp_path)
        assert writer.add_novel_allele("dnaN", "s1", "AAAA") == "n1"
        assert writer.add_novel_allele("dnaN", "s2", "AAAT") == "n2"
        assert writer.add_novel_allele("gyrB", "s1", "CCCC") == "n1"
        writer.write()

        assert ">dnaN_n1" in (tmp_path / "dnaN_novel.fasta").read_text()
        assert ">dnaN_n2" in (tmp_path / "dnaN_novel.fasta").read_text()
        assert ">gyrB_n1" in (tmp_path / "gyrB_novel.fasta").read_text()

    def test_novel_allele_with_existing_database(self, tmp_path: Path) -> None:
        """Test that only novel calls (not exact hits) are written to _novel.fasta."""
        allele_writer = NovelAlleleWriter(tmp_path)
        result = SimpleNamespace(
            sample_id="s1",
            st=None,
            is_complete=True,
            has_conflicting_multicopy=False,
            locus_calls={
                "dnaN": SimpleNamespace(
                    call_type="novel", allele_id="5", novel_sequence="ATGC"
                ),
                "gyrB": SimpleNamespace(
                    call_type="exact", allele_id="3", novel_sequence=None
                ),
            },
        )
        collect_novel_typing_results(
            results=[result],
            allele_writer=allele_writer,
            profile_writer=None,
            logger=logging.getLogger("test.novel_allele"),
        )
        written = allele_writer.write()
        assert set(written) == {"dnaN"}
        assert not (tmp_path / "gyrB_novel.fasta").exists()

    def test_novel_allele_directory_structure(self, tmp_path: Path) -> None:
        """Test that novel allele files are created in the specified directory."""
        out_dir = tmp_path / "novel_data"
        allele_writer, profile_writer = create_novel_writers(
            novel_allele=True,
            novel_profile=False,
            output_dir=out_dir,
            loci=["dnaN"],
            allele_writer_cls=NovelAlleleWriter,
            profile_writer_cls=NovelProfileWriter,
        )
        assert isinstance(allele_writer, NovelAlleleWriter)
        assert profile_writer is None
        assert allele_writer.add_novel_allele("dnaN", "s1", "ATGC") == "n1"
        allele_writer.write()
        assert (out_dir / "dnaN_novel.fasta").is_file()


class TestNovelProfileGeneration:
    """Test --novel-profile flag behavior."""

    def test_novel_profile_file_generation(self, tmp_path: Path) -> None:
        """Test that complete novel ST profiles are saved to profiles_novel.txt."""
        writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        assert writer.add_profile("s1", {"dnaN": "n1", "gyrB": "5"}) == "N1"
        path = writer.write()

        assert path is not None
        assert path == tmp_path / "profiles_novel.txt"
        assert path.read_text() == "ST\tsample\tdnaN\tgyrB\nN1\ts1\tn1\t5\n"

    def test_novel_st_numbering(self, tmp_path: Path) -> None:
        """Test that distinct novel ST profiles get N1, N2... sequentially."""
        writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        assert writer.add_profile("s1", {"dnaN": "n1", "gyrB": "5"}) == "N1"
        assert writer.add_profile("s2", {"dnaN": "n2", "gyrB": "5"}) == "N2"
        assert writer.add_profile("s3", {"dnaN": "n1", "gyrB": "6"}) == "N3"

    def test_incomplete_profiles_excluded(self, tmp_path: Path) -> None:
        """Test that profiles with missing loci are not assigned N numbers."""
        writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        assert writer.add_profile("s_missing", {"dnaN": "-", "gyrB": "5"}) is None
        assert writer.add_profile("s_empty", {"dnaN": "", "gyrB": "5"}) is None
        assert writer.add_profile("s_absent", {"gyrB": "5"}) is None
        assert writer.add_profile("s_ok", {"dnaN": "n1", "gyrB": "5"}) == "N1"

        path = writer.write()
        assert path is not None
        assert path.read_text() == "ST\tsample\tdnaN\tgyrB\nN1\ts_ok\tn1\t5\n"

    def test_novel_profile_sample_column(self, tmp_path: Path) -> None:
        """Test that shared allele combinations reuse the same ST with each sample."""
        writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        assert writer.add_profile("s1", {"dnaN": "n1", "gyrB": "5"}) == "N1"
        assert writer.add_profile("s2", {"dnaN": "n1", "gyrB": "5"}) == "N1"
        path = writer.write()

        assert path is not None
        assert path.read_text() == (
            "ST\tsample\tdnaN\tgyrB\nN1\ts1\tn1\t5\nN1\ts2\tn1\t5\n"
        )


class TestNovelAlleleProfileIntegration:
    """Test interaction between --novel-allele and --novel-profile."""

    def test_both_flags_together(self, tmp_path: Path) -> None:
        """Test using both writers together yields consistent nX references."""
        allele_writer = NovelAlleleWriter(tmp_path)
        profile_writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        results = [
            SimpleNamespace(
                sample_id=sid,
                st=None,
                is_complete=True,
                has_conflicting_multicopy=False,
                locus_calls={
                    "dnaN": SimpleNamespace(
                        call_type="novel", allele_id="9", novel_sequence="ATGCTA"
                    ),
                    "gyrB": SimpleNamespace(
                        call_type="exact", allele_id="5", novel_sequence=None
                    ),
                },
            )
            for sid in ("isoA", "isoB")
        ]
        collect_novel_typing_results(
            results=results,
            allele_writer=allele_writer,
            profile_writer=profile_writer,
            logger=logging.getLogger("test.novel_allele"),
        )
        allele_writer.write()
        profile_writer.write()

        alleles, profiles = NovelDataReader(tmp_path).read_all()
        assert alleles["dnaN"][0].allele_id == "n1"
        assert alleles["dnaN"][0].samples == ["isoA", "isoB"]
        assert [(p.st, p.sample, p.allele_calls["dnaN"]) for p in profiles] == [
            ("N1", "isoA", "n1"),
            ("N1", "isoB", "n1"),
        ]

    def test_dependency_order(self, tmp_path: Path) -> None:
        """Test that novel calls without an allele writer do not leak template IDs."""
        profile_writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        result = SimpleNamespace(
            sample_id="isoA",
            st=None,
            is_complete=True,
            has_conflicting_multicopy=False,
            locus_calls={
                "dnaN": SimpleNamespace(
                    call_type="novel", allele_id="5", novel_sequence="ATGCTA"
                ),
                "gyrB": SimpleNamespace(
                    call_type="exact", allele_id="7", novel_sequence=None
                ),
            },
        )
        collect_novel_typing_results(
            results=[result],
            allele_writer=None,
            profile_writer=profile_writer,
            logger=logging.getLogger("test.novel_allele"),
        )
        assert profile_writer.write() is None


def _prepare_custom_scheme_inputs(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> tuple[Path, Path]:
    source_dir = tmp_path / "source"
    source_dir.mkdir(exist_ok=True)
    dna_tfa = source_dir / "dnaN.tfa"
    dna_tfa.write_text(">dnaN_1\nATGC\n")
    gyr_tfa = source_dir / "gyrB.tfa"
    gyr_tfa.write_text(">gyrB_5\nGCGC\n")
    profile_txt = source_dir / "saureus_1.txt"
    profile_txt.write_text("ST\tdnaN\tgyrB\n1\t1\t5\n")
    scheme = Scheme(
        name="saureus_1",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": dna_tfa, "gyrB": gyr_tfa},
        profile_file=profile_txt,
    )
    monkeypatch.setattr(
        DatabaseCache,
        "load_catalog",
        lambda self, provider: (
            [{"scheme_name": "saureus_1", "scheme_type": "mlst"}]
            if provider == "pubmlst"
            else []
        ),
    )
    monkeypatch.setattr(DatabaseCache, "ensure_scheme", lambda *_a, **_k: scheme)

    data_dir = tmp_path / "novel"
    data_dir.mkdir(exist_ok=True)
    (data_dir / "dnaN_novel.fasta").write_text(">dnaN_n1 sample=isoA\nATGCTA\n")
    (data_dir / "profiles_novel.txt").write_text(
        "ST\tsample\tdnaN\tgyrB\nN1\tisoA\tn1\t5\n"
    )
    return data_dir, tmp_path / "cache"


class TestCustomSchemeCreation:
    """Test gmlst scheme create command."""

    def test_create_custom_scheme_basic(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        """Test basic custom scheme creation merges alleles and novel profiles."""
        data_dir, cache_dir = _prepare_custom_scheme_inputs(monkeypatch, tmp_path)
        res = CliRunner().invoke(
            main,
            [
                "scheme",
                "create",
                "-t",
                "mlst",
                "-s",
                "saureus_1",
                "--datadir",
                str(data_dir),
                "--cache-dir",
                str(cache_dir),
            ],
        )
        assert res.exit_code == 0, res.output
        assert (
            ">dnaN_n1 sample=isoA"
            in (cache_dir / "local" / "custom_1" / "dnaN.tfa").read_text()
        )
        assert (
            "N1\tn1\t5"
            in (cache_dir / "local" / "custom_1" / "custom_1.txt").read_text()
        )

    def test_custom_scheme_auto_numbering(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        """Test that custom schemes get auto-incremented numbers."""
        data_dir, cache_dir = _prepare_custom_scheme_inputs(monkeypatch, tmp_path)
        runner = CliRunner()
        for expected in ("custom_1", "custom_2"):
            res = runner.invoke(
                main,
                [
                    "scheme",
                    "create",
                    "-t",
                    "mlst",
                    "-s",
                    "saureus_1",
                    "--data-dir",
                    str(data_dir),
                    "--cache-dir",
                    str(cache_dir),
                ],
            )
            assert res.exit_code == 0, res.output
            assert (cache_dir / "local" / expected).is_dir()

    def test_custom_scheme_in_catalog(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        """Test that created custom schemes are written to the local catalog."""
        data_dir, cache_dir = _prepare_custom_scheme_inputs(monkeypatch, tmp_path)
        res = CliRunner().invoke(
            main,
            [
                "scheme",
                "create",
                "-t",
                "mlst",
                "-s",
                "saureus_1",
                "--data-dir",
                str(data_dir),
                "--cache-dir",
                str(cache_dir),
            ],
        )
        assert res.exit_code == 0, res.output
        catalog = json.loads(DatabaseCache(cache_dir).local_catalog_path().read_text())
        assert [s["scheme_name"] for s in catalog["schemes"]] == ["custom_1"]
        assert catalog["schemes"][0]["provider"] == "local"

    def test_custom_scheme_structure(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        """Test the internal structure of a created custom scheme directory."""
        data_dir, cache_dir = _prepare_custom_scheme_inputs(monkeypatch, tmp_path)
        res = CliRunner().invoke(
            main,
            [
                "scheme",
                "create",
                "-t",
                "mlst",
                "-s",
                "saureus_1",
                "--data-dir",
                str(data_dir),
                "--cache-dir",
                str(cache_dir),
            ],
        )
        assert res.exit_code == 0, res.output
        custom_dir = cache_dir / "local" / "custom_1"
        assert (custom_dir / "dnaN.tfa").is_file()
        assert (custom_dir / "gyrB.tfa").is_file()
        assert (custom_dir / "custom_1.txt").is_file()
        assert (custom_dir / ".meta.json").is_file()

    def test_create_with_description(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        """Test --desc parameter is stored in .meta.json."""
        data_dir, cache_dir = _prepare_custom_scheme_inputs(monkeypatch, tmp_path)
        res = CliRunner().invoke(
            main,
            [
                "scheme",
                "create",
                "-t",
                "mlst",
                "-s",
                "saureus_1",
                "--data-dir",
                str(data_dir),
                "--cache-dir",
                str(cache_dir),
                "--desc",
                "Lab collection 2024",
            ],
        )
        assert res.exit_code == 0, res.output
        meta = json.loads((cache_dir / "local" / "custom_1" / ".meta.json").read_text())
        assert meta["description"] == "Lab collection 2024"


class TestNovelAlleleFormat:
    """Test format specifications for novel allele files."""

    def test_fasta_header_format(self, tmp_path: Path) -> None:
        """Test FASTA header format: ``>{locus}_n{number} sample={sample_name}``."""
        writer = NovelAlleleWriter(tmp_path)
        assert writer.add_novel_allele("dnaN", "isolate_A", "ATGC") == "n1"
        assert writer.add_novel_allele("gyrB", "isolate_B", "GCTA") == "n1"
        writer.write()

        assert (tmp_path / "dnaN_novel.fasta").read_text().splitlines()[0] == (
            ">dnaN_n1 sample=isolate_A"
        )
        assert (tmp_path / "gyrB_novel.fasta").read_text().splitlines()[0] == (
            ">gyrB_n1 sample=isolate_B"
        )

    def test_profile_tsv_format(self, tmp_path: Path) -> None:
        """Test TSV format for novel profiles."""
        writer = NovelProfileWriter(tmp_path, ["dnaN", "gyrB"])
        assert writer.add_profile("isolate_A", {"dnaN": "n1", "gyrB": "12"}) == "N1"
        path = writer.write()

        assert path is not None
        assert path.read_text() == "ST\tsample\tdnaN\tgyrB\nN1\tisolate_A\tn1\t12\n"

    def test_underscore_separator(self) -> None:
        """Test that custom scheme uses underscore separator consistently.

        Even if source database uses hyphen (arcC-5), custom scheme
        should standardize to underscore (arcC_5).
        """
        pass


class TestEdgeCases:
    """Test edge cases and error handling."""

    def test_no_novel_alleles(
        self, tmp_path: Path, capsys: pytest.CaptureFixture[str]
    ) -> None:
        """Test behavior when no novel alleles are found."""
        allele_writer = NovelAlleleWriter(tmp_path)
        profile_writer = NovelProfileWriter(tmp_path, ["dnaN"])
        write_novel_outputs(allele_writer=allele_writer, profile_writer=profile_writer)
        assert list(tmp_path.glob("*_novel.fasta")) == []
        assert not (tmp_path / "profiles_novel.txt").exists()
        captured = capsys.readouterr()
        assert "No novel alleles detected." in captured.err

    def test_duplicate_novel_sequences(self, tmp_path: Path) -> None:
        """Test identical novel sequences from different samples share bare ``n1``."""
        writer = NovelAlleleWriter(tmp_path)
        assert writer.add_novel_allele("dnaN", "isoA", "ATGCATGC") == "n1"
        assert writer.add_novel_allele("dnaN", "isoB", "atgc-atgc") == "n1"
        writer.write()

        lines = (tmp_path / "dnaN_novel.fasta").read_text().splitlines()
        assert lines == [">dnaN_n1 sample=isoA isoB", "ATGCATGC"]

    def test_very_long_sequences(self, tmp_path: Path) -> None:
        """Test handling of unusually long/short allele sequences.

        Expected:
        - Length validation (e.g., 100bp - 5000bp typical range)
        - Warnings for outliers
        """
        pass

    def test_special_characters_in_sample_names(self, tmp_path: Path) -> None:
        """Test spaces and control characters in sample names are sanitized to ``_``."""
        writer = NovelAlleleWriter(tmp_path)
        assert writer.add_novel_allele("dnaN", "iso A\tb\nc", "ATGC") == "n1"
        assert writer.add_novel_allele("dnaN", "   ", "GCTA") is None
        writer.write()

        lines = (tmp_path / "dnaN_novel.fasta").read_text().splitlines()
        assert lines == [">dnaN_n1 sample=iso_A_b_c", "ATGC"]

    def test_incremental_writer_preloads_existing_and_uses_sha256(
        self, tmp_path: Path
    ) -> None:
        """Incremental runs preserve n1..nK IDs, sequences, and sample lists."""
        # Run 1 writes n1 and n2 for dnaN, and n1 for gyrB.
        w1 = NovelAlleleWriter(tmp_path)
        assert w1.add_novel_allele("dnaN", "isoA", "ATGCATGC") == "n1"
        assert w1.add_novel_allele("dnaN", "isoB", "GGGGCCCC") == "n2"
        assert w1.add_novel_allele("gyrB", "isoA", "TTTTAAAA") == "n1"
        assert set(w1.write()) == {"dnaN", "gyrB"}

        # Run 2 initializes on the same directory.
        w2 = NovelAlleleWriter(tmp_path)
        # Dedup key uses full 64-hex-char SHA-256, not 16-char MD5.
        assert all(len(seq_hash) == 64 for _loc, seq_hash in w2._seen_sequences)
        # Writing without changes is a no-op.
        assert w2.write() == {}

        # Existing sequence from a new sample reuses n1 and appends sample.
        assert w2.add_novel_allele("dnaN", "isoC", "ATGCATGC") == "n1"
        # New sequence continues numbering at n3 (does not overwrite n1/n2).
        assert w2.add_novel_allele("dnaN", "isoD", "ACACACAC") == "n3"
        written = w2.write()
        # Only modified locus is rewritten; untouched gyrB is preserved as-is.
        assert set(written) == {"dnaN"}

        alleles, _ = NovelDataReader(tmp_path).read_all()
        assert [(a.allele_id, a.sequence, a.samples) for a in alleles["dnaN"]] == [
            ("n1", "ATGCATGC", ["isoA", "isoC"]),
            ("n2", "GGGGCCCC", ["isoB"]),
            ("n3", "ACACACAC", ["isoD"]),
        ]
        assert [(a.allele_id, a.sequence, a.samples) for a in alleles["gyrB"]] == [
            ("n1", "TTTTAAAA", ["isoA"]),
        ]

    def test_novel_allele_writer_atomic_replace_preserves_existing_on_failure(
        self, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
    ) -> None:
        """Failed atomic replace leaves prior FASTA intact with no leftover tmp."""
        w1 = NovelAlleleWriter(tmp_path)
        assert w1.add_novel_allele("dnaN", "isoA", "ATGCATGC") == "n1"
        w1.write()
        fasta = tmp_path / "dnaN_novel.fasta"
        original = fasta.read_text()

        w2 = NovelAlleleWriter(tmp_path)
        assert w2.add_novel_allele("dnaN", "isoB", "GGGGCCCC") == "n2"

        def _boom(_src: object, _dst: object) -> None:
            raise OSError("disk full")

        monkeypatch.setattr("gmlst.novel.writer.os.replace", _boom)
        with pytest.raises(OSError, match="disk full"):
            w2.write()

        assert fasta.read_text() == original
        assert list(tmp_path.glob("*.tmp")) == []

    def test_validate_against_scheme_reports_unknown_loci_at_cgmlst_scale(
        self, tmp_path: Path
    ) -> None:
        """Validation uses O(1) locus lookup and reports unknown profile/allele loci."""
        reader = NovelDataReader(tmp_path)
        scheme_loci = [f"LOC{i:04d}" for i in range(2500)]
        valid_calls = {loc: "1" for loc in scheme_loci}

        profiles = [
            NovelProfile(st=f"N{i}", sample=f"s{i}", allele_calls=valid_calls)
            for i in range(200)
        ]
        alleles = {
            "LOC0000": [NovelAllele("LOC0000", "n1", "ATGC", ["s0"])],
            "LOC2499": [NovelAllele("LOC2499", "n1", "GCTA", ["s1"])],
        }
        assert reader.validate_against_scheme(alleles, profiles, scheme_loci) == []

        bad_profile = NovelProfile(
            st="N999",
            sample="s_bad",
            allele_calls={"LOC0000": "1", "UNKNOWN_P": "2"},
        )
        bad_alleles = {
            **alleles,
            "UNKNOWN_A": [NovelAllele("UNKNOWN_A", "n1", "AAAA", ["s_bad"])],
        }
        errors = reader.validate_against_scheme(
            bad_alleles,
            [profiles[0], bad_profile],
            scheme_loci,
        )
        assert errors == [
            "Profile N999 has unknown locus: UNKNOWN_P",
            "Novel alleles for unknown locus: UNKNOWN_A",
        ]
