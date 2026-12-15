from __future__ import annotations

from pathlib import Path

import pytest

from gmlst.database import schema as schema_mod
from gmlst.database.schema import Scheme


def test_load_profiles_skips_rows_with_missing_locus_values(tmp_path: Path) -> None:
    allele_file = tmp_path / "dnaN.tfa"
    allele_file.write_text(">dnaN_1\nATGC\n")
    profile_file = tmp_path / "scheme.txt"
    profile_file.write_text("ST\tdnaN\tgyrB\n1\t1\n2\t1\t5\n")

    scheme = Scheme(
        name="demo",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": allele_file},
        profile_file=profile_file,
    )

    assert scheme.lookup_st({"dnaN": "1", "gyrB": "5"}) == 2
    assert scheme._profiles == {("1", "5"): 2}


def test_large_profile_uses_sqlite_hash_index(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    monkeypatch.setattr(schema_mod, "_MAX_IN_MEMORY_PROFILE_BYTES", 1)
    allele_file = tmp_path / "dnaN.tfa"
    allele_file.write_text(">dnaN_1\nATGC\n")
    profile_file = tmp_path / "big_cgmlst.txt"
    profile_file.write_text("ST\tdnaN\tgyrB\n1\t1\t\n2\t1\t5\n42\t3\t7\n")

    scheme = Scheme(
        name="big_cgmlst",
        loci=["dnaN", "gyrB"],
        allele_files={"dnaN": allele_file},
        profile_file=profile_file,
    )

    assert scheme.lookup_st({"dnaN": "1", "gyrB": "5"}) == 2
    assert scheme.lookup_st({"dnaN": "3", "gyrB": "7"}) == 42
    assert scheme.lookup_st({"dnaN": "9", "gyrB": "9"}) is None
    assert scheme.lookup_st({"dnaN": "1", "gyrB": "-"}) is None
    assert scheme._profiles == {}
    assert scheme._profile_db_path is not None
    assert scheme._profile_db_path.is_file()
