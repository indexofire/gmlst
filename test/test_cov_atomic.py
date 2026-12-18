"""Unit tests covering atomic text and binary write helpers."""

from __future__ import annotations

import os
from pathlib import Path

import pytest

from gmlst.database.atomic import atomic_write_bytes, atomic_write_text


def test_atomic_write_text_creates_parents_and_writes_content(tmp_path: Path) -> None:
    target = tmp_path / "nested" / "dir" / "data.txt"
    atomic_write_text(target, "hello atomic\n")

    assert target.read_text(encoding="utf-8") == "hello atomic\n"
    assert [p.name for p in target.parent.iterdir()] == ["data.txt"]


def test_atomic_write_text_overwrites_existing_file_cleanly(tmp_path: Path) -> None:
    target = tmp_path / "state.json"
    target.write_text("old-content", encoding="utf-8")

    atomic_write_text(target, "new-content")

    assert target.read_text(encoding="utf-8") == "new-content"
    assert [p.name for p in tmp_path.iterdir()] == ["state.json"]


def test_atomic_write_text_cleans_up_temp_file_on_replace_error(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    target = tmp_path / "config.txt"
    target.write_text("original", encoding="utf-8")

    def _fail_replace(_src: str | os.PathLike[str], _dst: Path) -> None:
        raise OSError("simulated rename failure")

    monkeypatch.setattr("gmlst.database.atomic.os.replace", _fail_replace)

    with pytest.raises(OSError, match="simulated rename failure"):
        atomic_write_text(target, "replacement")

    assert target.read_text(encoding="utf-8") == "original"
    assert [p.name for p in tmp_path.iterdir()] == ["config.txt"]


def test_atomic_write_text_suppresses_unlink_oserror_and_reraises_original(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    target = tmp_path / "config.txt"
    seen_tmp: list[str] = []

    def _fail_replace(src: str | os.PathLike[str], _dst: Path) -> None:
        seen_tmp.append(str(src))
        os.unlink(src)
        raise RuntimeError("boom during replace")

    monkeypatch.setattr("gmlst.database.atomic.os.replace", _fail_replace)

    with pytest.raises(RuntimeError, match="boom during replace"):
        atomic_write_text(target, "payload")

    assert len(seen_tmp) == 1
    assert not Path(seen_tmp[0]).exists()
    assert not target.exists()


def test_atomic_write_bytes_creates_parents_and_writes_binary(tmp_path: Path) -> None:
    target = tmp_path / "deep" / "blob.bin"
    payload = b"\x00\x01\xfe\xffgmlst\n\r\x10"

    atomic_write_bytes(target, payload)

    assert target.read_bytes() == payload
    assert [p.name for p in target.parent.iterdir()] == ["blob.bin"]


def test_atomic_write_bytes_overwrites_existing_binary_cleanly(tmp_path: Path) -> None:
    target = tmp_path / "index.bin"
    target.write_bytes(b"v1-bytes")

    atomic_write_bytes(target, b"v2-bytes-longer")

    assert target.read_bytes() == b"v2-bytes-longer"
    assert [p.name for p in tmp_path.iterdir()] == ["index.bin"]


def test_atomic_write_bytes_cleans_up_temp_file_on_replace_error(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    target = tmp_path / "index.bin"
    target.write_bytes(b"intact")

    def _fail_replace(_src: str | os.PathLike[str], _dst: Path) -> None:
        raise OSError("disk full on replace")

    monkeypatch.setattr("gmlst.database.atomic.os.replace", _fail_replace)

    with pytest.raises(OSError, match="disk full on replace"):
        atomic_write_bytes(target, b"partial-new")

    assert target.read_bytes() == b"intact"
    assert [p.name for p in tmp_path.iterdir()] == ["index.bin"]


def test_atomic_write_bytes_suppresses_unlink_oserror_and_reraises_original(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    target = tmp_path / "index.bin"
    seen_tmp: list[str] = []

    def _fail_replace(src: str | os.PathLike[str], _dst: Path) -> None:
        seen_tmp.append(str(src))
        os.unlink(src)
        raise ValueError("unexpected binary replace failure")

    monkeypatch.setattr("gmlst.database.atomic.os.replace", _fail_replace)

    with pytest.raises(ValueError, match="unexpected binary replace failure"):
        atomic_write_bytes(target, b"\xff\x00")

    assert len(seen_tmp) == 1
    assert not Path(seen_tmp[0]).exists()
    assert not target.exists()
