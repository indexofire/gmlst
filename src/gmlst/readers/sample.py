"""SampleInput: unified representation of one input file."""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

InputType = Literal["fasta", "fastq"]
PairKey = tuple[Path, str]

_FASTA_SUFFIXES = {".fasta", ".fa", ".fna", ".ffn", ".frn"}
_FASTQ_SUFFIXES = {".fastq", ".fq"}
_SEQUENCE_SUFFIXES = _FASTA_SUFFIXES | _FASTQ_SUFFIXES
_ILLUMINA_TAIL_RE = re.compile(
    r"^(?P<base>.+)_S\d+(?:_L\d{3})?(?:_R[12])?(?:_\d{3})?$",
    flags=re.IGNORECASE,
)
_FASTQ_MATE_TAIL_RE = re.compile(
    r"^(?P<base>.+?)(?:[_\.]R[12])(?:[_\.]\d{3})?$",
    flags=re.IGNORECASE,
)
_FASTQ_PAIR_R_RE = re.compile(
    r"^(.*?)(?:[_\.]R([12]))(?:[_\.]\d{3})?$",
    flags=re.IGNORECASE,
)
_FASTQ_PAIR_NUM_RE = re.compile(
    r"^(.*?)(?:[_\.])([12])(?:[_\.]\d{3})?$",
    flags=re.IGNORECASE,
)


@dataclass
class SampleInput:
    """Represents one input sample (FASTA or FASTQ, optionally gzipped)."""

    sample_id: str
    path: Path
    input_type: InputType
    mate_path: Path | None = None

    @classmethod
    def from_path(cls, path: Path) -> SampleInput:
        """Auto-detect input type from file extension.

        Strips a trailing ``.gz`` suffix before checking the extension.

        Raises
        ------
        ValueError
            If the extension is not recognised as FASTA or FASTQ.
        """
        p = path
        if p.suffix.lower() == ".gz":
            p = p.with_suffix("")  # strip .gz to inspect real extension

        suffix = p.suffix.lower()
        if suffix in _FASTA_SUFFIXES:
            input_type: InputType = "fasta"
        elif suffix in _FASTQ_SUFFIXES:
            input_type = "fastq"
        else:
            raise ValueError(
                f"Cannot determine input type for '{path}'. "
                f"Expected one of: "
                f"{sorted(_FASTA_SUFFIXES | _FASTQ_SUFFIXES)} (optionally .gz)"
            )

        # Build a clean sample ID: strip at most one .gz (already removed from p)
        # and the single matching sequence extension.
        sample_id = p.stem

        if input_type == "fastq":
            sample_id = _normalize_fastq_sample_id(sample_id)

        return cls(sample_id=sample_id, path=path, input_type=input_type)

    @classmethod
    def from_fastq_pair(
        cls, r1_path: Path, r2_path: Path, sample_id: str
    ) -> SampleInput:
        """Build a paired-end FASTQ input from R1/R2 paths under one sample id."""
        return cls(
            sample_id=sample_id, path=r1_path, input_type="fastq", mate_path=r2_path
        )


def detect_sample(path: Path) -> SampleInput:
    """Convenience wrapper around :meth:`SampleInput.from_path`."""
    return SampleInput.from_path(path)


def _normalize_fastq_sample_id(sample_id: str) -> str:
    match = _ILLUMINA_TAIL_RE.match(sample_id)
    if match is not None:
        base = match.group("base")
        if base:
            return base

    mate_match = _FASTQ_MATE_TAIL_RE.match(sample_id)
    if mate_match is not None:
        base = mate_match.group("base")
        if base:
            return base

    return sample_id


def prepare_sample_inputs(samples: list[Path]) -> list[Path | SampleInput]:
    """Group paired FASTQ files (``R1/R2`` or ``1/2`` naming) into single
    :class:`SampleInput` entries with ``mate_path`` set.

    Mate pairing is scoped to the same resolved parent directory so files
    with matching stems in different directories never overwrite each other
    or pair across directories. Only complete pairs are collapsed (at the
    first mate's position, preserving input order); unpaired files pass
    through unchanged as plain paths.

    Raises
    ------
    ValueError
        If two inputs share the same mate slot within a directory or resolve
        to the same ``sample_id``.
    """
    key_by_sample: dict[Path, tuple[PairKey, str]] = {}
    mates_by_key: dict[PairKey, dict[str, Path]] = {}

    for sample in samples:
        pair_info = _extract_fastq_pair_info(sample)
        if pair_info is None:
            continue
        stem, mate = pair_info
        pair_key: PairKey = (sample.parent.resolve(), stem)
        mates = mates_by_key.setdefault(pair_key, {})
        existing_mate = mates.get(mate)
        if existing_mate is not None:
            sample_id = (
                _normalize_fastq_sample_id(stem)
                if stem
                else SampleInput.from_path(sample).sample_id
            )
            raise ValueError(
                f"Duplicate FASTQ mate {mate} for sample_id '{sample_id}': "
                f"'{existing_mate}' and '{sample}'"
            )
        key_by_sample[sample] = (pair_key, mate)
        mates[mate] = sample

    paired_keys = {
        key for key, mates in mates_by_key.items() if "1" in mates and "2" in mates
    }
    if not paired_keys:
        prepared_unpaired: list[Path | SampleInput] = list(samples)
        _validate_unique_sample_ids(prepared_unpaired)
        return prepared_unpaired

    prepared: list[Path | SampleInput] = []
    emitted_keys: set[PairKey] = set()
    for sample in samples:
        pair = key_by_sample.get(sample)
        if pair is None:
            prepared.append(sample)
            continue

        pair_key, _mate = pair
        if pair_key in paired_keys:
            if pair_key not in emitted_keys:
                r1 = mates_by_key[pair_key]["1"]
                r2 = mates_by_key[pair_key]["2"]
                pair_base = pair_key[1]
                sample_id = (
                    _normalize_fastq_sample_id(pair_base)
                    if pair_base
                    else SampleInput.from_path(r1).sample_id
                )
                prepared.append(SampleInput.from_fastq_pair(r1, r2, sample_id))
                emitted_keys.add(pair_key)
            continue

        prepared.append(sample)

    _validate_unique_sample_ids(prepared)
    return prepared


def _sample_id_for_entry(entry: Path | SampleInput) -> str | None:
    if isinstance(entry, SampleInput):
        return entry.sample_id
    p = entry.with_suffix("") if entry.suffix.lower() == ".gz" else entry
    if p.suffix.lower() not in _SEQUENCE_SUFFIXES:
        return None
    return SampleInput.from_path(entry).sample_id


def _format_entry_paths(entry: Path | SampleInput) -> str:
    if isinstance(entry, SampleInput) and entry.mate_path is not None:
        return f"'{entry.path}', '{entry.mate_path}'"
    path = entry.path if isinstance(entry, SampleInput) else entry
    return f"'{path}'"


def _validate_unique_sample_ids(entries: list[Path | SampleInput]) -> None:
    seen: dict[str, Path | SampleInput] = {}
    for entry in entries:
        sample_id = _sample_id_for_entry(entry)
        if sample_id is None:
            continue
        previous = seen.get(sample_id)
        if previous is not None:
            raise ValueError(
                f"Duplicate sample_id '{sample_id}' from conflicting inputs: "
                f"{_format_entry_paths(previous)} and {_format_entry_paths(entry)}"
            )
        seen[sample_id] = entry


def _extract_fastq_pair_info(sample_path: Path) -> tuple[str, str] | None:
    name = sample_path.name
    lower_name = name.lower()
    if not (
        lower_name.endswith(".fastq")
        or lower_name.endswith(".fq")
        or lower_name.endswith(".fastq.gz")
        or lower_name.endswith(".fq.gz")
    ):
        return None

    stem = name
    if stem.lower().endswith(".gz"):
        stem = stem[:-3]
    if stem.lower().endswith(".fastq"):
        stem = stem[:-6]
    elif stem.lower().endswith(".fq"):
        stem = stem[:-3]

    match = _FASTQ_PAIR_R_RE.match(stem)
    if match:
        return (match.group(1), match.group(2))

    match = _FASTQ_PAIR_NUM_RE.match(stem)
    if match:
        return (match.group(1), match.group(2))

    return None
