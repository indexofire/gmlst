"""Writer for novel alleles and profiles.

Handles generation of:
- {locus}_novel.fasta files
- profiles_novel.txt files
"""

from __future__ import annotations

import csv
import hashlib
import os
import re
import tempfile
from collections import defaultdict
from contextlib import suppress
from pathlib import Path

_VALID_LOCUS_RE = re.compile(r"^[A-Za-z0-9_.-]+$")
_SEQ_STRIP_RE = re.compile(r"[\s-]+")
_SAMPLE_UNSAFE_RE = re.compile(r"[\r\n\t ]")
_TSV_UNSAFE_RE = re.compile(r"[\r\n\t]")


def _is_valid_locus(locus: str) -> bool:
    """Return True when *locus* is a safe single-component identifier."""
    return (
        bool(locus)
        and locus != "."
        and ".." not in locus
        and _VALID_LOCUS_RE.fullmatch(locus) is not None
    )


def _sanitize_sample(sample: str) -> str:
    """Replace characters that break FASTA headers or TSV columns with ``_``."""
    return _SAMPLE_UNSAFE_RE.sub("_", sample)


def _sanitize_tsv_cell(value: str) -> str:
    """Replace characters that break TSV rows or columns with ``_``."""
    return _TSV_UNSAFE_RE.sub("_", value)


def _sequence_hash(sequence: str) -> str:
    """Return full SHA-256 hex digest for a normalized DNA sequence."""
    return hashlib.sha256(sequence.encode("utf-8")).hexdigest()


class NovelAlleleWriter:
    """Write novel alleles to FASTA files.

    Manages per-locus FASTA files with sequential numbering (n1, n2...).
    Handles deduplication based on sequence content.
    """

    def __init__(self, output_dir: Path):
        """Initialize writer.

        Args:
            output_dir: Directory to write {locus}_novel.fasta files
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)

        # Track assigned numbers per locus: {locus: current_max_number}
        self._counters: dict[str, int] = defaultdict(int)

        # Track seen sequences for dedup: {(locus, seq_hash): allele_id}
        self._seen_sequences: dict[tuple[str, str], str] = {}

        # Track samples per allele for header: {full_id: [samples]}
        self._allele_samples: dict[str, list[str]] = defaultdict(list)

        # Buffer for writing: {locus: [(allele_id, sample, sequence), ...]}
        self._buffer: dict[str, list[tuple[str, str, str]]] = defaultdict(list)

        # Loci added or updated since initialization / last write
        self._dirty_loci: set[str] = set()

        self._load_existing_alleles()

    def _load_existing_alleles(self) -> None:
        """Preload existing ``{locus}_novel.fasta`` files to preserve IDs."""
        for fasta_path in sorted(self.output_dir.glob("*_novel.fasta")):
            if not fasta_path.is_file():
                continue
            locus = fasta_path.stem.removesuffix("_novel")
            if not _is_valid_locus(locus):
                continue

            current_id: str | None = None
            current_samples: list[str] = []
            seq_parts: list[str] = []

            def _commit(
                loc: str,
                aid: str | None,
                samples: list[str],
                parts: list[str],
            ) -> None:
                if not aid:
                    return
                seq = _SEQ_STRIP_RE.sub("", "".join(parts).upper())
                if not seq:
                    return
                if aid.startswith("n"):
                    # Non-numeric novel allele suffix (e.g. "n-") — skip counter update
                    with suppress(ValueError):
                        self._counters[loc] = max(self._counters[loc], int(aid[1:]))
                full_id = f"{loc}_{aid}"
                for s in samples:
                    clean = _sanitize_sample(s)
                    if clean and clean not in self._allele_samples[full_id]:
                        self._allele_samples[full_id].append(clean)
                first_sample = (
                    self._allele_samples[full_id][0]
                    if self._allele_samples[full_id]
                    else ""
                )
                self._seen_sequences.setdefault((loc, _sequence_hash(seq)), aid)
                self._buffer[loc].append((aid, first_sample, seq))

            with fasta_path.open("r", encoding="utf-8") as handle:
                for raw_line in handle:
                    line = raw_line.strip()
                    if line.startswith(">"):
                        _commit(locus, current_id, current_samples, seq_parts)
                        header = line[1:]
                        full_id, _sep, sample_part = header.partition(" sample=")
                        prefix = f"{locus}_"
                        if full_id.startswith(prefix):
                            current_id = full_id[len(prefix) :]
                        elif "_" in full_id:
                            current_id = full_id.rsplit("_", 1)[1]
                        else:
                            current_id = full_id
                        current_samples = sample_part.split() if sample_part else []
                        seq_parts = []
                    elif line:
                        seq_parts.append(line)
                _commit(locus, current_id, current_samples, seq_parts)

    def add_novel_allele(
        self,
        locus: str,
        sample: str,
        sequence: str,
    ) -> str | None:
        """Add a novel allele.

        Args:
            locus: Locus name (e.g., "dnaN")
            sample: Sample identifier
            sequence: DNA sequence (uppercase, no gaps)

        Returns:
            Assigned allele ID (e.g., "n1", "n2") or None if not novel
        """
        # Locus names become filenames ({locus}_novel.fasta); reject values
        # that could escape the output directory (e.g. from untrusted JSON).
        if not _is_valid_locus(locus):
            return None
        if not sample or not sample.strip():
            return None
        clean_sample = _sanitize_sample(sample)
        if not clean_sample:
            return None

        # Normalize sequence before checking emptiness (e.g. "---" or "   ").
        sequence = _SEQ_STRIP_RE.sub("", sequence.upper()) if sequence else ""
        if not sequence:
            return None

        # Check for duplicate sequence
        seq_hash = _sequence_hash(sequence)
        key = (locus, seq_hash)

        if key in self._seen_sequences:
            # Existing allele, just add sample and return bare nX ID
            allele_id = self._seen_sequences[key]
            full_id = f"{locus}_{allele_id}"
            if clean_sample not in self._allele_samples[full_id]:
                self._allele_samples[full_id].append(clean_sample)
                self._dirty_loci.add(locus)
            return allele_id

        # New allele, assign number
        self._counters[locus] += 1
        allele_id = f"n{self._counters[locus]}"
        full_id = f"{locus}_{allele_id}"

        self._seen_sequences[key] = allele_id
        self._allele_samples[full_id].append(clean_sample)
        self._buffer[locus].append((allele_id, clean_sample, sequence))
        self._dirty_loci.add(locus)

        return allele_id

    def write(self) -> dict[str, Path]:
        """Write all modified novel allele loci atomically to FASTA files.

        Returns:
            Mapping of locus to written file path
        """
        written_files: dict[str, Path] = {}

        for locus, entries in self._buffer.items():
            if not entries or locus not in self._dirty_loci:
                continue

            filepath = self.output_dir / f"{locus}_novel.fasta"
            fd, tmp_name = tempfile.mkstemp(
                dir=self.output_dir,
                prefix=f".{locus}_novel.",
                suffix=".tmp",
            )
            try:
                with os.fdopen(fd, "w", encoding="utf-8") as f:
                    for allele_id, _sample, sequence in entries:
                        full_id = f"{locus}_{allele_id}"
                        samples = self._allele_samples[full_id]
                        if samples:
                            sample_str = " ".join(_sanitize_sample(s) for s in samples)
                            f.write(f">{full_id} sample={sample_str}\n")
                        else:
                            f.write(f">{full_id}\n")
                        # Write sequence in 60-char lines
                        for i in range(0, len(sequence), 60):
                            f.write(sequence[i : i + 60] + "\n")
                os.replace(tmp_name, filepath)
            except BaseException:
                with suppress(OSError):
                    # Temp file may already have been replaced or removed.
                    os.unlink(tmp_name)
                raise

            written_files[locus] = filepath

        self._dirty_loci.clear()
        return written_files


class NovelProfileWriter:
    """Write novel ST profiles to TSV file.

    Manages sequential ST numbering (N1, N2...) and ensures
    only complete profiles (all loci resolved) are included.
    """

    def __init__(self, output_dir: Path, loci: list[str]):
        """Initialize writer.

        Args:
            output_dir: Directory to write profiles_novel.txt
            loci: Ordered list of locus names
        """
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.loci = loci

        # Profile counter
        self._st_counter = 0

        # Track seen profiles for dedup: {tuple of allele IDs: ST number}
        self._seen_profiles: dict[tuple[str, ...], str] = {}

        # Buffer: [(st, sample, {locus: allele}), ...]
        self._buffer: list[tuple[str, str, dict[str, str]]] = []

        self._load_existing_profiles()

    def _load_existing_profiles(self) -> None:
        filepath = self.output_dir / "profiles_novel.txt"
        if not filepath.exists():
            return

        with filepath.open() as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                st = str(row.get("ST", "")).strip()
                if st.startswith("N"):
                    # non-numeric novel ST suffix (e.g. "N-") — skip silently
                    with suppress(ValueError):
                        self._st_counter = max(self._st_counter, int(st[1:]))
                profile_key: list[str] = []
                for locus in self.loci:
                    profile_key.append(str(row.get(locus, "-")))
                self._seen_profiles[tuple(profile_key)] = st

    def add_profile(
        self,
        sample: str,
        allele_calls: dict[str, str],
    ) -> str | None:
        """Add a profile.

        Args:
            sample: Sample identifier
            allele_calls: Mapping from locus to allele ID (e.g., "5", "n1")

        Returns:
            Assigned ST (e.g., "N1", "N2") or None if incomplete/invalid
        """
        if not sample or not sample.strip():
            return None
        clean_sample = _sanitize_sample(sample)
        if not clean_sample:
            return None

        # Check completeness: all loci must have a value
        profile_key: list[str] = []
        sanitized_calls: dict[str, str] = {}
        for locus in self.loci:
            raw_allele = allele_calls.get(locus, "-")
            if raw_allele in ("-", "", None) or not str(raw_allele).strip():
                # Missing locus - skip this profile
                return None
            allele = _sanitize_tsv_cell(str(raw_allele))
            if allele in ("-", ""):
                return None
            sanitized_calls[locus] = allele
            profile_key.append(allele)

        profile_tuple = tuple(profile_key)

        # Check for duplicate profile
        if profile_tuple in self._seen_profiles:
            st = self._seen_profiles[profile_tuple]
            self._buffer.append((st, clean_sample, sanitized_calls))
            return st

        # New profile, assign ST number
        self._st_counter += 1
        st = f"N{self._st_counter}"
        self._seen_profiles[profile_tuple] = st
        self._buffer.append((st, clean_sample, sanitized_calls))

        return st

    def write(self) -> Path | None:
        """Write all buffered profiles to TSV file.

        Returns:
            Path to written file or None if no profiles
        """
        if not self._buffer:
            return None

        filepath = self.output_dir / "profiles_novel.txt"

        file_exists = filepath.exists()
        with filepath.open("a") as f:
            if not file_exists:
                header_cells = [
                    "ST",
                    "sample",
                    *(_sanitize_tsv_cell(locus) for locus in self.loci),
                ]
                f.write("\t".join(header_cells) + "\n")
            for st, sample, allele_calls in self._buffer:
                row = [_sanitize_tsv_cell(st), _sanitize_sample(sample)]
                for locus in self.loci:
                    row.append(_sanitize_tsv_cell(allele_calls.get(locus, "-")))
                f.write("\t".join(row) + "\n")

        self._buffer.clear()
        return filepath
