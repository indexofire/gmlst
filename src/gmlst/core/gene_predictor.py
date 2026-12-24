"""Gene prediction via Pyrodigal with Prodigal-CLI and heuristic fallbacks.

Wraps Prodigal-style CDS prediction in three tiers: the Cython
``pyrodigal`` module, the external ``prodigal`` binary, and a
window-splitting heuristic used only when neither is available. Used by
cgMLST exact-hash calling, chewBBACA-style policies, and scheme-free
(tgmlst) allele discovery.
"""

from __future__ import annotations

import gzip
import io
import logging
import os
import shutil
import subprocess
import tempfile
from contextlib import suppress
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from gmlst.readers.fasta import FastaReader

if TYPE_CHECKING:
    from pyrodigal import TrainingInfo

logger = logging.getLogger(__name__)

try:
    import pyrodigal
except ImportError:
    pyrodigal = None

_FALLBACK_WINDOW_SIZE = 900


@dataclass(frozen=True, slots=True)
class PredictedGene:
    """One predicted CDS with its sequence and genomic coordinates."""

    sample_id: str
    gene_id: str
    sequence: str
    contig_id: str | None = None
    start: int | None = None
    end: int | None = None
    strand: str | None = None
    partial_begin: bool | None = None
    partial_end: bool | None = None

    @property
    def key(self) -> str:
        """Stable identity key combining sample and gene ID."""
        return f"{self.sample_id}|{self.gene_id}"


_MIN_SINGLE_TRAIN_BP = 20_000


def train_pyrodigal_bytes(sample_path: Path) -> bytes | None:
    """Train Pyrodigal once on *sample_path* and return serialized TrainingInfo bytes.

    Returns ``None`` if pyrodigal is unavailable or the sample has fewer than
    20,000 bp (Prodigal's minimum for single-genome training).
    """
    if pyrodigal is None:
        return None
    contigs = [
        record.sequence.encode("ascii") for record in FastaReader(sample_path).records()
    ]
    total_bp = sum(len(contig) for contig in contigs)
    if not contigs or total_bp < _MIN_SINGLE_TRAIN_BP:
        return None
    finder = pyrodigal.GeneFinder(meta=False)
    training_info = finder.train(contigs[0], *contigs[1:])
    buf = io.BytesIO()
    training_info.dump(buf)
    return buf.getvalue()


def create_pyrodigal_training_file(sample_path: Path, output_path: Path) -> Path:
    """Train Pyrodigal on *sample_path* contigs and dump a ``.trn`` file.

    Raises ``ImportError`` when pyrodigal is missing and ``ValueError``
    when the sample contains no sequences. Returns *output_path*.
    """
    if pyrodigal is None:
        raise ImportError("pyrodigal is required to create training files")
    records = list(FastaReader(sample_path).records())
    contigs = [record.sequence.encode("ascii") for record in records]
    if not contigs:
        raise ValueError(f"No sequences found in {sample_path}")

    finder = pyrodigal.GeneFinder(meta=False)
    training_info = finder.train(contigs[0], *contigs[1:])

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        dir=output_path.parent, prefix=f"{output_path.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(fd, "wb") as handle:
            training_info.dump(handle)
        os.replace(tmp_name, output_path)
    except BaseException:
        with suppress(OSError):
            # Temp file may already have been replaced or removed; keep original error.
            os.unlink(tmp_name)
        raise
    return output_path


class ProdigalPredictor:
    """Predict CDS genes with pyrodigal, falling back to prodigal/CLI/heuristic.

    Tiers: the ``pyrodigal`` module (meta or trained ``single`` mode with an
    optional training file), the external ``prodigal`` binary, and a
    window-splitting placeholder used only when neither tool is available.
    """

    def __init__(
        self,
        tool: str = "pyrodigal",
        mode: str = "meta",
        min_gene_len: int = 100,
        max_gene_len: int | None = None,
        training_file: Path | str | None = None,
        training_info_bytes: bytes | None = None,
        closed_ends: bool = False,
        prodigal_bin: str = "prodigal",
        enable_fallback: bool = True,
        timeout_sec: float = 300.0,
    ) -> None:
        self.tool = tool
        self.mode = mode
        self.min_gene_len = min_gene_len
        self.max_gene_len = max_gene_len
        self.training_file = Path(training_file) if training_file is not None else None
        self.training_info_bytes = training_info_bytes
        self.closed_ends = closed_ends
        self.prodigal_bin = prodigal_bin
        self.enable_fallback = enable_fallback
        self.timeout_sec = timeout_sec
        self._cached_training_info: TrainingInfo | None = None

    def predict(self, sample_path: Path, sample_id: str) -> list[PredictedGene]:
        """Predict genes for a sample, applying enabled fallbacks on failure.

        On pyrodigal errors, retries meta mode when single-mode training was
        the problem, then falls back to the prodigal CLI; when
        *enable_fallback* is off the original error propagates. Genes
        outside ``[min_gene_len, max_gene_len]`` are filtered out.
        """
        if self.tool == "pyrodigal":
            try:
                return self._predict_with_pyrodigal(sample_path, sample_id)
            except (RuntimeError, ValueError) as exc:
                if self.enable_fallback and self.mode.strip().lower() in {
                    "single",
                    "auto",
                }:
                    message = str(exc).lower()
                    if (
                        "at least 20000" in message
                        or "without having trained" in message
                    ):
                        try:
                            return self._predict_with_pyrodigal(
                                sample_path, sample_id, "meta"
                            )
                        except (RuntimeError, ValueError):
                            pass
                if self.enable_fallback:
                    return self._predict_with_prodigal_cli(sample_path, sample_id)
                raise
            except ImportError:
                if self.enable_fallback:
                    return self._predict_with_prodigal_cli(sample_path, sample_id)
                raise
        return self._predict_with_prodigal_cli(sample_path, sample_id)

    @staticmethod
    def _is_gzip_file(path: Path) -> bool:
        if path.suffix.lower() == ".gz":
            return True
        with path.open("rb") as handle:
            return handle.read(2) == b"\x1f\x8b"

    def _build_prodigal_cmd(
        self,
        *,
        input_path: Path,
        genes_fna: Path,
        prodigal_mode: str,
        training_file: Path | None,
    ) -> list[str]:
        cmd = [
            self.prodigal_bin,
            "-i",
            str(input_path),
            "-d",
            str(genes_fna),
            "-f",
            "gff",
            "-p",
            prodigal_mode,
            "-q",
        ]
        if self.closed_ends:
            cmd.append("-c")
        if prodigal_mode == "single" and training_file is not None:
            cmd.extend(["-t", str(training_file)])
        return cmd

    def _predict_with_prodigal_cli(
        self,
        sample_path: Path,
        sample_id: str,
    ) -> list[PredictedGene]:
        if not sample_path.is_file():
            raise FileNotFoundError(f"Sample FASTA not found: {sample_path}")
        if shutil.which(self.prodigal_bin) is None:
            if self.enable_fallback:
                logger.warning(
                    "Neither pyrodigal nor prodigal is available for %s; "
                    "falling back to fixed-window CDS slicing.",
                    sample_id,
                )
                return self._fallback_predict(sample_path, sample_id)
            raise ImportError("prodigal is required for schemefree gene prediction")

        training_arg: Path | None = None
        if self.training_file is not None:
            if self.training_file.is_file():
                training_arg = self.training_file
            elif self.enable_fallback:
                logger.warning(
                    "Prodigal training file %s not found; running without -t.",
                    self.training_file,
                )
            else:
                raise FileNotFoundError(
                    f"Prodigal training file not found: {self.training_file}"
                )

        normalized_mode = self.mode.strip().lower()
        prodigal_mode = "single" if normalized_mode == "auto" else normalized_mode

        with tempfile.TemporaryDirectory(prefix="gmlst_prodigal_") as temp_dir:
            temp_root = Path(temp_dir)
            input_path = sample_path
            if self._is_gzip_file(sample_path):
                input_path = temp_root / "input.fna"
                with (
                    gzip.open(sample_path, "rb") as src,
                    input_path.open("wb") as dst,
                ):
                    shutil.copyfileobj(src, dst)

            genes_fna = temp_root / "genes.fna"
            cmd = self._build_prodigal_cmd(
                input_path=input_path,
                genes_fna=genes_fna,
                prodigal_mode=prodigal_mode,
                training_file=training_arg,
            )
            try:
                subprocess.run(
                    cmd,
                    check=True,
                    capture_output=True,
                    text=True,
                    timeout=self.timeout_sec,
                )
            except subprocess.CalledProcessError as exc:
                combined = f"{exc.stderr or ''}\n{exc.stdout or ''}".lower()
                short_seq_error = "20000" in combined or "meta" in combined
                can_retry_meta = prodigal_mode == "single" and (
                    normalized_mode == "auto"
                    or (
                        self.enable_fallback
                        and normalized_mode == "single"
                        and short_seq_error
                    )
                )
                if not can_retry_meta:
                    raise
                meta_cmd = self._build_prodigal_cmd(
                    input_path=input_path,
                    genes_fna=genes_fna,
                    prodigal_mode="meta",
                    training_file=None,
                )
                subprocess.run(
                    meta_cmd,
                    check=True,
                    capture_output=True,
                    text=True,
                    timeout=self.timeout_sec,
                )
            return self._parse_predicted_genes(genes_fna, sample_id)

    def _load_training_info(self) -> TrainingInfo | None:
        if self._cached_training_info is not None:
            return self._cached_training_info
        if pyrodigal is None:
            if self.training_info_bytes is None and self.training_file is None:
                return None
            raise ImportError("pyrodigal is required for pyrodigal gene prediction")
        if self.training_info_bytes is not None:
            try:
                info = pyrodigal.TrainingInfo.load(io.BytesIO(self.training_info_bytes))
            except (OSError, EOFError, ValueError) as exc:
                if self.enable_fallback:
                    logger.warning(
                        "Failed to load in-memory Pyrodigal training data (%s); "
                        "falling back to untrained prediction.",
                        exc,
                    )
                    return None
                raise
            self._cached_training_info = info
            return info
        if self.training_file is not None:
            try:
                with self.training_file.open("rb") as handle:
                    info = pyrodigal.TrainingInfo.load(handle)
            except (OSError, EOFError, ValueError) as exc:
                if self.enable_fallback:
                    logger.warning(
                        "Failed to load Pyrodigal training file %s (%s); "
                        "falling back to untrained prediction.",
                        self.training_file,
                        exc,
                    )
                    return None
                raise
            self._cached_training_info = info
            return info
        return None

    def _predict_with_pyrodigal(
        self,
        sample_path: Path,
        sample_id: str,
        mode_override: str | None = None,
    ) -> list[PredictedGene]:
        if pyrodigal is None:
            raise ImportError("pyrodigal is required for pyrodigal gene prediction")

        mode = self.mode.strip().lower() if mode_override is None else mode_override
        records = list(FastaReader(sample_path).records())
        encoded_contigs = [record.sequence.encode("ascii") for record in records]

        training_info = None
        if mode == "meta":
            meta_mode = True
        else:
            training_info = self._load_training_info()
            if training_info is not None:
                meta_mode = False
            elif mode == "auto":
                total_bp = sum(len(contig) for contig in encoded_contigs)
                meta_mode = total_bp < _MIN_SINGLE_TRAIN_BP
            else:
                meta_mode = False

        finder = pyrodigal.GeneFinder(
            training_info=training_info,
            meta=meta_mode,
            closed=self.closed_ends,
            min_gene=self.min_gene_len,
        )

        if not meta_mode and training_info is None and encoded_contigs:
            finder.train(encoded_contigs[0], *encoded_contigs[1:])

        genes: list[PredictedGene] = []
        gene_index = 1
        min_len = self.min_gene_len
        max_len = self.max_gene_len
        for record, contig_bytes in zip(records, encoded_contigs, strict=True):
            predicted_genes = finder.find_genes(contig_bytes)
            seq_id = record.seq_id
            for gene in predicted_genes:
                sequence = gene.sequence().upper()
                seq_len = len(sequence)
                if seq_len < min_len or (max_len is not None and seq_len > max_len):
                    continue
                genes.append(
                    PredictedGene(
                        sample_id=sample_id,
                        gene_id=f"gene_{gene_index}",
                        sequence=sequence,
                        contig_id=seq_id,
                        start=int(gene.begin),
                        end=int(gene.end),
                        strand="+" if int(gene.strand) >= 0 else "-",
                        partial_begin=bool(gene.partial_begin),
                        partial_end=bool(gene.partial_end),
                    )
                )
                gene_index += 1
        return genes

    def _parse_predicted_genes(
        self, genes_fna: Path, sample_id: str
    ) -> list[PredictedGene]:
        genes: list[PredictedGene] = []
        for index, record in enumerate(FastaReader(genes_fna).records(), start=1):
            seq = record.sequence
            if len(seq) < self.min_gene_len or (
                self.max_gene_len is not None and len(seq) > self.max_gene_len
            ):
                continue
            header_parts = [part.strip() for part in record.header.split("#")]
            contig_id = header_parts[0] if header_parts else None
            start: int | None = None
            end: int | None = None
            strand: str | None = None
            partial_begin: bool | None = None
            partial_end: bool | None = None
            if len(header_parts) >= 4:
                if contig_id:
                    head, sep, tail = contig_id.rpartition("_")
                    if sep == "_" and head and tail.isdigit():
                        contig_id = head
                with_start = header_parts[1]
                with_end = header_parts[2]
                with_strand = header_parts[3]
                if with_start.isdigit():
                    start = int(with_start)
                if with_end.isdigit():
                    end = int(with_end)
                if with_strand in {"1", "+"}:
                    strand = "+"
                elif with_strand in {"-1", "-"}:
                    strand = "-"
            if len(header_parts) >= 5:
                attrs = header_parts[4]
                marker = "partial="
                idx = attrs.find(marker)
                if idx >= 0 and idx + len(marker) + 1 < len(attrs):
                    pair = attrs[idx + len(marker) : idx + len(marker) + 2]
                    if (
                        len(pair) == 2
                        and pair[0] in {"0", "1"}
                        and pair[1] in {"0", "1"}
                    ):
                        partial_begin = pair[0] == "1"
                        partial_end = pair[1] == "1"
            genes.append(
                PredictedGene(
                    sample_id=sample_id,
                    gene_id=f"gene_{index}",
                    sequence=seq,
                    contig_id=contig_id,
                    start=start,
                    end=end,
                    strand=strand,
                    partial_begin=partial_begin,
                    partial_end=partial_end,
                )
            )
        return genes

    def _fallback_predict(
        self, sample_path: Path, sample_id: str
    ) -> list[PredictedGene]:
        genes: list[PredictedGene] = []
        index = 1
        effective_max = (
            self.max_gene_len
            if self.max_gene_len is not None
            else _FALLBACK_WINDOW_SIZE
        )
        for record in FastaReader(sample_path).records():
            sequence = record.sequence
            window = max(self.min_gene_len, min(_FALLBACK_WINDOW_SIZE, effective_max))
            if len(sequence) <= effective_max and len(sequence) >= self.min_gene_len:
                genes.append(
                    PredictedGene(
                        sample_id=sample_id,
                        gene_id=f"gene_{index}",
                        sequence=sequence,
                        contig_id=record.seq_id,
                        start=1,
                        end=len(sequence),
                        strand="+",
                        partial_begin=False,
                        partial_end=False,
                    )
                )
                index += 1
                continue

            for start in range(0, len(sequence), window):
                fragment = sequence[start : start + window]
                if len(fragment) < self.min_gene_len:
                    continue
                genes.append(
                    PredictedGene(
                        sample_id=sample_id,
                        gene_id=f"gene_{index}",
                        sequence=fragment,
                        contig_id=record.seq_id,
                        start=start + 1,
                        end=start + len(fragment),
                        strand="+",
                        partial_begin=start > 0,
                        partial_end=(start + len(fragment)) < len(sequence),
                    )
                )
                index += 1
        return genes
