"""CDS prediction support for cgMLST workflows.

Coordinates Pyrodigal/Prodigal gene prediction used by exact-hash allele
calling and chewBBACA-style classification: resolves the training file to
use, runs prediction for a sample, and exports predicted CDS coordinates.
All implementation functions take injected callables/loggers so the core
package can wire them via adapter modules without import cycles.
"""

from __future__ import annotations

import csv
import logging
from collections import OrderedDict
from collections.abc import Callable
from pathlib import Path
from typing import Any

from gmlst.readers.sample import SampleInput
from gmlst.scheme_load_cache import _MEMO_LOCK, register_memo

_TrainingStatKey = tuple[str, int | None, int | None] | None
_CdsCacheKey = tuple[str, int, int, str, _TrainingStatKey, bool, int]
_CDS_GENES_CACHE: OrderedDict[_CdsCacheKey, list[Any]] = OrderedDict()
_CDS_GENES_CACHE_MAX = 8
register_memo("cds_genes", _CDS_GENES_CACHE)


def resolve_cgmlst_cds_training_file_impl(
    *,
    allele_files: dict[str, Path],
    sample_paths: list[Path],
    mode: str,
    configured_training_file_fn: Callable[[], Path | None],
    scheme_precomputed_dir_fn: Callable[[dict[str, Path]], Path],
    logger: logging.Logger,
) -> Path | None:
    """Resolve the Pyrodigal training file to use for CDS prediction.

    Resolution order:
    1. ``GMLST_CGMLST_CDS_TRAINING_FILE`` (via *configured_training_file_fn*)
    2. ``<scheme>/pre_computed/pyrodigal_training.trn`` next to the allele
       files, if it already exists and is non-empty
    3. In ``"single"`` mode only: auto-create it by training on the first
       existing sample file; other modes return ``None`` on a miss.

    Returns ``None`` (never raises) when no training file can be resolved;
    callers then fall back to meta mode or untrained prediction.
    """
    configured = configured_training_file_fn()
    if configured is not None:
        target = configured
    else:
        if not allele_files:
            return None
        try:
            target = scheme_precomputed_dir_fn(allele_files) / "pyrodigal_training.trn"
        except (OSError, ValueError) as exc:
            logger.warning(
                "Cannot resolve precomputed directory for Pyrodigal training file: %s",
                exc,
            )
            return None

    try:
        if target.exists() and target.is_file() and target.stat().st_size > 0:
            return target
    except OSError as exc:
        logger.warning(
            "Cannot access Pyrodigal training file at %s: %s",
            target,
            exc,
        )
        return None
    if mode != "single":
        return None

    sample_path: Path | None = None
    for candidate in sample_paths:
        if candidate.exists() and candidate.is_file():
            sample_path = candidate
            break
    if sample_path is None:
        return None

    from gmlst.core.gene_predictor import create_pyrodigal_training_file

    try:
        create_pyrodigal_training_file(sample_path, target)
    except (ImportError, ValueError, RuntimeError, OSError) as exc:
        logger.warning(
            "Failed to auto-create Pyrodigal training file at %s: %s",
            target,
            exc,
        )
        return None
    return target


def predict_cds_genes_impl(
    sample_path: Path,
    *,
    cds_prediction_mode: str,
    cds_training_file: Path | None,
    cds_closed_ends: bool,
    cds_min_gene_len: int = 100,
) -> list[Any]:
    """Predict CDS genes for *sample_path* and return ``PredictedGene`` objects.

    *cds_min_gene_len* is Pyrodigal's minimum gene length.  The default (100)
    is gmlst's long-standing value; the chewBBACA policies pass 90, Pyrodigal's
    own default and chewBBACA's, because the constraint changes the dynamic
    programming solution (start-codon choice) at some loci and the CDS gate
    would otherwise demote exact alleles that chewBBACA calls.

    Uses a Pyrodigal-backed :class:`ProdigalPredictor` with fallback to the
    external ``prodigal`` binary. *cds_prediction_mode* selects Prodigal's
    ``meta``/``single`` strategy; *cds_closed_ends* suppresses partial genes
    at contig edges. Results are memoized in a small stat-keyed LRU cache so
    Stage-0 CDS hashing, chewBBACA CDS gating, and coordinate export do not
    re-run Pyrodigal on the same genome.
    """
    cache_key: _CdsCacheKey | None = None
    try:
        resolved = sample_path.resolve()
        st = resolved.stat()
        trn_key: _TrainingStatKey = None
        if cds_training_file is not None:
            resolved_trn = cds_training_file.resolve()
            try:
                trn_st = resolved_trn.stat()
                trn_key = (str(resolved_trn), trn_st.st_size, trn_st.st_mtime_ns)
            except OSError:
                trn_key = (str(resolved_trn), None, None)
        cache_key = (
            str(resolved),
            st.st_size,
            st.st_mtime_ns,
            cds_prediction_mode,
            trn_key,
            cds_closed_ends,
            cds_min_gene_len,
        )
    except OSError:
        cache_key = None

    if cache_key is not None:
        with _MEMO_LOCK:
            cached = _CDS_GENES_CACHE.get(cache_key)
            if cached is not None:
                _CDS_GENES_CACHE.move_to_end(cache_key)
                return list(cached)

    from gmlst.core.gene_predictor import ProdigalPredictor

    predictor = ProdigalPredictor(
        tool="pyrodigal",
        mode=cds_prediction_mode,
        max_gene_len=None,
        training_file=cds_training_file,
        closed_ends=cds_closed_ends,
        enable_fallback=True,
        min_gene_len=cds_min_gene_len,
    )
    genes = predictor.predict(sample_path, sample_path.stem)
    if cache_key is not None:
        with _MEMO_LOCK:
            _CDS_GENES_CACHE[cache_key] = list(genes)
            _CDS_GENES_CACHE.move_to_end(cache_key)
            while len(_CDS_GENES_CACHE) > _CDS_GENES_CACHE_MAX:
                _CDS_GENES_CACHE.popitem(last=False)
    return genes


def write_cds_coordinates_impl(
    *,
    samples: list[SampleInput],
    output_path: Path,
    prediction_mode: str,
    training_file: Path | None,
    closed_ends: bool,
    predict_cds_genes_fn: Callable[..., list[Any]],
    logger: logging.Logger,
    cds_min_gene_len: int = 100,
) -> None:
    """Write a TSV of predicted CDS coordinates for all FASTA-only samples.

    Skips FASTQ samples and paired inputs (gene prediction requires an
    assembly). Creates parent directories and writes one row per predicted
    gene with coordinates, strand, partial flags, and run settings.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "sample_id",
                "gene_id",
                "contig_id",
                "start",
                "end",
                "strand",
                "length",
                "partial_begin",
                "partial_end",
                "mode",
                "training_file",
                "closed_ends",
            ]
        )
        for sample in samples:
            if sample.input_type != "fasta" or sample.mate_path is not None:
                continue
            genes = predict_cds_genes_fn(
                sample.path,
                cds_prediction_mode=prediction_mode,
                cds_training_file=training_file,
                cds_closed_ends=closed_ends,
                cds_min_gene_len=cds_min_gene_len,
            )
            for gene in genes:
                writer.writerow(
                    [
                        sample.sample_id,
                        getattr(gene, "gene_id", ""),
                        getattr(gene, "contig_id", "") or "",
                        getattr(gene, "start", "") or "",
                        getattr(gene, "end", "") or "",
                        getattr(gene, "strand", "") or "",
                        len(getattr(gene, "sequence", "")),
                        int(bool(getattr(gene, "partial_begin", False))),
                        int(bool(getattr(gene, "partial_end", False))),
                        prediction_mode,
                        str(training_file) if training_file is not None else "",
                        int(closed_ends),
                    ]
                )
    logger.info("Wrote CDS coordinates to %s", output_path)
