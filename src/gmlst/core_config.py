"""Runtime configuration for cgMLST workflows via environment variables.

Each accessor reads a ``GMLST_*`` variable with validation and a safe
default: invalid values log a warning and fall back, so runs keep
documented behaviour instead of crashing.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path

from gmlst.config_registry import registry_default

logger = logging.getLogger(__name__)

DEFAULT_PREFILTER_MAX_LOCI = int(registry_default("GMLST_CGMLST_PREFILTER_MAX_LOCI"))
_TRUTHY = {"1", "true", "yes", "on"}
_FALSY = {"0", "false", "no", "off"}


def _env_flag(env_var: str) -> bool | None:
    """Return the explicit boolean setting for *env_var* (None when unset)."""
    raw = os.getenv(env_var, "").strip().lower()
    if not raw:
        return None
    if raw in _TRUTHY:
        return True
    if raw in _FALSY:
        return False
    logger.warning("Invalid %s=%r; ignoring", env_var, raw)
    return None


def _env_int(env_var: str, default: int | None = None) -> int:
    resolved_default = int(registry_default(env_var)) if default is None else default
    raw = os.getenv(env_var, str(resolved_default))
    try:
        value = int(raw)
    except ValueError:
        logger.warning(
            "Invalid %s=%r; using default %d", env_var, raw, resolved_default
        )
        return resolved_default
    return max(0, value)


def _env_bool(env_var: str) -> bool:
    raw = os.getenv(env_var, registry_default(env_var)).strip().lower()
    return raw in _TRUTHY


def cgmlst_prefilter_max_loci() -> int:
    """Max loci for enabling the cgMLST prefilter (0 = disabled)."""
    raw = os.getenv("GMLST_CGMLST_PREFILTER_MAX_LOCI")
    if raw is None:
        return DEFAULT_PREFILTER_MAX_LOCI
    try:
        value = int(raw)
    except ValueError:
        logger.warning(
            "Invalid GMLST_CGMLST_PREFILTER_MAX_LOCI=%r; using default %d",
            raw,
            DEFAULT_PREFILTER_MAX_LOCI,
        )
        return DEFAULT_PREFILTER_MAX_LOCI
    return max(0, value)


def minimap2_hash_prefilter_enabled() -> bool:
    """Whether the minimap2 representative prefilter is on."""
    return _env_bool("GMLST_CGMLST_MINIMAP2_HASH_PREFILTER")


def minimap2_hash_prefilter_flag() -> bool | None:
    """Explicit ``GMLST_CGMLST_MINIMAP2_HASH_PREFILTER`` value (None = unset).

    An explicitly set value (either way) overrides the ``--cgmlst-mode``
    preset, so users can force the representative-only fast path with
    ``GMLST_CGMLST_MINIMAP2_HASH_PREFILTER=1`` or opt out with ``=0``.
    """
    return _env_flag("GMLST_CGMLST_MINIMAP2_HASH_PREFILTER")


def exact_hash_prefilter_flag() -> bool | None:
    """Explicit ``GMLST_CGMLST_EXACT_HASH_PREFILTER`` value (None = unset).

    Overrides the ``--cgmlst-mode`` preset the same way as
    :func:`minimap2_hash_prefilter_flag`. Setting ``=0`` skips loading and
    hashing the full allele database — essential for schemes whose merged
    alleles reach gigabytes.
    """
    return _env_flag("GMLST_CGMLST_EXACT_HASH_PREFILTER")


def minimap2_fasta_emit_cigar_enabled() -> bool:
    """Whether minimap2 FASTA output includes CIGAR (-c)."""
    return _env_bool("GMLST_MINIMAP2_FASTA_EMIT_CIGAR")


def minimap2_hash_refine_max_loci() -> int:
    """Cap on missing-loci refinement passes (0 = off)."""
    return _env_int("GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI")


def minimap2_hash_locus_top_n() -> int:
    """Per-locus allele cap from the k-mer prefilter (0 = all)."""
    return _env_int("GMLST_CGMLST_MINIMAP2_HASH_LOCI_TOP_N")


def candidate_max_alleles_per_locus() -> int:
    """Max alleles per locus written to candidate FASTA (0 = all alleles)."""
    return _env_int("GMLST_CGMLST_CANDIDATE_MAX_ALLELES")


def minimap2_bsr_confirm_max_loci() -> int:
    """Cap on BSR-style confirmation loci (0 = off)."""
    return _env_int("GMLST_CGMLST_MINIMAP2_BSR_CONFIRM_MAX_LOCI")


def minimap2_ultrafast_second_pass_max_loci() -> int | None:
    """Cap on second-pass rescue loci in ultrafast mode.

    ``None`` (from "adaptive"/"auto") lets the runner choose a budget
    based on the run.
    """
    raw = (
        os.getenv(
            "GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI",
            registry_default("GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI"),
        )
        .strip()
        .lower()
    )
    if raw in {"", "adaptive", "auto"}:
        return None
    try:
        value = int(raw)
    except ValueError:
        logger.warning(
            "Invalid GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI=%r; "
            "using adaptive budget",
            raw,
        )
        return None
    return max(0, value)


def kma_fastq_mem_mode_enabled() -> bool:
    """Whether KMA FASTQ typing uses -mem_mode."""
    return _env_bool("GMLST_CGMLST_KMA_FASTQ_MEM_MODE")


def kma_fastq_mem_confirm_max_loci() -> int:
    """Strict re-check cap after the fast -mem_mode pass."""
    return _env_int("GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI")


def exact_hash_prefilter_enabled() -> bool:
    """Whether exact-hash pre-resolution runs before alignment."""
    return _env_bool("GMLST_CGMLST_EXACT_HASH_PREFILTER")


def strobealign_read_length() -> int:
    """Configured strobealign read length for cached ``.sti`` indexes (0=auto)."""
    return _env_int("GMLST_STROBEALIGN_READ_LENGTH")


def minimap2_fasta_speed_profile() -> str:
    """minimap2 FASTA speed profile: default/fast/ultrafast."""
    default = registry_default("GMLST_MINIMAP2_FASTA_SPEED_PROFILE")
    raw = os.getenv("GMLST_MINIMAP2_FASTA_SPEED_PROFILE", default).strip().lower()
    if raw in {"default", "fast", "ultrafast"}:
        return raw
    logger.warning(
        "Invalid GMLST_MINIMAP2_FASTA_SPEED_PROFILE=%r; using default %r",
        raw,
        default,
    )
    return default


def minimap2_representative_main_alignment() -> bool:
    """Whether the main alignment uses one representative allele per locus."""
    return _env_bool("GMLST_CGMLST_MINIMAP2_REPRESENTATIVE_MAIN_ALIGNMENT")


def cgmlst_evidence_fallback_backend() -> str:
    """Fallback aligner for low-confidence loci (none = off)."""
    default = registry_default("GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND")
    raw = os.getenv("GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND", default).strip().lower()
    if raw in {"none", "blastn", "kma", "minibwa", "nucmer", "strobealign"}:
        return raw
    logger.warning(
        "Invalid GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND=%r; using %r",
        raw,
        default,
    )
    return default


def cgmlst_evidence_fallback_max_loci() -> int:
    """Cap on evidence-fallback loci (0 = unlimited)."""
    return _env_int("GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI")


def cgmlst_cds_prediction_mode() -> str:
    """CDS prediction mode for cgMLST: meta or single."""
    default = registry_default("GMLST_CGMLST_CDS_PREDICTION_MODE")
    raw = os.getenv("GMLST_CGMLST_CDS_PREDICTION_MODE", default).strip().lower()
    if raw in {"single", "meta"}:
        return raw
    logger.warning(
        "Invalid GMLST_CGMLST_CDS_PREDICTION_MODE=%r; using default %r",
        raw,
        default,
    )
    return default


def configured_cgmlst_cds_training_file() -> Path | None:
    """Configured Prodigal training file path, if any."""
    raw = os.getenv("GMLST_CGMLST_CDS_TRAINING_FILE", "").strip()
    if not raw:
        return None
    return Path(raw).expanduser()


def cgmlst_cds_closed_ends() -> bool:
    """Whether predicted CDSs are closed (complete gene models)."""
    return _env_bool("GMLST_CGMLST_CDS_CLOSED_ENDS")


def cgmlst_cds_coordinates_out() -> Path | None:
    """Optional path to write predicted CDS coordinates file."""
    raw = os.getenv("GMLST_CGMLST_CDS_COORDINATES_OUT", "").strip()
    if not raw:
        return None
    return Path(raw).expanduser()


def cluster_index_mode() -> str:
    """Clustered representative + exact-hash index mode: auto/on/off."""
    default = registry_default("GMLST_CLUSTER_INDEX")
    raw = os.getenv("GMLST_CLUSTER_INDEX", default).strip().lower()
    if raw in {"", "auto"}:
        return "auto"
    if raw in _TRUTHY:
        return "on"
    if raw in _FALSY:
        return "off"
    logger.warning(
        "Invalid GMLST_CLUSTER_INDEX=%r; using default %r",
        raw,
        default,
    )
    return "auto"


def cluster_index_min_alleles() -> int:
    """Minimum scheme alleles required to auto-enable clustered index."""
    return _env_int("GMLST_CLUSTER_INDEX_MIN_ALLELES")
