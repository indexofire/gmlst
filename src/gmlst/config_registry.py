"""Configuration registry and env.sh loading (standard library only).

This module is imported by the console entry point before any other gmlst
package so that values from ``~/.config/gmlst/env.sh`` are in the
environment when import-time readers (provider base URLs, aligner
presets, the URL guard) evaluate. Keep it free of third-party and
gmlst-internal imports.
"""

from __future__ import annotations

import logging
import os
import shlex
from dataclasses import dataclass
from pathlib import Path

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class ConfigEntry:
    """One registry entry describing a supported environment variable."""

    name: str
    description: str
    default: str
    category: str


CONFIG_REGISTRY: list[ConfigEntry] = [
    ConfigEntry(
        "GMLST_CACHE_DIR",
        "Cache root directory",
        "~/.local/share/gmlst",
        "Cache",
    ),
    ConfigEntry("GMLST_TMPDIR", "Temp working directory for typing", "/tmp", "Cache"),
    ConfigEntry(
        "GMLST_DOWNLOAD_DELAY",
        "Minimum delay between provider HTTP requests in seconds (0 = off)",
        "0",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_DOWNLOAD_CHUNK_PAUSE",
        "Pause between 500-file download batches in seconds (0 = off)",
        "20",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_DOWNLOAD_RETRY_ROUNDS",
        "Automatic retry rounds for failed batch downloads (0 = off)",
        "3",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_DOWNLOAD_RETRY_PAUSE",
        "Pause between batch download retry rounds in seconds",
        "60",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_DOWNLOAD_429_RETRIES",
        "Per-request retry attempts on HTTP 429 rate limits",
        "5",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_BIGSDB_MAX_CONNECTIONS",
        "Max concurrent connections for BIGSdb scheme downloads (0 = auto)",
        "0",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_PUBMLST_BASE_URL",
        "PubMLST REST API base URL",
        "https://rest.pubmlst.org/db",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_PASTEUR_BASE_URL",
        "Pasteur BIGSdb API base URL",
        "https://bigsdb.pasteur.fr/api/db",
        "Provider",
    ),
    ConfigEntry(
        "GMLST_PRIVATE_BIGSDB_URL", "Private BIGSdb instance URL", "", "Provider"
    ),
    ConfigEntry(
        "GMLST_PRIVATE_BIGSDB_NAME", "Private BIGSdb provider name", "", "Provider"
    ),
    ConfigEntry(
        "GMLST_PRIVATE_BIGSDB_LABEL", "Private BIGSdb display label", "", "Provider"
    ),
    ConfigEntry(
        "GMLST_PUBMLST_API_KEY",
        "PubMLST API key (post-2024 data access)",
        "",
        "Auth",
    ),
    ConfigEntry(
        "GMLST_PASTEUR_API_KEY",
        "Pasteur BIGSdb API key (post-2024 data access)",
        "",
        "Auth",
    ),
    ConfigEntry(
        "GMLST_ALLOW_PRIVATE_URLS",
        "Bypass SSRF guard for private URLs (1/0)",
        "0",
        "Security",
    ),
    ConfigEntry("ENTEROBASE_TOKEN", "Enterobase API auth token", "", "Auth"),
    ConfigEntry(
        "GMLST_CLUSTER_INDEX",
        "Clustered representative + exact-hash index mode (auto/1/0)",
        "auto",
        "Alignment",
    ),
    ConfigEntry(
        "GMLST_CLUSTER_INDEX_MIN_ALLELES",
        "Min scheme alleles to auto-enable clustered index",
        "2000",
        "Alignment",
    ),
    ConfigEntry(
        "GMLST_MINIMAP2_FASTA_PRESET",
        "minimap2 preset for FASTA index/alignment",
        "asm5",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_CANDIDATE_MAX_ALLELES",
        "Max alleles per locus in candidate FASTA (0 = all)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_MINIMAP2_FASTA_EMIT_CIGAR",
        "minimap2 FASTA emit CIGAR (1/0)",
        "1",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_MINIMAP2_FASTA_SPEED_PROFILE",
        "minimap2 FASTA speed profile (default/fast/ultrafast)",
        "default",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_PREFILTER_MAX_LOCI",
        "Max loci for cgMLST prefilter (0 = disabled)",
        "3000",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_MINIMAP2_HASH_PREFILTER",
        "Use minimap2 hash prefilter (1/0)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI",
        "Max loci for hash refinement (0 = off)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_MINIMAP2_HASH_LOCI_TOP_N",
        "Top-N loci for hash prefilter (0 = all)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_MINIMAP2_BSR_CONFIRM_MAX_LOCI",
        "Max loci for BSR confirmation (0 = off)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI",
        "Max loci for ultrafast 2nd pass (adaptive/auto/N)",
        "adaptive",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_MINIMAP2_REPRESENTATIVE_MAIN_ALIGNMENT",
        "Use representative alignment (1/0)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_KMA_FASTQ_MEM_MODE", "KMA FASTQ mem mode (1/0)", "1", "cgMLST"
    ),
    ConfigEntry(
        "GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI",
        "Max loci for KMA FASTQ confirm",
        "64",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_EXACT_HASH_PREFILTER",
        "Use exact hash prefilter (1/0)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_STROBEALIGN_READ_LENGTH",
        "Strobealign target index read length (0 = auto-detect)",
        "0",
        "Alignment",
    ),
    ConfigEntry(
        "GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND",
        "Evidence fallback backend (none/blastn/kma/minibwa/nucmer/strobealign)",
        "none",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI",
        "Max loci for evidence fallback (0 = unlimited)",
        "300",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_CDS_PREDICTION_MODE",
        "CDS prediction mode (single/meta)",
        "single",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_CGMLST_CDS_TRAINING_FILE", "CDS training file path", "", "cgMLST"
    ),
    ConfigEntry("GMLST_CGMLST_CDS_CLOSED_ENDS", "CDS closed ends (1/0)", "0", "cgMLST"),
    ConfigEntry(
        "GMLST_CGMLST_CDS_COORDINATES_OUT", "Output CDS coordinates file", "", "cgMLST"
    ),
    ConfigEntry(
        "GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS",
        "Auto thread count for FASTQ KMA (<=1 disables)",
        "8",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_KMA_ALLOW_LARGE_INDEX",
        "Bypass host RAM pre-flight guard before kma index (1/0)",
        "0",
        "cgMLST",
    ),
    ConfigEntry(
        "GMLST_KMA_FASTA_WINDOW",
        "KMA assembly shred window in bp (default 50000; halves on retry)",
        "",
        "cgMLST",
    ),
]

REGISTRY_BY_NAME: dict[str, ConfigEntry] = {e.name: e for e in CONFIG_REGISTRY}


def registry_default(name: str) -> str:
    """Return the canonical default string registered for *name*."""
    return REGISTRY_BY_NAME[name].default


ENV_FILE_CANDIDATES = [
    Path.home() / ".config" / "gmlst" / "env.sh",
    Path.home() / ".gmlst" / "env.sh",
]


def find_env_file() -> Path | None:
    for p in ENV_FILE_CANDIDATES:
        try:
            if p.is_file():
                return p
        except OSError:
            continue
    return None


def _parse_export_line(line: str) -> tuple[str, str] | None:
    """Parse one ``export NAME=VALUE`` line using POSIX shell word rules."""
    stripped = line.lstrip()
    if not stripped.startswith("export"):
        return None
    rest = stripped[len("export") :]
    if not rest or not rest[0].isspace():
        return None
    assignment = rest.lstrip()
    if "=" not in assignment:
        return None
    name, raw = assignment.split("=", 1)
    if (
        not name
        or not (name[0].isalpha() or name[0] == "_")
        or not all(ch.isalnum() or ch == "_" for ch in name)
    ):
        return None

    raw_value = raw.rstrip("\r\n")
    if not raw_value or raw_value[0].isspace():
        return name, ""

    lexer = shlex.shlex(raw_value, posix=True)
    lexer.whitespace_split = True
    lexer.commenters = ""
    try:
        token = lexer.get_token()
    except ValueError:
        # Malformed quoting in a user-edited file; skip this line.
        return None
    if token is None:
        return name, ""
    return name, token


def read_env_file_exports(env_file: Path | None = None) -> dict[str, str]:
    """Parse all ``export NAME=VALUE`` lines from *env_file* once.

    Returns an empty dict (logging a warning) when the file is absent,
    unreadable, or not valid UTF-8 so CLI startup never crashes. Later
    exports for the same variable win, matching shell semantics.
    """
    target = env_file if env_file is not None else find_env_file()
    if target is None:
        return {}
    try:
        text = target.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        logger.warning("Ignoring unreadable config file %s: %s", target, exc)
        return {}

    exports: dict[str, str] = {}
    for line in text.splitlines():
        parsed = _parse_export_line(line)
        if parsed is not None:
            key, value = parsed
            exports[key] = value
    return exports


def env_file_export_value(name: str) -> str | None:
    """Return the value exported for *name* in the env.sh config file, if any.

    The config file is sourced by the shell before the CLI runs, so its
    values are indistinguishable from other environment variables at
    runtime; matching the live value against the file's export line is the
    closest available provenance heuristic. Later exports win, matching
    shell semantics.
    """
    return read_env_file_exports().get(name)


def load_env_file_into_environ() -> dict[str, str]:
    """Apply env.sh values into ``os.environ`` for keys not already set.

    ``gmlst config set`` writes env.sh expecting the shell to source it;
    when the current shell hasn't (new machine, subshell, CI), the CLI
    applies the file itself as a fallback layer so ``config show``/``get``
    and authenticated provider downloads see the configured values.
    Explicit environment variables always win. Returns the injected
    mapping.
    """
    exports = read_env_file_exports()
    if not exports:
        return {}
    injected: dict[str, str] = {}
    for entry in CONFIG_REGISTRY:
        if os.environ.get(entry.name):
            continue
        value = exports.get(entry.name)
        if value:
            os.environ[entry.name] = value
            injected[entry.name] = value
    return injected
