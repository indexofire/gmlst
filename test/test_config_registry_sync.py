"""The config registry must list exactly the GMLST_* variables the code reads."""

from __future__ import annotations

import re
from pathlib import Path

import gmlst
from gmlst.config_registry import CONFIG_REGISTRY

_PKG = Path(gmlst.__file__).resolve().parent
_VAR = re.compile(r"""["'](GMLST_[A-Z0-9_]+|ENTEROBASE_TOKEN)["']""")
_EXCLUDED_FILES = {"config_registry.py"}
# Read dynamically: bigsdb.py builds f"GMLST_{provider}_API_KEY".
_DYNAMIC_READS = {"GMLST_PUBMLST_API_KEY", "GMLST_PASTEUR_API_KEY"}
# Matches the pattern but is a Flask app.config key, not an env variable.
_NOT_ENV = {"GMLST_VISUAL_TITLE", "GMLST_VISUAL_ENFORCE_HOST_ALLOWLIST"}


def _vars_read_by_code() -> set[str]:
    found: set[str] = set()
    for path in _PKG.rglob("*.py"):
        if path.name in _EXCLUDED_FILES:
            continue
        found.update(_VAR.findall(path.read_text(encoding="utf-8")))
    return (found - _NOT_ENV) | _DYNAMIC_READS


def test_every_code_variable_is_registered() -> None:
    registered = {e.name for e in CONFIG_REGISTRY}
    missing = _vars_read_by_code() - registered
    assert not missing, f"read by code but not in CONFIG_REGISTRY: {sorted(missing)}"


def test_every_registered_variable_is_read() -> None:
    registered = {e.name for e in CONFIG_REGISTRY}
    dead = registered - _vars_read_by_code()
    assert not dead, f"in CONFIG_REGISTRY but never read: {sorted(dead)}"


def test_registry_names_are_unique() -> None:
    names = [e.name for e in CONFIG_REGISTRY]
    assert len(names) == len(set(names))


def test_core_config_defaults_match_registry(monkeypatch) -> None:
    from gmlst import core_config
    from gmlst.config_registry import REGISTRY_BY_NAME

    for entry in CONFIG_REGISTRY:
        monkeypatch.delenv(entry.name, raising=False)

    assert core_config.cgmlst_prefilter_max_loci() == int(
        REGISTRY_BY_NAME["GMLST_CGMLST_PREFILTER_MAX_LOCI"].default
    )
    assert core_config.minimap2_fasta_emit_cigar_enabled() is (
        REGISTRY_BY_NAME["GMLST_MINIMAP2_FASTA_EMIT_CIGAR"].default == "1"
    )
    assert (
        core_config.minimap2_fasta_speed_profile()
        == REGISTRY_BY_NAME["GMLST_MINIMAP2_FASTA_SPEED_PROFILE"].default
    )
    assert core_config.kma_fastq_mem_mode_enabled() is (
        REGISTRY_BY_NAME["GMLST_CGMLST_KMA_FASTQ_MEM_MODE"].default == "1"
    )
    assert core_config.kma_fastq_mem_confirm_max_loci() == int(
        REGISTRY_BY_NAME["GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI"].default
    )
    assert (
        core_config.cgmlst_evidence_fallback_backend()
        == REGISTRY_BY_NAME["GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND"].default
    )
    assert core_config.cgmlst_evidence_fallback_max_loci() == int(
        REGISTRY_BY_NAME["GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI"].default
    )
    assert (
        core_config.cgmlst_cds_prediction_mode()
        == REGISTRY_BY_NAME["GMLST_CGMLST_CDS_PREDICTION_MODE"].default
    )
    assert core_config.minimap2_ultrafast_second_pass_max_loci() is None
    assert (
        REGISTRY_BY_NAME["GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI"].default
        == "adaptive"
    )
    assert core_config.cluster_index_mode() == "auto"
    assert core_config.cluster_index_min_alleles() == int(
        REGISTRY_BY_NAME["GMLST_CLUSTER_INDEX_MIN_ALLELES"].default
    )
