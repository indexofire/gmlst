"""Environment-driven configuration for the core typing pipeline.

Re-exports the env-var readers from :mod:`gmlst.core_config` under
underscore-prefixed names so pipeline modules share one config surface:
prefilter toggles and budgets, minimap2/KMA tuning, CDS prediction
settings, and evidence-fallback limits.
"""

from __future__ import annotations

from gmlst.core_config import (
    candidate_max_alleles_per_locus as _candidate_max_alleles_per_locus,
)
from gmlst.core_config import cgmlst_cds_closed_ends as _cgmlst_cds_closed_ends
from gmlst.core_config import cgmlst_cds_coordinates_out as _cgmlst_cds_coordinates_out
from gmlst.core_config import cgmlst_cds_prediction_mode as _cgmlst_cds_prediction_mode
from gmlst.core_config import (
    cgmlst_evidence_fallback_backend as _cgmlst_evidence_fallback_backend,
)
from gmlst.core_config import (
    cgmlst_evidence_fallback_max_loci as _cgmlst_evidence_fallback_max_loci,
)
from gmlst.core_config import cgmlst_prefilter_max_loci as _cgmlst_prefilter_max_loci
from gmlst.core_config import (
    cluster_index_min_alleles as _cluster_index_min_alleles,
)
from gmlst.core_config import cluster_index_mode as _cluster_index_mode
from gmlst.core_config import (
    configured_cgmlst_cds_training_file as _configured_cgmlst_cds_training_file,
)
from gmlst.core_config import (
    exact_hash_prefilter_enabled as _exact_hash_prefilter_enabled,
)
from gmlst.core_config import (
    exact_hash_prefilter_flag as _exact_hash_prefilter_flag,
)
from gmlst.core_config import (
    kma_fastq_mem_confirm_max_loci as _kma_fastq_mem_confirm_max_loci,
)
from gmlst.core_config import kma_fastq_mem_mode_enabled as _kma_fastq_mem_mode_enabled
from gmlst.core_config import (
    minimap2_bsr_confirm_max_loci as _minimap2_bsr_confirm_max_loci,
)
from gmlst.core_config import (
    minimap2_fasta_emit_cigar_enabled as _minimap2_fasta_emit_cigar_enabled,
)
from gmlst.core_config import (
    minimap2_fasta_speed_profile as _minimap2_fasta_speed_profile,
)
from gmlst.core_config import minimap2_hash_locus_top_n as _minimap2_hash_locus_top_n
from gmlst.core_config import (
    minimap2_hash_prefilter_enabled as _minimap2_hash_prefilter_enabled,
)
from gmlst.core_config import (
    minimap2_hash_prefilter_flag as _minimap2_hash_prefilter_flag,
)
from gmlst.core_config import (
    minimap2_hash_refine_max_loci as _minimap2_hash_refine_max_loci,
)
from gmlst.core_config import (
    minimap2_representative_main_alignment as _minimap2_representative_main_alignment,
)
from gmlst.core_config import (
    minimap2_ultrafast_second_pass_max_loci as _minimap2_ultrafast_second_pass_max_loci,
)
from gmlst.core_config import (
    strobealign_read_length as _strobealign_read_length,
)

__all__ = [
    "_cgmlst_cds_closed_ends",
    "_cgmlst_cds_coordinates_out",
    "_cgmlst_cds_prediction_mode",
    "_cgmlst_evidence_fallback_backend",
    "_cgmlst_evidence_fallback_max_loci",
    "_cgmlst_prefilter_max_loci",
    "_cluster_index_min_alleles",
    "_cluster_index_mode",
    "_configured_cgmlst_cds_training_file",
    "_exact_hash_prefilter_enabled",
    "_exact_hash_prefilter_flag",
    "_kma_fastq_mem_confirm_max_loci",
    "_kma_fastq_mem_mode_enabled",
    "_minimap2_bsr_confirm_max_loci",
    "_minimap2_fasta_emit_cigar_enabled",
    "_minimap2_fasta_speed_profile",
    "_minimap2_hash_locus_top_n",
    "_strobealign_read_length",
    "_minimap2_hash_prefilter_enabled",
    "_minimap2_hash_prefilter_flag",
    "_minimap2_hash_refine_max_loci",
    "_minimap2_representative_main_alignment",
    "_minimap2_ultrafast_second_pass_max_loci",
    "_candidate_max_alleles_per_locus",
]
