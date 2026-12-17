"""Focused unit tests for schemefree typing_engine helper modules."""

from __future__ import annotations

import pickle
from pathlib import Path

import gmlst.schemefree.typing_engine as te_mod
from gmlst.readers.sample import SampleInput
from gmlst.schemefree._prediction_pool import (
    SampleProcessingError,
    parse_sample_inputs,
)
from gmlst.schemefree._scheme_anchor import (
    SCHEME_ANCHOR_SAMPLE_ID,
    locus_sort_key,
    remap_anchor_clusters,
)
from gmlst.schemefree._scheme_state import run_status


def test_typing_engine_reexports_backward_compatible_symbols() -> None:
    assert te_mod.SCHEME_ANCHOR_SAMPLE_ID == SCHEME_ANCHOR_SAMPLE_ID
    assert te_mod.SampleProcessingError is SampleProcessingError
    assert callable(te_mod.train_pyrodigal_bytes)
    assert hasattr(te_mod, "SchemeFreeTyper")
    assert hasattr(te_mod, "SampleProfile")


def test_sample_processing_error_roundtrips_through_pickle() -> None:
    err = SampleProcessingError("s1", "prediction", "prodigal crashed")
    restored = pickle.loads(pickle.dumps(err))
    assert isinstance(restored, SampleProcessingError)
    assert restored.sample_id == "s1"
    assert restored.stage == "prediction"
    assert str(restored) == "prodigal crashed"


def test_remap_anchor_clusters_picks_lowest_anchor_and_canonical_novels() -> None:
    anchor_loci = {
        f"{SCHEME_ANCHOR_SAMPLE_ID}|locus_10": "locus_10",
        f"{SCHEME_ANCHOR_SAMPLE_ID}|locus_2": "locus_2",
    }
    assignments = {
        f"{SCHEME_ANCHOR_SAMPLE_ID}|locus_10": "c_anchored",
        f"{SCHEME_ANCHOR_SAMPLE_ID}|locus_2": "c_anchored",
        "s1|g_a": "c_anchored",
        "s1|g_z": "c_novel_b",
        "s1|g_b": "c_novel_a",
    }
    remapped = remap_anchor_clusters(
        assignments,
        anchor_loci,
        scheme_max_locus_number=10,
    )
    assert remapped == {
        "s1|g_a": "locus_2",
        "s1|g_b": "locus_11",
        "s1|g_z": "locus_12",
    }


def test_locus_sort_key_orders_numerically() -> None:
    loci = ["locus_10", "locus_2", "locus_1"]
    assert sorted(loci, key=locus_sort_key) == ["locus_1", "locus_2", "locus_10"]


def test_run_status_variants() -> None:
    assert run_status(3, 0) == "success"
    assert run_status(0, 2) == "failed"
    assert run_status(2, 1) == "partial_failed"


def test_parse_sample_inputs_records_invalid_extension_errors(tmp_path: Path) -> None:
    valid = tmp_path / "ok.fna"
    valid.write_text(">c1\nATCG\n")
    unsupported = tmp_path / "bad.txt"
    unsupported.write_text("not a sequence file\n")
    existing_input = SampleInput.from_path(valid)

    parsed, errors = parse_sample_inputs([existing_input, unsupported])
    assert parsed == [existing_input]
    assert len(errors) == 1
    assert errors[0]["sample_id"] == "bad.txt"
    assert errors[0]["stage"] == "input"
