from __future__ import annotations

from pathlib import Path

from gmlst.aligners.base import AlleleMatch
from gmlst.calling.allele import LocusCall
from gmlst.calling.chew_policy import classify_chew_style_calls


def _write_locus(path: Path, locus: str) -> Path:
    file_path = path / f"{locus}.tfa"
    file_path.write_text(f">{locus}_1\nATGAAATAG\n")
    return file_path


def test_chew_policy_keeps_exact_numeric(tmp_path: Path) -> None:
    locus = "VPX001"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        )
    }

    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={locus: allele_file},
    )

    assert classes[locus] == "1"


def test_chew_policy_marks_multihit_nonexact_as_niph(tmp_path: Path) -> None:
    locus = "VPX002"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="2",
            call_type="closest",
            confidence=0.8,
            multiple_hits=True,
            allele_ids=["2", "3"],
            best_match=AlleleMatch(
                locus=locus,
                allele_id="2",
                identity=99.0,
                coverage=0.98,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        )
    }

    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={locus: allele_file},
    )

    assert classes[locus] == "NIPH"


def test_chew_policy_marks_boundary_extension_as_plot3(tmp_path: Path) -> None:
    locus = "VPX003"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="4",
            call_type="closest",
            confidence=0.7,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="4",
                identity=98.0,
                coverage=0.95,
                strand="+",
                allele_length=120,
                allele_start=0,
                allele_end=90,
                query_contig_length=130,
                query_start=5,
                query_end=110,
            ),
        )
    }

    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={locus: allele_file},
    )

    assert classes[locus] == "PLOT3"


def test_chew_policy_exact_call_needs_no_cds_support(tmp_path: Path) -> None:
    """An exact call is the allele by definition: no predicted CDS may veto it."""
    locus = "VPX004"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        )
    }

    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
    )

    assert classes[locus] == "1"


def test_chew_policy_exact_call_survives_extended_cds(
    tmp_path: Path,
) -> None:
    locus = "VPX005"
    allele_seq = "ATG" + "AAA" * 8 + "TAG"  # 30 bp (mode_len=30, +20% -> 36 bp)
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n{allele_seq}\n")
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                allele_length=len(allele_seq),
                allele_start=0,
                allele_end=len(allele_seq),
            ),
        )
    }

    # The predictor chose a start one codon upstream; the exact allele copy still wins.
    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_sequences=[f"GTG{allele_seq}"],
    )

    assert classes[locus] == "1"


def test_chew_policy_can_disable_cds_gate(tmp_path: Path) -> None:
    locus = "VPX006"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        )
    }

    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        enforce_cds_gate=False,
    )

    assert classes[locus] == "1"


def test_chew_metadata_cache_reuses_unchanged_allele_files(
    tmp_path: Path, monkeypatch
) -> None:
    from gmlst.calling import chew_policy

    locus = "VPX_CACHE"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        )
    }
    chew_policy._CHEW_METADATA_CACHE.clear()
    classify_chew_style_calls(locus_calls=calls, allele_files={locus: allele_file})

    def boom(*args, **kwargs):
        raise AssertionError("allele FASTA should be cached")

    monkeypatch.setattr(chew_policy, "iter_fasta_records", boom)
    assert classify_chew_style_calls(
        locus_calls=calls, allele_files={locus: allele_file}
    ) == {locus: "1"}


def test_chew_metadata_cache_invalidates_on_file_change(tmp_path: Path) -> None:
    from gmlst.calling import chew_policy

    locus = "VPX_CACHE2"
    allele_file = _write_locus(tmp_path, locus)
    calls = {
        locus: LocusCall(
            locus=locus,
            allele_id="1",
            call_type="closest",
            confidence=0.8,
            best_match=AlleleMatch(
                locus=locus,
                allele_id="1",
                identity=99.0,
                coverage=0.9,
                allele_length=20,
                allele_start=0,
                allele_end=9,
            ),
        )
    }
    chew_policy._CHEW_METADATA_CACHE.clear()
    first = classify_chew_style_calls(
        locus_calls=calls, allele_files={locus: allele_file}
    )
    allele_file.write_text(f">{locus}_1\nATGAAATAGATGAAATAGATGAAATAG\n")
    second = classify_chew_style_calls(
        locus_calls=calls, allele_files={locus: allele_file}
    )
    assert first != second


def _boundary_call(
    *,
    strand: str,
    allele_len: int,
    allele_start: int,
    allele_end: int,
    contig_len: int,
    query_start: int,
    query_end: int,
) -> LocusCall:
    return LocusCall(
        locus="BOUND",
        allele_id="1",
        call_type="closest",
        confidence=0.8,
        best_match=AlleleMatch(
            locus="BOUND",
            allele_id="1",
            identity=99.0,
            coverage=0.95,
            strand=strand,
            allele_length=allele_len,
            allele_start=allele_start,
            allele_end=allele_end,
            query_contig_length=contig_len,
            query_start=query_start,
            query_end=query_end,
        ),
    )


def test_chew_boundary_codes_table(tmp_path: Path) -> None:
    locus = "BOUND"
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n" + "A" * 120 + "\n")
    cases = [
        (
            "PLOT5",
            _boundary_call(
                strand="+",
                allele_len=120,
                allele_start=10,
                allele_end=110,
                contig_len=130,
                query_start=0,
                query_end=120,
            ),
        ),
        (
            "PLOT3",
            _boundary_call(
                strand="+",
                allele_len=120,
                allele_start=10,
                allele_end=110,
                contig_len=130,
                query_start=10,
                query_end=130,
            ),
        ),
        (
            "PLOT5",
            _boundary_call(
                strand="-",
                allele_len=120,
                allele_start=10,
                allele_end=110,
                contig_len=130,
                query_start=10,
                query_end=121,
            ),
        ),
        (
            "PLOT3",
            _boundary_call(
                strand="-",
                allele_len=120,
                allele_start=10,
                allele_end=110,
                contig_len=130,
                query_start=0,
                query_end=120,
            ),
        ),
        (
            "LOTSC",
            _boundary_call(
                strand="+",
                allele_len=120,
                allele_start=10,
                allele_end=110,
                contig_len=100,
                query_start=0,
                query_end=100,
            ),
        ),
    ]
    for expected, call in cases:
        classes = classify_chew_style_calls(
            locus_calls={locus: call},
            allele_files={locus: allele_file},
        )
        assert classes[locus] == expected


def test_chew_size_outliers(tmp_path: Path) -> None:
    locus = "SIZE"
    allele_file = _write_locus(tmp_path, locus)
    small = _boundary_call(
        strand="+",
        allele_len=2,
        allele_start=0,
        allele_end=2,
        contig_len=2,
        query_start=0,
        query_end=2,
    )
    large = _boundary_call(
        strand="+",
        allele_len=40,
        allele_start=0,
        allele_end=40,
        contig_len=40,
        query_start=0,
        query_end=40,
    )
    for expected, call in (("ASM", small), ("ALM", large)):
        classes = classify_chew_style_calls(
            locus_calls={locus: call},
            allele_files={locus: allele_file},
        )
        assert classes[locus] == expected


def test_chew_cds_index_recovers_closest_inf_and_flags_truncated_cds_as_asm(
    tmp_path: Path,
) -> None:
    from types import SimpleNamespace

    locus = "LOC_CDS"
    allele_file = tmp_path / f"{locus}.tfa"
    ref_seq = "ATG" + "GCT" * 38 + "TAA"  # 120 bp
    allele_file.write_text(f">{locus}_1\n{ref_seq}\n>{locus}_12\n{ref_seq}\n")

    novel_seq_a = "ATG" + "GCC" + "GCT" * 37 + "TAA"  # 120 bp, 1 SNP
    novel_seq_b = "ATG" + "GCA" + "GCT" * 37 + "TAA"  # 120 bp, different SNP
    trunc_seq = "ATG" + "GCT" * 20 + "TAA"  # 66 bp (< 80% of 120 bp -> ASM)

    call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="closest",
        confidence=0.95,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=99.1,
            coverage=1.0,
            strand="+",
            query_contig="ctg1",
            query_contig_length=1000,
            query_start=100,
            query_end=220,
            allele_length=120,
            allele_start=0,
            allele_end=120,
        ),
    )

    genes_a = [
        SimpleNamespace(
            contig_id="ctg1", start=101, end=220, strand="+", sequence=novel_seq_a
        )
    ]
    genes_b = [
        SimpleNamespace(
            contig_id="ctg1", start=101, end=220, strand="+", sequence=novel_seq_b
        )
    ]
    genes_trunc = [
        SimpleNamespace(
            contig_id="ctg1", start=101, end=166, strand="+", sequence=trunc_seq
        )
    ]

    hashes_a: dict[str, str] = {}
    classes_a = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_genes=genes_a,
        inferred_hashes_out=hashes_a,
    )
    assert classes_a[locus] == "INF-1"
    assert locus in hashes_a

    hashes_b: dict[str, str] = {}
    classes_b = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_genes=genes_b,
        inferred_hashes_out=hashes_b,
    )
    assert classes_b[locus] == "INF-1"
    assert hashes_b[locus] != hashes_a[locus]

    # Truncated predicted CDS (< 80% of mode_len) is flagged as ASM, not INF.
    hashes_t: dict[str, str] = {}
    classes_t = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_genes=genes_trunc,
        inferred_hashes_out=hashes_t,
    )
    assert classes_t[locus] == "ASM"
    assert locus not in hashes_t

    # Missing predicted CDS at the locus coordinate is demoted to LNF.
    classes_none = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        cds_dna_hashes=set(),
        cds_genes=[],
    )
    assert classes_none[locus] == "LNF"


def test_chew_inferred_assigner_matches_chewbbaca_numbering(tmp_path: Path) -> None:
    from gmlst.calling.chew_inferred import ChewInferredAssigner, hash_inferred_sequence
    from gmlst.calling.chew_metadata import load_chew_max_allele_ids
    from gmlst.calling.st_lookup import STResult

    locus = "LOC_INF"
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(
        f">{locus}_1\nATGAAATAG\n>{locus}_12\nATGAAGTAG\n>{locus}_custom\nATGACATAG\n"
    )
    max_ids = load_chew_max_allele_ids({locus: allele_file})
    assert max_ids == {locus: 12}

    assigner = ChewInferredAssigner(max_ids)
    h1 = hash_inferred_sequence("ATGACCTAG")
    h2 = hash_inferred_sequence("ATGACGTAG")

    r1 = STResult(
        sample_id="s1",
        scheme="demo",
        st=None,
        call_policy="chewbbaca",
        chew_style_calls={locus: "INF-1", "OTHER": "5"},
        chew_inferred_hashes={locus: h1},
    )
    r2 = STResult(
        sample_id="s2",
        scheme="demo",
        st=None,
        call_policy="chewbbaca",
        chew_style_calls={locus: "INF-1", "OTHER": "LNF"},
        chew_inferred_hashes={locus: h1},
    )
    r3 = STResult(
        sample_id="s3",
        scheme="demo",
        st=None,
        call_policy="chewbbaca",
        chew_style_calls={locus: "INF-1", "OTHER": "5"},
        chew_inferred_hashes={locus: h2},
    )

    assigner.assign_result(r1)
    assigner.assign_result(r2)
    assigner.assign_result(r3)

    # First occurrence of h1 -> INF-13; repeat of h1 -> bare 13; distinct h2 -> INF-14
    assert r1.chew_style_calls[locus] == "INF-13"
    assert r2.chew_style_calls[locus] == "13"
    assert r3.chew_style_calls[locus] == "INF-14"
    # Non-inferred calls remain untouched
    assert r1.chew_style_calls["OTHER"] == "5"
    assert r2.chew_style_calls["OTHER"] == "LNF"


def test_chew_inferred_assigner_no_cds_gate_extracts_contig_slice(
    tmp_path: Path,
) -> None:
    from gmlst.calling.chew_inferred import ChewInferredAssigner
    from gmlst.calling.st_lookup import STResult

    locus = "LOC_NOCDS"
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n" + "ATG" + "GCT" * 10 + "TAA\n")

    fa1 = tmp_path / "s1.fna"
    fa2 = tmp_path / "s2.fna"
    fa3 = tmp_path / "s3.fna"
    seq_a = "ATG" + "GCC" + "GCT" * 9 + "TAA"
    seq_b = "ATG" + "GCA" + "GCT" * 9 + "TAA"
    fa1.write_text(f">c1\nAAAAA{seq_a}TTTTT\n")
    fa2.write_text(f">c1\nAAAAA{seq_a}TTTTT\n")
    fa3.write_text(f">c1\nAAAAA{seq_b}TTTTT\n")

    call = LocusCall(
        locus=locus,
        allele_id="1",
        call_type="closest",
        confidence=0.95,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=97.0,
            coverage=1.0,
            strand="+",
            query_contig="c1",
            query_contig_length=46,
            query_start=5,
            query_end=41,
            allele_length=36,
            allele_start=0,
            allele_end=36,
        ),
    )

    assigner = ChewInferredAssigner({locus: 1})
    assigned: list[str] = []
    for idx, sample_fa in enumerate((fa1, fa2, fa3), start=1):
        hashes: dict[str, str] = {}
        classes = classify_chew_style_calls(
            locus_calls={locus: call},
            allele_files={locus: allele_file},
            sample_path=sample_fa,
            enforce_cds_gate=False,
            inferred_hashes_out=hashes,
        )
        res = STResult(
            sample_id=f"s{idx}",
            scheme="demo",
            st=None,
            call_policy="chewbbaca",
            chew_style_calls=classes,
            chew_inferred_hashes=hashes,
        )
        assigner.assign_result(res)
        assigned.append(res.chew_style_calls[locus])

    assert assigned == ["INF-2", "2", "INF-3"]


def test_chew_cds_gate_fast_paths_skip_disk_allele_rescan(
    tmp_path: Path, monkeypatch
) -> None:
    from types import SimpleNamespace

    from gmlst.calling import chew_metadata

    loc_span = "LOC_SPAN"
    loc_ver = "LOC_VER"
    f1 = _write_locus(tmp_path, loc_span)
    f2 = _write_locus(tmp_path, loc_ver)
    # Prime length stats cache first so only LazyAlleleHashMap would scan disk.
    chew_metadata.load_chew_metadata({loc_span: f1, loc_ver: f2})

    def fail_lookup(*_args, **_kwargs):
        raise AssertionError("disk allele lookup should be bypassed by CDS fast path")

    monkeypatch.setattr(chew_metadata, "lookup_allele_sequence", fail_lookup)

    calls = {
        loc_span: LocusCall(
            locus=loc_span,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=loc_span,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                strand="+",
                query_contig="ctg1",
                query_start=10,
                query_end=19,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        ),
        loc_ver: LocusCall(
            locus=loc_ver,
            allele_id="1",
            call_type="exact",
            confidence=1.0,
            best_match=AlleleMatch(
                locus=loc_ver,
                allele_id="1",
                identity=100.0,
                coverage=1.0,
                allele_length=9,
                allele_start=0,
                allele_end=9,
            ),
        ),
    }
    genes = [
        SimpleNamespace(
            contig_id="ctg1", start=11, end=19, strand="+", sequence="ATGAAATAG"
        )
    ]

    classes = classify_chew_style_calls(
        locus_calls=calls,
        allele_files={loc_span: f1, loc_ver: f2},
        cds_dna_hashes=set(),
        cds_genes=genes,
        verified_cds_loci={loc_ver},
    )
    assert classes == {loc_span: "1", loc_ver: "1"}


def _alt_start_gene(contig: str, start1: int, end1: int, seq: str) -> object:
    from types import SimpleNamespace

    return SimpleNamespace(
        contig_id=contig,
        start=start1,
        end=end1,
        strand="+",
        sequence=seq,
        partial_begin=False,
        partial_end=False,
    )


def _exact_call(locus: str, allele_seq: str, q_start: int, q_end: int) -> LocusCall:
    return LocusCall(
        locus=locus,
        allele_id="1",
        call_type="exact",
        confidence=1.0,
        best_match=AlleleMatch(
            locus=locus,
            allele_id="1",
            identity=100.0,
            coverage=1.0,
            allele_length=len(allele_seq),
            allele_start=0,
            allele_end=len(allele_seq),
            query_contig="ctg",
            query_contig_length=100,
            query_start=q_start,
            query_end=q_end,
            strand="+",
        ),
    )


def test_chew_policy_cds_gate_accepts_exact_allele_with_alternative_start(
    tmp_path: Path,
) -> None:
    """An exact allele whose only difference to the predicted CDS is the start
    codon (same stop codon, same frame) is an intact ORF and must stay a known
    allele instead of being demoted to INF."""
    locus = "VPX010"
    allele_seq = "ATG" + "AAA" * 8 + "TAG"  # 30 bp, on the contig at [20, 50)
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n{allele_seq}\n")
    shorter = allele_seq[9:]  # predictor chose a start 3 codons downstream
    gene = _alt_start_gene("ctg", 30, 50, shorter)  # 1-based -> [29, 50)
    from gmlst.calling.chew_inferred import CdsIntervalIndex, hash_inferred_sequence

    index = CdsIntervalIndex([gene])
    call = _exact_call(locus, allele_seq, 20, 50)
    assert not index.has_exact_span(call)
    assert index.shares_stop_codon(call)

    classes = classify_chew_style_calls(
        locus_calls={locus: call},
        allele_files={locus: allele_file},
        cds_dna_hashes={hash_inferred_sequence(shorter)},  # allele itself is not a CDS
        cds_genes=[gene],
    )
    assert classes[locus] == "1"


def test_chew_policy_cds_gate_still_rejects_unrelated_cds(tmp_path: Path) -> None:
    locus = "VPX011"
    allele_seq = "ATG" + "AAA" * 8 + "TAG"
    allele_file = tmp_path / f"{locus}.tfa"
    allele_file.write_text(f">{locus}_1\n{allele_seq}\n")
    from gmlst.calling.chew_inferred import CdsIntervalIndex

    # same stop codon but off by one base -> not in frame
    off_frame = _alt_start_gene("ctg", 30, 49, allele_seq[9:28])
    index = CdsIntervalIndex([off_frame])
    call = _exact_call(locus, allele_seq, 20, 50)
    assert not index.shares_stop_codon(call)

    # different stop codon -> not the same gene
    other_stop = _alt_start_gene("ctg", 21, 48, allele_seq[:27])
    assert not CdsIntervalIndex([other_stop]).shares_stop_codon(call)
    assert not CdsIntervalIndex([]).shares_stop_codon(call)


def test_extract_inferred_sequence_prefers_consistent_cds() -> None:
    """The predicted CDS is only used when it contains (or is contained in) the
    aligned genome sequence; an overlapping neighbour gene must not define the
    inferred allele."""
    from gmlst.calling.chew_inferred import extract_inferred_sequence

    genome_seq = "ATGAAACGTTAG"
    call = LocusCall(
        locus="L",
        allele_id="1",
        call_type="novel",
        confidence=0.9,
        best_match=AlleleMatch(locus="L", allele_id="1", identity=97.0, coverage=1.0),
        novel_sequence=genome_seq,
    )
    extended = "GTG" + genome_seq
    assert extract_inferred_sequence(call, matched_cds_seq=extended) == extended
    assert extract_inferred_sequence(call, matched_cds_seq="ATGTTTTTTTAG") == genome_seq
    assert extract_inferred_sequence(call, matched_cds_seq=None) == genome_seq
