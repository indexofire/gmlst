"""Read-only allele sequence lookup and pairwise nucleotide comparison.

Resolves allele FASTA sequences from user-supplied FASTA text or locally
cached gmlst schemes (strictly read-only), aligns allele pairs, and annotates
SNPs, indels, and in-frame bacterial codon/amino-acid changes.
"""

from __future__ import annotations

import difflib
import json
import math
import os
from pathlib import Path
from typing import Any

from gmlst.database.cache import _default_data_root, _validate_scheme_identifier
from gmlst.fasta_io import iter_fasta_records

_TRANSITIONS = frozenset({("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
_MAX_MUTATIONS = 120
_MAX_NW_BLOCK = 400

# NCBI Genetic Code 11 (Bacterial, Archaeal and Plant Plastid) — internal codons.
_CODON_TABLE: dict[str, str] = {
    "TTT": "Phe",
    "TTC": "Phe",
    "TTA": "Leu",
    "TTG": "Leu",
    "CTT": "Leu",
    "CTC": "Leu",
    "CTA": "Leu",
    "CTG": "Leu",
    "ATT": "Ile",
    "ATC": "Ile",
    "ATA": "Ile",
    "ATG": "Met",
    "GTT": "Val",
    "GTC": "Val",
    "GTA": "Val",
    "GTG": "Val",
    "TCT": "Ser",
    "TCC": "Ser",
    "TCA": "Ser",
    "TCG": "Ser",
    "CCT": "Pro",
    "CCC": "Pro",
    "CCA": "Pro",
    "CCG": "Pro",
    "ACT": "Thr",
    "ACC": "Thr",
    "ACA": "Thr",
    "ACG": "Thr",
    "GCT": "Ala",
    "GCC": "Ala",
    "GCA": "Ala",
    "GCG": "Ala",
    "TAT": "Tyr",
    "TAC": "Tyr",
    "TAA": "*",
    "TAG": "*",
    "CAT": "His",
    "CAC": "His",
    "CAA": "Gln",
    "CAG": "Gln",
    "AAT": "Asn",
    "AAC": "Asn",
    "AAA": "Lys",
    "AAG": "Lys",
    "GAT": "Asp",
    "GAC": "Asp",
    "GAA": "Glu",
    "GAG": "Glu",
    "TGT": "Cys",
    "TGC": "Cys",
    "TGA": "*",
    "TGG": "Trp",
    "CGT": "Arg",
    "CGC": "Arg",
    "CGA": "Arg",
    "CGG": "Arg",
    "AGT": "Ser",
    "AGC": "Ser",
    "AGA": "Arg",
    "AGG": "Arg",
    "GGT": "Gly",
    "GGC": "Gly",
    "GGA": "Gly",
    "GGG": "Gly",
}


def _readonly_cache_root(cache_root: Path | None = None) -> Path:
    """Resolve the gmlst cache root without touching or creating directories."""
    if cache_root is not None:
        return cache_root
    env_dir = os.environ.get("GMLST_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return _default_data_root()


def list_available_schemes(cache_root: Path | None = None) -> list[dict[str, Any]]:
    """List locally cached schemes read-only; returns [] when absent/unreadable."""
    root = _readonly_cache_root(cache_root)
    try:
        if not root.is_dir():
            return []
        provider_dirs = sorted(root.iterdir())
    except OSError:
        return []

    schemes: list[dict[str, Any]] = []
    for provider_dir in provider_dirs:
        if not provider_dir.is_dir() or provider_dir.name.startswith("_"):
            continue
        provider = provider_dir.name
        try:
            _validate_scheme_identifier(provider, "provider")
            entries = sorted(provider_dir.iterdir())
        except (ValueError, OSError):
            continue
        for scheme_dir in entries:
            if not scheme_dir.is_dir() or scheme_dir.name.startswith("."):
                continue
            scheme_name = scheme_dir.name
            try:
                _validate_scheme_identifier(scheme_name, "scheme name")
            except ValueError:
                continue
            meta_file = scheme_dir / ".meta.json"
            if not meta_file.is_file():
                continue
            try:
                meta = json.loads(meta_file.read_text())
            except (OSError, json.JSONDecodeError):
                meta = {}
            loci = meta.get("loci", []) if isinstance(meta, dict) else []
            loci_count = len(loci) if isinstance(loci, list) else 0
            schemes.append(
                {
                    "id": f"{provider}/{scheme_name}",
                    "scheme": scheme_name,
                    "provider": provider,
                    "scheme_type": (
                        str(meta.get("scheme_type", "mlst"))
                        if isinstance(meta, dict)
                        else "mlst"
                    ),
                    "loci_count": loci_count,
                }
            )
    schemes.sort(key=lambda item: (str(item["scheme"]).lower(), str(item["provider"])))
    return schemes


def _split_fasta_header(
    header: str,
    sorted_loci: list[str],
) -> tuple[str, str] | None:
    """Split a FASTA record header into ``(locus, allele_id)``."""
    token = header.strip().split()[0] if header.strip() else ""
    if not token:
        return None

    candidates = [token]
    if "|" in token:
        _, right = token.split("|", 1)
        if right:
            candidates.insert(0, right)

    for candidate in candidates:
        for locus in sorted_loci:
            if not candidate.startswith(locus):
                continue
            rest = candidate[len(locus) :]
            if rest and rest[0] in ("_", "-", "|", ":"):
                allele_id = rest[1:].strip()
                if allele_id:
                    return locus, allele_id

    for sep in ("_", "-", "|", ":"):
        if sep in token:
            locus, allele_id = token.rsplit(sep, 1)
            if locus and allele_id:
                return locus.strip(), allele_id.strip()
    return None


def parse_allele_fasta_text(
    fasta_text: str,
    known_loci: set[str] | None = None,
) -> dict[tuple[str, str], str]:
    """Parse multi-locus allele FASTA text into ``{(locus, allele_id): sequence}``.

    Matches longest known locus prefix first so underscore-containing locus
    names like ``LOC_01_1`` resolve to ``("LOC_01", "1")``.
    """
    if not fasta_text or not fasta_text.strip():
        return {}
    sorted_loci = sorted(known_loci or set(), key=len, reverse=True)
    sequences: dict[tuple[str, str], str] = {}
    current_key: tuple[str, str] | None = None
    chunks: list[str] = []

    def _flush() -> None:
        if current_key is not None and chunks:
            sequences[current_key] = "".join(chunks).upper()

    for raw_line in fasta_text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            _flush()
            current_key = _split_fasta_header(line[1:], sorted_loci)
            chunks = []
            continue
        if current_key is not None:
            chunks.append(line)
    _flush()
    return sequences


def _validate_locus_name(locus: str) -> None:
    """Reject locus names that are empty or could traverse outside a scheme dir."""
    if not locus:
        raise ValueError("Invalid locus: '' (must be non-empty)")
    if "\x00" in locus:
        raise ValueError(f"Invalid locus: {locus!r} (contains null byte)")
    if "/" in locus or "\\" in locus:
        raise ValueError(f"Invalid locus: {locus!r} (path separators are not allowed)")
    if ".." in locus:
        raise ValueError(f"Invalid locus: {locus!r} ('..' sequences are not allowed)")


def _locate_scheme_dir(
    *,
    scheme_id: str,
    tsv_scheme_hint: str,
    target_loci: set[str],
    cache_root: Path | None,
) -> tuple[Path, str] | None:
    requested = scheme_id.strip()
    if requested and requested.lower() != "auto":
        if "/" in requested:
            provider, name = requested.split("/", 1)
            _validate_scheme_identifier(provider, "provider")
            if provider.startswith("_"):
                raise ValueError(
                    f"Invalid provider: {provider!r} (must not start with '_')"
                )
            _validate_scheme_identifier(name, "scheme name")
        else:
            _validate_scheme_identifier(requested, "scheme name")

    root = _readonly_cache_root(cache_root)
    try:
        if not root.is_dir():
            return None
    except OSError:
        return None

    available = list_available_schemes(cache_root=root)
    if not available:
        return None

    if requested and requested.lower() != "auto":
        if "/" in requested:
            provider, name = requested.split("/", 1)
            candidate = root / provider / name
            if (candidate / ".meta.json").is_file():
                return candidate, f"{provider}/{name}"
            return None
        for item in available:
            if item["scheme"] == requested:
                return root / str(item["provider"]) / str(item["scheme"]), str(
                    item["id"]
                )
        return None

    hint = tsv_scheme_hint.strip()
    if hint:
        for item in available:
            if item["scheme"] == hint or item["id"] == hint:
                return root / str(item["provider"]) / str(item["scheme"]), str(
                    item["id"]
                )

    if not target_loci:
        return None

    best: tuple[int, Path, str] | None = None
    min_overlap = max(1, math.ceil(len(target_loci) * 0.5))
    for item in available:
        scheme_dir = root / str(item["provider"]) / str(item["scheme"])
        meta_file = scheme_dir / ".meta.json"
        loci_names: set[str] = set()
        try:
            meta = json.loads(meta_file.read_text())
            if isinstance(meta, dict) and isinstance(meta.get("loci"), list):
                loci_names = {str(x) for x in meta["loci"]}
        except (OSError, json.JSONDecodeError):
            pass
        if not loci_names:
            try:
                loci_names = {
                    p.stem
                    for pat in ("*.tfa", "*.fasta")
                    for p in scheme_dir.glob(pat)
                    if not p.name.startswith("_")
                }
            except OSError:
                continue
        overlap = len(target_loci & loci_names)
        if overlap >= min_overlap and (best is None or overlap > best[0]):
            best = (overlap, scheme_dir, str(item["id"]))
    if best is None:
        return None
    return best[1], best[2]


def _extract_allele_id_for_locus(header: str, locus: str) -> str:
    token = header.strip().split()[0] if header.strip() else ""
    if token.startswith(locus) and len(token) > len(locus):
        sep = token[len(locus)]
        if sep in ("_", "-", "|", ":"):
            return token[len(locus) + 1 :]
    for sep in ("_", "-"):
        if sep in token:
            return token.rsplit(sep, 1)[1]
    return token


def resolve_scheme_sequences(
    needed: dict[str, set[str]],
    *,
    scheme_id: str = "",
    tsv_scheme_hint: str = "",
    all_loci: list[str] | None = None,
    cache_root: Path | None = None,
) -> tuple[dict[tuple[str, str], str], str | None]:
    """Load only the required ``(locus, allele_id)`` sequences from a local scheme."""
    if not needed:
        return {}, None

    for locus, wanted_ids in needed.items():
        if wanted_ids:
            _validate_locus_name(locus)

    target_loci = set(all_loci) if all_loci else set(needed.keys())
    located = _locate_scheme_dir(
        scheme_id=scheme_id,
        tsv_scheme_hint=tsv_scheme_hint,
        target_loci=target_loci,
        cache_root=cache_root,
    )
    if located is None:
        return {}, None

    scheme_dir, resolved_id = located
    resolved_scheme_dir = scheme_dir.resolve()
    sequences: dict[tuple[str, str], str] = {}
    for locus, wanted_ids in needed.items():
        if not wanted_ids:
            continue
        allele_path: Path | None = None
        for ext in (".tfa", ".fasta"):
            candidate = scheme_dir / f"{locus}{ext}"
            resolved_candidate = candidate.resolve()
            if not resolved_candidate.is_relative_to(resolved_scheme_dir):
                raise ValueError(
                    f"Invalid locus: {locus!r} (resolves outside scheme directory)"
                )
            if resolved_candidate.is_file():
                allele_path = resolved_candidate
                break
        if allele_path is None:
            continue
        remaining = set(wanted_ids)
        try:
            for header, seq in iter_fasta_records(allele_path):
                aid = _extract_allele_id_for_locus(header, locus)
                if aid in remaining:
                    sequences[(locus, aid)] = seq
                    remaining.discard(aid)
                    if not remaining:
                        break
        except OSError:
            continue
    return sequences, resolved_id


def _nw_align_block(left: str, right: str) -> tuple[str, str]:
    """Exact Needleman-Wunsch global alignment for short mismatch/indel blocks."""
    n, m = len(left), len(right)
    match_s, mismatch_s, gap_s = 2, -1, -2
    dp: list[list[int]] = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        dp[i][0] = i * gap_s
    for j in range(1, m + 1):
        dp[0][j] = j * gap_s

    for i in range(1, n + 1):
        li = left[i - 1]
        row = dp[i]
        prev = dp[i - 1]
        for j in range(1, m + 1):
            diag = prev[j - 1] + (match_s if li == right[j - 1] else mismatch_s)
            up = prev[j] + gap_s
            left_move = row[j - 1] + gap_s
            row[j] = (
                diag
                if diag >= up and diag >= left_move
                else (up if up >= left_move else left_move)
            )

    a_left: list[str] = []
    a_right: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            score = match_s if left[i - 1] == right[j - 1] else mismatch_s
            if dp[i][j] == dp[i - 1][j - 1] + score:
                a_left.append(left[i - 1])
                a_right.append(right[j - 1])
                i -= 1
                j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i - 1][j] + gap_s:
            a_left.append(left[i - 1])
            a_right.append("-")
            i -= 1
        else:
            a_left.append("-")
            a_right.append(right[j - 1])
            j -= 1
    a_left.reverse()
    a_right.reverse()
    return "".join(a_left), "".join(a_right)


def _align_sequences(seq_left: str, seq_right: str) -> tuple[str, str]:
    """Align two allele sequences rapidly with exact indel/SNP resolution."""
    if seq_left == seq_right:
        return seq_left, seq_right

    if len(seq_left) == len(seq_right):
        mismatches = sum(1 for a, b in zip(seq_left, seq_right, strict=True) if a != b)
        if mismatches <= max(12, int(len(seq_left) * 0.15)):
            return seq_left, seq_right

    matcher = difflib.SequenceMatcher(None, seq_left, seq_right, autojunk=False)
    out_left: list[str] = []
    out_right: list[str] = []
    for tag, i1, i2, j1, j2 in matcher.get_opcodes():
        sub_l = seq_left[i1:i2]
        sub_r = seq_right[j1:j2]
        if tag == "equal":
            out_left.append(sub_l)
            out_right.append(sub_r)
        elif tag == "delete":
            out_left.append(sub_l)
            out_right.append("-" * len(sub_l))
        elif tag == "insert":
            out_left.append("-" * len(sub_r))
            out_right.append(sub_r)
        elif len(sub_l) == len(sub_r):
            out_left.append(sub_l)
            out_right.append(sub_r)
        elif max(len(sub_l), len(sub_r)) <= _MAX_NW_BLOCK:
            al, ar = _nw_align_block(sub_l, sub_r)
            out_left.append(al)
            out_right.append(ar)
        else:
            pad = abs(len(sub_l) - len(sub_r))
            if len(sub_l) < len(sub_r):
                out_left.append(sub_l + "-" * pad)
                out_right.append(sub_r)
            else:
                out_left.append(sub_l)
                out_right.append(sub_r + "-" * pad)
    return "".join(out_left), "".join(out_right)


_BACTERIAL_START_CODONS = frozenset({"ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA"})


def _translate_codon(codon: str, *, is_start: bool = False) -> str | None:
    """Translate a triplet under NCBI Table 11 (bacterial start codons -> Met)."""
    if is_start and codon in _BACTERIAL_START_CODONS:
        return "Met"
    return _CODON_TABLE.get(codon)


def _all_indels_in_frame(aligned_left: str, aligned_right: str) -> bool:
    """Return True when every gap run in both aligned strings has length % 3 == 0."""
    n = len(aligned_left)
    i = 0
    while i < n:
        if aligned_left[i] == "-":
            start = i
            while i < n and aligned_left[i] == "-":
                i += 1
            if (i - start) % 3 != 0:
                return False
        elif aligned_right[i] == "-":
            start = i
            while i < n and aligned_right[i] == "-":
                i += 1
            if (i - start) % 3 != 0:
                return False
        else:
            i += 1
    return True


def _gc_pct(sequence: str) -> float:
    if not sequence:
        return 0.0
    gc = sum(1 for base in sequence if base in ("G", "C"))
    return round(100.0 * gc / len(sequence), 1)


def compare_allele_sequences(
    seq_left: str,
    seq_right: str,
    *,
    include_alignment: bool = True,
) -> dict[str, Any]:
    """Align two allele nucleotide sequences and return rich variant annotations."""
    clean_left = "".join(seq_left.split()).upper()
    clean_right = "".join(seq_right.split()).upper()
    aligned_left, aligned_right = _align_sequences(clean_left, clean_right)

    align_len = len(aligned_left)
    matches = 0
    snp_count = 0
    transitions = 0
    transversions = 0
    indel_events = 0
    indel_bases = 0
    midline_chars: list[str] = []
    mutations: list[dict[str, Any]] = []
    mutations_truncated = False

    cds_mod3 = (
        len(clean_left) > 0
        and len(clean_right) > 0
        and len(clean_left) % 3 == 0
        and len(clean_right) % 3 == 0
    )
    in_frame = cds_mod3 and _all_indels_in_frame(aligned_left, aligned_right)
    has_bacterial_start = cds_mod3 and (
        clean_left[:3] in _BACTERIAL_START_CODONS
        or clean_right[:3] in _BACTERIAL_START_CODONS
    )

    left_pos = 0
    right_pos = 0
    idx = 0
    while idx < align_len:
        b1 = aligned_left[idx]
        b2 = aligned_right[idx]
        if b1 == b2 and b1 != "-":
            matches += 1
            left_pos += 1
            right_pos += 1
            midline_chars.append("|")
            idx += 1
            continue

        if b1 == "-" or b2 == "-":
            indel_events += 1
            start_col = idx + 1
            start_left_pos = left_pos + 1
            start_right_pos = right_pos + 1
            is_insertion = b1 == "-"
            seg_l: list[str] = []
            seg_r: list[str] = []
            while idx < align_len and (
                (is_insertion and aligned_left[idx] == "-")
                or (not is_insertion and aligned_right[idx] == "-")
            ):
                if aligned_left[idx] != "-":
                    left_pos += 1
                if aligned_right[idx] != "-":
                    right_pos += 1
                seg_l.append(aligned_left[idx])
                seg_r.append(aligned_right[idx])
                midline_chars.append(" ")
                indel_bases += 1
                idx += 1
            run_len = len(seg_l)
            if len(mutations) < _MAX_MUTATIONS:
                kind = "insertion" if is_insertion else "deletion"
                prefix = "ins" if is_insertion else "del"
                indel_entry: dict[str, Any] = {
                    "pos": start_left_pos,
                    "align_pos": start_col,
                    "left_base": "".join(seg_l).replace("-", "") or "-",
                    "right_base": "".join(seg_r).replace("-", "") or "-",
                    "length": run_len,
                    "kind": kind,
                    "label": f"{prefix}{start_left_pos}_{run_len}bp",
                }
                if (
                    cds_mod3
                    and run_len % 3 == 0
                    and (start_left_pos - 1) % 3 == 0
                    and (start_right_pos - 1) % 3 == 0
                ):
                    indel_seq = (
                        indel_entry["right_base"]
                        if is_insertion
                        else indel_entry["left_base"]
                    )
                    codon_start_idx = (start_left_pos - 1) // 3
                    codon_num = codon_start_idx + 1
                    n_codons = run_len // 3
                    aas: list[str] = []
                    valid_aas = True
                    for c_off in range(n_codons):
                        trip = indel_seq[c_off * 3 : (c_off + 1) * 3]
                        aa = _translate_codon(
                            trip,
                            is_start=(
                                codon_start_idx + c_off == 0 and has_bacterial_start
                            ),
                        )
                        if aa is None:
                            valid_aas = False
                            break
                        aas.append(aa)
                    if valid_aas and aas:
                        aa_str = "".join(aas)
                        if is_insertion:
                            indel_entry.update(
                                {
                                    "codon_pos": codon_num,
                                    "codon_left": "-" * run_len,
                                    "codon_right": indel_seq,
                                    "aa_left": "-",
                                    "aa_right": aa_str,
                                    "effect": "inframe_insertion",
                                    "aa_change": f"ins{codon_num}{aa_str}",
                                }
                            )
                        else:
                            end_codon = codon_num + n_codons - 1
                            aa_change = (
                                f"{aas[0]}{codon_num}del"
                                if n_codons == 1
                                else f"{aas[0]}{codon_num}_{aas[-1]}{end_codon}del"
                            )
                            indel_entry.update(
                                {
                                    "codon_pos": codon_num,
                                    "codon_left": indel_seq,
                                    "codon_right": "-" * run_len,
                                    "aa_left": aa_str,
                                    "aa_right": "-",
                                    "effect": "inframe_deletion",
                                    "aa_change": aa_change,
                                }
                            )
                mutations.append(indel_entry)
            else:
                mutations_truncated = True
            continue

        left_pos += 1
        right_pos += 1
        snp_count += 1
        if (b1, b2) in _TRANSITIONS:
            transitions += 1
            kind = "transition"
            midline_chars.append(".")
        else:
            transversions += 1
            kind = "transversion"
            midline_chars.append(" ")

        if len(mutations) < _MAX_MUTATIONS:
            entry: dict[str, Any] = {
                "pos": left_pos,
                "align_pos": idx + 1,
                "left_base": b1,
                "right_base": b2,
                "length": 1,
                "kind": kind,
                "label": f"{b1}{left_pos}{b2}",
            }
            if cds_mod3 and (left_pos - 1) % 3 == (right_pos - 1) % 3:
                codon_idx_l = (left_pos - 1) // 3
                codon_idx_r = (right_pos - 1) // 3
                c_start_l = codon_idx_l * 3
                c_start_r = codon_idx_r * 3
                c_left = clean_left[c_start_l : c_start_l + 3]
                c_right = clean_right[c_start_r : c_start_r + 3]
                is_start = codon_idx_l == 0 and codon_idx_r == 0 and has_bacterial_start
                aa_left = _translate_codon(c_left, is_start=is_start)
                aa_right = _translate_codon(c_right, is_start=is_start)
                if aa_left is not None and aa_right is not None:
                    codon_num = codon_idx_l + 1
                    if aa_left == aa_right:
                        effect = "synonymous"
                        aa_change = f"{aa_left}{codon_num}="
                    elif aa_right == "*" or aa_left == "*":
                        effect = "nonsense"
                        aa_change = f"{aa_left}{codon_num}{aa_right}"
                    else:
                        effect = "missense"
                        aa_change = f"{aa_left}{codon_num}{aa_right}"
                    entry.update(
                        {
                            "codon_pos": codon_num,
                            "codon_left": c_left,
                            "codon_right": c_right,
                            "aa_left": aa_left,
                            "aa_right": aa_right,
                            "effect": effect,
                            "aa_change": aa_change,
                        }
                    )
            mutations.append(entry)
        else:
            mutations_truncated = True
        idx += 1

    identity_pct = round(100.0 * matches / align_len, 2) if align_len else 0.0
    result: dict[str, Any] = {
        "available": True,
        "left_length": len(clean_left),
        "right_length": len(clean_right),
        "alignment_length": align_len,
        "matches": matches,
        "snp_count": snp_count,
        "transitions": transitions,
        "transversions": transversions,
        "indel_events": indel_events,
        "indel_bases": indel_bases,
        "identity_pct": identity_pct,
        "gc_left_pct": _gc_pct(clean_left),
        "gc_right_pct": _gc_pct(clean_right),
        "in_frame": in_frame,
        "mutations": mutations,
        "mutations_truncated": mutations_truncated,
    }
    if include_alignment:
        result["aligned_left"] = aligned_left
        result["midline"] = "".join(midline_chars)
        result["aligned_right"] = aligned_right
    return result
