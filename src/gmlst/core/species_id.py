"""Species identification from genome k-mer fingerprints.

A fingerprint is the set of canonical k-mer codes (same rolling hash as
:mod:`gmlst.kmer_prefilter`) carried by at least a quarter of the catalogued
alleles at each locus of one organism's MLST scheme (and by at least two
alleles when the locus has multiple records). A query genome is sketched
the same way and scored by containment — ``|query ∩ fingerprint| /
|fingerprint|`` — because the genome sketch is huge and noisy while the
fingerprint is the reference.
"""

from __future__ import annotations

import json
from collections import Counter
from collections.abc import Callable
from pathlib import Path
from typing import Any

from gmlst.core.sequences import (
    load_scheme_allele_sequences_impl,
    split_allele_header_impl,
)
from gmlst.database.cache import DatabaseCache
from gmlst.fasta_io import iter_fasta_records
from gmlst.kmer_prefilter import _iter_canonical_kmer_codes

FINGERPRINTS_VERSION = 2
FINGERPRINT_K = 21
FINGERPRINT_SAMPLE_RATE = 7
FINGERPRINTS_GZ_FILENAME = "species_fingerprints.json.gz"
BUNDLED_FINGERPRINTS_PATH = (
    Path(__file__).parent.parent / "data" / FINGERPRINTS_GZ_FILENAME
)

# Cap on loci sketched per scheme.
MAX_SCHEME_LOCI = 2000
# Cap on genome bases read for one detection query.
GENOME_SKETCH_CAP_BP = 5_000_000

# Detection thresholds: an organism is only a confident winner above the
# minimum score AND with a clear margin over the runner-up.
DETECT_MIN_CONTAINMENT = 0.05
DETECT_MIN_TOP_SCORE = 0.3
DETECT_MARGIN_FACTOR = 2.0

ProgressCb = Callable[[str, str], None]


def sketch_sequence(
    seq: str, *, k: int = FINGERPRINT_K, sample_rate: int = FINGERPRINT_SAMPLE_RATE
) -> set[int]:
    """Return a deterministic sample of *seq*'s canonical k-mer codes.

    Sampling keeps k-mers whose code is divisible by *sample_rate* — a
    value-based rule, so a subsequence and its containing genome sample
    the same k-mer subset regardless of genomic offset (positional
    strides would break containment scoring). K-mers containing non-ACGT
    characters are skipped by the underlying rolling hash.
    """
    if k <= 0:
        raise ValueError("k must be positive")
    if sample_rate <= 0:
        raise ValueError("sample_rate must be positive")
    return {
        code
        for code in _iter_canonical_kmer_codes(seq.upper(), k, stride=1)
        if code % sample_rate == 0
    }


def sketch_fasta_sample(
    path: Path,
    *,
    cap_bp: int = GENOME_SKETCH_CAP_BP,
    k: int = FINGERPRINT_K,
    sample_rate: int = FINGERPRINT_SAMPLE_RATE,
) -> set[int]:
    """Sketch FASTA records from *path* until *cap_bp* bases were read."""
    hashes: set[int] = set()
    total_bp = 0
    for _header, sequence in iter_fasta_records(path):
        hashes |= sketch_sequence(sequence, k=k, sample_rate=sample_rate)
        total_bp += len(sequence)
        if total_bp >= cap_bp:
            break
    return hashes


def bundled_fingerprints_path() -> Path | None:
    """Return the pre-built fingerprint database bundled with the package."""
    if BUNDLED_FINGERPRINTS_PATH.exists():
        return BUNDLED_FINGERPRINTS_PATH
    return None


def detect_species(
    query_hashes: set[int], fingerprints: list[dict[str, Any]]
) -> list[tuple[str, float]]:
    """Rank organisms by containment of their fingerprint in the query.

    Returns ``(organism, score)`` pairs with score above
    :data:`DETECT_MIN_CONTAINMENT`, sorted by descending score then
    organism name for determinism.
    """
    ranked: list[tuple[str, float]] = []
    for fingerprint in fingerprints:
        organism = str(fingerprint.get("organism", ""))
        hashes = fingerprint.get("hashes") or []
        if not organism or not hashes:
            continue
        reference = set(hashes)
        score = len(query_hashes & reference) / len(reference)
        if score > DETECT_MIN_CONTAINMENT:
            ranked.append((organism, score))
    ranked.sort(key=lambda item: (-item[1], item[0]))
    return ranked


def is_unique_detection(ranked: list[tuple[str, float]]) -> bool:
    """Apply the detection margin rule to a ranked organism list.

    The winner is unique when its score reaches :data:`DETECT_MIN_TOP_SCORE`
    and is at least :data:`DETECT_MARGIN_FACTOR` times the runner-up's.
    """
    if not ranked:
        return False
    top_score = ranked[0][1]
    if top_score < DETECT_MIN_TOP_SCORE:
        return False
    if len(ranked) == 1:
        return True
    return top_score >= DETECT_MARGIN_FACTOR * ranked[1][1]


def _organism_alias_group(organism: str, preferences: list[Any]) -> set[str]:
    """Return lowercase canonical organism plus all configured aliases."""
    accepted = {organism.strip().lower()}
    changed = True
    while changed:
        changed = False
        for pref in preferences:
            names = {str(pref.organism).strip().lower()} | {
                str(alias).strip().lower() for alias in pref.aliases
            }
            if (names & accepted) and not names.issubset(accepted):
                accepted |= names
                changed = True
    return accepted


def schemes_for_organism(
    cache: DatabaseCache,
    organism: str,
    scheme_types: set[str],
) -> list[dict[str, Any]]:
    """Return catalog rows whose organism matches *organism* or any curated alias
    (case-insensitive) and whose type is in *scheme_types*, sorted by
    locus count then scheme name. Blocked schemes are excluded."""
    from gmlst.database.cache import _load_blocked_schemes, is_scheme_blocked
    from gmlst.database.providers import AVAILABLE_PROVIDERS
    from gmlst.database.scheme_prefs import load_scheme_preferences

    accepted_names = _organism_alias_group(organism, load_scheme_preferences())
    types = {scheme_type.lower() for scheme_type in scheme_types}
    blocked = _load_blocked_schemes()
    rows: list[dict[str, Any]] = []
    for provider in AVAILABLE_PROVIDERS:
        catalog = cache.load_catalog(provider)
        if not catalog:
            continue
        for item in catalog:
            if str(item.get("organism", "")).strip().lower() not in accepted_names:
                continue
            if str(item.get("scheme_type", "")).lower() not in types:
                continue
            if is_scheme_blocked(
                provider,
                str(item.get("scheme_name") or ""),
                item.get("extra"),
                blocked,
            ):
                continue
            row = dict(item)
            row.setdefault("provider", provider)
            rows.append(row)
    rows.sort(
        key=lambda row: (int(row.get("n_loci") or 0), str(row.get("scheme_name")))
    )
    return rows


def fingerprints_path(cache: DatabaseCache) -> Path:
    """Return the fingerprints file location inside the cache root."""
    return cache.root / FINGERPRINTS_GZ_FILENAME


def save_fingerprints(payload: dict[str, Any], path: Path) -> None:
    """Write fingerprints as zlib-compressed JSON."""
    import zlib

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(
        zlib.compress(json.dumps(payload, separators=(",", ":")).encode(), 9)
    )


def load_fingerprints(path: Path) -> dict[str, Any]:
    """Load fingerprints from compressed (.json.gz) or plain (.json)."""
    import zlib

    if path.name.endswith(".gz"):
        return json.loads(zlib.decompress(path.read_bytes()))
    plain_gz = path.with_suffix(".json.gz")
    if plain_gz.exists():
        return json.loads(zlib.decompress(plain_gz.read_bytes()))
    return json.loads(path.read_text())


def is_compatible_fingerprints(payload: dict[str, Any]) -> bool:
    """Return True when *payload* uses the current fingerprint format/params."""
    return (
        payload.get("version") == FINGERPRINTS_VERSION
        and payload.get("k") == FINGERPRINT_K
        and payload.get("sample_rate") == FINGERPRINT_SAMPLE_RATE
    )


def merge_fingerprints(base: dict[str, Any], new: dict[str, Any]) -> dict[str, Any]:
    """Return *base* plus organisms from *new* that *base* lacks.

    Existing entries win (case-insensitive organism match). Raises
    ValueError when the two payloads were sketched with different
    format version, k-mer size, or sample rate, since their hashes are
    not comparable.
    """
    if base.get("version") != new.get("version"):
        raise ValueError(
            "Cannot merge fingerprints with different versions: "
            f"existing version={base.get('version')}, "
            f"new version={new.get('version')}. Rebuild the full database."
        )
    params = ("k", "sample_rate")
    if any(base.get(key) != new.get(key) for key in params):
        raise ValueError(
            "Cannot merge fingerprints with different sketch parameters: "
            f"existing k={base.get('k')}, sample_rate={base.get('sample_rate')}; "
            f"new k={new.get('k')}, sample_rate={new.get('sample_rate')}"
        )
    existing = list(base.get("fingerprints", []))
    known = {str(f.get("organism", "")).lower() for f in existing}
    added = [
        f
        for f in new.get("fingerprints", [])
        if str(f.get("organism", "")).lower() not in known
    ]
    merged = dict(base)
    merged["fingerprints"] = sorted(
        existing + added, key=lambda f: str(f.get("organism", "")).lower()
    )
    return merged


def build_fingerprints(
    cache: DatabaseCache,
    *,
    organisms: set[str] | None = None,
    exclude: set[str] | None = None,
    max_connections: int | None = None,
    progress_cb: ProgressCb | None = None,
) -> dict[str, Any]:
    """Build one fingerprint per catalog organism.

    Organisms in *exclude* (case-insensitive, canonical names) are skipped
    before any download, which lets callers build only missing entries.

    Each organism is sketched from its preferred/classic MLST scheme
    (organisms with only cgMLST schemes are skipped) using k-mers shared
    by at least a quarter of each locus's alleles (minimum two alleles
    when a locus has multiple records); the source scheme is downloaded
    via ``cache.ensure_scheme`` when needed. Failures for one organism
    skip that organism without aborting the build. ``progress_cb(event,
    detail)`` observes the build: ``total``, ``download``, ``sketch``,
    and ``skip`` events.
    """

    def emit(event: str, detail: str) -> None:
        if progress_cb is not None:
            progress_cb(event, detail)

    groups = _catalog_schemes_by_organism(cache, organisms)
    if exclude:
        skip = {o.strip().lower() for o in exclude}
        groups = {o: rows for o, rows in groups.items() if o.lower() not in skip}
    emit("total", str(len(groups)))

    from gmlst.database.scheme_prefs import load_scheme_preferences

    preferences = load_scheme_preferences()
    fingerprints: list[dict[str, Any]] = []
    for organism in sorted(groups):
        order = None
        for pref in preferences:
            if pref.matches_organism(organism) and pref.type == "mlst":
                order = pref.order_names
                break
        source = _select_source_scheme(groups[organism], order=order)
        if source is None:
            emit("skip", f"{organism}: no mlst/cgmlst scheme in catalog")
            continue
        name = str(source["scheme_name"])
        provider = str(source.get("provider", "pubmlst"))
        scheme_type = str(source.get("scheme_type", "mlst")).lower() or "mlst"
        try:
            if not cache.is_downloaded(name, provider):
                emit("download", f"{name} ({provider})")
            scheme = cache.ensure_scheme(
                name,
                provider=provider,
                scheme_type=scheme_type,
                max_connections=max_connections,
            )
            hashes = _sketch_scheme(scheme)
        except Exception as exc:
            emit("skip", f"{organism}: {name}: {exc}")
            continue
        if not hashes:
            emit("skip", f"{organism}: {name}: no allele sequences")
            continue
        fingerprints.append(
            {
                "organism": organism,
                "k": FINGERPRINT_K,
                "sample_rate": FINGERPRINT_SAMPLE_RATE,
                "hashes": sorted(hashes),
                "source_scheme": name,
            }
        )
        emit("sketch", organism)

    return {
        "version": FINGERPRINTS_VERSION,
        "k": FINGERPRINT_K,
        "sample_rate": FINGERPRINT_SAMPLE_RATE,
        "fingerprints": fingerprints,
    }


def _catalog_schemes_by_organism(
    cache: DatabaseCache,
    organisms: set[str] | None,
) -> dict[str, list[dict[str, Any]]]:
    """Group catalog rows from every provider by organism field.

    Organisms merged by a curated alias group (scheme_preferences.json)
    collapse onto the group's canonical name, so aliased keys like
    ``Escherichia`` / ``Escherichia coli`` / ``Escherichia spp.``
    produce one fingerprint instead of near-duplicate ones that deadlock
    detection in ambiguity. Blocked schemes (hidden from ``scheme list``)
    are excluded so fingerprint sources stay downloadable through the
    regular commands.
    """
    from gmlst.database.cache import _load_blocked_schemes, is_scheme_blocked
    from gmlst.database.providers import AVAILABLE_PROVIDERS
    from gmlst.database.scheme_prefs import load_scheme_preferences

    preferences = load_scheme_preferences()
    blocked = _load_blocked_schemes()
    wanted = None
    if organisms is not None:
        wanted = {o.strip().lower() for o in organisms}
        for pref in preferences:
            names = {pref.organism.lower()} | {a.lower() for a in pref.aliases}
            if names & wanted:
                wanted |= names
    groups: dict[str, list[dict[str, Any]]] = {}
    for provider in AVAILABLE_PROVIDERS:
        catalog = cache.load_catalog(provider)
        if not catalog:
            continue
        for item in catalog:
            organism = str(item.get("organism", "")).strip()
            if not organism:
                continue
            canonical = _canonical_organism(organism, preferences)
            if wanted is not None and not (
                organism.lower() in wanted or canonical.lower() in wanted
            ):
                continue
            row = dict(item)
            row.setdefault("provider", provider)
            if is_scheme_blocked(
                provider,
                str(row.get("scheme_name") or ""),
                row.get("extra"),
                blocked,
            ):
                continue
            groups.setdefault(canonical, []).append(row)
    return groups


def _canonical_organism(organism: str, preferences: list[Any]) -> str:
    """Return the curated canonical name for *organism*, or itself."""
    for pref in preferences:
        if pref.matches_organism(organism):
            return pref.organism
    return organism


def _select_source_scheme(
    rows: list[dict[str, Any]], order: list[str] | None = None
) -> dict[str, Any] | None:
    """Pick the classic-MLST source scheme for species fingerprinting.

    Schemes with at least 6 loci (classic housekeeping-gene range) are
    preferred; smaller partial schemes (Pasteur exposes 2-5 locus schemes
    typed as ``mlst``) are deprioritized because a handful of loci gives
    a weak species signal. cgMLST schemes (2000+ loci) are NOT used: they
    take minutes to download and offer no better species discrimination.
    When *order* is given (a curated preference list), the first listed
    scheme present among the rows wins over the size heuristic.
    """
    typed = [row for row in rows if str(row.get("scheme_type", "")).lower() == "mlst"]
    if order:
        wanted = [name for name in order if name != "*"]
        for name in wanted:
            for row in typed:
                if str(row.get("scheme_name")) == name:
                    return row

    def sort_key(row: dict[str, Any]) -> tuple[int, int, str]:
        loci = int(row.get("n_loci") or 0)
        return (
            1 if loci < 6 else 0,
            abs(loci - 7),
            str(row.get("scheme_name", "")),
        )

    if typed:
        return min(typed, key=sort_key)
    return None


def _locus_shared_hashes(locus_sequences: dict[str, str]) -> set[int]:
    """Return sampled k-mers shared by a quarter of *locus_sequences*.

    At least two alleles must carry the k-mer whenever a locus has more
    than one catalogued allele; a single record is used as-is.
    """
    allele_count = len(locus_sequences)
    if allele_count == 0:
        return set()
    min_support = 1 if allele_count == 1 else max(2, (allele_count + 3) // 4)
    counts: Counter[int] = Counter()
    for sequence in locus_sequences.values():
        counts.update(sketch_sequence(sequence))
    return {code for code, count in counts.items() if count >= min_support}


def _sketch_scheme(scheme: Any, *, max_loci: int = MAX_SCHEME_LOCI) -> set[int]:
    """Sketch k-mers shared across each locus's catalogued alleles.

    Requiring support from at least a quarter of alleles (and at least two
    when multiple exist) prevents a divergent or mislabeled first record
    from blanking out the species signal, while keeping enough alleles in
    common for a query genome carrying any mainstream allele to match.
    """
    allele_files = getattr(scheme, "allele_files", None) or {}
    if not allele_files:
        return set()
    allele_sequences = load_scheme_allele_sequences_impl(
        allele_files,
        split_allele_header_fn=split_allele_header_impl,
    )
    hashes: set[int] = set()
    for locus_sequences in list(allele_sequences.values())[:max_loci]:
        hashes |= _locus_shared_hashes(locus_sequences)
    return hashes
