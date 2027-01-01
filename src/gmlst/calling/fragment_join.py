"""Multi-fragment joint allele reconstruction.

When a gene is split across assembly contigs, no single HSP covers the full
allele and the locus degrades to a partial call.  This module inspects the
raw fragment HSPs for one locus and, when they are consistent, produces
joint evidence:

* ``reconstructed`` — the fragments overlap on the allele with exactly
  agreeing sequence, so they can be tiled into one synthetic full-length
  match that re-enters the normal calling pipeline (possibly yielding an
  exact call).
* ``joint`` — the fragments are disjoint; only the combined coverage is
  reported to upgrade the partial call.

All coordinate math is in ALLELE coordinates; fragment sequences are
allele-oriented by construction (blastn ``sseq`` natively, minimap2 slices
reverse-complemented by the parser), so this module never re-orients
sequences.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Literal

from gmlst.aligners.base import AlleleMatch

JoinKind = Literal["reconstructed", "joint"]

AlleleHashLookup = Callable[[str, str], "tuple[str, ...] | None"]
"""``(locus, allele-oriented sequence) -> allele ids`` with exactly that sequence."""


class AlleleTable:
    """Every allele of one locus: ``(allele_id, sequence)`` pairs and, on
    first use, an index by the first bases of the sequences."""

    def __init__(self, alleles: Sequence[tuple[str, str]]) -> None:
        self.alleles: Sequence[tuple[str, str]] = alleles
        self._index: dict[str, list[tuple[str, str]]] | None = None

    def __len__(self) -> int:
        return len(self.alleles)

    def prefix_index(self) -> dict[str, list[tuple[str, str]]]:
        if self._index is None:
            index: dict[str, list[tuple[str, str]]] = {}
            for allele_id, seq in self.alleles:
                if len(seq) >= _PREFIX_LEN:
                    index.setdefault(seq[:_PREFIX_LEN], []).append((allele_id, seq))
            self._index = index
        return self._index


LocusAlleles = Callable[[str], "AlleleTable | Sequence[tuple[str, str]] | None"]
"""``(locus) -> every scheme allele`` as (allele_id, allele-oriented sequence)."""

ContigSequence = Callable[[str, int, int], str]
"""``(contig, start, end) -> forward-strand contig slice`` (clamped to the contig)."""

_MAX_JOIN_FRAGMENTS = 3

# Overlaps shorter than this are treated as disjoint: a junction insertion
# whose prefix happens to extend the allele match can fabricate a tiny
# overlap and must not trigger reconstruction (soundness rule).
_MIN_JOIN_OVERLAP = 10

_Placement = tuple[str | None, int | None, int | None, str]


# Soundness rules on where the fragments lie in the genome (a join is only
# evidence for the allele if the pieces sit where the allele would):
# a piece may stop this far short of its contig end (or start this far into
# the next contig) and still be a contig-boundary split -- draft assemblies
# carry a few dozen bases of misassembled flank at some junctions.
_JOIN_END_TOLERANCE = 100
# On one contig and strand the contig distance between consecutive pieces must
# equal their distance on the allele within this many bases; a larger
# discrepancy means the genome has extra (or missing) sequence between the
# pieces, i.e. a different allele, however well each piece matches on its own.
_JOIN_GAP_TOLERANCE = 10


@dataclass
class JoinedEvidence:
    """Outcome of attempting to join the fragments of one locus."""

    kind: JoinKind
    allele_id: str
    strand: str
    joint_coverage: float
    """Union of fragment allele intervals / allele length."""
    synthetic: AlleleMatch | None = None
    """Tiled reconstruction; only for ``kind == "reconstructed"``."""
    template: AlleleMatch | None = None
    """Strongest member fragment; basis for ``kind == "joint"`` partial calls."""
    fragment_coords: list[dict[str, object]] = field(default_factory=list)
    """Per-fragment placement: ``{contig, allele_start, allele_end}``."""
    verified: bool = False
    """True when the tiled sequence hashed to a scheme allele (``reconstructed``)."""
    allele_ids: tuple[str, ...] = ()
    """All scheme allele ids with exactly the tiled sequence (``verified`` only)."""
    extra: list[AlleleMatch] = field(default_factory=list)
    """Further verified reconstructions of the locus at other genomic placements
    (paralogous copies of a split gene): each an exact match, with ``copy_count``
    set when a copy's allele recurs."""
    placements: tuple[_Placement, ...] = ()
    """Contig placements of the pieces behind this evidence."""


def _placement(match: AlleleMatch) -> _Placement:
    return (
        match.query_contig,
        match.query_start,
        match.query_end,
        match.strand,
    )


@dataclass
class _Frag:
    """Fragment with resolved (non-None) coordinates and sequence."""

    match: AlleleMatch
    start: int
    end: int
    allele_length: int
    seq: str


def join_locus_fragments(
    fragments: list[AlleleMatch],
    *,
    min_identity: float,
    min_coverage: float,
    min_join_overlap: int = _MIN_JOIN_OVERLAP,
    allele_hash_lookup: AlleleHashLookup | None = None,
    contig_lengths: Mapping[str, int] | None = None,
    locus_alleles: LocusAlleles | None = None,
    contig_sequence: ContigSequence | None = None,
) -> JoinedEvidence | None:
    """Attempt to join fragment HSPs of one locus into joint evidence.

    Returns ``None`` when no convincing join exists (too few/too many
    fragments, below-identity hits, chimeric evidence for two different
    alleles, sequence disagreement in an overlap, or fragments that cannot
    lie where the allele does -- see :func:`_geometry_consistent`).

    With *allele_hash_lookup*, a successfully tiled sequence is hashed
    against the scheme: when it is exactly a scheme allele the synthetic match
    becomes a full-length exact match for that allele (``verified=True``),
    whichever allele the fragments hit; otherwise it keeps the length-weighted
    identity of its pieces.  *contig_lengths* supplies the assembly's contig
    lengths for the boundary rules when the aligner did not report them.

    With *locus_alleles*, a cross-contig pair is settled against the scheme
    and the assembly instead of by hash: the 5' piece is read to its contig
    end and the 3' piece from its contig start (*contig_sequence* supplies
    the genome there, whatever the aligner clipped or the reads mis-matched),
    and every scheme allele that reads as the genome does is an exact
    reading -- one, or several when the contig break hides a tandem repeat
    or an insertion (``72,4367``); none when the genome at the break is no
    scheme allele.  Other copies of the locus among the fragments (a
    paralogous family) are reported like single-fragment multi-copy hits:
    ``extra`` holds their alleles, and ``copy_count`` the copies of one allele
    (``5*``, or ``5,5`` with ``count_same_copy``).
    """
    usable = [
        _Frag(
            match=frag,
            start=frag.allele_start,
            end=frag.allele_end,
            allele_length=frag.allele_length,
            seq=(frag.sequence or "").upper(),
        )
        for frag in fragments
        if frag.identity >= min_identity
        and frag.sequence
        and frag.allele_start is not None
        and frag.allele_end is not None
        and frag.allele_length is not None
        and frag.allele_length > 0
        and frag.allele_start >= 0
        and frag.allele_end > frag.allele_start
    ]
    if not usable:
        return None

    groups: dict[str, list[_Frag]] = {}
    for frag in usable:
        groups.setdefault(frag.match.allele_id, []).append(frag)

    def _sorted(group: list[_Frag]) -> list[_Frag]:
        return sorted(
            group,
            key=lambda f: (
                f.start,
                -f.end,
                -f.match.identity,
                -f.match.score,
                f.match.query_contig or "",
                f.match.strand,
                f.seq,
            ),
        )

    joinable = [
        _sorted(group)
        for group in groups.values()
        if 2 <= len(group) <= _MAX_JOIN_FRAGMENTS
        and not _has_same_contig_strand_conflict(group)
        and _geometry_consistent(_sorted(group), contig_lengths)
    ]
    if not joinable:
        # The pieces of a gene split across contigs often hit different
        # representatives of the locus (each piece is closest to a different
        # allele), so no single allele owns two fragments.  A tiling across
        # alleles is only accepted when it hashes to a scheme allele.
        return _with_extra_copies(
            None,
            usable,
            min_join_overlap=min_join_overlap,
            allele_hash_lookup=allele_hash_lookup,
            contig_lengths=contig_lengths,
            locus_alleles=locus_alleles,
            contig_sequence=contig_sequence,
        )

    def strength(group: list[_Frag]) -> tuple[float, float]:
        return (
            _union_len(group) / group[0].allele_length,
            min(f.match.identity for f in group),
        )

    joinable.sort(key=strength, reverse=True)
    best = joinable[0]
    if (
        len(joinable) > 1
        and strength(joinable[1]) == strength(best)
        and allele_hash_lookup is None
    ):
        # Chimeric guard: equally strong evidence for another allele.  With a
        # lookup each group is settled by verification instead: two complete
        # copies of a duplicated gene are reported as such.
        return None

    allele_length = best[0].allele_length
    joint_coverage = _union_len(best) / allele_length
    if joint_coverage < min_coverage * 0.5:
        return None
    # across contigs the junction is not in the pieces: with the scheme's
    # alleles it is settled there (every consistent allele), not by the
    # hash of one register of the pieces
    cross_contig = len({f.match.query_contig for f in best}) > 1
    settle_in_scheme = cross_contig and locus_alleles is not None
    coords = [
        {
            "contig": frag.match.query_contig,
            "allele_start": frag.start,
            "allele_end": frag.end,
        }
        for frag in best
    ]

    if not _chains(best, min_join_overlap):
        # Disjoint fragments can never support an exact call by themselves: an
        # indel at the unsampled junction is invisible, so only joint coverage
        # is reported (soundness rule) -- unless the concatenation hashes to a
        # scheme allele, which settles the junction (aligners that clip the
        # unaligned part of a read leave exactly adjacent pieces).
        verified = (
            None
            if settle_in_scheme
            else _verified_two_piece(
                best[0],
                best[1],
                allele_hash_lookup,
                require_overlap=False,
                min_overlap=min_join_overlap,
                contig_lengths=contig_lengths,
                contig_sequence=contig_sequence,
            )
        )
        if verified is not None:
            return _with_extra_copies(
                verified,
                usable,
                min_join_overlap=min_join_overlap,
                allele_hash_lookup=allele_hash_lookup,
                contig_lengths=contig_lengths,
                locus_alleles=locus_alleles,
                contig_sequence=contig_sequence,
            )
        template = max(best, key=lambda f: (f.match.identity, f.match.coverage))
        return _with_extra_copies(
            JoinedEvidence(
                kind="joint",
                allele_id=best[0].match.allele_id,
                strand=best[0].match.strand,
                joint_coverage=joint_coverage,
                template=template.match,
                fragment_coords=coords,
                placements=tuple(_placement(f.match) for f in best),
            ),
            usable,
            min_join_overlap=min_join_overlap,
            allele_hash_lookup=allele_hash_lookup,
            contig_lengths=contig_lengths,
            locus_alleles=locus_alleles,
            contig_sequence=contig_sequence,
        )

    tiled = _tile(best)
    if tiled is None:
        # The pieces disagree in their overlap because they are measured on
        # different alleles (a split gene's pieces often hit different
        # representatives); a tiling across alleles is only accepted when it
        # hashes to a scheme allele.
        return _with_extra_copies(
            None,
            usable,
            min_join_overlap=min_join_overlap,
            allele_hash_lookup=allele_hash_lookup,
            contig_lengths=contig_lengths,
            locus_alleles=locus_alleles,
            contig_sequence=contig_sequence,
        )

    sequence, weighted_identity, span = tiled
    verified_ids: tuple[str, ...] = ()
    if allele_hash_lookup is not None and span == allele_length:
        hit_ids = allele_hash_lookup(best[0].match.locus, sequence)
        if hit_ids:
            verified_ids = tuple(hit_ids)
    if settle_in_scheme:
        verified_ids = ()
    verified = bool(verified_ids)
    synthetic = AlleleMatch(
        locus=best[0].match.locus,
        allele_id=verified_ids[0] if verified_ids else best[0].match.allele_id,
        identity=100.0 if verified else weighted_identity,
        coverage=1.0 if verified else span / allele_length,
        strand=best[0].match.strand,
        score=sum(f.match.score for f in best),
        alignment_length=span,
        sequence=sequence,
        allele_length=allele_length,
        allele_start=0 if verified else best[0].start,
        allele_end=allele_length if verified else max(f.end for f in best),
    )
    return _with_extra_copies(
        JoinedEvidence(
            kind="reconstructed",
            allele_id=synthetic.allele_id,
            strand=best[0].match.strand,
            joint_coverage=joint_coverage,
            synthetic=synthetic,
            fragment_coords=coords,
            verified=verified,
            allele_ids=verified_ids,
            placements=tuple(_placement(f.match) for f in best),
        ),
        usable,
        min_join_overlap=min_join_overlap,
        allele_hash_lookup=allele_hash_lookup,
        contig_lengths=contig_lengths,
        locus_alleles=locus_alleles,
        contig_sequence=contig_sequence,
    )


def _verified_tilings(
    usable: list[_Frag],
    *,
    min_join_overlap: int,
    allele_hash_lookup: AlleleHashLookup | None,
    contig_lengths: Mapping[str, int] | None,
    locus_alleles: LocusAlleles | None,
    contig_sequence: ContigSequence | None,
) -> list[JoinedEvidence]:
    """Every verified two-piece reconstruction among the fragments.

    A 5' piece and a 3' piece of *any* alleles tile into scheme alleles: on
    one contig by sequence overlap (or exact adjacency) and the scheme hash;
    across contigs by the scheme's alleles that are consistent with the
    genome at the break.  One genomic copy can be consistent with several
    alleles (a contig break inside a tandem repeat leaves the repeat count
    open: ``allele_ids``), and several copies (a paralogous family) yield
    tilings at different placements.  Reads of different alleles that
    aligned to the same piece of genome are one piece here (the best of
    them), so the search is over genomic placements, not over reads.
    """
    if len(usable) < 2:
        return []
    by_placement: dict[_Placement, list[_Frag]] = {}
    for frag in usable:
        by_placement.setdefault(_placement(frag.match), []).append(frag)
    five_prime: list[_Frag] = []
    three_prime: list[_Frag] = []
    for frags in by_placement.values():
        best = max(frags, key=lambda f: (f.match.identity, f.match.score))
        if any(f.start <= 0 for f in frags):
            five_prime.append(best)
        if any(f.allele_length > 0 and f.end >= f.allele_length for f in frags):
            three_prime.append(best)
    tilings: list[JoinedEvidence] = []
    seen: set[tuple[_Placement, _Placement]] = set()
    for a in five_prime:
        for b in three_prime:
            key = (_placement(a.match), _placement(b.match))
            if a is b or key in seen:
                continue
            seen.add(key)
            same_contig = bool(a.match.query_contig) and a.match.query_contig == (
                b.match.query_contig
            )
            if same_contig or locus_alleles is None:
                evidence = _verified_two_piece(
                    a,
                    b,
                    allele_hash_lookup,
                    require_overlap=False,
                    min_overlap=min_join_overlap,
                    contig_lengths=contig_lengths,
                    contig_sequence=contig_sequence,
                )
            else:
                # the genome at the break either reads as scheme allele(s) or
                # as none; the allele-read sequences of the pieces are not
                # evidence of what the genome has
                evidence = _consistent_alleles(
                    a,
                    b,
                    contig_lengths=contig_lengths,
                    locus_alleles=locus_alleles,
                    contig_sequence=contig_sequence,
                )
            if evidence is not None:
                tilings.append(evidence)
    return tilings


_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def _oriented_flank(
    match: AlleleMatch, *, side: str, contig_sequence: ContigSequence | None
) -> str:
    """Genome sequence adjacent to a piece on its 5' (``"5"``) or 3' (``"3"``)
    side, as far as the contig reaches (at most the contig-boundary tolerance),
    oriented like the allele."""
    if (
        contig_sequence is None
        or match.query_contig is None
        or match.query_start is None
        or match.query_end is None
    ):
        return ""
    contig, start, end = match.query_contig, match.query_start, match.query_end
    forward = match.strand != "-"
    if (side == "3") == forward:
        seq = contig_sequence(contig, end, end + _JOIN_END_TOLERANCE)
    else:
        seq = contig_sequence(contig, start - _JOIN_END_TOLERANCE, start)
    return seq.upper() if forward else seq.upper().translate(_COMPLEMENT)[::-1]


def _valid_overlaps(a: str, b: str) -> list[int]:
    """Every ``o`` with ``a[-o:] == b[:o]`` (``0`` included)."""
    return [o for o in range(0, min(len(a), len(b)) + 1) if a[len(a) - o :] == b[:o]]


def _oriented(
    match: AlleleMatch, start: int, end: int, contig_sequence: ContigSequence
) -> str:
    """Forward-strand contig slice re-cut like the allele."""
    seq = contig_sequence(match.query_contig or "", start, end).upper()
    if match.strand == "-":
        return seq.translate(_COMPLEMENT)[::-1]
    return seq


def _piece(match: AlleleMatch, contig_sequence: ContigSequence | None) -> str:
    """The genome a piece aligned to, in allele orientation (the allele-read
    sequence when the contigs are not available)."""
    if (
        contig_sequence is None
        or match.query_start is None
        or match.query_end is None
        or match.query_end <= match.query_start
    ):
        return match.sequence or ""
    return _oriented(match, match.query_start, match.query_end, contig_sequence)


def _consistent_with(
    allele: str,
    *,
    five_outer: str,
    left: str,
    right: str,
    three_outer: str,
    overlaps: list[int],
) -> bool:
    """Whether the allele reads as the genome does at a contig break:
    ``(end of five_outer) + left + hidden + right + (start of three_outer)``,
    where *hidden* is what the break hides (nothing, repeat units or an
    insertion of up to the boundary tolerance), or -- when the contigs
    overlap by ``o`` -- ``right[o:]`` directly inside the end of ``left``.
    The gene may start up to ``len(five_outer)`` before *left* and end up to
    ``len(three_outer)`` after
    *right* (a read never shows beyond its own ends)."""
    # the allele starts where the 5' piece does, or up to len(five_outer) before
    idx = allele.find(left, 0, len(five_outer) + len(left) + 1)
    if idx < 0:
        return False
    if idx and allele[:idx] != five_outer[-idx:]:
        return False
    end_left = idx + len(left)
    for o in overlaps:
        # the contigs overlap by o bases: the rest of the 3' part follows
        # the 5' part directly
        piece = right[o:]
        extra = allele[end_left + len(piece) :]
        if (
            allele[end_left : end_left + len(piece)] == piece
            and extra == three_outer[: len(extra)]
        ):
            return True
    # or after a hidden middle (repeat units or an insertion at the break);
    # more than the boundary tolerance of unobserved allele is not a reading
    tail = allele[end_left : end_left + _JOIN_END_TOLERANCE + len(right)]
    j = tail.rfind(right)
    if j < 0:
        return False
    extra = tail[j + len(right) :]
    return extra == three_outer[: len(extra)]


_PREFIX_LEN = 24


def _as_table(alleles: AlleleTable | Sequence[tuple[str, str]]) -> AlleleTable:
    return alleles if isinstance(alleles, AlleleTable) else AlleleTable(alleles)


def _consistent_alleles(
    a: _Frag,
    b: _Frag,
    *,
    contig_lengths: Mapping[str, int] | None,
    locus_alleles: LocusAlleles | None,
    contig_sequence: ContigSequence | None,
) -> JoinedEvidence | None:
    """Scheme alleles consistent with a cross-contig pair of pieces.

    The 5' piece is read to its contig end and the 3' piece from its contig
    start (the genome there is the gene's, whatever the aligner clipped);
    an allele is consistent when it reads as the genome does
    (:func:`_consistent_with`).  Several alleles are consistent when the
    break hides a tandem repeat or an insertion; none when the genome at
    the break is no scheme allele.  Without contig sequences the allele-read
    sequences of the pieces stand in for the genome.
    """
    if locus_alleles is None:
        return None
    if not _boundary_pair_consistent(a.match, b.match, contig_lengths):
        return None
    table = locus_alleles(a.match.locus)
    if not table:
        return None
    table = _as_table(table)
    if contig_sequence is not None:
        # the genome is the evidence; the allele-read sequences of the pieces
        # are not (they differ from the genome wherever the alignment did)
        five, three = _piece(a.match, contig_sequence), _piece(b.match, contig_sequence)
    else:
        five, three = a.seq, b.seq
    five_outer = _oriented_flank(a.match, side="5", contig_sequence=contig_sequence)
    three_outer = _oriented_flank(b.match, side="3", contig_sequence=contig_sequence)
    junction_a = _oriented_flank(a.match, side="3", contig_sequence=contig_sequence)
    junction_b = _oriented_flank(b.match, side="5", contig_sequence=contig_sequence)
    # the genome up to the contig ends is the gene's; when no allele reads
    # that way, the few bases between a piece and its contig end are treated
    # as misassembled flank (draft assemblies carry some at many junctions)
    # and the break is taken to start where the pieces end
    layouts = [(five + junction_a, junction_b + three)]
    if junction_a or junction_b:
        layouts.append((five, three))
    for left, right in layouts:
        evidence = _alleles_reading_as(
            table,
            left=left,
            right=right,
            five_outer=five_outer,
            three_outer=three_outer,
        )
        if evidence is not None:
            return _cross_evidence(a, b, evidence, left + right)
    return None


def _alleles_reading_as(
    table: AlleleTable,
    *,
    left: str,
    right: str,
    five_outer: str,
    three_outer: str,
) -> tuple[str, ...] | None:
    """The alleles that read as ``five_outer + left + hidden + right +
    three_outer`` do (see :func:`_consistent_with`), looked up by their first
    bases."""
    overlaps = _valid_overlaps(left, right)
    parts = dict(five_outer=five_outer, right=right, three_outer=three_outer)
    min_len = max(len(left), len(right))
    index = table.prefix_index()
    candidates: dict[str, str] = {}
    if len(left) >= _PREFIX_LEN and index:
        # the allele starts where the 5' piece does, or up to
        # len(five_outer) before it: look the candidates up by their first
        # bases and keep those that really start with the piece (the few
        # starting earlier are checked in full)
        head = left[:_PREFIX_LEN]
        for allele_id, seq in index.get(head, ()):
            if len(seq) >= min_len and seq.startswith(left):
                candidates[allele_id] = seq
        for idx in range(1, min(len(five_outer), _PREFIX_LEN - 1) + 1):
            key = five_outer[-idx:] + left[: _PREFIX_LEN - idx]
            for allele_id, seq in index.get(key, ()):
                if allele_id in candidates or len(seq) < min_len:
                    continue
                if _consistent_with(seq, left=left, overlaps=overlaps, **parts):
                    candidates[allele_id] = seq
    else:
        candidates = {allele_id: seq for allele_id, seq in table.alleles}
    ids = tuple(
        allele_id
        for allele_id, seq in candidates.items()
        if _consistent_with(seq, left=left, overlaps=overlaps, **parts)
    )
    return ids or None


def _cross_evidence(
    a: _Frag, b: _Frag, ids: tuple[str, ...], sequence: str
) -> JoinedEvidence:
    return JoinedEvidence(
        kind="reconstructed",
        allele_id=ids[0],
        strand=a.match.strand,
        joint_coverage=1.0,
        synthetic=AlleleMatch(
            locus=a.match.locus,
            allele_id=ids[0],
            identity=100.0,
            coverage=1.0,
            strand=a.match.strand,
            score=a.match.score + b.match.score,
            alignment_length=len(sequence),
            sequence=sequence,
            allele_length=len(sequence),
            allele_start=0,
            allele_end=len(sequence),
        ),
        fragment_coords=[
            {
                "contig": f.match.query_contig,
                "allele_start": f.start,
                "allele_end": f.end,
            }
            for f in (a, b)
        ],
        verified=True,
        allele_ids=ids,
        placements=(_placement(a.match), _placement(b.match)),
    )


def _with_extra_copies(
    primary: JoinedEvidence | None,
    usable: list[_Frag],
    *,
    min_join_overlap: int,
    allele_hash_lookup: AlleleHashLookup | None,
    contig_lengths: Mapping[str, int] | None,
    locus_alleles: LocusAlleles | None,
    contig_sequence: ContigSequence | None,
) -> JoinedEvidence | None:
    """Complete a join with every other verified reading of the locus.

    Other readings of the same pieces (a contig break in a tandem repeat) and
    copies at other placements (a paralogous family) are reported like
    single-fragment multi-copy hits: a copy count (``5*`` / ``5,5``) when the
    copies carry the same allele, conflicting alleles (``72,4367``)
    otherwise.  Without a lookup nothing is added; an unverified
    reconstruction yields to verified tilings.
    """
    unverified = primary if primary is not None and not primary.verified else None
    tilings = _verified_tilings(
        usable,
        min_join_overlap=min_join_overlap,
        allele_hash_lookup=allele_hash_lookup,
        contig_lengths=contig_lengths,
        locus_alleles=locus_alleles,
        contig_sequence=contig_sequence,
    )
    if primary is None or not primary.verified:
        if not tilings:
            return unverified
        primary = max(
            tilings,
            key=lambda e: (e.synthetic.score if e.synthetic else 0.0, e.allele_id),
        )
    own_places = set(primary.placements)
    own = [e for e in tilings if own_places & set(e.placements)]
    others = [e for e in tilings if not own_places & set(e.placements)]
    # Pieces of identical or near-identical copies are interchangeable, so a
    # copy count is only claimed where the pieces force it: the 5' (3') pieces
    # at non-overlapping placements whose every tiling yields allele X.  The
    # smaller of the two counts is the copies of X (at least one).
    alleles_at: dict[tuple[_Placement, int], set[str]] = {}
    for e in tilings:
        if e.placements:
            alleles_at.setdefault((e.placements[0], 0), set()).update(e.allele_ids)
            alleles_at.setdefault((e.placements[-1], 1), set()).update(e.allele_ids)
    five_clusters = _placement_clusters([p for p, side in alleles_at if side == 0])
    three_clusters = _placement_clusters([p for p, side in alleles_at if side == 1])

    def _only(cluster: list[_Placement], side: int, allele_id: str) -> bool:
        return all(alleles_at[(place, side)] <= {allele_id} for place in cluster)

    copies: dict[str, int] = {}
    for allele_id in dict.fromkeys(i for e in tilings for i in e.allele_ids):
        n5 = sum(1 for c in five_clusters if _only(c, 0, allele_id))
        n3 = sum(1 for c in three_clusters if _only(c, 1, allele_id))
        copies[allele_id] = max(1, min(n5, n3))
    primary_count = copies.get(primary.allele_id, 1)
    if primary.synthetic is not None:
        primary.synthetic = dataclasses.replace(
            primary.synthetic, copy_count=primary_count
        )
    # every other allele is a further exact match with its own copy count:
    # another reading of this copy (a contig break in a tandem repeat), an
    # identical-sequence sibling, or another copy of the locus.  Alleles of
    # this copy with the same count ride along as siblings of the primary.
    extras: dict[str, AlleleMatch] = {}
    own_ids = list(
        dict.fromkeys(
            [
                primary.allele_id,
                *primary.allele_ids,
                *(i for e in own for i in e.allele_ids),
            ]
        )
    )
    siblings = [primary.allele_id]
    for allele_id in own_ids[1:]:
        count = copies.get(allele_id, 1)
        if count == primary_count and primary.synthetic is not None:
            siblings.append(allele_id)
        elif primary.synthetic is not None:
            extras[allele_id] = dataclasses.replace(
                primary.synthetic, allele_id=allele_id, copy_count=count
            )
    primary.allele_ids = tuple(siblings)
    for evidence in others:
        synthetic = evidence.synthetic
        if synthetic is None:
            continue
        for allele_id in evidence.allele_ids:
            if allele_id in own_ids or allele_id in extras:
                continue
            extras[allele_id] = dataclasses.replace(
                synthetic, allele_id=allele_id, copy_count=copies.get(allele_id, 1)
            )
    primary.extra = list(extras.values())
    primary.fragment_coords = _piece_coords(primary, tilings)
    return primary


def _placement_clusters(
    placements: list[_Placement],
) -> list[list[_Placement]]:
    """Group contig placements into non-overlapping ones (same contig and
    strand with intersecting intervals belong together)."""
    clusters: list[list[_Placement]] = []
    for place in placements:
        contig, start, end, strand = place
        if contig is None or start is None or end is None:
            clusters.append([place])
            continue
        hit = None
        for cluster in clusters:
            c_contig, c_start, c_end, c_strand = cluster[0]
            if (
                c_contig == contig
                and c_strand == strand
                and c_start is not None
                and c_end is not None
                and start < c_end
                and c_start < end
            ):
                hit = cluster
                break
        if hit is None:
            clusters.append([place])
        else:
            hit.append(place)
    return clusters


def _piece_coords(
    primary: JoinedEvidence, tilings: list[JoinedEvidence]
) -> list[dict[str, object]]:
    """Coordinates of the distinct pieces behind a join (a piece reused by an
    alternative tiling is listed once)."""
    coords: list[dict[str, object]] = []
    seen: set[_Placement] = set()
    for evidence in (primary, *tilings):
        for place, coord in zip(
            evidence.placements, evidence.fragment_coords, strict=False
        ):
            if place not in seen:
                seen.add(place)
                coords.append(coord)
    return coords


def _verified_two_piece(
    a: _Frag,
    b: _Frag,
    allele_hash_lookup: AlleleHashLookup | None,
    *,
    require_overlap: bool,
    min_overlap: int = _MIN_JOIN_OVERLAP,
    contig_lengths: Mapping[str, int] | None = None,
    contig_sequence: ContigSequence | None = None,
) -> JoinedEvidence | None:
    """Verified reconstruction of two pieces in allele order (*a* then *b*).

    On one contig the genome between and around the pieces is known, so the
    reconstruction is the contig slice from the 5' end of *a* to the 3' end
    of *b* (when *contig_sequence* is available); otherwise it is built from
    the allele-read sequences of the pieces, which must overlap by at least
    *min_overlap* bases with agreeing sequence, or -- when *require_overlap*
    is false -- be exactly adjacent.  The reconstruction must hash to a scheme
    allele.  Cross-contig pairs must additionally lie at contig boundaries.
    """
    # only a gap the allele does not have is rejected here (a hidden middle
    # longer than the gap tolerance); overlaps are settled by the sequence
    if allele_hash_lookup is None or b.start > a.end + _JOIN_GAP_TOLERANCE:
        return None
    if not _boundary_pair_consistent(a.match, b.match, contig_lengths):
        return None
    same_contig = bool(a.match.query_contig) and a.match.query_contig == (
        b.match.query_contig
    )
    sequence: str | None = None
    if same_contig and contig_sequence is not None:
        # the genome itself, whatever the reads clipped or mis-matched
        qa, qb = a.match, b.match
        if None not in (qa.query_start, qa.query_end, qb.query_start, qb.query_end):
            lo = min(qa.query_start, qb.query_start)  # type: ignore[type-var]
            hi = max(qa.query_end, qb.query_end)  # type: ignore[type-var]
            sequence = _oriented(qa, lo, hi, contig_sequence)
    if sequence is None:
        overlap = _sequence_overlap(a.seq, b.seq, max(min_overlap, 1))
        if overlap is None:
            if require_overlap or abs(a.end - b.start) > _JOIN_GAP_TOLERANCE:
                return None
            overlap = 0
        sequence = a.seq + b.seq[overlap:]
    hit_ids = allele_hash_lookup(a.match.locus, sequence)
    if not hit_ids:
        return None
    return JoinedEvidence(
        kind="reconstructed",
        allele_id=hit_ids[0],
        strand=a.match.strand,
        joint_coverage=(max(a.end, b.end) - a.start) / a.allele_length,
        synthetic=AlleleMatch(
            locus=a.match.locus,
            allele_id=hit_ids[0],
            identity=100.0,
            coverage=1.0,
            strand=a.match.strand,
            score=a.match.score + b.match.score,
            alignment_length=len(sequence),
            sequence=sequence,
            allele_length=len(sequence),
            allele_start=0,
            allele_end=len(sequence),
        ),
        fragment_coords=[
            {
                "contig": f.match.query_contig,
                "allele_start": f.start,
                "allele_end": f.end,
            }
            for f in (a, b)
        ],
        verified=True,
        allele_ids=tuple(hit_ids),
        placements=(_placement(a.match), _placement(b.match)),
    )


def _sequence_overlap(a: str, b: str, min_overlap: int) -> int | None:
    """Longest overlap with ``a`` ending in ``b``'s prefix, or ``None``."""
    for overlap in range(min(len(a), len(b)), min_overlap - 1, -1):
        if a[len(a) - overlap :] == b[:overlap]:
            return overlap
    return None


def _boundary_pair_consistent(
    pm: AlleleMatch,
    nm: AlleleMatch,
    contig_lengths: Mapping[str, int] | None = None,
) -> bool:
    """Cross-contig placement rule for an earlier/later pair of allele pieces."""
    if pm.strand == nm.strand == "-":
        # earlier allele piece at a contig start, later piece at a contig end
        return _starts_at_contig_start(pm) and _reaches_contig_end(nm, contig_lengths)
    if pm.strand == nm.strand:
        # earlier allele piece at a contig end, later piece at a contig start
        return _reaches_contig_end(pm, contig_lengths) and _starts_at_contig_start(nm)
    # opposite strands on different contigs (contig orientations are
    # arbitrary): each piece must still touch a contig boundary
    return all(
        _reaches_contig_end(m, contig_lengths) or _starts_at_contig_start(m)
        for m in (pm, nm)
    )


def _geometry_consistent(
    sorted_group: list[_Frag],
    contig_lengths: Mapping[str, int] | None = None,
) -> bool:
    """True when consecutive fragments lie in the genome as they do on the allele.

    On one contig and strand, the contig distance between two pieces must equal
    their allele distance (within ``_JOIN_GAP_TOLERANCE``).  Across contigs,
    the pieces must sit at contig boundaries as an assembly break inside the
    gene leaves them: on the ``+`` strand the earlier allele piece runs into
    its contig's end and the later one starts at its contig's start; on the
    ``-`` strand it is the other way round (within ``_JOIN_END_TOLERANCE``).
    Pieces in the middle of contigs, or on one contig hundreds of bases apart,
    come from different copies of the gene and must not be glued into an
    exact call.  Coordinates that an aligner did not report cannot be checked
    and are not held against the fragments.
    """
    for prev, nxt in zip(sorted_group, sorted_group[1:], strict=False):
        allele_gap = nxt.start - prev.end
        pm, nm = prev.match, nxt.match
        if pm.query_contig and nm.query_contig and pm.query_contig == nm.query_contig:
            if (
                pm.query_start is None
                or pm.query_end is None
                or nm.query_start is None
                or nm.query_end is None
            ):
                return False
            if pm.strand == "-":
                contig_gap = pm.query_start - nm.query_end
            else:
                contig_gap = nm.query_start - pm.query_end
            if abs(contig_gap - allele_gap) > _JOIN_GAP_TOLERANCE:
                return False
            continue
        if not _boundary_pair_consistent(pm, nm, contig_lengths):
            return False
    return True


def _reaches_contig_end(
    match: AlleleMatch, contig_lengths: Mapping[str, int] | None = None
) -> bool:
    if match.query_end is None:
        return True
    length = match.query_contig_length
    if length is None and contig_lengths is not None and match.query_contig:
        length = contig_lengths.get(match.query_contig)
    if length is None:
        return True
    return length - match.query_end <= _JOIN_END_TOLERANCE


def _starts_at_contig_start(match: AlleleMatch) -> bool:
    if match.query_start is None:
        return True
    return match.query_start <= _JOIN_END_TOLERANCE


def _has_same_contig_strand_conflict(group: list[_Frag]) -> bool:
    """Return True when two fragments on the same contig have opposite strands.

    Fragments on *different* contigs have arbitrary contig orientation and are
    already allele-oriented, so mixed strands across contigs are valid.  Two
    opposite-strand hits on the *same* contig (or when contig identity is
    unknown) indicate an inverted repeat / rearrangement and must not join.
    """
    strands_by_contig: dict[str, set[str]] = {}
    unknown_strands: set[str] = set()
    for frag in group:
        contig = frag.match.query_contig
        if not contig:
            unknown_strands.add(frag.match.strand)
        else:
            strands_by_contig.setdefault(contig, set()).add(frag.match.strand)
    if len(unknown_strands) > 1:
        return True
    if unknown_strands and any(
        strands - unknown_strands for strands in strands_by_contig.values()
    ):
        return True
    return any(len(strands) > 1 for strands in strands_by_contig.values())


def _union_len(sorted_group: list[_Frag]) -> int:
    """Total length of the union of allele intervals (gaps excluded)."""
    total = 0
    reach = -1
    for frag in sorted_group:
        total += max(0, frag.end - max(frag.start, reach))
        reach = max(reach, frag.end)
    return total


def _chains(sorted_group: list[_Frag], min_join_overlap: int) -> bool:
    """True when fragments overlap the running union enough to tile.

    Each later fragment must overlap the union of all earlier ones
    (``cursor`` = max end so far) by at least ``min_join_overlap`` bases;
    a fully contained middle fragment still chains.
    """
    cursor = sorted_group[0].end
    for frag in sorted_group[1:]:
        if min(frag.end, cursor) - frag.start < max(min_join_overlap, 1):
            return False
        cursor = max(cursor, frag.end)
    return True


def _tile(sorted_group: list[_Frag]) -> tuple[str, float, int] | None:
    """Tile overlapping fragments into one sequence.

    Returns ``(sequence, length-weighted identity, span)``, or ``None`` when
    the fragments disagree over any shared allele interval.  Each fragment's
    sequence is assumed to cover exactly ``[start, end)`` in allele
    coordinates (true for gapless blocks; gapped blocks fail verification
    conservatively).
    """
    for frag in sorted_group:
        if "-" in frag.seq or len(frag.seq) != frag.end - frag.start:
            return None

    sequence = sorted_group[0].seq
    group_start = sorted_group[0].start
    cursor = sorted_group[0].end
    contributed = cursor - group_start
    weighted_identity = sorted_group[0].match.identity * contributed
    total = contributed
    for frag in sorted_group[1:]:
        shared = min(frag.end, cursor) - frag.start
        if shared < 0:
            return None
        if shared > 0:
            offset = frag.start - group_start
            if frag.seq[:shared] != sequence[offset : offset + shared]:
                return None
        if frag.end > cursor:
            sequence += frag.seq[shared:]
        fresh = max(0, frag.end - max(frag.start, cursor))
        weighted_identity += frag.match.identity * fresh
        total += fresh
        cursor = max(cursor, frag.end)
    span = cursor - group_start
    identity = weighted_identity / total if total else 0.0
    return sequence, identity, span
