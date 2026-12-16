"""ST profile lookup and result assembly."""

from __future__ import annotations

from dataclasses import dataclass, field

from gmlst.calling.allele import LocusCall
from gmlst.database.schema import Scheme


def _sort_allele_ids(allele_ids: list[str]) -> list[str]:
    return sorted(
        set(allele_ids),
        key=lambda value: (
            not value.isdigit(),
            int(value) if value.isdigit() else value,
        ),
    )


def _with_detail(base: str, call: LocusCall, detail: bool) -> str:
    """Append position info to allele call string.

    Format: allele_id;contig:start-end:strand
    Example: 19;contig1:3153925-3154481:+
    """
    if not detail or call.best_match is None:
        return base
    m = call.best_match
    contig = m.query_contig or "?"
    start = m.query_start if m.query_start is not None else "?"
    end = m.query_end if m.query_end is not None else "?"
    strand = m.strand or "?"
    return f"{base};{contig}:{start}-{end}:{strand}"


def _locus_call_to_dict(call: LocusCall) -> dict:
    """Serialize one :class:`LocusCall`, including fragment evidence when set."""
    m = call.best_match
    payload: dict = {
        "allele_id": call.allele_id,
        "call_type": call.call_type,
        "allele_ids": call.allele_ids,
        "multiple_hits": call.multiple_hits,
        "copy_count": call.copy_count,
        "novel_sequence": call.novel_sequence,
        "identity": m.identity if m else None,
        "coverage": m.coverage if m else None,
        "strand": m.strand if m else None,
        "query_contig": m.query_contig if m else None,
        "query_contig_length": m.query_contig_length if m else None,
        "query_start": m.query_start if m else None,
        "query_end": m.query_end if m else None,
        "allele_length": m.allele_length if m else None,
        "allele_start": m.allele_start if m else None,
        "allele_end": m.allele_end if m else None,
    }
    if call.fragments is not None:
        payload["fragments"] = call.fragments
    return payload


@dataclass
class STResult:
    """Final MLST typing result for one sample."""

    sample_id: str
    scheme: str
    st: int | None
    """Called ST number, or ``None`` if novel / incomplete."""

    locus_calls: dict[str, LocusCall] = field(default_factory=dict)
    """Per-locus call details."""

    backend: str = ""
    runtime_seconds: float = 0.0
    scheme_version: str = ""
    """Date or checksum tag from the downloaded scheme."""

    call_policy: str = "default"
    chew_style_calls: dict[str, str] = field(default_factory=dict)
    chew_inferred_hashes: dict[str, str] = field(default_factory=dict, repr=False)

    @property
    def is_novel(self) -> bool:
        """True if any locus has a non-exact call."""
        return any(c.call_type != "exact" for c in self.locus_calls.values())

    @property
    def is_complete(self) -> bool:
        """True if every locus was called (no missing)."""
        return all(
            c.call_type not in ("missing", "partial") for c in self.locus_calls.values()
        )

    @property
    def has_conflicting_multicopy(self) -> bool:
        """True if any locus has multiple distinct allele hits.

        Conflicting multi-copy loci (different alleles detected at
        different genomic copies, e.g. paralogs) make the profile
        ambiguous, so ST lookup is skipped and rendered as ``-``.
        """
        return any(call.multiple_hits for call in self.locus_calls.values())

    def allele_ids(self) -> dict[str, str]:
        """Return ``{locus: allele_id}`` for all loci.  Missing → ``"-"``."""
        return {
            locus: (call.allele_id or "-") for locus, call in self.locus_calls.items()
        }

    def format_tsv_row(
        self,
        loci: list[str],
        *,
        include_scheme: bool = True,
        count_same_copy: bool = False,
        call_policy: str = "default",
        detail: bool = False,
    ) -> str:
        """Render this result as one tseemann/mlst-style TSV row.

        Columns: ``sample_id [scheme] st <allele calls in *loci* order>``.
        The scheme column is included unless *include_scheme* is False.
        The ST is rendered as ``-`` when the profile is novel or has
        conflicting multi-copy loci. Per-locus markers:

        * ``42`` — exact call (``42*`` when the same allele appears on
          multiple genomic copies)
        * ``~42`` — closest or novel call; ``42?`` — partial call;
          ``-`` — missing
        * ``41,42`` — conflicting multi-copy hits (deduplicated,
          numerically sorted)
        * ``42,42`` — same-allele copies expanded when *count_same_copy*
          is set

        With ``call_policy="chewbbaca"``, chewBBACA-style classifications
        take precedence over these markers; *detail* appends
        ``;contig:start-end:strand`` to each allele call.
        """
        st_str = (
            "-"
            if self.has_conflicting_multicopy or self.is_novel
            else str(self.st)
            if self.st is not None
            else "-"
        )

        allele_parts: list[str] = []
        for locus in loci:
            if call_policy == "chewbbaca":
                chew_value = self.chew_style_calls.get(locus)
                if chew_value is not None:
                    allele_parts.append(chew_value)
                    continue
            call = self.locus_calls.get(locus)
            if call is None or call.allele_id is None:
                allele_parts.append("-")
            elif call.multiple_hits and call.allele_ids:
                base = ",".join(_sort_allele_ids(call.allele_ids))
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            elif count_same_copy and call.call_type == "exact" and call.copy_count > 1:
                base = ",".join([call.allele_id] * call.copy_count)
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            elif call.call_type == "exact" and call.copy_count > 1:
                base = f"{call.allele_id}*"
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            elif call.call_type == "exact":
                base = call.allele_id
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            elif call.call_type == "closest":
                base = f"~{call.allele_id}"
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            elif call.call_type == "partial":
                base = f"{call.allele_id}?"
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            elif call.call_type == "novel":
                base = f"~{call.allele_id}"
                allele_parts.append(
                    _with_detail(base, call, detail) if detail else base
                )
            else:
                allele_parts.append("-")

        cols = [self.sample_id, st_str] + allele_parts
        if include_scheme:
            cols = [self.sample_id, self.scheme, st_str] + allele_parts
        return "\t".join(cols)

    def to_dict(self) -> dict:
        """Convert result to dictionary."""
        is_novel = False
        is_complete = True
        has_conflicting_multicopy = False
        for call in self.locus_calls.values():
            if call.call_type != "exact":
                is_novel = True
            if call.call_type in ("missing", "partial"):
                is_complete = False
            if call.multiple_hits:
                has_conflicting_multicopy = True
        from gmlst.calling.scoring import score_result

        scored = score_result(self)
        return {
            "sample_id": self.sample_id,
            "scheme": self.scheme,
            "st": self.st,
            "score": scored.score,
            "status": scored.status,
            "allele_calls": {
                locus: _locus_call_to_dict(call)
                for locus, call in self.locus_calls.items()
            },
            "is_novel": is_novel,
            "is_complete": is_complete,
            "has_conflicting_multicopy": has_conflicting_multicopy,
            "backend": self.backend,
            "runtime_seconds": self.runtime_seconds,
            "call_policy": self.call_policy,
            "chew_style_calls": self.chew_style_calls,
        }


def lookup_st(
    sample_id: str,
    scheme: Scheme,
    locus_calls: dict[str, LocusCall],
    *,
    backend: str = "",
    runtime_seconds: float = 0.0,
    call_policy: str = "default",
    chew_style_calls: dict[str, str] | None = None,
    chew_inferred_hashes: dict[str, str] | None = None,
) -> STResult:
    """Perform ST lookup and assemble a complete :class:`STResult`.

    Parameters
    ----------
    sample_id:
        Sample identifier.
    scheme:
        Loaded MLST scheme (provides :meth:`~Scheme.lookup_st`).
    locus_calls:
        Per-locus calls from :func:`~gmlst.calling.allele.call_all_loci`.
    backend:
        Name of the aligner backend used.
    runtime_seconds:
        Wall-clock time for the alignment step.
    """
    allele_ids = {locus: (call.allele_id or "-") for locus, call in locus_calls.items()}

    if any(
        call.multiple_hits or call.call_type != "exact" for call in locus_calls.values()
    ):
        st = None
    else:
        st = scheme.lookup_st(allele_ids)

    return STResult(
        sample_id=sample_id,
        scheme=scheme.name,
        st=st,
        locus_calls=locus_calls,
        backend=backend,
        runtime_seconds=runtime_seconds,
        call_policy=call_policy,
        chew_style_calls=chew_style_calls or {},
        chew_inferred_hashes=chew_inferred_hashes or {},
    )
