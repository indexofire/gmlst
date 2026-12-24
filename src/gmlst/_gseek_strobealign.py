"""Strobealign gseek adapter compatibility shim.

Uses ``gseek.adapters.strobealign`` when the installed gseek release provides
it, otherwise supplies an equivalent adapter built on gseek's public adapter
protocol so gmlst keeps working with gseek 0.10.8 wheel deployments.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator, Mapping

from gseek.adapter import (
    AlignPlan,
    AlignRequest,
    BaseAdapter,
    IndexPlan,
    IndexRequest,
    ParseContext,
    PlanContext,
)
from gseek.adapters.base import (
    SAM_CARRIED_TAGS,
    NumericParam,
    check_numeric_params,
    parse_sam_alignments,
)
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.execution import CommandPlan
from gseek.io import merge_fasta
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import IndexScope, InputKind, JsonValue, OutputKind

_ALLOWED_PARAMS = frozenset(
    {"read_length", "profile", "secondary", "max_secondary", "mcs", "eqx"}
)
_PROFILES = frozenset({"noisy"})
_MCS_STRATEGIES = frozenset({"always", "rescue", "off", "first-strobe"})
_DEFAULT_MAX_SECONDARY = 5
_NUMERIC_PARAMS = {
    "read_length": NumericParam(integer=True, minimum=1, nullable=True),
    "max_secondary": NumericParam(integer=True, minimum=1, nullable=True),
}
_VERSION_HINT = "install strobealign (conda-forge/bioconda package `strobealign`)"
_INDEX_ENTRY_RE = re.compile(r"\.r(\d+)\.sti$")


class StrobealignAdapter(BaseAdapter):
    """Strobealign short-read alignment, streaming SAM output."""

    spec = BackendSpec(
        name="strobealign",
        family="strobealign",
        summary=(
            "Strobealign short-read alignment (SAM, streaming, optional target index)"
        ),
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA, InputKind.FASTQ}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
            paired=True,
            index_scope=IndexScope.TARGET,
            streaming=True,
            threads=True,
        ),
        tools=(
            ToolRequirement(
                binary="strobealign",
                role="aligner",
                version_args=("--version",),
                version_pattern=r"strobealign\s+(\d+)\.(\d+)\.(\d+)",
                min_version=(0, 20, 0),
                hint=_VERSION_HINT,
            ),
        ),
    )

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        validated = _validated_params(params)
        read_length = validated.get("read_length")
        if read_length is None:
            return {}
        assert isinstance(read_length, int)
        return {"read_length": read_length}

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan | None:
        params = _validated_params(request.params)
        read_length = params.get("read_length")
        if read_length is None:
            return None
        assert isinstance(read_length, int)
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(
            request.target,
            index_dir / "targets.fasta",
            on_duplicate="error",
        )
        entry = f"targets.fasta.r{read_length}.sti"
        argv = [
            "strobealign",
            "--create-index",
            "-t",
            str(max(1, request.threads)),
            "-r",
            str(read_length),
            str(merged.resolve()),
        ]
        return IndexPlan(
            commands=(CommandPlan(argv=tuple(argv), label="strobealign index"),),
            entry=entry,
            artifacts=("targets.fasta", entry),
            params={"read_length": read_length},
        )

    def plan_align(
        self,
        request: AlignRequest,
        index: IndexRef | None,
        ctx: PlanContext,
    ) -> AlignPlan:
        self.check_align_request(request)
        params = _validated_params(request.params)
        if index is not None:
            if "profile" in params:
                raise UnsupportedFeatureError(
                    "strobealign indexed mode cannot be combined with profile="
                    f"{params['profile']!r}; the index is built for the canonical "
                    "profile",
                    context={"backend": "strobealign"},
                )
            index_dir = (ctx.index_dir or ctx.workspace).resolve()
            index_length = _read_length_from_index(index)
            requested_length = params.get("read_length")
            if requested_length is not None and requested_length != index_length:
                raise UnsupportedFeatureError(
                    f"strobealign index was built for read_length={index_length}, "
                    f"got {requested_length!r}",
                    context={
                        "backend": "strobealign",
                        "entry": index.entry,
                        "read_length": str(requested_length),
                    },
                )
            params["read_length"] = index_length
            subject = str(index_dir / "targets.fasta")
        else:
            subject = str(
                merge_fasta(
                    request.target,
                    ctx.path("targets.fasta"),
                    on_duplicate="error",
                ).resolve()
            )

        argv: list[str] = ["strobealign"]
        if index is not None:
            argv.append("--use-index")
        argv.extend(["-t", str(max(1, request.threads)), "-U"])
        if "read_length" in params:
            argv.extend(["-r", str(params["read_length"])])
        if "profile" in params:
            argv.extend(["-P", str(params["profile"])])
        if "mcs" in params:
            argv.extend(["--mcs", str(params["mcs"])])
        if params.get("secondary") == "all":
            max_secondary = params.get("max_secondary", _DEFAULT_MAX_SECONDARY)
            argv.extend(["-N", str(max_secondary)])
        if params.get("eqx") is True:
            argv.append("--eqx")
        argv.append(subject)
        argv.extend(str(path.resolve()) for path in request.query)
        return AlignPlan(
            commands=(
                CommandPlan(
                    argv=tuple(argv),
                    label="strobealign align",
                    timeout_s=request.timeout_s,
                ),
            ),
            stream=True,
        )

    def parse_align(
        self,
        ctx: ParseContext,
        stream: Iterable[str] | None = None,
    ) -> Iterator[AlignmentRecord]:
        if not isinstance(ctx.request, AlignRequest):  # pragma: no cover
            raise ParseError("alignment parser received a non-alignment request")
        raw_secondary = str(ctx.request.params.get("secondary", "no")).lower()
        secondary_mode = "all" if raw_secondary == "all" else "no"
        yield from parse_sam_alignments(
            ctx,
            stream,
            secondary_mode=secondary_mode,
            carried_tags=SAM_CARRIED_TAGS,
        )


def _read_length_from_index(index: IndexRef) -> int:
    match = _INDEX_ENTRY_RE.search(index.entry)
    if match is None:
        raise UnsupportedFeatureError(
            f"strobealign index entry {index.entry!r} does not encode a read "
            "length (.r<N>.sti)",
            context={"backend": "strobealign", "entry": index.entry},
        )
    return int(match.group(1))


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported strobealign parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    check_numeric_params(params, _NUMERIC_PARAMS, backend="strobealign")

    profile = params.get("profile")
    if profile is not None and (
        not isinstance(profile, str) or profile.lower() not in _PROFILES
    ):
        raise UnsupportedFeatureError(
            f"strobealign profile must be one of {sorted(_PROFILES)}, got {profile!r}",
            context={"backend": "strobealign", "profile": repr(profile)},
        )
    mcs = params.get("mcs")
    if mcs is not None and (
        not isinstance(mcs, str) or mcs.lower() not in _MCS_STRATEGIES
    ):
        raise UnsupportedFeatureError(
            f"strobealign mcs must be one of {sorted(_MCS_STRATEGIES)}, got {mcs!r}",
            context={"backend": "strobealign", "mcs": repr(mcs)},
        )
    secondary = params.get("secondary")
    if secondary is not None and (
        not isinstance(secondary, str) or secondary.lower() not in ("no", "all")
    ):
        raise UnsupportedFeatureError(
            f"strobealign secondary must be 'no' or 'all', got {secondary!r}",
            context={"backend": "strobealign", "secondary": repr(secondary)},
        )
    eqx = params.get("eqx")
    if eqx is not None and not isinstance(eqx, bool):
        raise UnsupportedFeatureError(
            f"strobealign eqx must be a boolean, got {eqx!r}",
            context={"backend": "strobealign", "eqx": repr(eqx)},
        )
    read_length = params.get("read_length")
    if read_length is not None and profile is not None:
        raise UnsupportedFeatureError(
            "strobealign read_length and profile are mutually exclusive "
            "(strobealign -r cannot be used with -P)",
            context={"backend": "strobealign"},
        )

    normalized: dict[str, JsonValue] = {}
    if read_length is not None:
        normalized["read_length"] = read_length
    if profile is not None:
        normalized["profile"] = str(profile).lower()
    if "max_secondary" in params and params["max_secondary"] is not None:
        normalized["max_secondary"] = params["max_secondary"]
    if mcs is not None:
        normalized["mcs"] = str(mcs).lower()
    if secondary is not None:
        normalized["secondary"] = str(secondary).lower()
    if eqx is not None:
        normalized["eqx"] = bool(eqx)
    return normalized


__all__ = ["StrobealignAdapter"]
