"""Minibwa adapter: BWA-MEM successor alignment on the shared SAM parser.

Minibwa requires a concrete FM-index (``prefix.mbw`` + ``prefix.l2b``) built
by ``minibwa index``. The adapter plans that reusable target index, then runs
``minibwa map`` with SAM output streamed from stdout. Unmapped reads are
suppressed with ``-u`` because they never become records.
"""

from __future__ import annotations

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

_PRESETS = ("adap", "sr", "lr")
_DEFAULT_PRESET = "adap"
_DEFAULT_SEED = 11
_DEFAULT_SAMPLE_RATE = 4
_DEFAULT_MAX_SECONDARY = 5
_ALLOWED_PARAMS = frozenset(
    {"preset", "secondary", "max_secondary", "eqx", "seed", "sample_rate"}
)
_NUMERIC_PARAMS = {
    "max_secondary": NumericParam(integer=True, minimum=1, nullable=True),
    "seed": NumericParam(integer=True, minimum=0, nullable=True),
    "sample_rate": NumericParam(integer=True, minimum=0, maximum=30, nullable=True),
}
_INDEX_ARTIFACTS = ("targets.mbw", "targets.l2b")
_CARRIED_TAGS: tuple[str, ...] = (*SAM_CARRIED_TAGS, "ms", "XA")
_VERSION_HINT = "install minibwa (conda-forge/bioconda package `minibwa`)"


class MinibwaAdapter(BaseAdapter):
    """Minibwa alignment against a reusable FM-index, SAM output over stdout."""

    spec = BackendSpec(
        name="minibwa",
        family="minibwa",
        summary="Minibwa short/accurate-long-read alignment (SAM, reusable FM-index)",
        capabilities=Capabilities(
            inputs=frozenset({InputKind.FASTA, InputKind.FASTQ}),
            outputs=frozenset({OutputKind.ALIGNMENT}),
            paired=True,
            index_scope=IndexScope.TARGET,
            streaming=True,
            threads=True,
            presets=_PRESETS,
        ),
        tools=(
            ToolRequirement(
                binary="minibwa",
                role="aligner",
                version_args=("version",),
                version_pattern=r"(\d+\.\d+(?:-r\d+)?)",
                min_version=(0, 7, 0),
                hint=_VERSION_HINT,
            ),
        ),
    )

    # ------------------------------------------------------------------
    # Index
    # ------------------------------------------------------------------

    def index_params(self, params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
        validated = _validated_params(params)
        seed = validated.get("seed", _DEFAULT_SEED)
        sample_rate = validated.get("sample_rate", _DEFAULT_SAMPLE_RATE)
        assert isinstance(seed, int)
        assert isinstance(sample_rate, int)
        return {"seed": seed, "sample_rate": sample_rate}

    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan:
        params = _validated_params(request.params)
        seed = params.get("seed", _DEFAULT_SEED)
        sample_rate = params.get("sample_rate", _DEFAULT_SAMPLE_RATE)
        assert isinstance(seed, int)
        assert isinstance(sample_rate, int)
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        index_dir.mkdir(parents=True, exist_ok=True)
        merged = merge_fasta(
            request.target,
            index_dir / "targets.fasta",
            on_duplicate="error",
        )
        prefix = (index_dir / "targets").resolve()
        argv = [
            "minibwa",
            "index",
            "-t",
            str(max(1, request.threads)),
            "-s",
            str(seed),
            "-u",
            str(sample_rate),
            str(merged.resolve()),
            str(prefix),
        ]
        return IndexPlan(
            commands=(CommandPlan(argv=tuple(argv), label="minibwa index"),),
            entry="targets",
            artifacts=_INDEX_ARTIFACTS,
            params=self.index_params(request.params),
        )

    # ------------------------------------------------------------------
    # Alignment
    # ------------------------------------------------------------------

    def plan_align(
        self,
        request: AlignRequest,
        index: IndexRef | None,
        ctx: PlanContext,
    ) -> AlignPlan:
        self.check_align_request(request)
        params = _validated_params(request.params)
        if index is None:
            raise UnsupportedFeatureError(
                "minibwa requires a target index "
                "(index_policy='none' is not supported)",
                hint="use index='auto' or build the minibwa index first",
                context={"backend": self.spec.name},
            )
        index_dir = (ctx.index_dir or ctx.workspace).resolve()
        prefix = index_dir / index.entry
        argv: list[str] = [
            "minibwa",
            "map",
            "-t",
            str(max(1, request.threads)),
            "-u",
            "-x",
            str(params.get("preset", _DEFAULT_PRESET)),
        ]
        if params.get("secondary") == "all":
            argv.append(f"--outn={params.get('max_secondary', _DEFAULT_MAX_SECONDARY)}")
        if params.get("eqx") is True:
            argv.append("--eqx")
        argv.append(str(prefix))
        argv.extend(str(path.resolve()) for path in request.query)
        return AlignPlan(
            commands=(
                CommandPlan(
                    argv=tuple(argv),
                    label="minibwa map",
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
            carried_tags=_CARRIED_TAGS,
        )


ADAPTER = MinibwaAdapter

__all__ = ["ADAPTER", "MinibwaAdapter"]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _validated_params(params: Mapping[str, JsonValue]) -> dict[str, JsonValue]:
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise UnsupportedFeatureError(
            f"unsupported minibwa parameters: {sorted(unknown)}",
            context={"params": ", ".join(sorted(unknown))},
        )
    check_numeric_params(params, _NUMERIC_PARAMS, backend="minibwa")

    preset = params.get("preset")
    if preset is not None and (not isinstance(preset, str) or preset not in _PRESETS):
        raise UnsupportedFeatureError(
            f"minibwa preset must be one of {list(_PRESETS)}, got {preset!r}",
            context={"backend": "minibwa", "preset": repr(preset)},
        )
    secondary = params.get("secondary")
    if secondary is not None and (
        not isinstance(secondary, str) or secondary.lower() not in ("no", "all")
    ):
        raise UnsupportedFeatureError(
            f"minibwa secondary must be 'no' or 'all', got {secondary!r}",
            context={"backend": "minibwa", "secondary": repr(secondary)},
        )
    eqx = params.get("eqx")
    if eqx is not None and not isinstance(eqx, bool):
        raise UnsupportedFeatureError(
            f"minibwa eqx must be a boolean, got {eqx!r}",
            context={"backend": "minibwa", "eqx": repr(eqx)},
        )

    normalized: dict[str, JsonValue] = {}
    if preset is not None:
        normalized["preset"] = preset
    if secondary is not None:
        normalized["secondary"] = secondary.lower()
    if "max_secondary" in params and params["max_secondary"] is not None:
        normalized["max_secondary"] = params["max_secondary"]
    if eqx is not None:
        normalized["eqx"] = bool(eqx)
    if "seed" in params and params["seed"] is not None:
        normalized["seed"] = params["seed"]
    if "sample_rate" in params and params["sample_rate"] is not None:
        normalized["sample_rate"] = params["sample_rate"]
    return normalized
