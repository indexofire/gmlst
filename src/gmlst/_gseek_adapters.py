"""Slim gseek adapters avoiding target copies, pipe threads, and CIGAR parsing."""

from __future__ import annotations

import contextlib
import os
import tempfile
import threading
import weakref
from collections.abc import Iterable, Iterator, Mapping
from pathlib import Path
from typing import Any

from gseek.adapter import (
    AlignmentAdapter,
    AlignPlan,
    AlignRequest,
    BaseAdapter,
    ParseContext,
    PlanContext,
)
from gseek.adapters import blast as _blast
from gseek.adapters import kma as _kma
from gseek.adapters import minimap2 as _mm2
from gseek.adapters import mummer as _mummer
from gseek.adapters.base import finite_float, float_or_none, result_lines
from gseek.errors import ParseError, UnsupportedFeatureError
from gseek.execution import CommandPlan, Executor, ToolResolver
from gseek.index import IndexStore
from gseek.io import is_compressed
from gseek.model import AlignmentRecord, IndexRef
from gseek.types import InputKind, Strand

# Optional adapters only exist in newer gseek wheels; the locked 0.10.8
# environment uses the local fallbacks below, so pyright treats the imports
# as unresolved even though the try/except handles it at runtime.  gseek also
# keeps its blast plan helpers private; this adapter mirrors them across gseek
# releases where no public equivalent exists.
# pyright: reportMissingImports=false
# pyright: reportPrivateImportUsage=false
try:  # Newer gseek releases ship these adapters; use them when available.
    from gseek.adapters.strobealign import StrobealignAdapter as _StrobealignAdapter
except ImportError:  # pragma: no cover - exercised on gseek 0.10.8 wheels
    from gmlst._gseek_strobealign import StrobealignAdapter as _StrobealignAdapter

try:
    from gseek.adapters.minibwa import MinibwaAdapter as _MinibwaAdapter
except ImportError:  # pragma: no cover - exercised on gseek 0.10.8 wheels
    from gmlst._gseek_minibwa import MinibwaAdapter as _MinibwaAdapter

_BLAST_FMT = (
    "6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore"
)
_BLAST_TAGS = {"identity_method": "blast_pident"}
_MM2_MATCH_TAGS = {"identity_method": "paf_matches"}
_BLAST_OPT = ("culling_limit", "max_hsps", "qcov_hsp_perc", "strand", "word_size")
_MM2_BOOL = (("cigar", "-c"), ("md", "--MD"), ("eqx", "--eqx"))


def _is_direct(req: AlignRequest, index: IndexRef | None) -> bool:
    return index is None and len(req.target) == 1 and not is_compressed(req.target[0])


def _iter_lines(
    ctx: ParseContext, stream: Iterable[str] | None
) -> Iterator[tuple[int, str]]:
    if stream is None and ctx.plan.result_files:
        path = ctx.plan.result_files[0]
        if not path.is_file():
            return
        cm = path.open(encoding="utf-8", errors="replace")
    else:
        cm = contextlib.nullcontext(result_lines(ctx, stream))
    with cm as lines:
        for i, raw in enumerate(lines, 1):
            if (line := raw.rstrip("\r\n")) and not line.startswith("#"):
                yield i, line


def _file_plan(
    argv: list[str], label: str, timeout: float | None, out: Path
) -> AlignPlan:
    cmd = CommandPlan(argv=tuple(argv), label=label, timeout_s=timeout)
    return AlignPlan(commands=(cmd,), stream=False, result_files=(out,))


def _err(msg: str, path: str | None, line_no: int, line: str) -> ParseError:
    return ParseError(msg, path=path, line_number=line_no, raw_line=line)


def _paf_tags(
    fields: list[str], *, need_tp: bool = True
) -> tuple[bool, bool, str | None, str | None]:
    is_primary, has_sa, nm_raw, as_raw = True, False, None, None
    tp_seen = not need_tp
    for field in fields:
        tag = field[:3]
        if tag in {"tp:", "NM:", "AS:", "SA:"} and ":" in field[3:]:
            val = field.split(":", 2)[2]
            if tag == "tp:":
                is_primary = val == "P"
                tp_seen = True
            elif tag == "NM:":
                nm_raw = val
            elif tag == "AS:":
                as_raw = val
            else:
                has_sa = True
            if nm_raw is not None and tp_seen and not need_tp:
                break
    return is_primary, has_sa, nm_raw, as_raw


class _FastBlastAdapter(_blast.BlastAdapter):
    """BLAST+ adapter avoiding per-sample subject copies and ``stitle`` pipes."""

    def plan_align(
        self, request: AlignRequest, index: IndexRef | None, ctx: PlanContext
    ) -> AlignPlan:
        out = ctx.path("hits.tsv")
        outfmt = f"{_BLAST_FMT} sseq" if request.params.get("sseq") else _BLAST_FMT
        if not (
            _is_direct(request, index)
            and _blast._external_db(request.params) is None
            and _blast._task_from(request.params) not in _blast._PROTEIN_TASKS
        ):
            plan = super().plan_align(request, index, ctx)
            argv = list(plan.commands[0].argv)
            argv[argv.index("-outfmt") + 1] = outfmt
            argv += ["-out", str(out)]
            lbl = plan.commands[0].label or "blastn align"
            return _file_plan(argv, lbl, request.timeout_s, out)

        self.check_align_request(request)
        params = _blast._validated_params(request.params)
        task = _blast._task_from(params)
        binary = _blast._TASK_TO_BINARY[task]
        max_t = params.get("max_targets", params.get("max_target_seqs", 500))
        evalue = params.get("evalue", _blast._DEFAULT_EVALUE)
        q_s, t_s = str(request.query[0].resolve()), str(request.target[0].resolve())
        argv = [binary, "-query", q_s, "-subject", t_s, "-outfmt", outfmt]
        argv += ["-out", str(out), "-evalue", str(evalue)]
        argv += ["-max_target_seqs", str(max_t), "-task", task]
        argv += ["-num_threads", str(max(1, request.threads))]
        dust = params.get("dust", False)
        if dust is False or not isinstance(dust, bool):
            argv += ["-dust", "no" if dust is False else str(dust)]
        min_id = params.get("min_identity", params.get("perc_identity", 0))
        if float(str(min_id)) > 0:
            argv += ["-perc_identity", str(min_id)]
        for key in _BLAST_OPT:
            if (val := params.get(key)) is not None:
                argv += [f"-{key}", str(val)]
        return _file_plan(argv, f"{binary} align", request.timeout_s, out)

    def parse_align(
        self, ctx: ParseContext, stream: Iterable[str] | None = None
    ) -> Iterator[AlignmentRecord]:
        assert isinstance(ctx.request, AlignRequest)
        tfilter = ctx.request.target_filter
        has_sseq = bool(ctx.request.params.get("sseq"))
        path = str(ctx.plan.result_files[0]) if ctx.plan.result_files else None
        for i, line in _iter_lines(ctx, stream):
            f = line.split("\t")
            if len(f) < 11:
                raise _err(f"expected >= 11 BLAST fields, got {len(f)}", path, i, line)
            if tfilter is not None and f[1] not in tfilter:
                continue
            try:
                qs, qe, ss, se = int(f[5]), int(f[6]), int(f[7]), int(f[8])
                sseq = (f[11].strip() or None) if has_sseq and len(f) > 11 else None
                yield AlignmentRecord(
                    query_id=f[0],
                    target_id=f[1],
                    query_length=int(f[4]),
                    query_start=min(qs, qe) - 1,
                    query_end=max(qs, qe),
                    target_start=min(ss, se) - 1,
                    target_end=max(ss, se),
                    strand=Strand.MINUS if ss > se else Strand.PLUS,
                    identity=finite_float(f[2]),
                    aligned_length=int(f[3]),
                    evalue=finite_float(f[9]),
                    bit_score=finite_float(f[10]),
                    target_aligned=sseq,
                    tags=_BLAST_TAGS,
                )
            except (TypeError, ValueError) as exc:
                raise _err(f"invalid BLAST field: {exc}", path, i, line) from exc


class _FastMinimap2Adapter(_mm2.Minimap2Adapter):
    """minimap2 adapter avoiding target copies, pipe threads, and CIGAR parsing."""

    def plan_align(
        self, request: AlignRequest, index: IndexRef | None, ctx: PlanContext
    ) -> AlignPlan:
        paf = ctx.path("hits.paf")
        if not _is_direct(request, index):
            plan = super().plan_align(request, index, ctx)
            argv = list(plan.commands[0].argv)
            pos = len(argv) - (1 + len(request.query))
            argv[pos:pos] = ["-o", str(paf)]
            return _file_plan(argv, "minimap2 align", request.timeout_s, paf)

        self.check_align_request(request)
        params = _mm2._validated_params(request.params)
        preset = _mm2._require_preset(params)
        sec = str(params.get("secondary", "no")).lower()
        if sec not in {"no", "all"}:
            raise UnsupportedFeatureError(
                f"minimap2 secondary must be 'no' or 'all', got {sec!r}",
                context={"secondary": sec},
            )
        argv = ["minimap2", "-x", preset, "-t", str(max(1, request.threads))]
        if sec == "no":
            argv.append("--secondary=no")
        argv.extend(flag for key, flag in _MM2_BOOL if params.get(key))
        if cs := params.get("cs"):
            argv.append("--cs" if cs is True else f"--cs={cs}")
        for key, flag in _mm2._ALIGN_FLAGS.items():
            if (val := params.get(key)) is not None:
                argv += [flag, str(val)]
        argv += ["-o", str(paf), str(request.target[0].resolve())]
        argv.extend(str(p.resolve()) for p in request.query)
        return _file_plan(argv, "minimap2 align", request.timeout_s, paf)

    def parse_align(
        self, ctx: ParseContext, stream: Iterable[str] | None = None
    ) -> Iterator[AlignmentRecord]:
        assert isinstance(ctx.request, AlignRequest)
        sec_mode = str(ctx.request.params.get("secondary", "no")).lower()
        tfilter = ctx.request.target_filter
        path = str(ctx.plan.result_files[0]) if ctx.plan.result_files else None
        for i, line in _iter_lines(ctx, stream):
            f = line.split("\t")
            if len(f) < 12:
                raise _err(f"expected >= 12 PAF fields, got {len(f)}", path, i, line)
            if tfilter is not None and f[5] not in tfilter:
                continue
            is_primary, has_sa, nm_raw, as_raw = _paf_tags(f[12:])
            if sec_mode == "no" and not is_primary:
                continue
            try:
                if f[4] not in {"+", "-"}:
                    raise ValueError(f"invalid PAF strand {f[4]!r}")
                nmatch, alen = int(f[9]), int(f[10])
                identity: float | None = None
                tags = _MM2_MATCH_TAGS
                if alen > 0:
                    if nm_raw is None:
                        identity = 100.0 * nmatch / alen
                    else:
                        if (edits := int(nm_raw)) < 0:
                            raise ValueError(f"PAF NM must be >= 0, got {edits}")
                        identity = 100.0 * max(0, alen - edits) / alen
                        tags = {"identity_method": "paf_nm", "NM": nm_raw}
                yield AlignmentRecord(
                    query_id=f[0],
                    target_id=f[5],
                    query_length=int(f[1]),
                    target_length=int(f[6]),
                    query_start=int(f[2]),
                    query_end=int(f[3]),
                    target_start=int(f[7]),
                    target_end=int(f[8]),
                    strand=Strand.PLUS if f[4] == "+" else Strand.MINUS,
                    identity=identity,
                    aligned_length=alen,
                    matches=nmatch,
                    mapq=int(f[11]),
                    score=float_or_none(as_raw),
                    is_primary=is_primary,
                    is_supplementary=has_sa,
                    tags=tags,
                )
            except (TypeError, ValueError) as exc:
                raise _err(f"invalid PAF row: {exc}", path, i, line) from exc


class _FastKmaAdapter(_kma.KmaAdapter):
    """KMA adapter supporting prebuilt ``external_db`` prefixes without re-indexing."""

    def plan_align(
        self, request: AlignRequest, index: IndexRef | None, ctx: PlanContext
    ) -> AlignPlan:
        ext_db = request.params.get("external_db")
        if ext_db is None:
            return super().plan_align(request, index, ctx)
        if index is not None:
            raise UnsupportedFeatureError(
                "params['external_db'] and a gseek index are mutually exclusive",
                context={"external_db": str(ext_db)},
            )
        self.check_align_request(request)
        params = _kma._validate_align_params(
            {k: v for k, v in request.params.items() if k != "external_db"}
        )
        kind = request.resolved_query_kind
        if request.paired and kind is not InputKind.FASTQ:
            raise UnsupportedFeatureError(
                "KMA paired mode requires FASTQ inputs", context={"input": kind.value}
            )
        out, db = ctx.path("out"), str(Path(str(ext_db)).resolve())
        argv = [
            "kma",
            "-t_db",
            db,
            "-o",
            str(out),
            "-tmp",
            f"{out.parent}/",
            "-t",
            str(max(1, request.threads)),
        ]
        qs = [str(p.resolve()) for p in request.query[: 2 if request.paired else 1]]
        argv += ["-ipe", *qs] if request.paired else ["-i", *qs]
        argv.append("-asm" if kind is InputKind.FASTA else "-ill")
        if kind is not InputKind.FASTA and params.get("mem_mode"):
            argv.append("-mem_mode")
        return _file_plan(argv, "kma align", request.timeout_s, out.with_suffix(".res"))


class _FastMummerAdapter(_mummer.MummerAdapter):
    """MUMmer4 adapter avoiding per-sample target FASTA copies on direct inputs."""

    def plan_align(
        self, request: AlignRequest, index: IndexRef | None, ctx: PlanContext
    ) -> AlignPlan:
        if not _is_direct(request, index):
            return super().plan_align(request, index, ctx)
        self.check_align_request(request)
        params = _mummer._validated_params(request.params)
        prefix = ctx.path("nucmer")
        delta = prefix.with_suffix(".delta")
        nucmer_argv: list[str] = ["nucmer"]
        if bool(params.get("maxmatch", True)):
            nucmer_argv.append("--maxmatch")
        nucmer_argv.extend(
            [
                "-c",
                str(params.get("min_cluster", _mummer._DEFAULT_MIN_CLUSTER)),
                "-l",
                str(params.get("min_match", _mummer._DEFAULT_MIN_MATCH)),
            ]
        )
        if request.threads > 1:
            nucmer_argv.extend(["-t", str(request.threads)])
        nucmer_argv.extend(
            [
                "-p",
                str(prefix),
                str(request.target[0].resolve()),
                str(request.query[0].resolve()),
            ]
        )
        coords_argv = ("show-coords", "-rcl", "-T", str(delta))
        return AlignPlan(
            commands=(
                CommandPlan(
                    argv=tuple(nucmer_argv),
                    label="nucmer align",
                    timeout_s=request.timeout_s,
                ),
                CommandPlan(
                    argv=coords_argv,
                    label="show-coords",
                    timeout_s=request.timeout_s,
                ),
            ),
            stream=True,
        )


class _LiveEnvExecutor(Executor):
    """Executor reading ``os.environ`` dynamically instead of snapshotting at import."""

    def __init__(
        self, *, base_env: Mapping[str, str] | None = None, **kwargs: Any
    ) -> None:
        self._fixed_base_env: dict[str, str] | None = (
            None if base_env is None else dict(base_env)
        )
        super().__init__(base_env={} if base_env is None else base_env, **kwargs)

    @property
    def base_env(self) -> dict[str, str]:
        if self._fixed_base_env is not None:
            return self._fixed_base_env
        return dict(os.environ)

    @base_env.setter
    def base_env(self, value: Mapping[str, str]) -> None:
        if self._fixed_base_env is not None or value:
            self._fixed_base_env = dict(value)


def _env_snapshot() -> tuple[tuple[str, str], ...]:
    return tuple(sorted(os.environ.items()))


_BLAST, _MM2, _KMA, _MUMMER, _STROBEALIGN, _MINIBWA = (
    _FastBlastAdapter(),
    _FastMinimap2Adapter(),
    _FastKmaAdapter(),
    _FastMummerAdapter(),
    _StrobealignAdapter(),
    _MinibwaAdapter(),
)
_NO_INDEX: IndexStore = IndexStore(enabled=False)
_EXECUTOR: Executor = _LiveEnvExecutor()
_RESOLVER_LOCK = threading.Lock()
_CACHED_RESOLVER_ENV: tuple[tuple[str, str], ...] | None = None
_CACHED_RESOLVER: ToolResolver | None = None
_BOUND_LOCK = threading.Lock()
_BOUND_EXECUTORS: weakref.WeakKeyDictionary[ToolResolver, dict[type[Any], Executor]] = (
    weakref.WeakKeyDictionary()
)


def fast_blast_adapter() -> _FastBlastAdapter:
    return _BLAST


def fast_minimap2_adapter() -> _FastMinimap2Adapter:
    return _MM2


def fast_kma_adapter() -> _FastKmaAdapter:
    return _KMA


def fast_mummer_adapter() -> _FastMummerAdapter:
    return _MUMMER


def fast_strobealign_adapter() -> BaseAdapter:
    """Return the shared strobealign adapter (gseek native or compat shim)."""
    return _STROBEALIGN


def fast_minibwa_adapter() -> BaseAdapter:
    """Return the shared minibwa adapter (gseek native or compat shim)."""
    return _MINIBWA


def disabled_index_store() -> IndexStore:
    return _NO_INDEX


def shared_executor() -> Executor:
    return _EXECUTOR


def tool_resolver() -> ToolResolver:
    """Cache external-binary probes for the current ``os.environ`` snapshot."""
    global _CACHED_RESOLVER_ENV, _CACHED_RESOLVER
    snapshot = _env_snapshot()
    with _RESOLVER_LOCK:
        if _CACHED_RESOLVER is not None and snapshot == _CACHED_RESOLVER_ENV:
            return _CACHED_RESOLVER
        resolver = ToolResolver(env=dict(snapshot), executor=_EXECUTOR)
        _CACHED_RESOLVER_ENV = snapshot
        _CACHED_RESOLVER = resolver
        return resolver


def bound_executor(adapter: AlignmentAdapter, resolver: ToolResolver) -> Executor:
    """Probe *adapter* once per resolver and cache its path-bound Executor."""
    adapter_type = type(adapter)
    with _BOUND_LOCK:
        per_adapter = _BOUND_EXECUTORS.get(resolver)
        if per_adapter is not None and adapter_type in per_adapter:
            return per_adapter[adapter_type]
        probe = adapter.probe(resolver, strict=True, include_optional=False)
        bound = _EXECUTOR.with_tool_paths(
            {tool.name: tool.path for tool in probe.tools if tool.path is not None}
        )
        _BOUND_EXECUTORS.setdefault(resolver, {})[adapter_type] = bound
        return bound


@contextlib.contextmanager
def run_adapter_plan(
    adapter: AlignmentAdapter,
    request: AlignRequest,
    resolver: ToolResolver,
) -> Iterator[Path]:
    """Plan and execute *adapter* via gseek, yielding its primary output file."""
    exec_ = bound_executor(adapter, resolver)
    tmp_root = os.getenv("GMLST_TMPDIR") or None
    if tmp_root is not None:
        Path(tmp_root).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=f"gseek-{adapter.spec.name}-", dir=tmp_root
    ) as tmp:
        ctx = PlanContext(workspace=Path(tmp), threads=request.threads)
        plan = adapter.plan_align(request, None, ctx)
        for cmd in plan.commands:
            exec_.run(cmd)
        if not plan.result_files:
            raise RuntimeError(
                f"gseek adapter {adapter.spec.name!r} produced no result file"
            )
        yield plan.result_files[0]
