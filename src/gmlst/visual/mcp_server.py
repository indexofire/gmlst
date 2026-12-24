"""Zero-dependency JSON-RPC 2.0 MCP stdio server for ``gmlst visual``.

Exposes stateful MST / clustering / metadata / allele-diff exploration and
declarative publication-grade SVG/PNG rendering (with multimodal ``image/png``
content blocks for AI agent visual self-inspection) plus bidirectional
``gmlst_session.json`` handoff with ``gmlst visual web``.
"""

from __future__ import annotations

import base64
import json
import sys
from enum import StrEnum
from pathlib import Path
from typing import TYPE_CHECKING, Any, TextIO

from gmlst import __version__

if TYPE_CHECKING:
    from gmlst.visual.session import VisualSessionStore

PROTOCOL_VERSION = "2025-06-18"
MCP_PROTOCOL_VERSION = PROTOCOL_VERSION

# Lightweight copies of schema-only constants so importing the MCP server
# and serving initialize/ping/tools/list never loads Flask, NumPy, or Numba.
_VALID_MST_METHODS: tuple[str, ...] = (
    "edmonds",
    "grapetree_v2",
    "grapetree_classic",
)
_COLOR_SCHEME_NAMES: tuple[str, ...] = (
    "default",
    "pastel",
    "vivid",
    "warm",
    "cool",
)
_DEFAULT_VISUAL_OPTION_KEYS: tuple[str, ...] = (
    "analysis_view",
    "cluster_filter",
    "collapse_threshold",
    "collapsed_nodes",
    "color_by",
    "color_scheme",
    "custom_node_colors",
    "edge_length_mode",
    "edge_length_scale",
    "height",
    "hidden_legend_values",
    "hidden_node_ids",
    "label_mode",
    "layout_mode",
    "long_branch_mode",
    "long_branch_threshold",
    "manual_root_id",
    "max_weight",
    "node_label_field",
    "node_position_overrides",
    "node_scale",
    "scale_node_size",
    "shape_by",
    "show_directed_arrows",
    "show_edge_labels",
    "show_node_counts",
    "show_node_labels",
    "show_scale_bar",
    "show_svg_legend",
    "svg_legend_pos",
    "theme",
    "width",
)


class McpState(StrEnum):
    """Explicit MCP stdio lifecycle matching gside/gspec."""

    UNINITIALIZED = "uninitialized"
    INITIALIZED = "initialized"
    READY = "ready"
    CLOSED = "closed"


TOOL_DEFINITIONS: list[dict[str, Any]] = [
    {
        "name": "visual_open_session",
        "description": (
            "Load an MLST/cgMLST/tgMLST profile TSV/CSV (plus optional metadata TSV, "
            "allele FASTA, or a saved gmlst_session.json from gmlst visual web) into "
            "a stateful in-memory session and build the initial MST summary."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "profile_path": {
                    "type": "string",
                    "description": "Path to profile TSV/CSV file.",
                },
                "tsv_text": {
                    "type": "string",
                    "description": (
                        "Inline profile TSV/CSV text (alternative to profile_path)."
                    ),
                },
                "metadata_path": {
                    "type": "string",
                    "description": "Optional path to metadata TSV/CSV file.",
                },
                "metadata_text": {
                    "type": "string",
                    "description": "Optional inline metadata TSV/CSV text.",
                },
                "allele_fasta_path": {
                    "type": "string",
                    "description": (
                        "Optional path to allele FASTA for base-level SNP diffs."
                    ),
                },
                "session_json_path": {
                    "type": "string",
                    "description": (
                        "Path to a gmlst_session.json exported from gmlst visual web."
                    ),
                },
                "method": {
                    "type": "string",
                    "enum": list(_VALID_MST_METHODS),
                    "default": "grapetree_classic",
                },
                "cluster_threshold": {
                    "type": "integer",
                    "minimum": 0,
                    "default": 1,
                },
                "include_missing": {"type": "boolean", "default": False},
                "multicopy_as_missing": {"type": "boolean", "default": False},
                "aggregate_profiles": {"type": "boolean", "default": True},
                "force_large": {"type": "boolean", "default": False},
            },
        },
    },
    {
        "name": "visual_build_mst",
        "description": (
            "Rebuild the MST and outbreak clusters on an existing session with updated "
            "tree algorithm, cluster threshold, missing-allele policy, or aggregation."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["session_id"],
            "properties": {
                "session_id": {"type": "string"},
                "method": {"type": "string", "enum": list(_VALID_MST_METHODS)},
                "cluster_threshold": {"type": "integer", "minimum": 0},
                "include_missing": {"type": "boolean"},
                "multicopy_as_missing": {"type": "boolean"},
                "aggregate_profiles": {"type": "boolean"},
            },
        },
    },
    {
        "name": "visual_inspect",
        "description": (
            "Drill down into a visual session without flooding context: inspect "
            "'summary', 'clusters', 'hiercc' (multi-threshold HC0/HC2/HC5/HC10/HC20/"
            "HC50 assignments), 'nodes' (node_id + layout coordinates for "
            "rooting/coloring/dragging), 'sample' (metadata + paginated alleles), "
            "'pair_diff' (exact locus & optional SNP sequence alignment between two "
            "samples), 'matrix' (pairwise distance pairs), or 'heatmap' (loci)."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["session_id", "target"],
            "properties": {
                "session_id": {"type": "string"},
                "target": {
                    "type": "string",
                    "enum": [
                        "summary",
                        "clusters",
                        "hiercc",
                        "nodes",
                        "sample",
                        "pair_diff",
                        "matrix",
                        "heatmap",
                    ],
                },
                "hc_thresholds": {
                    "type": "array",
                    "items": {"type": "integer", "minimum": 0},
                    "description": (
                        "Optional distance thresholds for target='hiercc' "
                        "(default [0, 2, 5, 10, 20, 50])."
                    ),
                },
                "sample_id": {"type": "string"},
                "query": {"type": "string"},
                "allele_query": {"type": "string"},
                "allele_status": {
                    "type": "string",
                    "enum": ["all", "called", "missing"],
                    "default": "all",
                },
                "left_label": {"type": "string"},
                "right_label": {"type": "string"},
                "scheme_id": {"type": "string"},
                "focus_locus": {"type": "string"},
                "threshold": {"type": "integer", "minimum": 0},
                "cluster_id": {"type": "integer"},
                "locus_query": {"type": "string"},
                "polymorphic_only": {"type": "boolean", "default": True},
                "limit": {"type": "integer", "minimum": 1, "default": 100},
                "offset": {"type": "integer", "minimum": 0, "default": 0},
            },
        },
    },
    {
        "name": "visual_configure",
        "description": (
            "Update visual layout and styling options on a session (1:1 aligned with "
            "gmlst visual web: layout_mode, color_by, color_scheme, shape_by, "
            "edge_length_mode, edge_length_scale, long_branch_mode/threshold, "
            "max_weight, show_node_labels, node_label_field, label_mode, "
            "show_edge_labels, show_directed_arrows, show_svg_legend, svg_legend_pos, "
            "manual_root_id, cluster_filter, custom_node_colors, "
            "node_position_overrides, theme, width, height)."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["session_id", "options"],
            "properties": {
                "session_id": {"type": "string"},
                "options": {
                    "type": "object",
                    "description": (
                        "Partial map of visual options. Supported keys: "
                        + ", ".join(_DEFAULT_VISUAL_OPTION_KEYS)
                        + ". Color schemes: "
                        + ", ".join(_COLOR_SCHEME_NAMES)
                    ),
                },
            },
        },
    },
    {
        "name": "visual_render",
        "description": (
            "Render the current MST view (including metadata colors, pie hubs, shapes, "
            "scale bar, and in-graph SVG legend) to SVG or PNG. When format='png' and "
            "include_image=true, returns an MCP image/png block so multimodal agents "
            "can visually inspect the figure and refine styling iteratively."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["session_id"],
            "properties": {
                "session_id": {"type": "string"},
                "format": {
                    "type": "string",
                    "enum": ["png", "svg"],
                    "default": "png",
                },
                "output_path": {
                    "type": "string",
                    "description": (
                        "Optional file path to save the rendered SVG or PNG."
                    ),
                },
                "scale": {
                    "type": "number",
                    "minimum": 0.5,
                    "maximum": 4.0,
                    "default": 2.0,
                },
                "include_image": {
                    "type": "boolean",
                    "default": True,
                    "description": (
                        "Attach base64 image/png content block when format='png'."
                    ),
                },
                "include_svg_text": {
                    "type": "boolean",
                    "default": False,
                    "description": (
                        "Include raw SVG markup inside JSON response when format='svg'."
                    ),
                },
            },
        },
    },
    {
        "name": "visual_export",
        "description": (
            "Export session artifacts: 'session_json' (directly importable in gmlst "
            "visual web for human handoff), 'newick', 'graph_json', 'table_tsv', "
            "or 'hiercc_tsv'."
        ),
        "inputSchema": {
            "type": "object",
            "required": ["session_id", "kind"],
            "properties": {
                "session_id": {"type": "string"},
                "kind": {
                    "type": "string",
                    "enum": [
                        "session_json",
                        "newick",
                        "graph_json",
                        "table_tsv",
                        "hiercc_tsv",
                    ],
                },
                "output_path": {
                    "type": "string",
                    "description": "Optional path to write the exported artifact.",
                },
                "include_content": {
                    "type": "boolean",
                    "default": False,
                    "description": (
                        "Return exported text inline "
                        "(auto-enabled if output_path is omitted)."
                    ),
                },
            },
        },
    },
    {
        "name": "visual_list_sessions",
        "description": "List all active in-memory visual analysis sessions.",
        "inputSchema": {"type": "object", "properties": {}},
    },
    {
        "name": "visual_close_session",
        "description": "Close an active visual session and release its memory.",
        "inputSchema": {
            "type": "object",
            "required": ["session_id"],
            "properties": {"session_id": {"type": "string"}},
        },
    },
]


_TOOL_NAMES: frozenset[str] = frozenset(t["name"] for t in TOOL_DEFINITIONS)


class VisualMcpServer:
    """Stateful MCP JSON-RPC 2.0 server for ``gmlst``."""

    def __init__(
        self,
        store: VisualSessionStore | None = None,
        *,
        max_sessions: int = 16,
    ) -> None:
        self._store = store
        self._max_sessions = max_sessions
        self.state = McpState.UNINITIALIZED
        self.protocol_version = PROTOCOL_VERSION

    @property
    def store(self) -> VisualSessionStore:
        """Lazily instantiate the session store on first tool execution."""
        if self._store is None:
            from gmlst.visual.session import VisualSessionStore

            self._store = VisualSessionStore(max_sessions=self._max_sessions)
        return self._store

    @store.setter
    def store(self, value: VisualSessionStore) -> None:
        self._store = value

    def close(self) -> None:
        self.state = McpState.CLOSED

    def handle_message(self, message: dict[str, Any]) -> dict[str, Any] | None:
        """Process one JSON-RPC 2.0 request/notification and return response or None."""
        has_id = "id" in message
        msg_id = message.get("id")
        method = message.get("method")
        raw_params = message.get("params")

        # Notifications carry no id and expect no reply
        if not has_id:
            if method == "notifications/initialized":
                self.state = McpState.READY
            return None

        if not isinstance(method, str):
            return _jsonrpc_error(
                msg_id, -32600, "invalid request: method must be a string"
            )
        if raw_params is not None and not isinstance(raw_params, dict):
            return _jsonrpc_error(
                msg_id, -32602, "invalid request: params must be an object"
            )
        params: dict[str, Any] = raw_params or {}

        try:
            if method == "initialize":
                raw_ver = params.get("protocolVersion")
                requested = raw_ver if isinstance(raw_ver, str) else ""
                negotiated = requested or PROTOCOL_VERSION
                self.protocol_version = negotiated
                self.state = McpState.INITIALIZED
                return _jsonrpc_ok(
                    msg_id,
                    {
                        "protocolVersion": negotiated,
                        "capabilities": {"tools": {}},
                        "serverInfo": {
                            "name": "gmlst",
                            "version": __version__,
                        },
                    },
                )
            if method == "ping":
                return _jsonrpc_ok(msg_id, {})
            if method == "tools/list":
                return _jsonrpc_ok(msg_id, {"tools": TOOL_DEFINITIONS})
            if method == "tools/call":
                raw_name = params.get("name")
                name = raw_name if isinstance(raw_name, str) else ""
                raw_args = params.get("arguments")
                if raw_args is not None and not isinstance(raw_args, dict):
                    return _jsonrpc_error(msg_id, -32602, "invalid tools/call params")
                if name not in _TOOL_NAMES:
                    return _jsonrpc_error(
                        msg_id, -32602, f"unknown tool: {name or '(none)'}"
                    )
                result = self._call_tool(name, raw_args or {})
                return _jsonrpc_ok(msg_id, result)
            return _jsonrpc_error(msg_id, -32601, f"method not found: {method}")
        except Exception as exc:
            return _jsonrpc_error(msg_id, -32603, str(exc))

    def _call_tool(self, name: str, args: dict[str, Any]) -> dict[str, Any]:
        try:
            if name == "visual_open_session":
                session = self.store.open_session(
                    profile_path=args.get("profile_path"),
                    tsv_text=args.get("tsv_text"),
                    metadata_path=args.get("metadata_path"),
                    metadata_text=args.get("metadata_text"),
                    allele_fasta_path=args.get("allele_fasta_path"),
                    session_json_path=args.get("session_json_path"),
                    method=str(args.get("method", "grapetree_classic")),
                    cluster_threshold=int(args.get("cluster_threshold", 1)),
                    include_missing=bool(args.get("include_missing", False)),
                    multicopy_as_missing=bool(args.get("multicopy_as_missing", False)),
                    aggregate_profiles=bool(args.get("aggregate_profiles", True)),
                    force_large=bool(args.get("force_large", False)),
                )
                payload = {
                    **session.mst_summary(),
                    "options": dict(session.options),
                }
                return _tool_ok(payload)

            if name == "visual_build_mst":
                session = self.store.get(str(args["session_id"]))
                summary = session.build_mst(
                    method=args.get("method"),
                    cluster_threshold=args.get("cluster_threshold"),
                    include_missing=args.get("include_missing"),
                    multicopy_as_missing=args.get("multicopy_as_missing"),
                    aggregate_profiles=args.get("aggregate_profiles"),
                )
                return _tool_ok(summary)

            if name == "visual_inspect":
                session = self.store.get(str(args["session_id"]))
                target = str(args.get("target", ""))
                if target == "summary":
                    return _tool_ok(session.mst_summary())
                if target == "clusters":
                    return _tool_ok(
                        session.inspect_clusters(limit=int(args.get("limit", 50)))
                    )
                if target == "hiercc":
                    return _tool_ok(
                        session.inspect_hiercc(
                            thresholds=args.get("hc_thresholds"),
                            query=str(args.get("query", "")),
                            limit=int(args.get("limit", 100)),
                            offset=int(args.get("offset", 0)),
                        )
                    )
                if target == "nodes":
                    return _tool_ok(
                        session.inspect_nodes(
                            cluster_id=args.get("cluster_id"),
                            query=str(args.get("query", "")),
                            limit=int(args.get("limit", 100)),
                            offset=int(args.get("offset", 0)),
                        )
                    )
                if target == "sample":
                    sample_id = str(args.get("sample_id", ""))
                    if not sample_id:
                        raise ValueError("sample_id is required for target='sample'")
                    return _tool_ok(
                        session.inspect_sample(
                            sample_id,
                            allele_query=str(args.get("allele_query", "")),
                            allele_status=str(args.get("allele_status", "all")),
                            limit=int(args.get("limit", 100)),
                            offset=int(args.get("offset", 0)),
                        )
                    )
                if target == "pair_diff":
                    left = str(args.get("left_label", ""))
                    right = str(args.get("right_label", ""))
                    if not left or not right:
                        raise ValueError(
                            "left_label and right_label are required "
                            "for target='pair_diff'"
                        )
                    return _tool_ok(
                        session.inspect_pair_diff(
                            left,
                            right,
                            scheme_id=str(args.get("scheme_id", "")),
                            focus_locus=str(args.get("focus_locus", "")),
                            max_differences=int(args.get("limit", 100)),
                        )
                    )
                if target == "matrix":
                    return _tool_ok(
                        session.inspect_matrix(
                            threshold=args.get("threshold"),
                            cluster_id=args.get("cluster_id"),
                            max_pairs=int(args.get("limit", 100)),
                        )
                    )
                if target == "heatmap":
                    return _tool_ok(
                        session.inspect_heatmap(
                            locus_query=str(args.get("locus_query", "")),
                            polymorphic_only=bool(args.get("polymorphic_only", True)),
                            max_loci=int(args.get("limit", 40)),
                        )
                    )
                raise ValueError(f"Unsupported inspect target: {target!r}")

            if name == "visual_configure":
                session = self.store.get(str(args["session_id"]))
                opts = session.configure(args.get("options") or {})
                return _tool_ok({"session_id": session.session_id, "options": opts})

            if name == "visual_render":
                session = self.store.get(str(args["session_id"]))
                fmt = str(args.get("format", "png")).lower()
                out_raw = args.get("output_path")
                out_path = Path(str(out_raw)) if out_raw else None
                scale = float(args.get("scale", 2.0))
                include_image = bool(args.get("include_image", True))
                include_svg_text = bool(args.get("include_svg_text", False))

                svg_text, png_bytes, meta = session.render(
                    fmt=fmt, output_path=out_path, scale=scale
                )
                result_data: dict[str, Any] = {
                    "session_id": session.session_id,
                    "format": fmt,
                    **meta,
                }
                if fmt == "svg" and (include_svg_text or out_path is None):
                    result_data["svg"] = svg_text

                content: list[dict[str, Any]] = [
                    {
                        "type": "text",
                        "text": json.dumps(result_data, ensure_ascii=False, indent=2),
                    }
                ]
                if fmt == "png" and png_bytes is not None and include_image:
                    content.append(
                        {
                            "type": "image",
                            "data": base64.b64encode(png_bytes).decode("ascii"),
                            "mimeType": "image/png",
                        }
                    )
                return {"content": content, "isError": False}

            if name == "visual_export":
                session = self.store.get(str(args["session_id"]))
                kind = str(args.get("kind", "session_json"))
                out_raw = args.get("output_path")
                out_path = Path(str(out_raw)) if out_raw else None
                include_content = bool(args.get("include_content", out_path is None))
                text, info = session.export(kind, output_path=out_path)
                if include_content:
                    info["content"] = text
                return _tool_ok(info)

            if name == "visual_list_sessions":
                return _tool_ok({"sessions": self.store.list_sessions()})

            if name == "visual_close_session":
                sid = str(args["session_id"])
                closed = self.store.close(sid)
                return _tool_ok({"session_id": sid, "closed": closed})

            raise ValueError(f"Unknown tool: {name!r}")
        except Exception as exc:
            return {
                "content": [{"type": "text", "text": f"{type(exc).__name__}: {exc}"}],
                "isError": True,
            }

    def serve_stdio(
        self,
        stdin: TextIO | None = None,
        stdout: TextIO | None = None,
    ) -> None:
        """Run the blocking MCP JSON-RPC 2.0 stdio loop until EOF."""
        in_stream = stdin or sys.stdin
        out_stream = stdout or sys.stdout
        raw_in_candidate: Any = getattr(in_stream, "buffer", None)
        raw_in: Any = (
            raw_in_candidate
            if raw_in_candidate is not None
            and hasattr(raw_in_candidate, "readline")
            and hasattr(raw_in_candidate, "read")
            else None
        )

        try:
            while True:
                if raw_in is not None:
                    raw_bytes = raw_in.readline()
                    if not raw_bytes:
                        break
                    stripped_bytes = raw_bytes.strip()
                    if not stripped_bytes:
                        continue

                    if stripped_bytes.lower().startswith(b"content-length:"):
                        try:
                            length = int(stripped_bytes.split(b":", 1)[1].strip())
                        except ValueError:
                            continue
                        if length <= 0:
                            continue
                        while True:
                            hdr_bytes = raw_in.readline()
                            if not hdr_bytes or hdr_bytes.strip() == b"":
                                break
                        body_bytes = _read_exact_bytes(raw_in, length)
                        if len(body_bytes) < length:
                            break
                        try:
                            payload_text = body_bytes.decode("utf-8")
                        except UnicodeDecodeError:
                            continue
                        use_framing = True
                    else:
                        try:
                            payload_text = stripped_bytes.decode("utf-8")
                        except UnicodeDecodeError:
                            continue
                        use_framing = False
                else:
                    raw_line = in_stream.readline()
                    if not raw_line:
                        break
                    stripped = raw_line.strip()
                    if not stripped:
                        continue

                    # Support optional Content-Length framing as well as NDJSON
                    if stripped.lower().startswith("content-length:"):
                        try:
                            length = int(stripped.split(":", 1)[1].strip())
                        except ValueError:
                            continue
                        if length <= 0:
                            continue
                        while True:
                            hdr = in_stream.readline()
                            if not hdr or hdr.strip() == "":
                                break
                        body = _read_exact_utf8_bytes_text(in_stream, length)
                        if not body:
                            break
                        payload_text = body
                        use_framing = True
                    else:
                        payload_text = stripped
                        use_framing = False

                try:
                    message = json.loads(payload_text)
                except json.JSONDecodeError:
                    # Match gside/gspec robustness: ignore non-JSON noise lines
                    continue

                if not isinstance(message, dict):
                    continue

                response = self.handle_message(message)
                if response is not None:
                    _write_message(out_stream, response, framed=use_framing)
        finally:
            self.close()


def _read_exact_bytes(stream: Any, byte_length: int) -> bytes:
    """Read *byte_length* bytes (or until EOF) from a binary stream."""
    if byte_length <= 0:
        return b""
    chunks: list[bytes] = []
    remaining = byte_length
    while remaining > 0:
        chunk = stream.read(remaining)
        if not chunk:
            break
        chunks.append(chunk)
        remaining -= len(chunk)
    return b"".join(chunks)


def _read_exact_utf8_bytes_text(stream: TextIO, byte_length: int) -> str:
    """Read *byte_length* UTF-8 bytes worth of characters from a text stream."""
    if byte_length <= 0:
        return ""
    chunks: list[str] = []
    remaining = byte_length
    while remaining > 0:
        ch = stream.read(1)
        if not ch:
            break
        chunks.append(ch)
        remaining -= len(ch.encode("utf-8"))
    return "".join(chunks)


def _jsonrpc_ok(msg_id: Any, result: dict[str, Any]) -> dict[str, Any]:
    return {"jsonrpc": "2.0", "id": msg_id, "result": result}


def _jsonrpc_error(msg_id: Any, code: int, message: str) -> dict[str, Any]:
    return {
        "jsonrpc": "2.0",
        "id": msg_id,
        "error": {"code": code, "message": message},
    }


def _tool_ok(payload: dict[str, Any]) -> dict[str, Any]:
    return {
        "content": [
            {"type": "text", "text": json.dumps(payload, ensure_ascii=False, indent=2)}
        ],
        "isError": False,
    }


def _write_message(stream: TextIO, payload: dict[str, Any], *, framed: bool) -> None:
    encoded = json.dumps(payload, separators=(",", ":"), ensure_ascii=False)
    encoded_bytes = encoded.encode("utf-8")
    raw_out = getattr(stream, "buffer", None)
    if raw_out is not None and hasattr(raw_out, "write"):
        stream.flush()
        if framed:
            header = f"Content-Length: {len(encoded_bytes)}\r\n\r\n".encode("ascii")
            raw_out.write(header + encoded_bytes)
        else:
            raw_out.write(encoded_bytes + b"\n")
        raw_out.flush()
        return

    if framed:
        stream.write(f"Content-Length: {len(encoded_bytes)}\r\n\r\n{encoded}")
    else:
        stream.write(encoded + "\n")
    stream.flush()


def main() -> None:
    """``gmlst-mcp`` console script entrypoint."""
    VisualMcpServer().serve_stdio()


if __name__ == "__main__":
    main()
