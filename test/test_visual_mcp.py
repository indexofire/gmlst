"""End-to-end tests for the stateful gmlst visual MCP stdio server."""

from __future__ import annotations

import base64
import io
import json
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from gmlst.cli import main
from gmlst.visual.mcp_server import PROTOCOL_VERSION, McpState, VisualMcpServer

PROFILE_TSV = (
    "FILE\tST\tlocA\tlocB\tlocC\tlocD\n"
    "S1\t11\t1\t1\t1\t1\n"
    "S2\t11\t1\t1\t2\t1\n"
    "S3\t11\t1\t-\t2\t1\n"
    "S4\t19\t5\t6\t7\t8\n"
)

META_TSV = (
    "ID\tRegion\tHost\n"
    "S1\tNorth\tHuman\n"
    "S2\tNorth\tHuman\n"
    "S3\tSouth\tFood\n"
    "S4\tWest\tEnv\n"
)


def _call_tool(
    server: VisualMcpServer,
    req_id: int,
    name: str,
    arguments: dict[str, Any],
) -> dict[str, Any]:
    resp = server.handle_message(
        {
            "jsonrpc": "2.0",
            "id": req_id,
            "method": "tools/call",
            "params": {"name": name, "arguments": arguments},
        }
    )
    assert resp is not None
    assert "result" in resp, resp
    return resp["result"]


def _json_text(tool_result: dict[str, Any]) -> dict[str, Any]:
    assert tool_result["isError"] is False, tool_result
    return json.loads(tool_result["content"][0]["text"])


def test_mcp_protocol_handshake_and_full_visual_workflow(tmp_path: Path) -> None:
    server = VisualMcpServer()

    # 1) initialize + initialized notification + ping + tools/list
    assert server.state == McpState.UNINITIALIZED
    init_resp = server.handle_message(
        {
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {"protocolVersion": PROTOCOL_VERSION},
        }
    )
    assert init_resp is not None
    assert init_resp["result"]["protocolVersion"] == "2025-06-18"
    assert init_resp["result"]["capabilities"] == {"tools": {}}
    assert init_resp["result"]["serverInfo"]["name"] == "gmlst"
    assert server.state == McpState.INITIALIZED

    notif = server.handle_message(
        {"jsonrpc": "2.0", "method": "notifications/initialized"}
    )
    assert notif is None
    assert server.state == McpState.READY

    ping = server.handle_message({"jsonrpc": "2.0", "id": 2, "method": "ping"})
    assert ping is not None and ping["result"] == {}

    tools_resp = server.handle_message(
        {"jsonrpc": "2.0", "id": 3, "method": "tools/list"}
    )
    assert tools_resp is not None
    tool_names = {t["name"] for t in tools_resp["result"]["tools"]}
    assert {
        "visual_open_session",
        "visual_build_mst",
        "visual_inspect",
        "visual_configure",
        "visual_render",
        "visual_export",
        "visual_list_sessions",
        "visual_close_session",
    }.issubset(tool_names)

    # 2) Open session from files
    profile_path = tmp_path / "profile.tsv"
    meta_path = tmp_path / "meta.tsv"
    profile_path.write_text(PROFILE_TSV, encoding="utf-8")
    meta_path.write_text(META_TSV, encoding="utf-8")

    opened = _json_text(
        _call_tool(
            server,
            4,
            "visual_open_session",
            {
                "profile_path": str(profile_path),
                "metadata_path": str(meta_path),
                "cluster_threshold": 1,
            },
        )
    )
    sid = opened["session_id"]
    assert opened["sample_count"] == 4
    assert opened["locus_count"] == 4
    assert "Region" in opened["metadata_fields"]

    # 3) Rebuild MST with threshold=2
    rebuilt = _json_text(
        _call_tool(
            server,
            5,
            "visual_build_mst",
            {"session_id": sid, "cluster_threshold": 2, "method": "grapetree_v2"},
        )
    )
    assert rebuilt["method"] == "grapetree_v2"
    assert rebuilt["cluster_threshold"] == 2

    # 4) Inspect clusters, sample (with missing filter), pair_diff, matrix, heatmap
    clusters = _json_text(
        _call_tool(
            server, 6, "visual_inspect", {"session_id": sid, "target": "clusters"}
        )
    )
    assert clusters["total_clusters"] >= 1

    sample_info = _json_text(
        _call_tool(
            server,
            7,
            "visual_inspect",
            {
                "session_id": sid,
                "target": "sample",
                "sample_id": "S3",
                "allele_status": "missing",
            },
        )
    )
    assert sample_info["metadata"]["Region"] == "South"
    assert sample_info["profile_stats"]["missing_loci"] == 1
    assert sample_info["alleles"][0]["locus"] == "locB"

    pair_diff = _json_text(
        _call_tool(
            server,
            8,
            "visual_inspect",
            {
                "session_id": sid,
                "target": "pair_diff",
                "left_label": "S1",
                "right_label": "S2",
            },
        )
    )
    assert pair_diff["summary"]["distance"] == 1
    assert pair_diff["differences"][0]["locus"] == "locC"

    matrix_info = _json_text(
        _call_tool(
            server,
            9,
            "visual_inspect",
            {"session_id": sid, "target": "matrix", "threshold": 2},
        )
    )
    assert matrix_info["matching_pair_count"] >= 1
    assert "matrix" in matrix_info

    heatmap_info = _json_text(
        _call_tool(
            server,
            10,
            "visual_inspect",
            {"session_id": sid, "target": "heatmap", "polymorphic_only": True},
        )
    )
    assert heatmap_info["matching_loci_count"] == 4

    # 5) Configure styling
    cfg = _json_text(
        _call_tool(
            server,
            11,
            "visual_configure",
            {
                "session_id": sid,
                "options": {
                    "color_by": "Region",
                    "shape_by": "Host",
                    "long_branch_mode": "shorten",
                    "long_branch_threshold": 2,
                    "show_svg_legend": True,
                    "svg_legend_pos": {"x": 24, "y": 24},
                    "width": 960,
                    "height": 640,
                },
            },
        )
    )
    assert cfg["options"]["color_by"] == "Region"
    assert cfg["options"]["svg_legend_pos"] == {"x": 24, "y": 24}

    # 6) Render PNG with multimodal image/png content block + file output
    png_out = tmp_path / "mst.png"
    render_res = _call_tool(
        server,
        12,
        "visual_render",
        {
            "session_id": sid,
            "format": "png",
            "scale": 1.0,
            "output_path": str(png_out),
            "include_image": True,
        },
    )
    assert render_res["isError"] is False
    assert len(render_res["content"]) == 2
    assert render_res["content"][1]["type"] == "image"
    assert render_res["content"][1]["mimeType"] == "image/png"
    decoded_png = base64.b64decode(render_res["content"][1]["data"])
    assert decoded_png.startswith(b"\x89PNG")
    assert png_out.read_bytes() == decoded_png

    # 7) Export session_json + newick + table_tsv, then re-open session_json
    session_out = tmp_path / "handoff_session.json"
    exported = _json_text(
        _call_tool(
            server,
            13,
            "visual_export",
            {
                "session_id": sid,
                "kind": "session_json",
                "output_path": str(session_out),
            },
        )
    )
    assert Path(exported["output_path"]).exists()

    newick_export = _json_text(
        _call_tool(
            server,
            14,
            "visual_export",
            {"session_id": sid, "kind": "newick"},
        )
    )
    assert newick_export["content"].strip().endswith(";")

    reopened = _json_text(
        _call_tool(
            server,
            15,
            "visual_open_session",
            {"session_json_path": str(session_out)},
        )
    )
    assert reopened["options"]["color_by"] == "Region"
    assert reopened["options"]["svg_legend_pos"] == {"x": 24, "y": 24}

    # 8) List & close sessions
    listed = _json_text(_call_tool(server, 16, "visual_list_sessions", {}))
    assert len(listed["sessions"]) == 2

    closed = _json_text(
        _call_tool(server, 17, "visual_close_session", {"session_id": sid})
    )
    assert closed["closed"] is True

    # Invalid option reports clean isError=True without crashing
    err_res = _call_tool(
        server,
        18,
        "visual_configure",
        {"session_id": reopened["session_id"], "options": {"not_a_real_opt": 1}},
    )
    assert err_res["isError"] is True
    assert "Unknown visual option" in err_res["content"][0]["text"]

    # Unknown tool returns JSON-RPC -32602 (matching gside/gspec)
    unknown_resp = server.handle_message(
        {
            "jsonrpc": "2.0",
            "id": 19,
            "method": "tools/call",
            "params": {"name": "does_not_exist", "arguments": {}},
        }
    )
    assert unknown_resp is not None
    assert unknown_resp["error"]["code"] == -32602

    # Invalid frame with id returns -32600 / -32602
    bad_method = server.handle_message({"jsonrpc": "2.0", "id": 20, "method": 123})
    assert bad_method is not None and bad_method["error"]["code"] == -32600
    bad_params = server.handle_message(
        {"jsonrpc": "2.0", "id": 21, "method": "ping", "params": [1, 2]}
    )
    assert bad_params is not None and bad_params["error"]["code"] == -32602


def test_mcp_stdio_ndjson_noise_resilience_and_content_length_transports() -> None:
    server = VisualMcpServer()

    # Standard NDJSON stdio + non-JSON noise lines ignored silently
    in_buf = io.StringIO(
        "not json noise line\n"
        + json.dumps({"jsonrpc": "2.0", "id": 1, "method": "ping"})
        + "\n"
        + json.dumps({"jsonrpc": "2.0", "method": "notifications/initialized"})
        + "\n"
        + json.dumps({"jsonrpc": "2.0", "id": 2, "method": "tools/list"})
        + "\n"
    )
    out_buf = io.StringIO()
    server.serve_stdio(stdin=in_buf, stdout=out_buf)
    assert server.state == McpState.CLOSED
    raw_lines = [line for line in out_buf.getvalue().splitlines() if line.strip()]
    assert len(raw_lines) == 2
    assert ": " not in raw_lines[0]  # compact JSON matching gside/gspec
    lines = [json.loads(line) for line in raw_lines]
    assert lines[0]["id"] == 1
    assert lines[1]["id"] == 2

    # Content-Length framed stdio
    body = json.dumps({"jsonrpc": "2.0", "id": 9, "method": "ping"})
    framed_in = io.StringIO(
        f"Content-Length: {len(body.encode('utf-8'))}\r\n\r\n{body}"
    )
    framed_out = io.StringIO()
    server.serve_stdio(stdin=framed_in, stdout=framed_out)
    raw_out = framed_out.getvalue()
    assert raw_out.startswith("Content-Length:")
    assert json.loads(raw_out.split("\r\n\r\n", 1)[1])["id"] == 9


def test_mcp_content_length_utf8_multibyte_cjk_framing() -> None:
    """Content-Length framing counts UTF-8 bytes on both text and binary stdio."""
    cjk_tsv = "FILE\t地区\tL1\tL2\n样本甲\t北京\t1\t1\n样本乙\t上海\t1\t2\n"
    msg1 = json.dumps(
        {
            "jsonrpc": "2.0",
            "id": 101,
            "method": "tools/call",
            "params": {
                "name": "visual_open_session",
                "arguments": {"tsv_text": cjk_tsv},
            },
        },
        ensure_ascii=False,
    )
    msg2 = json.dumps({"jsonrpc": "2.0", "id": 102, "method": "ping"})

    def _frame_bytes(text: str) -> bytes:
        raw = text.encode("utf-8")
        return f"Content-Length: {len(raw)}\r\n\r\n".encode("ascii") + raw

    def _parse_framed_bytes(raw: bytes) -> list[dict[str, Any]]:
        messages: list[dict[str, Any]] = []
        pos = 0
        while pos < len(raw):
            sep = raw.index(b"\r\n\r\n", pos)
            header = raw[pos:sep].decode("ascii")
            assert header.lower().startswith("content-length:")
            length = int(header.split(":", 1)[1].strip())
            body_start = sep + 4
            body_end = body_start + length
            body_bytes = raw[body_start:body_end]
            assert len(body_bytes) == length
            messages.append(json.loads(body_bytes.decode("utf-8")))
            pos = body_end
        return messages

    framed_payload_bytes = _frame_bytes(msg1) + _frame_bytes(msg2)

    # 1) Binary-backed stdio (TextIOWrapper around BytesIO, mirroring real sys.stdin)
    bin_in = io.TextIOWrapper(io.BytesIO(framed_payload_bytes), encoding="utf-8")
    bin_out_raw = io.BytesIO()
    bin_out = io.TextIOWrapper(bin_out_raw, encoding="utf-8")
    VisualMcpServer().serve_stdio(stdin=bin_in, stdout=bin_out)
    bin_responses = _parse_framed_bytes(bin_out_raw.getvalue())
    assert [r["id"] for r in bin_responses] == [101, 102]
    opened_bin = _json_text(bin_responses[0]["result"])
    assert "地区" in opened_bin["metadata_fields"]

    # 2) Pure text stream (StringIO without .buffer)
    txt_in = io.StringIO(framed_payload_bytes.decode("utf-8"))
    txt_out = io.StringIO()
    VisualMcpServer().serve_stdio(stdin=txt_in, stdout=txt_out)
    txt_responses = _parse_framed_bytes(txt_out.getvalue().encode("utf-8"))
    assert [r["id"] for r in txt_responses] == [101, 102]
    opened_txt = _json_text(txt_responses[0]["result"])
    assert "地区" in opened_txt["metadata_fields"]


def test_visual_session_options_deep_copy_isolation() -> None:
    """Mutating nested option dicts on one session must not leak to others/defaults."""
    from gmlst.visual.session import DEFAULT_VISUAL_OPTIONS, VisualSessionStore

    store = VisualSessionStore()
    s1 = store.open_session(tsv_text=PROFILE_TSV, metadata_text=META_TSV)
    s2 = store.open_session(tsv_text=PROFILE_TSV, metadata_text=META_TSV)

    s1.options["custom_node_colors"]["0"] = "#ff0000"
    s1.options["node_position_overrides"]["0"] = {"x": 10, "y": 20}
    s1.options["hidden_node_ids"]["0"] = True
    s1.options["hidden_legend_values"]["North"] = True

    for key in (
        "custom_node_colors",
        "node_position_overrides",
        "hidden_node_ids",
        "hidden_legend_values",
    ):
        assert s2.options[key] == {}
        assert DEFAULT_VISUAL_OPTIONS[key] == {}

    patch: dict[str, Any] = {
        "custom_node_colors": {"1": "#00ff00"},
        "svg_legend_pos": {"x": 12, "y": 34},
    }
    returned = s2.configure(patch)
    patch["custom_node_colors"]["1"] = "#0000ff"
    patch["svg_legend_pos"]["x"] = 999
    returned["custom_node_colors"]["2"] = "#123456"

    assert s2.options["custom_node_colors"] == {"1": "#00ff00"}
    assert s2.options["svg_legend_pos"] == {"x": 12, "y": 34}


def test_cli_visual_mcp_and_top_level_mcp_help() -> None:
    runner = CliRunner()
    res_visual = runner.invoke(main, ["visual", "mcp", "--help"])
    assert res_visual.exit_code == 0
    assert "--max-sessions" in res_visual.output

    res_top = runner.invoke(main, ["mcp", "--help"])
    assert res_top.exit_code == 0
    assert "--max-sessions" in res_top.output


def test_visual_session_recluster_cache_layout_cache_heap_matrix_and_nodes_mcp(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from gmlst.visual import render_svg as render_svg_mod
    from gmlst.visual import session as session_mod

    build_calls = 0
    orig_build = session_mod.build_mst_from_tsv

    def _counting_build(*args: Any, **kwargs: Any) -> Any:
        nonlocal build_calls
        build_calls += 1
        return orig_build(*args, **kwargs)

    monkeypatch.setattr(session_mod, "build_mst_from_tsv", _counting_build)

    server = VisualMcpServer()
    opened = _json_text(
        server._call_tool(
            "visual_open_session",
            {
                "tsv_text": PROFILE_TSV,
                "metadata_text": META_TSV,
                "cluster_threshold": 0,
            },
        )
    )
    sid = opened["session_id"]
    assert build_calls == 1

    # Changing only cluster_threshold reuses raw MST without calling build_mst_from_tsv
    reclustered = _json_text(
        server._call_tool(
            "visual_build_mst",
            {"session_id": sid, "cluster_threshold": 3},
        )
    )
    assert build_calls == 1
    assert reclustered["cluster_threshold"] == 3
    assert reclustered["cluster_count"] < opened["cluster_count"]

    # inspect_sample returns node_id; visual_inspect(target='nodes') returns node_id+x/y
    nodes_resp = _json_text(
        server._call_tool(
            "visual_inspect",
            {"session_id": sid, "target": "nodes", "limit": 10},
        )
    )
    assert nodes_resp["total_nodes"] == opened["node_count"]
    assert len(nodes_resp["nodes"]) == opened["node_count"]
    first_node = nodes_resp["nodes"][0]
    assert isinstance(first_node["node_id"], int)
    assert isinstance(first_node["x"], float)
    assert isinstance(first_node["y"], float)

    sample_resp = _json_text(
        server._call_tool(
            "visual_inspect",
            {
                "session_id": sid,
                "target": "sample",
                "sample_id": first_node["sample_id"],
            },
        )
    )
    assert sample_resp["node_id"] == first_node["node_id"]

    # Node ID from visual_inspect can drive custom_node_colors & layout cache stays warm
    layout_calls = 0
    orig_layout = render_svg_mod.compute_mst_layout

    def _counting_layout(*args: Any, **kwargs: Any) -> Any:
        nonlocal layout_calls
        layout_calls += 1
        return orig_layout(*args, **kwargs)

    monkeypatch.setattr(render_svg_mod, "compute_mst_layout", _counting_layout)

    server._call_tool(
        "visual_configure",
        {
            "session_id": sid,
            "options": {"custom_node_colors": {str(first_node["node_id"]): "#ff0000"}},
        },
    )
    r_svg = _json_text(
        server._call_tool(
            "visual_render",
            {"session_id": sid, "format": "svg", "include_svg_text": True},
        )
    )
    assert "#ff0000" in r_svg["svg"]
    assert (
        layout_calls == 0
    )  # precomputed layout from VisualSession._layout_cache reused!

    # Bounded-heap inspect_matrix preserves exact (distance, left, right) top-K ordering
    mat_top2 = _json_text(
        server._call_tool(
            "visual_inspect",
            {"session_id": sid, "target": "matrix", "limit": 2},
        )
    )
    mat_all = _json_text(
        server._call_tool(
            "visual_inspect",
            {"session_id": sid, "target": "matrix", "limit": 100},
        )
    )
    assert mat_top2["matching_pair_count"] == mat_all["matching_pair_count"]
    assert mat_top2["pairs"] == mat_all["pairs"][:2]
