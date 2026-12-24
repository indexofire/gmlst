"""Tests for 3-layer CLI lazy imports (root group, packages, visual/MCP)."""

from __future__ import annotations

import json
import subprocess
import sys

import click
import pytest

from gmlst import __version__


def _run_py(code: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        timeout=60,
        check=True,
    )


def test_import_cli_skips_heavy_modules() -> None:
    """Importing ``gmlst.cli`` must not load subcommands or heavy libraries."""
    forbidden = (
        "flask",
        "numba",
        "pyrodigal",
        "gmlst.core.pipeline",
        "gmlst.commands.typing",
        "gmlst.commands.scheme",
        "gmlst.commands.utils",
        "gmlst.commands.config",
        "gmlst.visual.cli",
        "gmlst.utils",
    )
    proc = _run_py(
        "import json, sys\n"
        "import gmlst.cli\n"
        f"forbidden = {forbidden!r}\n"
        "loaded = [m for m in forbidden if m in sys.modules]\n"
        "print(json.dumps(loaded))\n"
    )
    assert json.loads(proc.stdout) == []


def test_cli_help_does_not_import_subcommands() -> None:
    """Rendering ``gmlst --help`` uses static short_help without importing commands."""
    forbidden = (
        "flask",
        "numba",
        "pyrodigal",
        "gmlst.core.pipeline",
        "gmlst.commands.typing",
        "gmlst.commands.scheme",
        "gmlst.commands.utils",
        "gmlst.commands.config",
        "gmlst.visual.cli",
        "gmlst.utils",
    )
    proc = _run_py(
        "import json, sys\n"
        "from click.testing import CliRunner\n"
        "from gmlst.cli import main\n"
        "res = CliRunner().invoke(main, ['--help'])\n"
        "assert res.exit_code == 0, res.output\n"
        f"forbidden = {forbidden!r}\n"
        "loaded = [m for m in forbidden if m in sys.modules]\n"
        "print(json.dumps({'loaded': loaded, 'output': res.output}))\n"
    )
    data = json.loads(proc.stdout)
    assert data["loaded"] == []
    for cmd_name in ("config", "mcp", "scheme", "typing", "utils", "visual"):
        assert f"  {cmd_name} " in data["output"]


def test_import_commands_config_skips_heavy_modules() -> None:
    """Importing ``gmlst.commands.config`` must not pull typing, flask, or numba."""
    forbidden = (
        "gmlst.commands.typing",
        "gmlst.commands.scheme",
        "gmlst.commands.utils",
        "gmlst.core.pipeline",
        "pyrodigal",
        "flask",
        "numba",
    )
    proc = _run_py(
        "import json, sys\n"
        "import gmlst.commands.config\n"
        f"forbidden = {forbidden!r}\n"
        "loaded = [m for m in forbidden if m in sys.modules]\n"
        "print(json.dumps(loaded))\n"
    )
    assert json.loads(proc.stdout) == []


def test_import_visual_cli_skips_flask_and_numba() -> None:
    """Importing ``gmlst.visual.cli`` must not load Flask, NumPy, or Numba."""
    forbidden = (
        "flask",
        "numba",
        "numpy",
        "gmlst.visual.app",
        "gmlst.visual.mst",
        "gmlst.visual.session",
    )
    proc = _run_py(
        "import json, sys\n"
        "import gmlst.visual.cli\n"
        f"forbidden = {forbidden!r}\n"
        "loaded = [m for m in forbidden if m in sys.modules]\n"
        "print(json.dumps(loaded))\n"
    )
    assert json.loads(proc.stdout) == []


def test_import_visual_mcp_and_handshake_skip_flask_and_numba() -> None:
    """Importing ``mcp_server`` and handling initialize/ping/tools/list stays light."""
    forbidden = (
        "flask",
        "numba",
        "numpy",
        "gmlst.visual.app",
        "gmlst.visual.mst",
        "gmlst.visual.session",
    )
    proc = _run_py(
        "import json, sys\n"
        "from gmlst.visual.mcp_server import PROTOCOL_VERSION, VisualMcpServer\n"
        "srv = VisualMcpServer()\n"
        "init_r = srv.handle_message({\n"
        "    'jsonrpc': '2.0', 'id': 1, 'method': 'initialize',\n"
        "    'params': {'protocolVersion': PROTOCOL_VERSION},\n"
        "})\n"
        "assert init_r is not None and 'result' in init_r\n"
        "assert srv.handle_message(\n"
        "    {'jsonrpc': '2.0', 'method': 'notifications/initialized'}\n"
        ") is None\n"
        "ping_r = srv.handle_message({'jsonrpc': '2.0', 'id': 2, 'method': 'ping'})\n"
        "assert ping_r is not None and ping_r['result'] == {}\n"
        "list_r = srv.handle_message(\n"
        "    {'jsonrpc': '2.0', 'id': 3, 'method': 'tools/list'}\n"
        ")\n"
        "assert list_r is not None and len(list_r['result']['tools']) == 8\n"
        f"forbidden = {forbidden!r}\n"
        "loaded = [m for m in forbidden if m in sys.modules]\n"
        "print(json.dumps(loaded))\n"
    )
    assert json.loads(proc.stdout) == []


def test_cli_help_and_version_subprocesses() -> None:
    """``python -m gmlst --help`` and ``--version`` exit 0 with expected content."""
    help_proc = subprocess.run(
        [sys.executable, "-m", "gmlst", "--help"],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert help_proc.returncode == 0, help_proc.stderr
    expected_commands = ("config", "mcp", "scheme", "typing", "utils", "visual")
    positions = [help_proc.stdout.index(f"  {name} ") for name in expected_commands]
    assert positions == sorted(positions)

    ver_proc = subprocess.run(
        [sys.executable, "-m", "gmlst", "--version"],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert ver_proc.returncode == 0, ver_proc.stderr
    assert __version__ in ver_proc.stdout


def test_commands_package_pep562_lazy_exports() -> None:
    """``gmlst.commands`` resolves all ``__all__`` exports lazily via PEP 562."""
    import gmlst.commands as commands_pkg
    from gmlst.commands import common, scheme, typing, utils

    exported = set(commands_pkg.__all__)
    assert exported.issubset(set(dir(commands_pkg)))
    assert commands_pkg.console is common.console
    assert commands_pkg.err_console is common.err_console
    assert commands_pkg._natural_sort_key is common._natural_sort_key
    assert commands_pkg._load_blocked_schemes is common._load_blocked_schemes
    assert commands_pkg.cmd_typing is typing.cmd_typing
    assert commands_pkg.scheme_group is scheme.scheme_group
    assert commands_pkg.utils_group is utils.utils_group
    assert commands_pkg.cmd_benchmark is utils.cmd_benchmark

    missing_name = "nonexistent_command_symbol"
    with pytest.raises(AttributeError):
        _ = getattr(commands_pkg, missing_name)


def test_visual_package_pep562_lazy_exports() -> None:
    """``gmlst.visual`` resolves all ``__all__`` exports lazily via PEP 562."""
    import gmlst.visual as visual_pkg
    from gmlst.visual import app, mst

    exported = set(visual_pkg.__all__)
    assert exported.issubset(set(dir(visual_pkg)))
    assert visual_pkg.create_visual_app is app.create_visual_app
    assert visual_pkg.build_mst_from_tsv is mst.build_mst_from_tsv

    missing_name = "nonexistent_visual_symbol"
    with pytest.raises(AttributeError):
        _ = getattr(visual_pkg, missing_name)


def test_lazy_static_metadata_matches_loaded_targets() -> None:
    """Static help strings and schema mirrors stay aligned with canonical sources."""
    from gmlst.cli import _LAZY_SUBCOMMANDS, main
    from gmlst.visual import cli as visual_cli
    from gmlst.visual import mcp_server, mst, render_layout, session

    assert visual_cli.VALID_MST_METHODS == mst.VALID_MST_METHODS
    assert mst.VALID_MST_METHODS == mcp_server._VALID_MST_METHODS
    assert tuple(render_layout.COLOR_SCHEMES) == mcp_server._COLOR_SCHEME_NAMES
    assert (
        tuple(sorted(session.DEFAULT_VISUAL_OPTIONS))
        == mcp_server._DEFAULT_VISUAL_OPTION_KEYS
    )

    ctx = click.Context(main)
    for name, (_mod, _attr, static_help) in _LAZY_SUBCOMMANDS.items():
        cmd = main.get_command(ctx, name)
        assert cmd is not None
        assert static_help == cmd.get_short_help_str(limit=68)
