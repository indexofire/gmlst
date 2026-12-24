"""Command-line interface for gmlst."""

from __future__ import annotations

import importlib
from typing import Any

import click

from gmlst import __version__

HELP_SETTINGS = {"help_option_names": ["-h", "--help"]}

_LAZY_SUBCOMMANDS: dict[str, tuple[str, str, str]] = {
    "config": (
        "gmlst.commands.config",
        "config_group",
        "Inspect and manage gmlst configuration.",
    ),
    "mcp": (
        "gmlst.visual.cli",
        "cmd_visual_mcp",
        "Start the stdio MCP server for AI-agent visual analysis.",
    ),
    "scheme": (
        "gmlst.commands.scheme",
        "scheme_group",
        "Manage MLST, cgMLST, and wgMLST schemes and providers.",
    ),
    "typing": (
        "gmlst.commands.typing",
        "cmd_typing",
        "Typing command group: mlst, cgmlst, and tgmlst modes.",
    ),
    "utils": (
        "gmlst.commands.utils",
        "utils_group",
        "Utility commands for extraction, concatenation, and benchmarking.",
    ),
    "visual": (
        "gmlst.visual.cli",
        "visual_group",
        "Interactive visualization tools.",
    ),
}


class _LazyGroup(click.Group):
    """Click group that imports subcommands lazily on first access."""

    def __init__(
        self,
        *args: Any,
        lazy_subcommands: dict[str, tuple[str, str, str]] | None = None,
        **kwargs: Any,
    ) -> None:
        super().__init__(*args, **kwargs)
        self._lazy_subcommands: dict[str, tuple[str, str, str]] = dict(
            lazy_subcommands or {}
        )

    def list_commands(self, ctx: click.Context) -> list[str]:
        return sorted(set(self.commands) | set(self._lazy_subcommands))

    def get_command(self, ctx: click.Context, cmd_name: str) -> click.Command | None:
        if cmd_name in self.commands:
            return self.commands[cmd_name]
        spec = self._lazy_subcommands.get(cmd_name)
        if spec is None:
            return None
        module_name, attr_name, _short_help = spec
        module = importlib.import_module(module_name)
        cmd = getattr(module, attr_name)
        if not isinstance(cmd, click.Command):
            raise TypeError(
                f"Lazy command {cmd_name!r} resolved to {type(cmd).__name__}, "
                "expected click.Command"
            )
        self.commands[cmd_name] = cmd
        return cmd

    def format_commands(
        self, ctx: click.Context, formatter: click.HelpFormatter
    ) -> None:
        """Render the subcommand table without importing unloaded subcommands."""
        entries: list[tuple[str, click.Command | None, str]] = []
        for subcommand in self.list_commands(ctx):
            if subcommand in self.commands:
                cmd = self.commands[subcommand]
                if cmd.hidden:
                    continue
                entries.append((subcommand, cmd, ""))
            elif subcommand in self._lazy_subcommands:
                _, _, short_help = self._lazy_subcommands[subcommand]
                entries.append((subcommand, None, short_help))

        if not entries:
            return

        limit = formatter.width - 6 - max(len(name) for name, _, _ in entries)
        rows: list[tuple[str, str]] = []
        for subcommand, cmd, static_help in entries:
            help_text = (
                cmd.get_short_help_str(limit) if cmd is not None else static_help
            )
            rows.append((subcommand, help_text))

        if rows:
            with formatter.section("Commands"):
                formatter.write_dl(rows)


@click.group(
    cls=_LazyGroup,
    lazy_subcommands=_LAZY_SUBCOMMANDS,
    context_settings=HELP_SETTINGS,
    invoke_without_command=True,
    no_args_is_help=True,
)
@click.version_option(__version__, "--version", "-V")
@click.option(
    "--verbose", "-v", is_flag=True, help="Enable verbose (INFO-level) logging."
)
@click.option("--quiet", "-q", is_flag=True, help="Suppress non-error logging.")
@click.pass_context
def main(ctx: click.Context, verbose: bool, quiet: bool) -> None:
    """gmlst — fast MLST cgMLST/wgMLST typing via multiple alignment backends."""
    if verbose and quiet:
        raise click.UsageError("--verbose and --quiet cannot be used together")
    from gmlst.utils import setup_logging

    setup_logging(verbose=verbose, quiet=quiet)
    if ctx.invoked_subcommand is None:
        click.echo(ctx.get_help())


if __name__ == "__main__":
    main()
