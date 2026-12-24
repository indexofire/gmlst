"""CLI command implementations for gmlst.

This package contains modular command implementations:
- common: Shared utilities and helpers
- typing: Typing command
- scheme: Scheme management commands (list, show, providers, download, update)
- utils: Utility commands (check/extract/concat/benchmark)
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from gmlst.commands.common import (
        _load_blocked_schemes as _load_blocked_schemes,
    )
    from gmlst.commands.common import (
        _natural_sort_key as _natural_sort_key,
    )
    from gmlst.commands.common import (
        console as console,
    )
    from gmlst.commands.common import (
        err_console as err_console,
    )
    from gmlst.commands.scheme import scheme_group as scheme_group
    from gmlst.commands.typing import cmd_typing as cmd_typing
    from gmlst.commands.utils import (
        cmd_benchmark as cmd_benchmark,
    )
    from gmlst.commands.utils import (
        utils_group as utils_group,
    )

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "_load_blocked_schemes": ("gmlst.commands.common", "_load_blocked_schemes"),
    "_natural_sort_key": ("gmlst.commands.common", "_natural_sort_key"),
    "console": ("gmlst.commands.common", "console"),
    "err_console": ("gmlst.commands.common", "err_console"),
    "cmd_typing": ("gmlst.commands.typing", "cmd_typing"),
    "scheme_group": ("gmlst.commands.scheme", "scheme_group"),
    "utils_group": ("gmlst.commands.utils", "utils_group"),
    "cmd_benchmark": ("gmlst.commands.utils", "cmd_benchmark"),
}

__all__ = [
    "_load_blocked_schemes",
    "_natural_sort_key",
    "console",
    "err_console",
    "cmd_typing",
    "scheme_group",
    "utils_group",
    "cmd_benchmark",
]


def __getattr__(name: str) -> Any:
    target = _LAZY_EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module_name, attr_name = target
    value = getattr(importlib.import_module(module_name), attr_name)
    globals()[name] = value
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(__all__))
