"""Local visualization package — Flask app factory and MST building API."""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from gmlst.visual.app import create_visual_app as create_visual_app
    from gmlst.visual.mst import build_mst_from_tsv as build_mst_from_tsv

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "build_mst_from_tsv": ("gmlst.visual.mst", "build_mst_from_tsv"),
    "create_visual_app": ("gmlst.visual.app", "create_visual_app"),
}

__all__ = ["build_mst_from_tsv", "create_visual_app"]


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
