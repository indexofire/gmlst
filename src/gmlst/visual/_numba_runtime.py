"""Shared optional Numba runtime helper for visual MST backends."""

from __future__ import annotations

from enum import StrEnum
from typing import Any


class KernelState(StrEnum):
    """Lifecycle states for lazily compiled Numba kernels."""

    UNINITIALIZED = "uninitialized"
    READY = "ready"
    COMPILE_FAILED = "compile_failed"


def import_numba() -> Any:
    """Import ``numba`` lazily if installed, otherwise return ``None``."""
    try:
        import numba  # noqa: PLC0415 - optional JIT backend loaded lazily
    except Exception:  # pragma: no cover - only when numba is unavailable
        return None
    return numba
