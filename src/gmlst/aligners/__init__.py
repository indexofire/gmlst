"""Alignment backend registry."""

from typing import Any

from gmlst.aligners.base import Aligner, AlignmentResult, AlleleMatch
from gmlst.aligners.blastn import BlastnAligner
from gmlst.aligners.kma import KmaAligner
from gmlst.aligners.minibwa import MinibwaAligner
from gmlst.aligners.minimap2 import Minimap2Aligner
from gmlst.aligners.nucmer import NucmerAligner
from gmlst.aligners.strobealign import StrobealignAligner

_REGISTRY: dict[str, Any] = {
    "blastn": BlastnAligner,
    "kma": KmaAligner,
    "minimap2": Minimap2Aligner,
    "nucmer": NucmerAligner,
    "strobealign": StrobealignAligner,
    "minibwa": MinibwaAligner,
    # Accepted compatibility alias for the strobealign backend.
    "bstrobealign": StrobealignAligner,
}
_BACKEND_ALIASES: dict[str, str] = {"bstrobealign": "strobealign"}

AVAILABLE_BACKENDS: list[str] = list(_REGISTRY.keys())


def canonical_backend(name: str) -> str:
    """Return the canonical backend name, resolving accepted aliases."""
    lowered = name.strip().lower()
    return _BACKEND_ALIASES.get(lowered, lowered)


def get_aligner(name: str, **kwargs) -> Aligner:
    """Return an instantiated aligner by backend name.

    Parameters
    ----------
    name:
        Backend name (blastn, kma, minimap2, minibwa, nucmer, strobealign).
    **kwargs:
        Additional arguments passed to aligner constructor.
    """
    name = name.strip().lower()
    if name not in _REGISTRY:
        raise ValueError(
            f"Unknown backend '{name}'. Available: {', '.join(AVAILABLE_BACKENDS)}"
        )
    return _REGISTRY[name](**kwargs)


__all__ = [
    "Aligner",
    "AlleleMatch",
    "AlignmentResult",
    "AVAILABLE_BACKENDS",
    "canonical_backend",
    "get_aligner",
]
