"""Runtime normalization for cgMLST typing (backend, mode, and thread policy)."""

from __future__ import annotations

import sys
from pathlib import Path

from gmlst.commands.common import status_console
from gmlst.readers.sample import SampleInput


def normalize_cgmlst_fastq_runtime(
    *,
    mode: str,
    prepared_samples: list[Path | SampleInput],
    normalized_policy: str,
    backend: str | None,
    cgmlst_mode: str,
    max_workers: int,
    threads: int,
    contains_fastq_samples_fn,
    fastq_kma_auto_threads_fn,
    err_console,
) -> tuple[str, str, int]:
    """Apply FASTQ-aware runtime adjustments, returning (backend, mode, threads).

    When *backend* is None, FASTQ inputs default to ``kma`` and FASTA inputs
    default to ``minimap2``.  Explicit assembly-only backends (``blastn``,
    ``nucmer``) on FASTQ auto-switch to ``kma``; explicit ``minimap2`` on
    FASTQ is honoured.  For cgMLST on FASTQ: chewbbaca call policy is rejected
    (exits 1), cgmlst_mode is coerced to "fast", and single-threaded serial
    kma runs may be bumped to the auto thread count.
    """
    contains_fastq = contains_fastq_samples_fn(prepared_samples)

    if backend is None:
        backend = "kma" if contains_fastq else "minimap2"
    elif contains_fastq and backend.lower() in ("blastn", "nucmer"):
        auto_backend = "kma"
        status_console.print(
            f"[yellow]Auto-switch:[/yellow] FASTQ input detected, "
            f"backend '{backend}' does not support reads. "
            f"Using [cyan]{auto_backend}[/cyan] "
            f"(use -b minibwa, minimap2, or strobealign to run FASTQ typing)."
        )
        backend = auto_backend

    if mode != "cgmlst" or not contains_fastq:
        return backend, cgmlst_mode, threads

    if normalized_policy in {"chewbbaca", "chew-exact"}:
        err_console.print(
            f"[red]Error:[/red] --call-policy {normalized_policy} "
            "requires FASTA assemblies."
        )
        sys.exit(1)
    if cgmlst_mode != "fast":
        status_console.print(
            "[yellow]Warning:[/yellow] FASTQ cgMLST ignores "
            "[cyan]--cgmlst-mode[/cyan]. Using default behavior."
        )
        cgmlst_mode = "fast"
    if backend.lower() == "kma" and max_workers <= 1 and threads == 1:
        auto_threads = fastq_kma_auto_threads_fn()
        if auto_threads > 1:
            status_console.print(
                "[yellow]Warning:[/yellow] FASTQ cgMLST with kma on "
                "a single thread is slow. Auto-setting per-sample threads "
                f"to [cyan]{auto_threads}[/cyan]."
            )
            threads = auto_threads

    return backend, cgmlst_mode, threads
