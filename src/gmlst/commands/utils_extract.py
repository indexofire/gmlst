"""Novel allele/profile extraction logic behind `gmlst utils extract`."""

from __future__ import annotations

import csv
import json
import logging
import sys
from pathlib import Path

import click

from gmlst.commands.common import emit_output_text, err_console
from gmlst.commands.scheme_common import resolve_effective_scheme_type
from gmlst.database.cache import DatabaseCache
from gmlst.genbank_io import ensure_fasta_samples
from gmlst.novel import NovelAlleleWriter, NovelProfileWriter
from gmlst.novel.service import is_novel_st_candidate, resolve_novel_profile_allele
from gmlst.readers.sample import SampleInput

logger = logging.getLogger(__name__)

_TSV_META_COLUMNS: frozenset[str] = frozenset(
    {
        "sample",
        "FILE",
        "SCHEME",
        "ST",
        "SCORE",
        "STATUS",
        "CC",
        "clonal_complex",
    }
)


def _normalize_rendered_allele(value: str) -> str:
    """Reduce a rendered TSV allele value to its allele id.

    Strips ``--detail`` suffixes (``19;contig1:3153925-3154481:+``) and the
    same-allele multicopy marker (``23*``) before screening; values that
    still carry an unresolved marker (``~2``, ``15?``, ``1,2``, ``-``)
    map to ``"-"``.
    """
    allele = value.split(";", 1)[0]
    if allele.endswith("*"):
        allele = allele[:-1]
    if not allele or "~" in allele or "?" in allele or "," in allele:
        return "-"
    return allele


def _extract_alleles_from_sample(
    *,
    sample_path: Path,
    scheme_name: str,
    provider: str | None,
    loci: list[str] | None,
    backend: str,
    cache_dir: Path | None,
) -> None:
    cache = DatabaseCache(cache_dir)

    try:
        resolved_provider = provider or cache.detect_provider(scheme_name) or "pubmlst"
        scheme_type = resolve_effective_scheme_type(
            cache, scheme_name, resolved_provider
        )
        scheme_obj = cache.ensure_scheme(
            scheme_name,
            provider=resolved_provider,
            scheme_type=scheme_type,
        )
        from gmlst.core import run_typing

        with ensure_fasta_samples([sample_path]) as fasta_paths:
            typing_paths: list[Path | SampleInput] = list(fasta_paths)
            results = run_typing(
                sample_paths=typing_paths,
                scheme_name=scheme_name,
                backend=backend,
                provider=resolved_provider,
                scheme_type=scheme_type,
                cache_root=cache_dir,
            )
    except Exception as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        sys.exit(1)
    if not results:
        raise click.UsageError("No typing result produced for input sample")

    result = results[0]
    selected_loci = loci or scheme_obj.loci
    missing_loci = [locus for locus in selected_loci if locus not in scheme_obj.loci]
    if missing_loci:
        raise click.UsageError(
            f"Unknown loci for scheme '{scheme_name}': {missing_loci}"
        )

    lines: list[str] = []
    for locus in selected_loci:
        call = result.locus_calls.get(locus)
        if call is None or call.allele_id is None:
            continue

        sequence: str | None = None
        if call.call_type in ("novel", "closest") and call.novel_sequence:
            sequence = call.novel_sequence
        else:
            for allele_obj in scheme_obj.load_alleles(locus):
                if allele_obj.allele_id == call.allele_id:
                    sequence = allele_obj.sequence
                    break

        if not sequence:
            continue

        lines.append(f">{result.sample_id}|{locus}_{call.allele_id}")
        for i in range(0, len(sequence), 60):
            lines.append(sequence[i : i + 60])

    if not lines:
        raise click.UsageError("No allele sequences extracted from typing result")
    emit_output_text("\n".join(lines), None)


def _extract_novel_from_result(
    *,
    input_path: Path,
    scheme_name: str | None,
    provider: str | None,
    backend: str,
    novel_allele: bool,
    novel_profile: bool,
    data_dir: Path,
    samples_dir: Path | None,
    cache_dir: Path | None,
) -> None:
    suffix = input_path.suffix.lower()
    if suffix == ".json":
        _extract_novel_from_json(
            input_path=input_path,
            novel_allele=novel_allele,
            novel_profile=novel_profile,
            data_dir=data_dir,
        )
        return
    if suffix in {".tsv", ".txt"}:
        if novel_allele:
            if not scheme_name:
                raise click.UsageError(
                    "TSV novel-allele extraction requires --scheme for re-typing."
                )
            if samples_dir is None:
                raise click.UsageError(
                    "TSV novel-allele extraction requires --samples-dir "
                    "to locate samples."
                )
            _extract_novel_from_tsv_with_retyping(
                input_path=input_path,
                scheme_name=scheme_name,
                provider=provider,
                backend=backend,
                data_dir=data_dir,
                cache_dir=cache_dir,
                samples_dir=samples_dir,
                novel_profile=novel_profile,
            )
            return
        if novel_profile:
            _extract_novel_profile_from_tsv(input_path=input_path, data_dir=data_dir)
            return
    raise click.UsageError(f"Unsupported input format for novel extraction: '{suffix}'")


def _extract_novel_from_json(
    *,
    input_path: Path,
    novel_allele: bool,
    novel_profile: bool,
    data_dir: Path,
) -> None:
    try:
        payload = json.loads(input_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise click.UsageError(
            f"Invalid JSON in input file {input_path}: {exc.msg} "
            f"(line {exc.lineno}, column {exc.colno})"
        ) from exc
    except (OSError, UnicodeDecodeError) as exc:
        raise click.UsageError(
            f"Could not read input file {input_path}: {exc}"
        ) from exc
    if isinstance(payload, dict) and isinstance(payload.get("data"), list):
        # gmlst-typing-v1 envelope emitted by `typing --format json`.
        payload = payload["data"]
    if not isinstance(payload, list):
        raise click.UsageError("Typing JSON result must be a list of sample objects")
    if not payload:
        return

    first = payload[0]
    if not isinstance(first, dict) or not isinstance(first.get("allele_calls"), dict):
        raise click.UsageError("Typing JSON format is invalid: missing allele_calls")

    loci = list(first["allele_calls"].keys())
    if not loci:
        return
    allele_writer = NovelAlleleWriter(data_dir) if novel_allele else None
    profile_writer = NovelProfileWriter(data_dir, loci) if novel_profile else None
    if allele_writer is None and profile_writer is None:
        return

    for entry in payload:
        if not isinstance(entry, dict):
            continue
        sample_id = str(entry.get("sample_id", ""))
        allele_calls = entry.get("allele_calls", {})
        if not isinstance(allele_calls, dict):
            continue

        profile_map: dict[str, str] = {}
        for locus in loci:
            call_obj = allele_calls.get(locus, {})
            if not isinstance(call_obj, dict):
                profile_map[locus] = "-"
                continue
            call_type = str(call_obj.get("call_type", ""))
            raw_allele_id = call_obj.get("allele_id")
            raw_seq = call_obj.get("novel_sequence")
            profile_map[locus] = resolve_novel_profile_allele(
                locus=locus,
                sample=sample_id,
                call_type=call_type,
                allele_id=raw_allele_id if isinstance(raw_allele_id, str) else None,
                novel_sequence=raw_seq if isinstance(raw_seq, str) else None,
                allele_writer=allele_writer,
                logger=logger,
                record_profile=profile_writer is not None,
            )

        # Legacy JSON exports lack is_complete/has_conflicting_multicopy;
        # default to complete/unconflicted so they keep being collected.
        if profile_writer is not None and is_novel_st_candidate(
            entry.get("st"),
            bool(entry.get("is_complete", True)),
            bool(entry.get("has_conflicting_multicopy", False)),
        ):
            profile_writer.add_profile(sample=sample_id, allele_calls=profile_map)

    if allele_writer is not None:
        allele_writer.write()
    if profile_writer is not None:
        profile_writer.write()


def _extract_novel_profile_from_tsv(*, input_path: Path, data_dir: Path) -> None:
    with input_path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t", restval="")
        if not reader.fieldnames:
            raise click.UsageError("TSV has no header")
        fields = list(reader.fieldnames)
        if len(fields) < 3:
            raise click.UsageError(
                "TSV must follow typing format header: FILE, SCHEME, ST, <loci...>"
            )

        sample_field = fields[0]
        if sample_field not in {"sample", "FILE"}:
            raise click.UsageError(
                "TSV must contain either 'sample' or 'FILE' as first column"
            )

        if sample_field == "sample":
            if fields[1] != "ST":
                raise click.UsageError(
                    "TSV must follow typing format header: sample, ST, <loci...>"
                )
            loci = fields[2:]
        else:
            if fields[2] != "ST":
                raise click.UsageError(
                    "TSV must follow typing format header: FILE, SCHEME, ST, <loci...>"
                )
            loci = fields[3:]

        writer = NovelProfileWriter(data_dir, loci)
        for row in reader:
            sample = (row.get(sample_field) or "").strip()
            if not sample:
                continue
            allele_calls: dict[str, str] = {}
            for locus in loci:
                value = (row.get(locus) or "").strip()
                allele_calls[locus] = _normalize_rendered_allele(value)
            # Novel ST candidates: no resolved ST and every locus value
            # screened to a valid allele id (no ~/?/,/- markers left).
            st_value = (row.get("ST") or "").strip()
            has_unresolved = any(value == "-" for value in allele_calls.values())
            if st_value.isdigit() or has_unresolved:
                continue
            writer.add_profile(sample=sample, allele_calls=allele_calls)
        writer.write()


def _extract_novel_from_tsv_with_retyping(
    *,
    input_path: Path,
    scheme_name: str,
    provider: str | None,
    backend: str,
    data_dir: Path,
    cache_dir: Path | None,
    samples_dir: Path,
    novel_profile: bool,
) -> None:
    retype_sample_ids: list[str] = []
    direct_profile_rows: list[tuple[str, dict[str, str]]] = []
    locus_columns: list[str] = []
    with input_path.open(encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t", restval="")
        if not reader.fieldnames:
            raise click.UsageError("TSV must contain a header")
        sample_field = (
            "sample"
            if "sample" in reader.fieldnames
            else ("FILE" if "FILE" in reader.fieldnames else None)
        )
        if sample_field is None:
            raise click.UsageError("TSV must contain a 'sample' or 'FILE' column")
        locus_columns = [
            col for col in reader.fieldnames if col and col not in _TSV_META_COLUMNS
        ]
        for row in reader:
            sample = (row.get(sample_field) or "").strip()
            if not sample:
                continue
            if not locus_columns:
                retype_sample_ids.append(sample)
                continue
            raw_cells = {
                locus: (row.get(locus) or "").strip() for locus in locus_columns
            }
            if any("~" in value.split(";", 1)[0] for value in raw_cells.values()):
                retype_sample_ids.append(sample)
                continue
            if novel_profile:
                st_value = (row.get("ST") or "").strip()
                if not st_value.isdigit():
                    normalized = {
                        locus: _normalize_rendered_allele(value)
                        for locus, value in raw_cells.items()
                    }
                    if all(val != "-" for val in normalized.values()):
                        direct_profile_rows.append((sample, normalized))

    if not retype_sample_ids:
        if novel_profile and direct_profile_rows:
            profile_writer = NovelProfileWriter(data_dir, locus_columns)
            for sample, allele_calls in direct_profile_rows:
                profile_writer.add_profile(sample=sample, allele_calls=allele_calls)
            profile_writer.write()
        return

    sample_paths = _resolve_sample_paths(retype_sample_ids, samples_dir)
    cache = DatabaseCache(cache_dir)
    try:
        chosen_provider = provider or cache.detect_provider(scheme_name) or "pubmlst"
        scheme_type = resolve_effective_scheme_type(cache, scheme_name, chosen_provider)
        scheme_obj = cache.ensure_scheme(
            scheme_name,
            provider=chosen_provider,
            scheme_type=scheme_type,
        )
        from gmlst.core import run_typing

        with ensure_fasta_samples(sample_paths) as fasta_paths:
            typing_paths: list[Path | SampleInput] = list(fasta_paths)
            results = run_typing(
                sample_paths=typing_paths,
                scheme_name=scheme_name,
                backend=backend,
                provider=chosen_provider,
                scheme_type=scheme_type,
                cache_root=cache_dir,
            )
    except Exception as exc:
        err_console.print(f"[red]Error:[/red] {exc}")
        sys.exit(1)

    loci = scheme_obj.loci

    allele_writer = NovelAlleleWriter(data_dir)
    profile_writer = NovelProfileWriter(data_dir, loci) if novel_profile else None
    for result in results:
        allele_calls: dict[str, str] = {}
        for locus in loci:
            call = result.locus_calls.get(locus)
            if call is None:
                allele_calls[locus] = "-"
                continue
            allele_calls[locus] = resolve_novel_profile_allele(
                locus=locus,
                sample=result.sample_id,
                call_type=str(call.call_type),
                allele_id=call.allele_id,
                novel_sequence=call.novel_sequence,
                allele_writer=allele_writer,
                logger=logger,
                record_profile=profile_writer is not None,
            )
        if profile_writer is not None and is_novel_st_candidate(
            result.st,
            result.is_complete,
            result.has_conflicting_multicopy,
        ):
            profile_writer.add_profile(
                sample=result.sample_id, allele_calls=allele_calls
            )

    if profile_writer is not None:
        for sample, direct_calls in direct_profile_rows:
            profile_writer.add_profile(sample=sample, allele_calls=direct_calls)

    allele_writer.write()
    if profile_writer is not None:
        profile_writer.write()


def _resolve_sample_paths(sample_ids: list[str], samples_dir: Path) -> list[Path]:
    suffixes = [
        "",
        ".fasta",
        ".fa",
        ".fna",
        ".ffn",
        ".frn",
        ".fastq",
        ".fq",
        ".fasta.gz",
        ".fa.gz",
        ".fna.gz",
        ".fastq.gz",
        ".fq.gz",
        ".gbk",
        ".gb",
        ".gbff",
        ".embl",
        ".gbk.gz",
        ".embl.gz",
    ]
    resolved_dir = samples_dir.resolve()
    paths: list[Path] = []
    missing: list[str] = []
    for sample_id in sample_ids:
        if (
            not sample_id
            or sample_id == "."
            or "/" in sample_id
            or "\\" in sample_id
            or "\x00" in sample_id
            or ".." in sample_id
        ):
            raise click.UsageError(
                f"Invalid sample ID (path traversal not allowed): {sample_id!r}"
            )
        found: Path | None = None
        for suffix in suffixes:
            candidate = samples_dir / f"{sample_id}{suffix}"
            try:
                resolved_candidate = candidate.resolve()
            except OSError:
                continue
            if not resolved_candidate.is_relative_to(resolved_dir):
                raise click.UsageError(
                    f"Sample ID resolves outside --samples-dir: {sample_id!r}"
                )
            if resolved_candidate.exists() and resolved_candidate.is_file():
                found = candidate
                break
        if found is None:
            missing.append(sample_id)
        else:
            paths.append(found)
    if missing:
        raise click.UsageError(
            f"Could not resolve sample files for IDs under --samples-dir: {missing}"
        )
    return paths
