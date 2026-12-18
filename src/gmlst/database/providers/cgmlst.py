"""cgMLST.org database provider.

cgMLST.org provides core genome MLST schemes for various bacterial species.
Unlike PubMLST/Pasteur, cgMLST.org doesn't have a REST API — schemes are
downloaded as a single bulk ZIP file per schema.

Source: https://www.cgmlst.org/ncs/
"""

from __future__ import annotations

import importlib.resources as pkg_resources
import json
import logging
import re
import shutil
import tempfile
import zipfile
import zlib
from pathlib import Path, PurePosixPath
from shutil import copyfileobj
from typing import Any

import requests

from gmlst.database._cache_paths import _validate_scheme_identifier
from gmlst.database.atomic import atomic_write_text
from gmlst.database.download import DownloadTool, download_file
from gmlst.database.providers.base import SchemeInfo, generate_scheme_base_name
from gmlst.database.providers.cgmlst_schemes import (
    _CGMLST_SCHEMES,
    CgmlstSchemeEntry,
)
from gmlst.fasta_io import is_valid_fasta, utc_now_iso

logger = logging.getLogger(__name__)

# Fallback mapping for multi-scheme organisms in legacy catalogs lacking
# ``extra.schema_id`` (Burkholderia mallei has both FLI and RKI schemes;
# FLI is ``bmallei_1`` standalone and ``bmallei_3`` after PubMLST conflict).
_LEGACY_SCHEMA_ID_BY_NAME: dict[str, str] = {
    "bmallei_1": "Bmallei_fli",
    "bmallei_2": "Bmallei_rki",
    "bmallei_3": "Bmallei_fli",
}


class CgmlstProvider:
    """Provider for cgMLST.org database."""

    def __init__(self) -> None:
        self._name = "cgmlst"
        self._label = "cgMLST.org"

    @property
    def name(self) -> str:
        """Short identifier: ``"cgmlst"``."""
        return self._name

    @property
    def label(self) -> str:
        """Human-readable provider name: ``"cgMLST.org"``."""
        return self._label

    def list_schemes(self, scheme_type: str = "cgmlst") -> list[SchemeInfo]:
        """Return available cgMLST schemes."""
        if scheme_type not in ("cgmlst", "all"):
            return []

        return [
            SchemeInfo(
                scheme_name=f"{scheme['name'].lower()}_{i}",
                display_name=scheme["display"],
                organism=scheme["organism"],
                scheme_type="cgmlst",
                compute_type="cgmlst",
                n_loci=scheme["loci"],
                provider=self._name,
                extra={"schema_id": scheme["schema_id"]},
            )
            for i, scheme in enumerate(_CGMLST_SCHEMES, 1)
        ]

    def _resolve_scheme_entry(
        self,
        scheme_name: str,
        *,
        extra: dict[str, Any] | None = None,
        local_meta: dict[str, Any] | None = None,
        dest_dir: Path | None = None,
    ) -> CgmlstSchemeEntry:
        """Resolve *scheme_name* to its ``_CGMLST_SCHEMES`` metadata entry.

        Prefers explicit ``extra["schema_id"]`` and cached ``.meta.json``
        ``schema_id``, then falls back to direct name/schema_id matching,
        unique organism base-name matching, sibling/bundled catalog display
        lookups, and legacy multi-scheme name aliases so old cached catalogs
        with ``extra={}`` continue resolving all 40 schemes.
        """
        extra_sid = str((extra or {}).get("schema_id") or "").strip()
        if extra_sid:
            found = _find_scheme_by_schema_id(extra_sid)
            if found is not None:
                return found

        meta_sid = str((local_meta or {}).get("schema_id") or "").strip()
        if meta_sid:
            found = _find_scheme_by_schema_id(meta_sid)
            if found is not None:
                return found

        # Direct match on exact scheme_name (handles schema_id or internal name)
        exact_lower = scheme_name.lower()
        for entry in _CGMLST_SCHEMES:
            if (
                entry["schema_id"].lower() == exact_lower
                or entry["name"].lower() == exact_lower
            ):
                return entry

        # Strip numeric suffix (e.g. 'abaumannii_4' -> 'abaumannii')
        base_name = scheme_name
        if "_" in scheme_name:
            parts = scheme_name.rsplit("_", 1)
            if parts[1].isdigit():
                base_name = parts[0]
        base_lower = base_name.lower()

        for entry in _CGMLST_SCHEMES:
            if (
                entry["name"].lower() == base_lower
                or entry["schema_id"].lower() == base_lower
            ):
                return entry

        # Unique organism base-name match (resolves brucella_4, campylobacter_14,
        # citrobacter_2, cronobacter_5, klebsiella_1, etc. regardless of suffix).
        org_matches = [
            entry
            for entry in _CGMLST_SCHEMES
            if generate_scheme_base_name(entry["organism"]).lower() == base_lower
        ]
        if len(org_matches) == 1:
            return org_matches[0]

        # Cached sibling catalog lookup (disambiguates multi-scheme organisms
        # such as Burkholderia mallei FLI vs RKI when extra={}).
        if dest_dir is not None:
            sibling_catalog = dest_dir.parent.parent / "_catalog" / f"{self._name}.json"
            found = _resolve_from_catalog_file(sibling_catalog, scheme_name)
            if found is not None:
                return found

        # Bundled catalog lookup for standalone/legacy scheme names.
        found = _resolve_from_bundled_catalog(scheme_name)
        if found is not None:
            return found

        legacy_sid = _LEGACY_SCHEMA_ID_BY_NAME.get(exact_lower)
        if legacy_sid:
            found = _find_scheme_by_schema_id(legacy_sid)
            if found is not None:
                return found

        raise ValueError(f"Unknown cgMLST scheme: {scheme_name}")

    def download_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "cgmlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict[str, Any] | None = None,
        *,
        overwrite: bool = False,
    ) -> None:
        """Download cgMLST scheme alleles from cgMLST.org.

        Downloads a single bulk ZIP containing all allele FASTA files using
        the best available tool (aria2c → curl → wget → httpx). Extracted
        FASTAs are validated in a staging directory before replacing live
        files.
        """
        dest_dir.mkdir(parents=True, exist_ok=True)
        local_meta = _read_local_meta(dest_dir / ".meta.json")
        scheme_info = self._resolve_scheme_entry(
            scheme_name,
            extra=extra,
            local_meta=local_meta,
            dest_dir=dest_dir,
        )

        schema_id = scheme_info["schema_id"]
        alleles_url = f"https://www.cgmlst.org/ncs/schema/{schema_id}/alleles/"
        zip_path = dest_dir / f"{scheme_name}.zip"

        if _has_valid_zip(zip_path):
            logger.info("Reusing existing ZIP archive: %s", zip_path)
        else:
            logger.info(
                "Downloading cgMLST scheme '%s' from %s", scheme_name, alleles_url
            )
            download_file(
                alleles_url,
                zip_path,
                tool=download_tool,
                max_connections=max_connections,
            )

        logger.info("Extracting loci from %s to %s", zip_path.name, dest_dir)
        staging_dir = Path(tempfile.mkdtemp(prefix=".extract.", dir=dest_dir))
        try:
            try:
                archive_loci = _extract_staged_fasta_entries(
                    zip_path, dest_dir, staging_dir, overwrite=overwrite
                )
            except (zipfile.BadZipFile, zlib.error, EOFError) as exc:
                zip_path.unlink(missing_ok=True)
                raise RuntimeError(
                    f"Invalid ZIP received for scheme '{scheme_name}'"
                ) from exc
            except RuntimeError:
                zip_path.unlink(missing_ok=True)
                raise

            status = _fetch_schema_status(schema_id)
            existing_loci = {path.stem for path in _iter_locus_fasta_files(dest_dir)}
            staged_loci = {path.stem for path in staging_dir.glob("*.fasta")}
            candidate_loci = (
                sorted(archive_loci)
                if overwrite
                else sorted(existing_loci | staged_loci)
            )
            expected_loci = _parse_locus_count(status.get("locus_count", ""))
            if expected_loci <= 0:
                raise RuntimeError(
                    f"Could not determine expected locus count for '{scheme_name}'"
                )
            if len(candidate_loci) < expected_loci:
                raise RuntimeError(
                    f"Incomplete cgMLST download for '{scheme_name}': "
                    f"expected {expected_loci} loci, got {len(candidate_loci)}"
                )

            for staged_file in sorted(staging_dir.glob("*.fasta")):
                staged_file.replace(dest_dir / staged_file.name)
            if overwrite:
                for live_file in _iter_locus_fasta_files(dest_dir):
                    if live_file.stem not in archive_loci:
                        live_file.unlink(missing_ok=True)
        finally:
            shutil.rmtree(staging_dir, ignore_errors=True)

        loci = sorted({path.stem for path in _iter_locus_fasta_files(dest_dir)})
        meta = {
            "scheme": scheme_name,
            "provider": self._name,
            "scheme_type": "cgmlst",
            "schema_id": schema_id,
            "downloaded_at": utc_now_iso(),
            "loci": loci,
            "remote": status,
        }
        atomic_write_text(dest_dir / ".meta.json", json.dumps(meta, indent=2))
        zip_path.unlink(missing_ok=True)
        logger.info(
            "Successfully downloaded cgMLST scheme '%s' to %s", scheme_name, dest_dir
        )

    def update_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "cgmlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict[str, Any] | None = None,
    ) -> bool:
        """Re-download the scheme when the remote schema changed or is incomplete.

        Compares the scraped schema status page (version, last change,
        locus count) against the cached ``remote`` metadata and checks the
        local locus count; on any difference (or an incomplete local copy)
        it drops the stale ZIP and re-downloads, returning ``True``.
        Unchanged schemes only get ``checked_at`` refreshed and ``False``
        is returned.
        """
        meta_file = dest_dir / ".meta.json"
        local_meta = _read_local_meta(meta_file)
        scheme_info = self._resolve_scheme_entry(
            scheme_name,
            extra=extra,
            local_meta=local_meta,
            dest_dir=dest_dir,
        )

        schema_id = scheme_info["schema_id"]
        remote = _fetch_schema_status(schema_id)
        raw_old_remote = local_meta.get("remote")
        old_remote = raw_old_remote if isinstance(raw_old_remote, dict) else {}

        expected_loci = _parse_locus_count(remote.get("locus_count", ""))
        if expected_loci <= 0:
            raise RuntimeError(
                f"Could not determine expected locus count for '{scheme_name}'"
            )
        local_loci_count = _count_local_fasta_files(dest_dir)

        remote_changed = (
            str(old_remote.get("version") or "") != remote.get("version", "")
            or str(old_remote.get("last_change") or "") != remote.get("last_change", "")
            or str(old_remote.get("locus_count") or "") != remote.get("locus_count", "")
        )
        incomplete_local = local_loci_count == 0 or (
            expected_loci > 0 and local_loci_count < expected_loci
        )
        changed = remote_changed or incomplete_local
        if changed:
            if remote_changed:
                (dest_dir / f"{scheme_name}.zip").unlink(missing_ok=True)
            merged_extra = {**(extra or {}), "schema_id": schema_id}
            self.download_scheme(
                scheme_name,
                dest_dir,
                scheme_type=scheme_type,
                download_tool=download_tool,
                max_connections=max_connections,
                extra=merged_extra,
                overwrite=remote_changed,
            )
            return True

        local_meta["checked_at"] = utc_now_iso()
        local_meta["remote"] = remote
        local_meta["schema_id"] = schema_id
        atomic_write_text(meta_file, json.dumps(local_meta, indent=2))
        return False


def _fetch_schema_status(schema_id: str) -> dict[str, str]:
    url = f"https://www.cgmlst.org/ncs/schema/{schema_id}/"
    try:
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise RuntimeError(
            f"Failed to fetch cgMLST schema status for schema_id={schema_id}"
        ) from exc
    html = resp.text
    status = {
        "version": _extract_schema_field(html, "Version"),
        "locus_count": _extract_schema_field(html, "Locus Count"),
        "ct_count": _extract_schema_field(html, "Complex Type Count"),
        "last_change": _extract_schema_field(html, "Last Change"),
    }
    if not any(status.values()):
        raise RuntimeError(
            f"Failed to parse cgMLST schema status page for schema_id={schema_id}"
        )
    return status


def _extract_schema_field(html: str, field_name: str) -> str:
    pattern = rf">\s*{re.escape(field_name)}\s*</td>\s*<td>\s*([^<]+?)\s*</td>"
    match = re.search(pattern, html, flags=re.IGNORECASE | re.DOTALL)
    if not match:
        return ""
    return match.group(1).strip()


def _find_scheme_by_schema_id(schema_id: str) -> CgmlstSchemeEntry | None:
    for entry in _CGMLST_SCHEMES:
        if entry["schema_id"] == schema_id:
            return entry
    lower = schema_id.lower()
    for entry in _CGMLST_SCHEMES:
        if entry["schema_id"].lower() == lower:
            return entry
    return None


def _find_scheme_by_display(display_name: str) -> CgmlstSchemeEntry | None:
    for entry in _CGMLST_SCHEMES:
        if entry["display"] == display_name:
            return entry
    lower = display_name.lower()
    for entry in _CGMLST_SCHEMES:
        if entry["display"].lower() == lower:
            return entry
    return None


def _resolve_from_catalog_payload(
    payload: Any, scheme_name: str
) -> CgmlstSchemeEntry | None:
    if not isinstance(payload, dict):
        return None
    schemes = payload.get("schemes")
    if not isinstance(schemes, list):
        return None
    for item in schemes:
        if not isinstance(item, dict) or item.get("scheme_name") != scheme_name:
            continue
        item_extra = item.get("extra")
        if isinstance(item_extra, dict):
            sid = str(item_extra.get("schema_id") or "").strip()
            if sid:
                found = _find_scheme_by_schema_id(sid)
                if found is not None:
                    return found
        display = str(item.get("display_name") or "").strip()
        if display:
            found = _find_scheme_by_display(display)
            if found is not None:
                return found
    return None


def _resolve_from_catalog_file(
    catalog_path: Path, scheme_name: str
) -> CgmlstSchemeEntry | None:
    if not catalog_path.is_file():
        return None
    try:
        payload = json.loads(catalog_path.read_text())
    except (OSError, json.JSONDecodeError):
        return None
    return _resolve_from_catalog_payload(payload, scheme_name)


def _resolve_from_bundled_catalog(scheme_name: str) -> CgmlstSchemeEntry | None:
    try:
        pkg_path = pkg_resources.files("gmlst") / "data" / "catalogs" / "cgmlst.json"
        if not pkg_path.is_file():
            return None
        payload = json.loads(pkg_path.read_text())
    except (OSError, json.JSONDecodeError):
        return None
    return _resolve_from_catalog_payload(payload, scheme_name)


def _read_local_meta(meta_file: Path) -> dict[str, Any]:
    if not meta_file.exists():
        return {}
    try:
        loaded = json.loads(meta_file.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("Failed to read cgMLST metadata %s: %s", meta_file, exc)
        return {}
    if not isinstance(loaded, dict):
        logger.warning("Ignoring non-object cgMLST metadata in %s", meta_file)
        return {}
    return loaded


def _has_valid_zip(path: Path) -> bool:
    if not path.exists():
        return False
    try:
        with zipfile.ZipFile(path):
            return True
    except (zipfile.BadZipFile, zlib.error, EOFError, OSError):
        return False


def _normalize_zip_fasta_name(member_filename: str) -> str | None:
    normalized = member_filename.replace("\\", "/")
    if normalized.endswith("/"):
        return None
    filename = PurePosixPath(normalized).name
    if (
        not filename
        or filename.startswith(".")
        or filename.startswith("_")
        or not filename.endswith(".fasta")
    ):
        return None
    _validate_scheme_identifier(Path(filename).stem, "cgMLST locus name")
    return filename


def _extract_staged_fasta_entries(
    zip_path: Path,
    dest_dir: Path,
    staging_dir: Path,
    *,
    overwrite: bool = False,
) -> set[str]:
    archive_loci: set[str] = set()
    with zipfile.ZipFile(zip_path) as zf:
        for member in zf.infolist():
            if member.is_dir():
                continue
            filename = _normalize_zip_fasta_name(member.filename)
            if filename is None:
                continue
            archive_loci.add(Path(filename).stem)
            live_file = dest_dir / filename
            if live_file.is_file() and not overwrite and is_valid_fasta(live_file):
                continue
            staged_file = staging_dir / filename
            with zf.open(member, "r") as src, staged_file.open("wb") as dst:
                copyfileobj(src, dst)
            if not is_valid_fasta(staged_file):
                raise RuntimeError(
                    f"Invalid FASTA content in cgMLST archive: {filename}"
                )
    return archive_loci


def _extract_missing_fasta_entries(
    zip_path: Path, dest_dir: Path, *, overwrite: bool = False
) -> None:
    staging_dir = Path(tempfile.mkdtemp(prefix=".extract.", dir=dest_dir))
    try:
        _extract_staged_fasta_entries(
            zip_path, dest_dir, staging_dir, overwrite=overwrite
        )
        for staged_file in sorted(staging_dir.glob("*.fasta")):
            staged_file.replace(dest_dir / staged_file.name)
    finally:
        shutil.rmtree(staging_dir, ignore_errors=True)


def _iter_locus_fasta_files(dest_dir: Path) -> list[Path]:
    return [
        path
        for path in dest_dir.glob("*.fasta")
        if path.is_file() and not path.name.startswith("_")
    ]


def _parse_locus_count(value: str) -> int:
    digits_only = re.sub(r"[^0-9]", "", value)
    return int(digits_only) if digits_only else 0


def _count_local_fasta_files(dest_dir: Path) -> int:
    return len(_iter_locus_fasta_files(dest_dir))
