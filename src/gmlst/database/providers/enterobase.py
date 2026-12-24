"""Enterobase provider with HTTP direct download support.

Enterobase provides open HTTP access to schemes at:
  https://enterobase.warwick.ac.uk/schemes/

Each scheme directory contains .fasta.gz allele files and a profiles.list.gz.
"""

from __future__ import annotations

import concurrent.futures
import gzip
import json
import logging
import re
import zlib
from pathlib import Path
from typing import Any
from urllib.parse import urljoin, urlparse

import requests

from gmlst.database._cache_paths import _validate_scheme_identifier
from gmlst.database.atomic import atomic_write_bytes, atomic_write_text
from gmlst.database.download import (
    DownloadTool,
    download_file,
    fetch_with_retry,
)
from gmlst.database.providers.base import SchemeInfo, download_required_files
from gmlst.database.url_guard import UrlGuardError, assert_public_url
from gmlst.fasta_io import (
    count_fasta_records,
    count_profile_rows,
    is_valid_fasta,
    utc_now_iso,
)

logger = logging.getLogger(__name__)

_BASE_URL = "https://enterobase.warwick.ac.uk/schemes"
_MAX_REDIRECTS = 5
_REDIRECT_STATUSES = frozenset({301, 302, 303, 307, 308})

_SCHEME_ALIASES: dict[str, str] = {
    "senterica_mlst": "Salmonella.Achtman7GeneMLST",
    "senterica_cgmlst": "Salmonella.cgMLSTv2",
    "senterica_rmlst": "Salmonella.rMLST",
    "senterica_wgmlst": "Salmonella.wgMLST",
    "ecoli_mlst": "Escherichia.Achtman7GeneMLST",
    "ecoli_cgmlst": "Escherichia.cgMLSTv1",
    "ecoli_wgmlst": "Escherichia.wgMLST",
    "yersinia_mlst": "Yersinia.Achtman7GeneMLST",
    "yersinia_mcnally": "Yersinia.McNally",
    "yersinia_cgmlst": "Yersinia.cgMLSTv1",
    "yersinia_wgmlst": "Yersinia.wgMLST",
    "klebsiella_mlst": "klebsiella.pasteur7gene",
    "klebsiella_cgmlst": "klebsiella.pasteurcgmlst",
    "moraxella_mlst": "Moraxella.Achtman7GeneMLST",
    "clostridium_mlst": "clostridium.Griffiths",
    "clostridium_cgmlst": "clostridium.cgMLSTv1",
    "clostridium_wgmlst": "clostridium.wgMLST",
    "spneumoniae_cgmlst": "Streptococcus.cgMLSTv1",
    "spneumoniae_wgmlst": "Streptococcus.wgMLSTv1",
    "vibrio_mlst": "Vibrio.Lan7Gene",
    "vibrio_cgmlst": "VIBwgMLST.cgMLSTv1",
    "pluminescens_cgmlst": "Photorhabdus.cgMLSTv1",
}

# Ordered Enterobase directory genus prefix -> organism mapping (first match wins).
_ORGANISM_BY_PREFIX: list[tuple[str, str]] = [
    ("salmonella", "Salmonella enterica"),
    ("escherichia", "Escherichia coli"),
    ("yersinia", "Yersinia enterocolitica"),
    ("klebsiella", "Klebsiella pneumoniae"),
    ("moraxella", "Moraxella catarrhalis"),
    ("clostridium", "Clostridium botulinum"),
    ("streptococcus", "Streptococcus pneumoniae"),
    ("vibwgmlst", "Vibrio spp."),
    ("vibrio", "Vibrio spp."),
    ("photorhabdus", "Photorhabdus luminescens"),
]


def _classify_scheme_type(dir_name: str) -> str:
    """Infer scheme type from directory name."""
    lower = dir_name.lower()
    if "cgmlst" in lower:
        return "cgmlst"
    elif "wgmlst" in lower:
        return "wgmlst"
    elif "rmlst" in lower:
        return "rmlst"
    return "mlst"


class EnterobaseProvider:
    """Database provider for Enterobase with HTTP direct download."""

    def __init__(self, token: str | None = None) -> None:
        self._token = token

    def _auth_headers(self, token: str | None = None) -> dict[str, str]:
        effective = token if token is not None else self._token
        if effective:
            return {"Authorization": f"Basic {effective}"}
        return {}

    @property
    def name(self) -> str:
        """Short identifier: ``"enterobase"``."""
        return "enterobase"

    @property
    def label(self) -> str:
        """Human-readable provider name: ``"Enterobase"``."""
        return "Enterobase"

    def _discover_remote_directories(self, *, token: str | None = None) -> list[str]:
        """Fetch the list of scheme directories from the Enterobase /schemes/ index."""
        try:
            resp = _safe_get(
                _BASE_URL + "/", timeout=30, headers=self._auth_headers(token)
            )
            resp.raise_for_status()
            dirs = re.findall(r'href="([^"]+)/"', resp.text)
            valid_dirs: list[str] = []
            for d in dirs:
                try:
                    _validate_scheme_identifier(d, "Enterobase directory")
                except ValueError:
                    continue
                valid_dirs.append(d)
            return valid_dirs
        except UrlGuardError:
            raise
        except (requests.RequestException, RuntimeError, ValueError) as exc:
            logger.warning("Failed to discover Enterobase directories: %s", exc)
            return []

    @staticmethod
    def _derive_organism(dir_name: str) -> str:
        genus = dir_name.split(".")[0].lower()
        for prefix, name in _ORGANISM_BY_PREFIX:
            if genus.startswith(prefix):
                return name
        return dir_name.split(".")[0]

    def list_schemes(
        self, scheme_type: str = "mlst", *, token: str | None = None
    ) -> list[SchemeInfo]:
        """Return available Enterobase schemes.

        Discovers scheme directories dynamically from the Enterobase /schemes/
        HTTP index. Falls back to the static _SCHEME_ALIASES if the network is
        unavailable.
        """
        results: list[SchemeInfo] = []
        seen_dirs: set[str] = set()

        remote_dirs = (
            self._discover_remote_directories(token=token)
            if token is not None
            else self._discover_remote_directories()
        )
        if remote_dirs:
            source_dirs = remote_dirs
            logger.debug(
                "Discovered %d Enterobase scheme directories from server",
                len(remote_dirs),
            )
        else:
            source_dirs = list(_SCHEME_ALIASES.values())
            logger.debug("Using static aliases (%d dirs)", len(source_dirs))

        for dir_name in source_dirs:
            if dir_name in seen_dirs:
                continue
            seen_dirs.add(dir_name)

            s_type = _classify_scheme_type(dir_name)
            if scheme_type != "all" and s_type != scheme_type:
                continue

            organism = self._derive_organism(dir_name)

            n_loci: int | None = None
            # count_loci may fail on restricted/inaccessible dirs — leave n_loci as None
            try:
                n_loci = (
                    self._count_loci(dir_name, token=token)
                    if token is not None
                    else self._count_loci(dir_name)
                )
            except UrlGuardError:
                raise
            except (OSError, RuntimeError, ValueError):
                n_loci = None

            results.append(
                SchemeInfo(
                    scheme_name=dir_name,
                    display_name=dir_name.replace(".", " "),
                    organism=organism,
                    scheme_type=s_type,
                    compute_type=s_type,
                    n_loci=n_loci or 0,
                    provider=self.name,
                    extra={"directory": dir_name},
                )
            )

        return results

    def _count_loci(self, dir_name: str, *, token: str | None = None) -> int:
        """Count number of loci by listing the scheme HTTP directory."""
        _validate_scheme_identifier(dir_name, "Enterobase directory")
        url = f"{_BASE_URL}/{dir_name}/"
        resp = _safe_get(url, timeout=120, headers=self._auth_headers(token))
        if resp.status_code == 403:
            logger.warning(
                "[enterobase] Directory '%s' returned 403 Forbidden. "
                "This scheme may require authentication or be restricted.",
                dir_name,
            )
            return 0
        resp.raise_for_status()
        return len(_parse_loci_from_listing(resp.text, strict=False))

    def download_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "mlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict[str, Any] | None = None,
        *,
        token: str | None = None,
    ) -> None:
        """Download allele FASTAs and ST profiles from Enterobase via HTTP.

        Uses aria2c batch mode for parallel downloading when available.
        All .fasta.gz files are downloaded first, then decompressed to .tfa.
        """
        dir_name = _resolve_dir_name(scheme_name, scheme_type, extra=extra)
        dest_dir.mkdir(parents=True, exist_ok=True)
        auth_headers = self._auth_headers(token)

        logger.info("[enterobase] Downloading %s (%s) …", scheme_name, dir_name)

        loci = (
            self._get_loci(dir_name, token=token)
            if token is not None
            else self._get_loci(dir_name)
        )
        if not loci:
            raise RuntimeError(
                f"[enterobase] No loci found for scheme '{scheme_name}' ({dir_name})"
            )
        logger.info("[enterobase] %d loci to download", len(loci))

        # Build URL/dest pairs for batch download — only for loci that are
        # not extracted yet. ``.tfa`` is the final artifact: once it exists
        # (decompression is atomic) the locus is complete, because the
        # ``.gz`` intermediate is deleted right after extraction. Listing
        # extracted loci again would re-download every one of them on each
        # retry of a large scheme.
        url_dest_pairs = []
        already_extracted = 0
        for locus in loci:
            tfa_path = dest_dir / f"{locus}.tfa"
            if tfa_path.exists():
                already_extracted += 1
                continue
            gz_path = dest_dir / f"{locus}.fasta.gz"
            url = f"{_BASE_URL}/{dir_name}/{locus}.fasta.gz"
            url_dest_pairs.append((url, gz_path))
        if already_extracted:
            logger.info(
                "[enterobase] %d/%d loci already extracted — resuming",
                already_extracted,
                len(loci),
            )

        # Batch download all .fasta.gz files
        if url_dest_pairs:
            download_required_files(
                url_dest_pairs,
                provider_name=self.name,
                download_tool=download_tool,
                max_connections=max_connections or 4,
                headers=auth_headers or None,
            )

        # Decompress downloaded .fasta.gz to .tfa (parallel; also cleans
        # stale .gz leftovers next to already-extracted .tfa files)
        self._extract_loci(dest_dir, loci, validate=False)

        profile_rows = self._download_profiles(
            dir_name,
            loci,
            dest_dir,
            scheme_name,
            download_tool=download_tool,
            max_connections=max_connections,
            headers=auth_headers or None,
        )
        profiles_url = f"{_BASE_URL}/{dir_name}/profiles.list.gz"
        profiles_headers = (
            _head_remote_file(profiles_url, headers=auth_headers)
            if auth_headers
            else _head_remote_file(profiles_url)
        )

        # Per-locus fingerprints (ETag/Last-Modified) are intentionally NOT
        # probed here: HEAD-ing every locus right after downloading all of
        # them doubles the request count for zero benefit. ``locus_remote``
        # starts empty and the first ``scheme update`` records fresh
        # fingerprints while trusting valid local files (see update_scheme).
        meta = _build_scheme_meta(
            scheme_name=scheme_name,
            provider_name=self.name,
            dir_name=dir_name,
            dest_dir=dest_dir,
            loci=loci,
            profiles_remote=profiles_headers,
            locus_remote={},
            downloaded_at=utc_now_iso(),
            profile_rows=profile_rows,
        )
        atomic_write_text(dest_dir / ".meta.json", json.dumps(meta, indent=2))
        logger.info("[enterobase] Done → %s", dest_dir)

    def _fetch_locus_headers(
        self,
        dir_name: str,
        loci: list[str],
        *,
        headers: dict[str, str] | None = None,
    ) -> dict[str, dict[str, str]]:
        """HEAD-probe every locus ``.fasta.gz`` in parallel.

        Returns a ``locus -> {etag, last_modified, content_length}`` map
        used for future ``update_scheme`` change detection. Parallel HEADs
        keep a 3000-locus scheme from serializing one request per locus.
        """

        def _fetch(locus: str) -> tuple[str, dict[str, str]]:
            locus_url = f"{_BASE_URL}/{dir_name}/{locus}.fasta.gz"
            resp_headers = (
                _head_remote_file(locus_url, headers=headers)
                if headers
                else _head_remote_file(locus_url)
            )
            return (locus, resp_headers)

        result: dict[str, dict[str, str]] = {}
        with concurrent.futures.ThreadPoolExecutor(max_workers=16) as executor:
            futures = [executor.submit(_fetch, locus) for locus in loci]
            for future in concurrent.futures.as_completed(futures):
                locus, headers = future.result()
                result[locus] = headers
        return result

    def _extract_loci(
        self,
        dest_dir: Path,
        loci: list[str],
        *,
        validate: bool,
        overwrite: bool = False,
    ) -> None:
        """Decompress locus ``.fasta.gz`` files into ``.tfa`` in parallel.

        Each locus is independent (read + gunzip + atomic write + gz
        cleanup), so a thread pool turns a serial 3000-file walk into a
        short parallel burst. The atomic write itself (mkstemp + rename,
        no fsync) is cheap — its purpose is crash safety: a ``.tfa`` that
        exists is always complete, which the resume logic relies on.

        With *validate*, each extracted ``.tfa`` is also checked as FASTA.
        With *overwrite*, a present ``.gz`` replaces an existing ``.tfa``
        (update semantics: fresh data wins); otherwise an existing
        ``.tfa`` is kept and only stale ``.gz`` leftovers are cleaned
        (download/resume semantics).
        All loci are processed even if some fail; the first failure is
        re-raised after the pool drains (successful files are kept so a
        re-run resumes instead of restarting).
        """
        if not loci:
            return

        if validate and overwrite:
            # Two-phase staging for updates: decompress and validate every
            # locus into a sibling .tmp file BEFORE replacing any live .tfa.
            staged: list[tuple[Path, Path, Path]] = []

            def _stage(locus: str) -> tuple[Path, Path, Path] | None:
                gz_path = dest_dir / f"{locus}.fasta.gz"
                tfa_path = dest_dir / f"{locus}.tfa"
                if gz_path.exists():
                    try:
                        payload = gzip.decompress(gz_path.read_bytes())
                    except (OSError, EOFError, zlib.error) as exc:
                        gz_path.unlink(missing_ok=True)
                        raise RuntimeError(
                            f"[enterobase] Failed to decompress {locus}: {exc}"
                        ) from exc
                    tmp_path = dest_dir / f".{locus}.tfa.tmp"
                    try:
                        tmp_path.write_bytes(payload)
                        if not is_valid_fasta(tmp_path):
                            gz_path.unlink(missing_ok=True)
                            raise RuntimeError(
                                f"[enterobase] Invalid FASTA content after update: "
                                f"{locus}"
                            )
                    except BaseException:
                        tmp_path.unlink(missing_ok=True)
                        raise
                    return (tmp_path, tfa_path, gz_path)
                if not is_valid_fasta(tfa_path):
                    raise RuntimeError(
                        f"[enterobase] Invalid FASTA content after update: {locus}"
                    )
                return None

            logger.info("[enterobase] Decompressing %d files …", len(loci))
            first_error: BaseException | None = None
            with concurrent.futures.ThreadPoolExecutor(max_workers=16) as executor:
                futures = {executor.submit(_stage, locus): locus for locus in loci}
                for future in concurrent.futures.as_completed(futures):
                    exc = future.exception()
                    if exc is not None:
                        logger.error("%s", exc)
                        if first_error is None:
                            first_error = exc
                    else:
                        entry = future.result()
                        if entry is not None:
                            staged.append(entry)
            if first_error is not None:
                for tmp_path, _tfa_path, _gz_path in staged:
                    tmp_path.unlink(missing_ok=True)
                raise first_error
            for tmp_path, tfa_path, gz_path in staged:
                tmp_path.replace(tfa_path)
                gz_path.unlink(missing_ok=True)
            return

        def _extract(locus: str) -> None:
            gz_path = dest_dir / f"{locus}.fasta.gz"
            tfa_path = dest_dir / f"{locus}.tfa"
            if gz_path.exists() and (overwrite or not tfa_path.exists()):
                try:
                    payload = gzip.decompress(gz_path.read_bytes())
                except (OSError, EOFError, zlib.error) as exc:
                    raise RuntimeError(
                        f"[enterobase] Failed to decompress {locus}: {exc}"
                    ) from exc
                if validate:
                    tmp_path = dest_dir / f".{locus}.tfa.tmp"
                    try:
                        tmp_path.write_bytes(payload)
                        if not is_valid_fasta(tmp_path):
                            gz_path.unlink(missing_ok=True)
                            raise RuntimeError(
                                f"[enterobase] Invalid FASTA content after update: "
                                f"{locus}"
                            )
                        tmp_path.replace(tfa_path)
                    except BaseException:
                        tmp_path.unlink(missing_ok=True)
                        raise
                else:
                    atomic_write_bytes(tfa_path, payload)
            # Clean up .gz file (also stale leftovers next to an existing .tfa)
            gz_path.unlink(missing_ok=True)
            if validate and not is_valid_fasta(tfa_path):
                raise RuntimeError(
                    f"[enterobase] Invalid FASTA content after update: {locus}"
                )

        logger.info("[enterobase] Decompressing %d files …", len(loci))
        first_error = None
        with concurrent.futures.ThreadPoolExecutor(max_workers=16) as executor:
            futures = {executor.submit(_extract, locus): locus for locus in loci}
            for future in concurrent.futures.as_completed(futures):
                exc = future.exception()
                if exc is not None:
                    logger.error("%s", exc)
                    if first_error is None:
                        first_error = exc
        if first_error is not None:
            raise first_error

    def update_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "mlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict[str, Any] | None = None,
        *,
        token: str | None = None,
    ) -> bool:
        """Re-download only the files whose remote headers changed.

        Probes every locus ``.fasta.gz`` and the profiles archive with HEAD
        requests (ETag / Last-Modified / Content-Length) plus FASTA
        validity, re-downloads and decompresses only the changed or
        missing ones, and rewrites ``.meta.json`` with the fresh headers.
        Loci without a stored fingerprint (fresh downloads record none)
        are trusted when their local ``.tfa`` is present and valid; this
        pass records their fingerprint for exact comparisons later.
        Returns whether any locus, profile, or the locus set changed.
        """
        meta_file = dest_dir / ".meta.json"
        local_meta = _read_local_meta(meta_file)
        dir_name = _resolve_dir_name(
            scheme_name, scheme_type, extra=extra, local_meta=local_meta
        )
        auth_headers = self._auth_headers(token)

        profiles_url = f"{_BASE_URL}/{dir_name}/profiles.list.gz"
        profiles_headers = (
            _head_remote_file(profiles_url, headers=auth_headers)
            if auth_headers
            else _head_remote_file(profiles_url)
        )
        raw_old_profiles = local_meta.get("profiles_remote")
        old_profiles = raw_old_profiles if isinstance(raw_old_profiles, dict) else {}

        loci = (
            self._get_loci(dir_name, token=token)
            if token is not None
            else self._get_loci(dir_name)
        )
        if not loci:
            raise RuntimeError(
                f"[enterobase] No loci found for scheme '{scheme_name}' ({dir_name})"
            )
        raw_local_loci = local_meta.get("loci")
        local_loci = (
            {str(loc) for loc in raw_local_loci if isinstance(loc, str)}
            if isinstance(raw_local_loci, list)
            else set()
        )
        loci_changed = set(loci) != local_loci

        profile_changed = (
            _headers_changed(old_profiles, profiles_headers)
            or not (dest_dir / f"{scheme_name}.txt").exists()
        )

        raw_old_locus_meta = local_meta.get("locus_remote")
        old_locus_meta = (
            raw_old_locus_meta if isinstance(raw_old_locus_meta, dict) else {}
        )
        changed_loci: list[str] = []
        new_locus_meta = (
            self._fetch_locus_headers(dir_name, loci, headers=auth_headers)
            if auth_headers
            else self._fetch_locus_headers(dir_name, loci)
        )
        for locus in loci:
            headers = new_locus_meta[locus]
            local_tfa = dest_dir / f"{locus}.tfa"
            raw_old_headers = old_locus_meta.get(locus)
            old_headers = raw_old_headers if isinstance(raw_old_headers, dict) else {}
            # No stored fingerprint (fresh download, or pre-fingerprint
            # cache): trust a valid local file instead of re-downloading,
            # and let the fresh headers below seed future comparisons.
            fingerprint_changed = bool(old_headers) and _headers_changed(
                old_headers, headers
            )
            if (
                fingerprint_changed
                or not local_tfa.exists()
                or not is_valid_fasta(local_tfa)
            ):
                changed_loci.append(locus)

        if changed_loci:
            logger.info(
                "[enterobase] Updating %d/%d loci in parallel ...",
                len(changed_loci),
                len(loci),
            )
            pairs = [
                (
                    f"{_BASE_URL}/{dir_name}/{locus}.fasta.gz",
                    dest_dir / f"{locus}.fasta.gz",
                )
                for locus in changed_loci
            ]
            download_required_files(
                pairs,
                provider_name=self.name,
                download_tool=download_tool,
                max_connections=max_connections or 4,
                headers=auth_headers or None,
            )
            self._extract_loci(dest_dir, changed_loci, validate=True, overwrite=True)

        profile_rows: int | None = None
        if profile_changed:
            profile_kwargs: dict[str, Any] = {
                "download_tool": download_tool,
                "max_connections": max_connections,
                "overwrite": True,
            }
            if auth_headers:
                profile_kwargs["headers"] = auth_headers
            profile_rows = self._download_profiles(
                dir_name,
                loci,
                dest_dir,
                scheme_name,
                **profile_kwargs,
            )
        else:
            raw_profile_meta = local_meta.get("profile_meta")
            if isinstance(raw_profile_meta, dict):
                existing_records = raw_profile_meta.get("records")
                if (
                    isinstance(existing_records, int)
                    and not isinstance(existing_records, bool)
                    and existing_records > 0
                ):
                    profile_rows = existing_records

        removed_loci = sorted(local_loci - set(loci))
        for stale_locus in removed_loci:
            try:
                _validate_scheme_identifier(stale_locus, "Enterobase locus name")
            except ValueError:
                continue
            (dest_dir / f"{stale_locus}.tfa").unlink(missing_ok=True)

        now = utc_now_iso()
        meta = _build_scheme_meta(
            scheme_name=scheme_name,
            provider_name=self.name,
            dir_name=dir_name,
            dest_dir=dest_dir,
            loci=loci,
            profiles_remote=profiles_headers,
            locus_remote=new_locus_meta,
            downloaded_at=str(local_meta.get("downloaded_at") or now),
            updated_at=now,
            profile_rows=profile_rows,
        )
        atomic_write_text(meta_file, json.dumps(meta, indent=2))

        return bool(changed_loci or profile_changed or loci_changed)

    def _get_loci(self, dir_name: str, *, token: str | None = None) -> list[str]:
        """Get list of locus names from the scheme HTTP directory listing."""
        _validate_scheme_identifier(dir_name, "Enterobase directory")
        url = f"{_BASE_URL}/{dir_name}/"
        try:
            resp = fetch_with_retry(
                "GET", url, timeout=30, headers=self._auth_headers(token)
            )
        except RuntimeError as exc:
            if "HTTP 403" in str(exc):
                raise RuntimeError(
                    f"Enterobase returned 403 Forbidden for '{dir_name}'. "
                    "This scheme may require authentication (--token) or "
                    "be unavailable. Try the same scheme from another provider."
                ) from exc
            raise

        loci = _parse_loci_from_listing(resp.text, strict=True)
        if not loci:
            raise RuntimeError(f"[enterobase] No loci found in directory '{dir_name}'")
        return loci

    def _download_profiles(
        self,
        dir_name: str,
        loci: list[str],
        dest_dir: Path,
        scheme_name: str,
        *,
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        overwrite: bool = False,
        headers: dict[str, str] | None = None,
    ) -> int | None:
        """Download and convert ST profiles to MLST format.

        Streams the archive line by line: cgMLST ``profiles.list.gz``
        archives reach ~1.5 GB compressed (~14 GB raw) and must never be
        held in memory at once. The ``.gz`` is kept when anything fails so
        a retry resumes the download instead of restarting it. Returns the
        converted row count, or ``None`` when an existing file was reused.
        """
        dest_file = dest_dir / f"{scheme_name}.txt"
        if dest_file.exists() and not overwrite:
            logger.debug("Profiles already exist")
            return None

        gz_path = dest_dir / "profiles.list.gz"
        url = f"{_BASE_URL}/{dir_name}/profiles.list.gz"
        logger.info("[enterobase] Downloading ST profiles …")

        try:
            dl_kwargs: dict[str, Any] = {
                "tool": download_tool,
                "max_connections": max_connections,
            }
            if headers:
                dl_kwargs["headers"] = headers
            download_file(url, gz_path, **dl_kwargs)
            rows = _convert_profiles_archive(gz_path, dest_file, loci)
        except UrlGuardError:
            raise
        except (OSError, RuntimeError, ValueError, EOFError, zlib.error) as exc:
            raise RuntimeError(
                f"[enterobase] Failed to download profiles: {exc}"
            ) from exc
        gz_path.unlink(missing_ok=True)
        logger.info("[enterobase] Profiles converted: %d STs", rows)
        return rows


def _convert_profiles_archive(gz_path: Path, dest_file: Path, loci: list[str]) -> int:
    """Stream-convert a ``profiles.list.gz`` archive into an MLST TSV.

    Reads the archive line by line and writes the converted TSV to a
    ``.tmp`` sibling that atomically replaces *dest_file*, so peak memory
    stays flat regardless of archive size — cgMLST profiles archives reach
    ~1.5 GB compressed (~14 GB raw, ~750k rows), which the previous
    whole-file approach loaded into RAM several times over. Returns the
    number of ST rows written.
    """
    tmp_file = dest_file.parent / f"{dest_file.name}.tmp"
    tmp_file.unlink(missing_ok=True)
    header: list[str] | None = None
    indices: list[int] | None = None
    rows = 0
    try:
        with gzip.open(gz_path, "rt") as src, tmp_file.open("w") as out:
            for line in src:
                line = line.rstrip("\r\n")
                if header is None:
                    if not line:
                        continue
                    header = line.split("\t")
                    if not header or header[0].strip().lstrip("#").upper() != "ST":
                        raise RuntimeError(
                            f"[enterobase] Unexpected profiles archive header: "
                            f"{header[:3]!r}"
                        )
                    out.write("ST\t" + "\t".join(loci) + "\n")
                    continue
                if indices is None:
                    # Resolve locus -> column once; per-row work stays C-level.
                    column_of = {name: i for i, name in enumerate(header[1:], 1)}
                    indices = [column_of.get(locus, -1) for locus in loci]
                fields = line.split("\t")
                if len(fields) < len(header):
                    continue
                allele_values = [fields[i] if i >= 0 else "-" for i in (indices or [])]
                out.write(fields[0] + "\t" + "\t".join(allele_values) + "\n")
                rows += 1
                if rows % 100_000 == 0:
                    logger.info("[enterobase] Profiles converted: %d STs …", rows)
    except BaseException:
        tmp_file.unlink(missing_ok=True)
        raise
    if header is None:
        tmp_file.unlink(missing_ok=True)
        raise RuntimeError("[enterobase] profiles archive contained no data")
    tmp_file.replace(dest_file)
    return rows


def _head_remote_file(
    url: str, *, headers: dict[str, str] | None = None
) -> dict[str, str]:
    # fetch_with_retry adds exponential backoff (with Retry-After support)
    # so a mid-connection TLS reset no longer aborts the whole scheme run.
    resp = fetch_with_retry("HEAD", url, timeout=30, headers=headers)
    return {
        "etag": resp.headers.get("ETag", ""),
        "last_modified": resp.headers.get("Last-Modified", ""),
        "content_length": resp.headers.get("Content-Length", ""),
    }


def _headers_changed(old: dict[str, Any], new: dict[str, str]) -> bool:
    return (
        str(old.get("etag", "")) != new.get("etag", "")
        or str(old.get("last_modified", "")) != new.get("last_modified", "")
        or str(old.get("content_length", "")) != new.get("content_length", "")
    )


def _safe_get(
    url: str,
    *,
    timeout: float,
    headers: dict[str, str] | None = None,
) -> requests.Response:
    """GET *url* while running ``assert_public_url`` on initial URL and redirects."""
    current_url = url
    req_headers = dict(headers) if headers else {}
    for _ in range(_MAX_REDIRECTS + 1):
        assert_public_url(current_url)
        resp = requests.get(
            current_url,
            timeout=timeout,
            headers=req_headers,
            allow_redirects=False,
        )
        if resp.status_code not in _REDIRECT_STATUSES:
            return resp
        location = resp.headers.get("Location") or resp.headers.get("location")
        if not location:
            return resp
        close_fn = getattr(resp, "close", None)
        if callable(close_fn):
            close_fn()
        next_url = urljoin(current_url, str(location))
        if urlparse(next_url).netloc.lower() != urlparse(current_url).netloc.lower():
            req_headers.pop("Authorization", None)
        current_url = next_url
    raise RuntimeError(f"Too many redirects fetching {url}")


def _parse_loci_from_listing(html: str, *, strict: bool) -> list[str]:
    """Extract sorted locus names from an Enterobase directory listing HTML."""
    loci: list[str] = []
    for line in html.split("\n"):
        match = re.search(r'href="([^"/]+)\.fasta\.gz"', line)
        if not match:
            continue
        locus_name = Path(match.group(1)).name
        if locus_name.endswith("_ref") or locus_name.endswith(".ref"):
            continue
        try:
            _validate_scheme_identifier(locus_name, "Enterobase locus name")
        except ValueError:
            if strict:
                raise
            continue
        loci.append(locus_name)
    return sorted(set(loci))


def _read_local_meta(meta_file: Path) -> dict[str, Any]:
    if not meta_file.exists():
        return {}
    try:
        loaded = json.loads(meta_file.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning("[enterobase] Failed to read metadata %s: %s", meta_file, exc)
        return {}
    if not isinstance(loaded, dict):
        logger.warning("[enterobase] Ignoring non-object metadata in %s", meta_file)
        return {}
    return loaded


def _resolve_dir_name(
    scheme_name: str,
    scheme_type: str,
    *,
    extra: dict[str, Any] | None = None,
    local_meta: dict[str, Any] | None = None,
) -> str:
    dir_name = str((extra or {}).get("directory") or "").strip()
    if not dir_name and local_meta:
        dir_name = str(local_meta.get("directory") or "").strip()
    if not dir_name:
        if scheme_name in _SCHEME_ALIASES.values():
            dir_name = scheme_name
        else:
            resolved = _resolve_enterobase_scheme_name(scheme_name, scheme_type)
            dir_name = _SCHEME_ALIASES[resolved]
    return _validate_scheme_identifier(dir_name, "Enterobase directory")


def _build_scheme_meta(
    *,
    scheme_name: str,
    provider_name: str,
    dir_name: str,
    dest_dir: Path,
    loci: list[str],
    profiles_remote: dict[str, str],
    locus_remote: dict[str, dict[str, str]],
    downloaded_at: str,
    updated_at: str | None = None,
    profile_rows: int | None = None,
) -> dict[str, Any]:
    resolved_profile_rows = (
        profile_rows
        if profile_rows is not None
        else count_profile_rows(dest_dir / f"{scheme_name}.txt")
    )
    meta: dict[str, Any] = {
        "scheme": scheme_name,
        "provider": provider_name,
        "scheme_type": _classify_scheme_type(dir_name),
        "directory": dir_name,
        "downloaded_at": downloaded_at,
        "loci": loci,
        "locus_meta": {
            locus: {"records": count_fasta_records(dest_dir / f"{locus}.tfa")}
            for locus in loci
        },
        "profile_meta": {
            "records": resolved_profile_rows,
        },
        "profiles_remote": profiles_remote,
        "locus_remote": locus_remote,
    }
    if updated_at is not None:
        meta["updated_at"] = updated_at
    return meta


def _resolve_enterobase_scheme_name(scheme_name: str, scheme_type: str) -> str:
    if scheme_name in _SCHEME_ALIASES:
        return scheme_name
    typed = f"{scheme_name}_{scheme_type}"
    if typed in _SCHEME_ALIASES:
        return typed
    raise ValueError(
        f"Unknown Enterobase scheme: {scheme_name}. "
        "Run 'gmlst scheme list -p enterobase' to see available schemes."
    )
