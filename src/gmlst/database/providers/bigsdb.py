"""BIGSdb provider — covers both PubMLST and Pasteur (identical REST API).

API structure (verified against both hosts):
  GET <base>/               → list of organism groups:
    [{"name": "saureus", "description": "...", "databases": [
        {"name": "pubmlst_saureus_isolates", "href": "...", "description": "..."},
        {"name": "pubmlst_saureus_seqdef",   "href": "...", "description": "..."},
    ]}, ...]

  GET <seqdef>/schemes → {"schemes": [{"scheme": "<url>", "description": "MLST"}, ...]}
                               "description": "MLST", "locus_count": 7, ...}
  #  GET <locus_url>/alleles_fasta  → FASTA text

scheme_type mapping:
  "mlst"   → description contains "MLST" (case-insensitive), locus_count <= 10
  "cgmlst" → description contains "cgMLST" or "core genome"
  "wgmlst" → description contains "wgMLST" or "whole genome"
"""

from __future__ import annotations

import concurrent.futures
import contextlib
import json
import logging
import os
import re
import time
from pathlib import Path
from typing import Any

from gmlst.database._download_batch import _is_download_complete
from gmlst.database.atomic import atomic_write_text
from gmlst.database.cache import _load_blocked_schemes, _validate_scheme_identifier
from gmlst.database.download import (
    DownloadTool,
    _NonRetryableDownloadError,
    download_file,
    download_file_requests,
    fetch_json,
)
from gmlst.database.providers.base import (
    SchemeInfo,
    download_required_files,
    generate_scheme_base_name,
)
from gmlst.fasta_io import count_fasta_records, count_profile_rows, utc_now_iso

logger = logging.getLogger(__name__)


# How to classify schemes by description keyword
_TYPE_KEYWORDS: dict[str, list[str]] = {
    "mlst": ["mlst"],
    "cgmlst": ["cgmlst", "core genome mlst", "core-genome"],
    "wgmlst": ["wgmlst", "whole genome mlst", "whole-genome"],
}


def _load_mapping_json(filename: str) -> dict[str, Any]:
    """Load a JSON mapping file from package data, filtering keys starting with '_'."""
    try:
        import importlib.resources as pkg_resources

        mapping_path = Path(str(pkg_resources.files("gmlst") / "data" / filename))
        if mapping_path.is_file():
            with mapping_path.open() as f:
                data = json.load(f)
                if isinstance(data, dict):
                    return {k: v for k, v in data.items() if not k.startswith("_")}
    except (OSError, json.JSONDecodeError, ValueError) as e:
        logger.warning("Could not load %s: %s", filename, e)
    return {}


# Load organism name mapping for all providers
_ORGANISM_MAPPINGS: dict[str, dict[str, str]] = _load_mapping_json(
    "organism_mapping.json"
)

# Exact seqdef database pins for scheme bases whose PubMLST REST org hosts
# several species-specific databases in arbitrary list order (org-level
# organism mapping alone could resolve to a sibling database).
_SEQDEF_DB_ALIASES: dict[str, str] = {
    "bcepacia": "pubmlst_bcc_seqdef",
    "cacnes": "pubmlst_pacnes_seqdef",
    "cliberibacter": "pubmlst_liberibacter_seqdef",
    "ganatis": "pubmlst_gallibacterium_seqdef",
    "gparasuis": "pubmlst_hparasuis_seqdef",
    "hpylori": "pubmlst_helicobacter_seqdef",
    "pmlst": "pubmlst_plasmid_seqdef",
}


class BigSdbProvider:
    """Database provider for BIGSdb-powered REST APIs (PubMLST, Pasteur)."""

    def __init__(self, name: str, base_url: str, label: str) -> None:
        self._name = name
        self._base_url = base_url.rstrip("/")
        self._label = label

    def _api_key_env_var(self) -> str:
        return f"GMLST_{self._name.upper()}_API_KEY"

    def _auth_headers(self) -> dict[str, str]:
        key = os.getenv(self._api_key_env_var(), "")
        if key:
            return {"X-API-Key": key}
        return {}

    def _api_key_setup_hint(self) -> str:
        if self._name == "pasteur":
            return (
                "Request a Personal API Key at "
                "https://bigsdb.pasteur.fr/requesting-api-key/ "
                "(ensure your Pasteur account is registered to this seqdef database) "
                "and set it via `gmlst config set GMLST_PASTEUR_API_KEY <key>`."
            )
        if self._name == "pubmlst":
            return (
                "Generate a Personal API Key from your PubMLST account profile "
                "(https://pubmlst.org/) and set it via "
                "`gmlst config set GMLST_PUBMLST_API_KEY <key>`."
            )
        return (
            f"Configure an API key via "
            f"`gmlst config set {self._api_key_env_var()} <key>`."
        )

    @staticmethod
    def _extract_auth_restriction_message(payload: dict[str, Any]) -> str:
        msg = " ".join(str(payload.get("message") or "").split())
        lower = msg.lower()
        if msg and ("authenticate" in lower or "restricted" in lower):
            return msg
        return ""

    # ------------------------------------------------------------------
    # Provider Protocol
    # ------------------------------------------------------------------

    @property
    def name(self) -> str:
        """Short identifier, e.g. ``"pubmlst"`` or ``"pasteur"``."""
        return self._name

    @property
    def label(self) -> str:
        """Human-readable provider name, e.g. ``"PubMLST"``."""
        return self._label

    # PubMLST rate-limits bursts (~10 rapid connections); Pasteur's reverse
    # proxy is stricter still, so large/Pasteur transfers are capped and paced.
    _LOCUS_COUNT_WORKERS = 4
    _LARGE_SCHEME_LOCI_THRESHOLD = 25

    def _batch_politeness(
        self,
        n_files: int,
        download_tool: DownloadTool,
        max_connections: int | None,
    ) -> tuple[DownloadTool, int, float, int]:
        """Compute polite ``(tool, max_connections, min_interval, batch_size)``.

        BIGSdb REST endpoints enforce strict per-IP burst/rate limits (HTTP 429).
        In ``auto`` mode, use pooled ``requests`` so Keep-Alive sockets,
        per-host spacing, and shared 429 cooldowns govern every request rather
        than firing unthrottled ``aria2c`` bursts. Explicit ``--download-tool``
        choices are honored when unauthenticated; when an API key is configured,
        ``requests`` is always forced so credentials never enter subprocess argv
        or get dropped.
        """
        has_api_key = bool(self._auth_headers())
        if has_api_key:
            if download_tool not in ("auto", "requests"):
                logger.warning(
                    "[%s] Forcing download tool 'requests' instead of '%s' because "
                    "%s is configured (avoids exposing the API key in subprocess "
                    "arguments or dropping authentication headers)",
                    self._name,
                    download_tool,
                    self._api_key_env_var(),
                )
            effective_tool: DownloadTool = "requests"
        else:
            effective_tool = "requests" if download_tool == "auto" else download_tool
        is_pasteur = self._name == "pasteur"
        is_large = n_files > self._LARGE_SCHEME_LOCI_THRESHOLD

        conn_cap: int | None = None
        raw_cap = os.getenv("GMLST_BIGSDB_MAX_CONNECTIONS", "").strip()
        if raw_cap:
            with contextlib.suppress(ValueError):
                parsed = int(raw_cap)
                if parsed > 0:
                    conn_cap = parsed
        if conn_cap is None:
            if has_api_key:
                conn_cap = 4
            elif is_pasteur or is_large:
                conn_cap = 2
            else:
                conn_cap = 4

        requested = max_connections if max_connections is not None else 4
        effective_conn = max(1, min(requested, conn_cap))

        if is_pasteur:
            min_interval = 0.25 if is_large else 0.10
        else:
            min_interval = 0.15 if is_large else 0.0
        if has_api_key:
            min_interval *= 0.5

        batch_size = (200 if is_pasteur else 250) if is_large else 500
        return effective_tool, effective_conn, min_interval, batch_size

    def list_schemes(self, scheme_type: str = "mlst") -> list[SchemeInfo]:
        """Return all schemes of *scheme_type* available on this BIGSdb host."""
        raw_orgs = _get_json(self._base_url, headers=self._auth_headers())
        if not isinstance(raw_orgs, list):
            raise ValueError(
                f"[{self._name}] Unexpected root API response from {self._base_url}: "
                f"expected list, got {type(raw_orgs).__name__}"
            )
        orgs: list[dict[str, Any]] = [org for org in raw_orgs if isinstance(org, dict)]

        # First pass: collect all schemes with their base names (sequential —
        # order matters for stable scheme numbering).
        raw_schemes: list[dict[str, Any]] = []
        seqdef_urls = [
            (org, seqdef_info)
            for org in orgs
            for seqdef_info in _find_seqdef_databases(org)
        ]

        for index, (org, seqdef_info) in enumerate(seqdef_urls, 1):
            _log_catalog_progress("Fetching scheme lists", index, len(seqdef_urls))
            seqdef_url = str(seqdef_info.get("url") or "")
            if not seqdef_url:
                continue
            db_desc = str(seqdef_info.get("description") or "")
            org_name = str(org.get("name") or "")
            org_desc = str(org.get("description") or org_name)
            organism_name = _extract_organism_name(db_desc) or org_desc

            # Apply organism name mapping if available for this provider
            provider_mappings = _ORGANISM_MAPPINGS.get(self._name, {})
            if org_name in provider_mappings:
                organism_name = provider_mappings[org_name]

            # Generate short base name for scheme naming (e.g., "lmonocytogenes")
            base_name = generate_scheme_base_name(organism_name)

            try:
                auth_headers = self._auth_headers()
                schemes = (
                    _fetch_schemes(seqdef_url, headers=auth_headers)
                    if auth_headers
                    else _fetch_schemes(seqdef_url)
                )
            except (RuntimeError, OSError, ValueError) as exc:
                logger.warning("Could not fetch schemes for %s: %s", seqdef_url, exc)
                continue

            for scheme_entry in schemes:
                if not isinstance(scheme_entry, dict):
                    continue
                s_url = str(scheme_entry.get("scheme") or "")
                s_desc = str(scheme_entry.get("description") or "")
                display_name = f"{organism_name} {s_desc}".strip()
                classify_text = display_name or s_desc
                s_type = _classify_scheme_type(classify_text)
                compute_type = _compute_scheme_type(classify_text)

                if scheme_type != "all" and s_type != scheme_type:
                    continue

                raw_schemes.append(
                    {
                        "base_name": base_name,
                        "organism_name": organism_name,
                        "display_name": display_name,
                        "s_desc": s_desc,
                        "s_type": s_type,
                        "compute_type": compute_type,
                        "n_loci": _safe_int(scheme_entry.get("locus_count"), 0),
                        "s_url": s_url,
                        "seqdef_url": seqdef_url,
                    }
                )

        # Second pass: fetch missing locus counts concurrently (bounded pool
        # keeps us under the server's burst rate limit).
        pending = [raw for raw in raw_schemes if not raw["n_loci"] and raw["s_url"]]
        if pending:
            workers = 2 if self._name == "pasteur" else self._LOCUS_COUNT_WORKERS
            logger.info(
                "[%s] Fetching locus counts for %d schemes (%d workers) …",
                self._name,
                len(pending),
                workers,
            )
            with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
                futures = {
                    executor.submit(self._fetch_locus_count, raw["s_url"]): raw
                    for raw in pending
                }
                for done_index, future in enumerate(
                    concurrent.futures.as_completed(futures), 1
                ):
                    _log_catalog_progress(
                        "Fetching locus counts", done_index, len(pending)
                    )
                    raw = futures[future]
                    with contextlib.suppress(OSError, ValueError, RuntimeError):
                        raw["n_loci"] = future.result()

        # Third pass: assign sequential numbers to each base_name group
        from collections import defaultdict

        name_counters: dict[str, int] = defaultdict(int)

        results: list[SchemeInfo] = []
        for raw in raw_schemes:
            base_name = raw["base_name"]
            name_counters[base_name] += 1
            scheme_name = f"{base_name}_{name_counters[base_name]}"

            results.append(
                SchemeInfo(
                    scheme_name=scheme_name,
                    display_name=raw["display_name"],
                    organism=raw["organism_name"],
                    scheme_type=raw["s_type"],
                    compute_type=raw["compute_type"],
                    n_loci=raw["n_loci"],
                    provider=self._name,
                    extra={
                        "seqdef_url": raw["seqdef_url"],
                        "scheme_url": raw["s_url"],
                    },
                )
            )

        return results

    def _fetch_locus_count(self, scheme_url: str) -> int:
        """Fetch locus_count for one scheme URL; 0 on failure (warns)."""
        try:
            detail = _get_json(scheme_url, headers=self._auth_headers())
            if isinstance(detail, dict):
                raw_count = detail.get("locus_count")
                if raw_count is not None:
                    return _safe_int(raw_count, 0)
                raw_loci = detail.get("loci")
                return len(raw_loci) if isinstance(raw_loci, list) else 0
        except (OSError, ValueError, TypeError, RuntimeError) as exc:
            logger.warning("Failed to fetch locus count for %s: %s", scheme_url, exc)
        return 0

    def _fetch_scheme_detail(
        self,
        scheme_name: str,
        scheme_type: str,
        extra: dict[str, Any] | None = None,
    ) -> tuple[str, str, dict]:
        """Resolve seqdef/scheme URLs and fetch validated scheme detail.

        Catalog ``extra`` URLs win when present: lineage-scoped schemes are
        display type ``other`` but compute type ``mlst``, so re-classifying the
        description by *scheme_type* would miss them.

        Returns ``(seqdef_url, scheme_url, scheme_detail)`` where
        *scheme_detail* is guaranteed to be a dict with a non-empty ``loci``
        list.
        """
        extra = extra or {}
        seqdef_url = str(extra.get("seqdef_url") or "").strip()
        if seqdef_url:
            logger.info("[%s] Using catalog seqdef: %s", self._name, seqdef_url)
        else:
            seqdef_url, matched_db = self._resolve_seqdef_url(scheme_name)
            logger.info(
                "[%s] Resolved seqdef: %s (%s)", self._name, matched_db, seqdef_url
            )

        scheme_url = str(extra.get("scheme_url") or "").strip()
        if scheme_url:
            logger.info("[%s] Using catalog scheme: %s", self._name, scheme_url)
        else:
            scheme_url = _resolve_scheme_url(self, seqdef_url, scheme_name, scheme_type)
            logger.info("[%s] Using scheme: %s", self._name, scheme_url)

        try:
            scheme_detail = _get_json(scheme_url, headers=self._auth_headers())
        except _NonRetryableDownloadError as exc:
            if exc.status_code in (401, 403):
                detail = f": {exc.upstream_message}" if exc.upstream_message else ""
                raise RuntimeError(
                    f"[{self._name}] Authentication failed (HTTP {exc.status_code}) "
                    f"for '{scheme_name}'{detail}. "
                    f"Check {self._api_key_env_var()}. {self._api_key_setup_hint()}"
                ) from exc
            raise
        if not isinstance(scheme_detail, dict):
            raise ValueError(f"Unexpected scheme response for '{scheme_name}'")
        restriction_msg = self._extract_auth_restriction_message(scheme_detail)
        if restriction_msg:
            logger.warning(
                "[%s] %s (set %s for full post-2024 dataset access)",
                self._name,
                restriction_msg,
                self._api_key_env_var(),
            )
        raw_loci = scheme_detail.get("loci")
        loci_urls: list[str] = raw_loci if isinstance(raw_loci, list) else []
        if not loci_urls:
            raise ValueError(
                f"No loci found in scheme '{scheme_url}' for '{scheme_name}'"
            )
        # Locus names become file names and aria2c input lines; validate them
        # before any download starts.
        for locus_url in loci_urls:
            if not isinstance(locus_url, str):
                raise ValueError(f"Invalid BIGSdb locus URL: {locus_url!r}")
            _validate_scheme_identifier(
                locus_url.rstrip("/").split("/")[-1], "BIGSdb locus name"
            )
        return seqdef_url, scheme_url, scheme_detail

    def download_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "mlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict[str, Any] | None = None,
    ) -> None:
        """Download allele FASTAs + ST profile for *scheme_name*."""
        dest_dir.mkdir(parents=True, exist_ok=True)

        seqdef_url, scheme_url, scheme_detail = self._fetch_scheme_detail(
            scheme_name, scheme_type, extra
        )
        loci_urls: list[str] = scheme_detail.get("loci", [])

        eff_tool, eff_conn, min_interval, batch_size = self._batch_politeness(
            len(loci_urls), download_tool, max_connections
        )
        parallel_profile = (
            self._name != "pasteur"
            and len(loci_urls) <= self._LARGE_SCHEME_LOCI_THRESHOLD
        )

        profiles_csv_url = str(scheme_detail.get("profiles_csv") or "").strip()
        profile_dest = dest_dir / f"{scheme_name}.txt"
        profile_tmp = dest_dir / f"{scheme_name}.txt.tmp"
        profile_future: concurrent.futures.Future[None] | None = None
        profile_executor: concurrent.futures.ThreadPoolExecutor | None = None
        auth_headers = self._auth_headers()
        profile_kwargs: dict[str, Any] = {
            "tool": eff_tool,
            "max_connections": eff_conn,
        }
        if min_interval > 0:
            profile_kwargs["min_interval"] = min_interval
        if auth_headers:
            profile_kwargs["headers"] = auth_headers

        if not profiles_csv_url:
            logger.warning("[%s] No profiles_csv for '%s'", self._name, scheme_name)

        # Download allele FASTAs
        logger.info(
            "[%s] Downloading %d loci for '%s' …",
            self._name,
            len(loci_urls),
            scheme_name,
        )
        url_dest_pairs: list[tuple[str, Path]] = []
        for locus_url in loci_urls:
            clean_locus_url = locus_url.rstrip("/")
            locus_name = clean_locus_url.split("/")[-1]
            dest_file = dest_dir / f"{locus_name}.tfa"
            if _is_download_complete(dest_file):
                logger.debug("Skipping %s (already exists)", locus_name)
                continue
            url_dest_pairs.append((f"{clean_locus_url}/alleles_fasta", dest_file))

        restriction_msg = self._extract_auth_restriction_message(scheme_detail)
        profile_promoted = False
        try:
            if url_dest_pairs and restriction_msg:
                probe_url, probe_dest = url_dest_pairs[0]
                try:
                    _probe_first_locus(
                        probe_url,
                        probe_dest,
                        headers=auth_headers or None,
                        min_interval=min_interval,
                    )
                except _NonRetryableDownloadError as exc:
                    if exc.status_code in (401, 403, 404):
                        probe_dest.unlink(missing_ok=True)
                        detail = (
                            f": {exc.upstream_message}" if exc.upstream_message else ""
                        )
                        raise RuntimeError(
                            f"[{self._name}] Scheme '{scheme_name}' requires "
                            "BIGSdb authentication and cannot be downloaded "
                            f"anonymously: {restriction_msg} "
                            f"(locus probe returned HTTP {exc.status_code}"
                            f"{detail}). {self._api_key_setup_hint()}"
                        ) from exc
                    raise

            if (
                profiles_csv_url
                and not _is_download_complete(profile_dest)
                and parallel_profile
            ):
                logger.info("[%s] Downloading ST profile in parallel …", self._name)
                profile_executor = concurrent.futures.ThreadPoolExecutor(max_workers=1)
                profile_future = profile_executor.submit(
                    _download_file,
                    profiles_csv_url,
                    profile_tmp,
                    **profile_kwargs,
                )

            if url_dest_pairs:
                logger.info(
                    "[%s] Downloading %d locus FASTA files "
                    "(tool=%s, connections=%d, interval=%.2fs) ...",
                    self._name,
                    len(url_dest_pairs),
                    eff_tool,
                    eff_conn,
                    min_interval,
                )
                batch_kwargs: dict[str, Any] = {
                    "provider_name": self._name,
                    "download_tool": eff_tool,
                    "max_connections": eff_conn,
                    "headers": auth_headers,
                }
                if min_interval > 0:
                    batch_kwargs["min_interval"] = min_interval
                if batch_size != 500:
                    batch_kwargs["batch_size"] = batch_size
                download_required_files(url_dest_pairs, **batch_kwargs)

            if profile_future is not None:
                try:
                    profile_future.result()
                except _NonRetryableDownloadError as exc:
                    self._raise_if_profile_auth_error(exc, scheme_name)
                    raise
                if not profile_tmp.exists() or profile_tmp.stat().st_size == 0:
                    raise RuntimeError(
                        f"[{self._name}] Empty ST profile download for '{scheme_name}'"
                    )
                profile_tmp.replace(profile_dest)
                profile_promoted = True
            elif profiles_csv_url and not _is_download_complete(profile_dest):
                logger.info("[%s] Downloading ST profile …", self._name)
                try:
                    _download_file(profiles_csv_url, profile_tmp, **profile_kwargs)
                except _NonRetryableDownloadError as exc:
                    self._raise_if_profile_auth_error(exc, scheme_name)
                    raise
                if not profile_tmp.exists() or profile_tmp.stat().st_size == 0:
                    raise RuntimeError(
                        f"[{self._name}] Empty ST profile download for '{scheme_name}'"
                    )
                profile_tmp.replace(profile_dest)
                profile_promoted = True
            if (
                restriction_msg
                and profile_dest.exists()
                and count_profile_rows(profile_dest) == 0
            ):
                logger.warning(
                    "[%s] ST profile table for '%s' contains 0 rows under anonymous "
                    "access; set %s to download post-2024 profiles.",
                    self._name,
                    scheme_name,
                    self._api_key_env_var(),
                )
        finally:
            if profile_executor is not None:
                # Drain the profile thread before unlinking so the cleanup
                # can never race with an in-flight write of the tmp file.
                profile_executor.shutdown(wait=True)
            if not profile_promoted:
                profile_tmp.unlink(missing_ok=True)

        # Write metadata
        meta = {
            "scheme": scheme_name,
            "provider": self._name,
            "scheme_type": scheme_type,
            "seqdef_url": seqdef_url,
            "scheme_url": scheme_url,
            "downloaded_at": utc_now_iso(),
            "loci": [u.rstrip("/").split("/")[-1] for u in loci_urls],
            "locus_meta": {
                path.stem: {
                    "records": count_fasta_records(path),
                    "last_updated": "",
                }
                for path in sorted(dest_dir.glob("*.tfa"))
            },
            "profile_meta": {
                "records": count_profile_rows(profile_dest),
                "last_updated": str(scheme_detail.get("last_updated") or ""),
                "last_added": str(scheme_detail.get("last_added") or ""),
            },
        }
        atomic_write_text(dest_dir / ".meta.json", json.dumps(meta, indent=2))
        _sweep_stale_temp_files(dest_dir)
        logger.info("[%s] Done → %s", self._name, dest_dir)

    def _raise_if_profile_auth_error(
        self, exc: _NonRetryableDownloadError, scheme_name: str
    ) -> None:
        if exc.status_code in (401, 403):
            detail = f": {exc.upstream_message}" if exc.upstream_message else ""
            raise RuntimeError(
                f"[{self._name}] Authentication failed "
                f"(HTTP {exc.status_code}) while downloading profiles for "
                f"'{scheme_name}'{detail}. "
                f"Check {self._api_key_env_var()}. {self._api_key_setup_hint()}"
            ) from exc

    def update_scheme(
        self,
        scheme_name: str,
        dest_dir: Path,
        scheme_type: str = "mlst",
        download_tool: DownloadTool = "auto",
        max_connections: int | None = None,
        extra: dict[str, Any] | None = None,
    ) -> bool:
        """Incrementally update a downloaded scheme, returning whether it changed.

        Compares each locus's remote ``records``/``last_updated`` (and the
        profile's) against the cached ``.meta.json``; only changed loci and
        a changed ST profile are re-downloaded, via temporary files that
        replace the finals only after both locus record counts and profile
        downloads succeed. Metadata is rewritten when anything changed or
        when local metadata is missing per-locus/per-profile counters or
        ``last_updated`` timestamps.
        """
        dest_dir.mkdir(parents=True, exist_ok=True)

        meta_file = dest_dir / ".meta.json"
        local_meta = _read_local_meta(meta_file, self._name)

        effective_extra: dict[str, Any] = {}
        if local_meta.get("seqdef_url"):
            effective_extra["seqdef_url"] = local_meta["seqdef_url"]
        if local_meta.get("scheme_url"):
            effective_extra["scheme_url"] = local_meta["scheme_url"]
        if extra:
            effective_extra.update({k: v for k, v in extra.items() if v})

        seqdef_url, scheme_url, scheme_detail = self._fetch_scheme_detail(
            scheme_name, scheme_type, effective_extra or None
        )
        loci_urls: list[str] = scheme_detail.get("loci", [])

        raw_old_locus_meta = local_meta.get("locus_meta")
        old_locus_meta = (
            raw_old_locus_meta if isinstance(raw_old_locus_meta, dict) else {}
        )
        new_locus_meta: dict[str, dict[str, str | int]] = {}
        changed_loci: list[str] = []
        locus_url_by_name: dict[str, str] = {}
        all_loci: list[str] = []

        eff_tool, eff_conn, min_interval, batch_size = self._batch_politeness(
            len(loci_urls), download_tool, max_connections
        )
        auth_headers = self._auth_headers()
        restriction_msg = self._extract_auth_restriction_message(scheme_detail)

        for locus_url in loci_urls:
            clean_locus_url = locus_url.rstrip("/")
            locus_name = clean_locus_url.split("/")[-1]
            all_loci.append(locus_name)
            locus_url_by_name[locus_name] = clean_locus_url
            try:
                allele_info = (
                    _get_json(
                        f"{clean_locus_url}/alleles",
                        headers=auth_headers,
                        min_interval=min_interval,
                    )
                    if min_interval > 0
                    else _get_json(f"{clean_locus_url}/alleles", headers=auth_headers)
                )
            except _NonRetryableDownloadError as exc:
                detail = f": {exc.upstream_message}" if exc.upstream_message else ""
                if exc.status_code in (401, 403):
                    raise RuntimeError(
                        f"[{self._name}] Authentication failed "
                        f"(HTTP {exc.status_code}) while updating "
                        f"'{scheme_name}'{detail}. "
                        f"Check {self._api_key_env_var()}. {self._api_key_setup_hint()}"
                    ) from exc
                if exc.status_code == 404 and restriction_msg:
                    raise RuntimeError(
                        f"[{self._name}] Scheme '{scheme_name}' requires BIGSdb "
                        f"authentication and cannot be updated anonymously: "
                        f"{restriction_msg} (HTTP 404{detail}). "
                        f"{self._api_key_setup_hint()}"
                    ) from exc
                raise
            if not isinstance(allele_info, dict):
                raise ValueError(f"Unexpected locus response for '{locus_name}'")
            records = _safe_int(allele_info.get("records"), 0)
            last_updated = str(allele_info.get("last_updated") or "")
            new_locus_meta[locus_name] = {
                "records": records,
                "last_updated": last_updated,
            }

            raw_old = old_locus_meta.get(locus_name)
            old = raw_old if isinstance(raw_old, dict) else {}
            local_file = dest_dir / f"{locus_name}.tfa"
            old_records = old.get("records")
            old_last_updated = str(old.get("last_updated") or "")
            if (
                not local_file.exists()
                or count_fasta_records(local_file) < records
                or (old_records is not None and _safe_int(old_records, -1) != records)
                or (old_last_updated and old_last_updated != last_updated)
            ):
                changed_loci.append(locus_name)

        raw_local_loci = local_meta.get("loci")
        old_loci_set = (
            {str(loc) for loc in raw_local_loci if isinstance(loc, str)}
            if isinstance(raw_local_loci, list)
            else set()
        )
        removed_loci = sorted(old_loci_set - set(all_loci))

        raw_old_profile_meta = local_meta.get("profile_meta")
        old_profile_meta = (
            raw_old_profile_meta if isinstance(raw_old_profile_meta, dict) else {}
        )
        new_profile_records = _safe_int(scheme_detail.get("records"), 0)
        new_profile_meta: dict[str, str | int] = {
            "records": new_profile_records,
            "last_updated": str(scheme_detail.get("last_updated") or ""),
            "last_added": str(scheme_detail.get("last_added") or ""),
        }
        profile_dest = dest_dir / f"{scheme_name}.txt"
        local_profile_records = count_profile_rows(profile_dest)
        old_profile_records = old_profile_meta.get("records")
        old_profile_updated = str(old_profile_meta.get("last_updated") or "")
        profiles_csv_url = str(scheme_detail.get("profiles_csv") or "").strip()
        profile_changed = bool(profiles_csv_url) and (
            not _is_download_complete(profile_dest)
            or local_profile_records < new_profile_records
            or (
                old_profile_records is not None
                and _safe_int(old_profile_records, -1) != new_profile_records
            )
            or (
                bool(old_profile_updated)
                and old_profile_updated != new_profile_meta["last_updated"]
            )
        )

        url_dest_pairs: list[tuple[str, Path]] = []
        for locus_name in changed_loci:
            tmp_file = dest_dir / f"{locus_name}.tfa.tmp"
            url_dest_pairs.append(
                (f"{locus_url_by_name[locus_name]}/alleles_fasta", tmp_file)
            )
        tmp_profile = dest_dir / f"{scheme_name}.txt.tmp"
        profile_staged = False

        # Two-phase commit across BOTH loci and profile: download and verify
        # every staged artifact before replacing any live file or pruning
        # removed loci so a failed profile download never leaves torn state.
        try:
            if url_dest_pairs:
                logger.info(
                    "[%s] Updating %d/%d loci in parallel ...",
                    self._name,
                    len(url_dest_pairs),
                    len(all_loci),
                )
                batch_kwargs: dict[str, Any] = {
                    "provider_name": self._name,
                    "download_tool": eff_tool,
                    "max_connections": eff_conn,
                    "headers": auth_headers,
                }
                if min_interval > 0:
                    batch_kwargs["min_interval"] = min_interval
                if batch_size != 500:
                    batch_kwargs["batch_size"] = batch_size
                download_required_files(url_dest_pairs, **batch_kwargs)

                for _, tmp_file in url_dest_pairs:
                    locus_name = tmp_file.name.removesuffix(".tfa.tmp")
                    expected = int(new_locus_meta[locus_name]["records"])
                    actual = count_fasta_records(tmp_file)
                    if actual < expected:
                        raise RuntimeError(
                            f"[{self._name}] Incomplete locus download for "
                            f"{locus_name}: expected >= {expected} alleles, "
                            f"got {actual}"
                        )

            if profile_changed and profiles_csv_url:
                upd_profile_kwargs: dict[str, Any] = {
                    "tool": eff_tool,
                    "max_connections": eff_conn,
                    "headers": auth_headers,
                }
                if min_interval > 0:
                    upd_profile_kwargs["min_interval"] = min_interval
                try:
                    _download_file(profiles_csv_url, tmp_profile, **upd_profile_kwargs)
                except _NonRetryableDownloadError as exc:
                    self._raise_if_profile_auth_error(exc, scheme_name)
                    raise
                if not tmp_profile.exists() or tmp_profile.stat().st_size == 0:
                    raise RuntimeError(
                        f"[{self._name}] Empty ST profile download for '{scheme_name}'"
                    )
                profile_staged = True

            for _, tmp_file in url_dest_pairs:
                final_file = tmp_file.with_suffix("")
                tmp_file.replace(final_file)
            if profile_staged:
                tmp_profile.replace(profile_dest)
                profile_staged = False
            for stale_locus in removed_loci:
                try:
                    _validate_scheme_identifier(stale_locus, "BIGSdb locus name")
                except ValueError:
                    continue
                (dest_dir / f"{stale_locus}.tfa").unlink(missing_ok=True)
        except BaseException:
            for _, tmp_file in url_dest_pairs:
                tmp_file.unlink(missing_ok=True)
            tmp_profile.unlink(missing_ok=True)
            raise

        changed = bool(changed_loci or profile_changed or removed_loci)
        missing_locus_timestamps = _has_missing_locus_timestamps(
            old_locus_meta, new_locus_meta
        )
        missing_profile_timestamp = (
            bool(new_profile_meta.get("last_updated")) and not old_profile_updated
        )
        needs_metadata_backfill = (
            not isinstance(local_meta.get("locus_meta"), dict)
            or not isinstance(local_meta.get("profile_meta"), dict)
            or missing_locus_timestamps
            or missing_profile_timestamp
        )
        if changed or needs_metadata_backfill:
            now = utc_now_iso()
            updated_meta = {
                "scheme": scheme_name,
                "provider": self._name,
                "scheme_type": scheme_type,
                "seqdef_url": seqdef_url,
                "scheme_url": scheme_url,
                "downloaded_at": str(local_meta.get("downloaded_at") or now),
                "updated_at": now,
                "loci": all_loci,
                "locus_meta": new_locus_meta,
                "profile_meta": new_profile_meta,
            }
            atomic_write_text(meta_file, json.dumps(updated_meta, indent=2))

        _sweep_stale_temp_files(dest_dir)
        return changed

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _resolve_seqdef_url(self, scheme_name: str) -> tuple[str, str]:
        """Match *scheme_name* to a seqdef database URL.

        Returns (href, db_name).  Priority:
        1. ``pubmlst_<scheme_name>_seqdef`` exact match
        2. ``scheme_name`` substring in db name
        3. ``scheme_name`` substring in organism description

        Handles suffixed scheme names (e.g., 'bcc_1' -> 'bcc').
        """
        raw_orgs = _get_json(self._base_url, headers=self._auth_headers())
        if not isinstance(raw_orgs, list):
            raise ValueError(
                f"[{self._name}] Unexpected root API response from {self._base_url}: "
                f"expected list, got {type(raw_orgs).__name__}"
            )
        orgs: list[dict[str, Any]] = [org for org in raw_orgs if isinstance(org, dict)]

        # Remove suffix (_1, _2, etc.) if present
        base_scheme_name = scheme_name
        if "_" in scheme_name:
            parts = scheme_name.rsplit("_", 1)
            if parts[1].isdigit():
                base_scheme_name = parts[0]

        lower = base_scheme_name.lower()
        provider_mappings = _ORGANISM_MAPPINGS.get(self._name, {})
        alias_db = _SEQDEF_DB_ALIASES.get(lower)
        candidates: list[tuple[int, str, str]] = []

        for org in orgs:
            org_name = str(org.get("name") or "")
            org_description = str(org.get("description") or "")

            mapped_organism = provider_mappings.get(org_name, "")
            mapped_base_name = (
                generate_scheme_base_name(mapped_organism).lower()
                if mapped_organism
                else ""
            )

            raw_dbs = org.get("databases")
            if not isinstance(raw_dbs, list):
                continue
            for db in raw_dbs:
                if not isinstance(db, dict):
                    continue
                db_name = str(db.get("name") or "")
                href = str(db.get("href") or "")
                if "seqdef" not in db_name:
                    continue
                if alias_db is not None and db_name == alias_db:
                    candidates.append((0, href, db_name))
                elif (
                    db_name == f"pubmlst_{lower}_seqdef" or db_name == base_scheme_name
                ):
                    candidates.append((1, href, db_name))
                elif mapped_base_name and lower == mapped_base_name:
                    candidates.append((2, href, db_name))
                elif lower in db_name.lower():
                    candidates.append((3, href, db_name))
                elif (
                    lower in org_description.lower() or lower in mapped_organism.lower()
                ):
                    candidates.append((4, href, db_name))

        if not candidates:
            raise ValueError(
                f"[{self._name}] Cannot find seqdef database for '{scheme_name}'. "
                "Run `gmlst scheme list` to browse available schemes."
            )

        candidates.sort(key=lambda t: t[0])
        _, href, db_name = candidates[0]
        return href, db_name


def _resolve_scheme_url(
    provider: BigSdbProvider,
    seqdef_url: str,
    scheme_name: str,
    scheme_type: str,
    *,
    organism_name: str = "",
) -> str:
    """Find the URL for the best-matching scheme within *seqdef_url*."""
    auth_headers = provider._auth_headers()
    schemes = (
        _fetch_schemes(seqdef_url, headers=auth_headers)
        if auth_headers
        else _fetch_schemes(seqdef_url)
    )
    blocked = _load_blocked_schemes().get(provider._name, set())
    if blocked and schemes:
        schemes = [
            entry for entry in schemes if str(entry.get("scheme") or "") not in blocked
        ]

    def _classify_target(entry: dict[str, Any]) -> str:
        desc = str(entry.get("description") or "")
        return f"{organism_name} {desc}".strip() if organism_name else desc

    target_index: int | None = None
    if "_" in scheme_name:
        suffix = scheme_name.rsplit("_", 1)[1]
        if suffix.isdigit():
            target_index = int(suffix)

    if target_index is not None:
        typed_schemes = [
            entry
            for entry in schemes
            if _classify_scheme_type(_classify_target(entry)) == scheme_type
        ]
        if 1 <= target_index <= len(typed_schemes):
            return str(typed_schemes[target_index - 1]["scheme"])

    for entry in schemes:
        if _classify_scheme_type(_classify_target(entry)) == scheme_type:
            return str(entry["scheme"])

    if schemes:
        logger.warning(
            "[%s] No scheme matching type '%s' for '%s', using first scheme: %s",
            provider._name,
            scheme_type,
            scheme_name,
            schemes[0].get("description", ""),
        )
        return str(schemes[0]["scheme"])

    raise ValueError(f"[{provider._name}] No schemes found at {seqdef_url}/schemes")


# ---------------------------------------------------------------------------
# Module-level helpers
# ---------------------------------------------------------------------------


_STALE_TEMP_GRACE_SECONDS = 3600.0


def _sweep_stale_temp_files(
    dest_dir: Path, *, min_age_seconds: float = _STALE_TEMP_GRACE_SECONDS
) -> None:
    """Delete leftover temp files from earlier failed or interrupted runs.

    Only removes ``*.tmp`` and ``*.aria2`` files whose modification time is
    older than *min_age_seconds* (default: 1 hour) so an active peer process
    writing an in-flight staging or resume file is never clobbered.
    """
    cutoff = time.time() - min_age_seconds
    for pattern in ("*.tmp", "*.aria2"):
        for stale in dest_dir.glob(pattern):
            if not stale.is_file():
                continue
            try:
                mtime = stale.stat().st_mtime
            except OSError:
                continue
            if mtime > cutoff:
                continue
            logger.info("[%s] Removing stale temp file: %s", dest_dir.name, stale.name)
            stale.unlink(missing_ok=True)


def _safe_int(value: Any, default: int = 0) -> int:
    """Coerce *value* to ``int``, returning *default* on ``None``/bool/bad types."""
    if value is None or isinstance(value, bool):
        return default
    try:
        return int(value)
    except (TypeError, ValueError):
        return default


def _has_missing_locus_timestamps(
    old_locus_meta: dict[str, Any],
    new_locus_meta: dict[str, dict[str, str | int]],
) -> bool:
    for locus, entry in new_locus_meta.items():
        if not entry.get("last_updated"):
            continue
        old_entry = old_locus_meta.get(locus)
        old_updated = (
            str(old_entry.get("last_updated") or "")
            if isinstance(old_entry, dict)
            else ""
        )
        if not old_updated:
            return True
    return False


def _read_local_meta(meta_file: Path, provider_name: str) -> dict[str, Any]:
    if not meta_file.exists():
        return {}
    try:
        loaded = json.loads(meta_file.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        logger.warning(
            "[%s] Failed to read metadata %s: %s", provider_name, meta_file, exc
        )
        return {}
    if not isinstance(loaded, dict):
        logger.warning(
            "[%s] Ignoring non-object metadata in %s", provider_name, meta_file
        )
        return {}
    return loaded


def _find_seqdef_databases(org: dict[str, Any]) -> list[dict[str, Any]]:
    """Return all seqdef databases from an organism entry.

    Returns list of dicts with 'url', 'description' and 'name' keys.
    """
    raw_dbs = org.get("databases")
    if not isinstance(raw_dbs, list):
        return []
    results = []
    for db in raw_dbs:
        if not isinstance(db, dict):
            continue
        db_name = str(db.get("name") or "")
        if "seqdef" in db_name:
            results.append(
                {
                    "url": str(db.get("href") or ""),
                    "description": str(db.get("description") or ""),
                    "name": db_name,
                }
            )
    return results


def _extract_organism_name(db_description: str) -> str | None:
    """Extract organism name from database description.

    Examples:
        "Staphylococcus aureus sequence/profile definitions" -> "Staphylococcus aureus"
        "Escherichia coli MLST" -> "Escherichia coli"

    Returns None if no clear organism name can be extracted.
    """
    if not db_description:
        return None

    # Common suffixes to strip
    suffixes = [
        " sequence/profile definitions",
        " sequence definitions",
        " profile definitions",
        " MLST",
        " cgMLST",
        " wgMLST",
    ]

    name = db_description
    for suffix in suffixes:
        if name.endswith(suffix):
            name = name[: -len(suffix)]
            break

    name = name.strip()
    # Return None if we ended up with something too short or generic
    if len(name) < 3 or name.endswith("spp."):
        return None

    return name


def _log_catalog_progress(label: str, current: int, total: int) -> None:
    """Log catalog-fetch progress every 25 items (avoids log flooding)."""
    if total <= 0:
        return
    if current == 1 or current == total or current % 25 == 0:
        logger.info("%s: %d/%d", label, current, total)


def _fetch_schemes(
    seqdef_url: str, *, headers: dict[str, str] | None = None
) -> list[dict[str, Any]]:
    """Return the list of scheme dicts from ``<seqdef>/schemes``."""
    data = _get_json(f"{seqdef_url}/schemes", headers=headers)
    if not isinstance(data, dict):
        raise ValueError(
            f"Unexpected /schemes response from {seqdef_url}: "
            f"expected object, got {type(data).__name__}"
        )
    raw_schemes = data.get("schemes")
    if not isinstance(raw_schemes, list):
        return []
    return [entry for entry in raw_schemes if isinstance(entry, dict)]


_NON_TYPING_KEYWORDS = [
    "pgmlst",
    "agmlst",
    "vmlst",
    "pmlst",
    "virulence",
    "resistance",
    "antimicrobial",
    "antibiotic",
    "pathogenicity",
    "plasmid mlst",
    "genoser",
]

# A standard MLST scheme is species-wide.  Descriptions that scope it to one
# or a few genotypes/lineages are catalogued as ``other`` (but still typed with
# the MLST engine via ``compute_type``).
_LINEAGE_PATTERNS = re.compile(
    r"\bST\s*\d+"
    r"|\bCC\s*\d+"
    r"|\bO1\b"
    r"|\bO139\b"
    r"|serovar|serotype|serogroup|ribotype"
    r"|clonal complex|lineage|genotype|subtype"
    r"|bacteriophage|phage",
    re.IGNORECASE,
)


def _classify_scheme_type(description: str) -> str:
    """Map a scheme description to its display/search type.

    ``cgmlst``/``wgmlst`` win first; non-typing panels and lineage-scoped MLST
    schemes become ``other``.  A plain species-wide MLST stays ``mlst``.
    """
    desc_lower = description.lower()
    if any(kw in desc_lower for kw in _NON_TYPING_KEYWORDS):
        return "other"
    for stype in ("wgmlst", "cgmlst"):
        if any(kw in desc_lower for kw in _TYPE_KEYWORDS[stype]):
            return stype
    if any(kw in desc_lower for kw in _TYPE_KEYWORDS["mlst"]):
        if _LINEAGE_PATTERNS.search(description):
            return "other"
        return "mlst"
    return "other"


def _compute_scheme_type(description: str) -> str:
    """Typing engine to use for a scheme (``mlst``/``cgmlst``/``wgmlst``).

    Lineage-scoped MLST schemes are display type ``other`` but compute type
    ``mlst``.  Non-typing panels return ``""``.
    """
    display = _classify_scheme_type(description)
    if display in {"mlst", "cgmlst", "wgmlst"}:
        return display
    desc_lower = description.lower()
    if any(kw in desc_lower for kw in _NON_TYPING_KEYWORDS):
        return ""
    if any(kw in desc_lower for kw in _TYPE_KEYWORDS["mlst"]):
        return "mlst"
    return ""


def _get_json(
    url: str,
    headers: dict[str, str] | None = None,
    *,
    min_interval: float = 0.0,
) -> dict | list:
    """Fetch a JSON API endpoint with retry (delegates to download.fetch_json)."""
    return fetch_json(url, headers=headers, min_interval=min_interval)


def _download_file(
    url: str,
    dest: Path,
    *,
    tool: DownloadTool = "auto",
    max_connections: int | None = None,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
) -> None:
    """Download a file with streaming and retry."""
    download_file(
        url,
        dest,
        tool=tool,
        max_connections=max_connections,
        headers=headers,
        min_interval=min_interval,
    )


def _probe_first_locus(
    url: str,
    dest: Path,
    *,
    headers: dict[str, str] | None = None,
    min_interval: float = 0.0,
) -> None:
    """Download the first pending locus to fail fast on post-2024 auth cutoffs."""
    download_file_requests(
        url,
        dest,
        headers=headers,
        min_interval=min_interval,
    )
