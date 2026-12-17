"""Gene clustering for scheme-free typing — mmseqs2 wrapper with hash fallback."""

from __future__ import annotations

import hashlib
import logging
import os
import shutil
import subprocess
from pathlib import Path

from gmlst.core.gene_predictor import PredictedGene
from gmlst.utils import temp_dir

logger = logging.getLogger(__name__)
_MAX_REPORTED_DUPLICATE_KEYS = 10


def _check_unique_gene_keys(genes: list[PredictedGene]) -> None:
    """Raise ``ValueError`` if two genes collide on ``sample_id|gene_id``."""
    seen: dict[str, str] = {}
    dup_samples: set[str] = set()
    dup_keys: set[str] = set()
    for gene in genes:
        key = gene.key
        first_sample = seen.get(key)
        if first_sample is not None:
            dup_samples.add(first_sample)
            dup_samples.add(gene.sample_id)
            dup_keys.add(key)
        else:
            seen[key] = gene.sample_id
    if dup_keys:
        samples = ", ".join(repr(sid) for sid in sorted(dup_samples))
        keys = ", ".join(
            repr(key) for key in sorted(dup_keys)[:_MAX_REPORTED_DUPLICATE_KEYS]
        )
        suffix = "..." if len(dup_keys) > _MAX_REPORTED_DUPLICATE_KEYS else ""
        raise ValueError(
            f"Duplicate gene key(s) detected for sample ID(s) {samples}: {keys}{suffix}"
        )


class MMseqsClusterEngine:
    """Group predicted genes into loci for tgMLST, with an exact-hash fallback."""

    def __init__(
        self,
        min_seq_id: float = 0.95,
        coverage: float = 0.8,
        cov_mode: int = 1,
        cluster_mode: int = 0,
        method: str = "fast",
        threads: str = "auto",
        mmseqs_bin: str = "mmseqs",
        enable_fallback: bool = True,
        timeout_sec: float = 300.0,
    ) -> None:
        self.min_seq_id = min_seq_id
        self.coverage = coverage
        self.cov_mode = cov_mode
        self.cluster_mode = cluster_mode
        self.method = method
        self.threads = threads
        self.mmseqs_bin = mmseqs_bin
        self.enable_fallback = enable_fallback
        self.timeout_sec = timeout_sec

    def cluster_genes(self, genes: list[PredictedGene]) -> dict[str, str]:
        """Cluster genes into loci, returning ``{gene key: locus_id}``.

        Deduplicates exact identical DNA sequences before invoking MMseqs2
        (``easy-linclust`` in ``fast`` mode or ``easy-cluster`` in ``sensitive``
        mode), then expands cluster assignments back to all member genes.
        Falls back to exact sequence-hash grouping when mmseqs is missing or
        produces no cluster table (unless fallback is disabled).
        """
        if not genes:
            return {}

        _check_unique_gene_keys(genes)

        if shutil.which(self.mmseqs_bin) is None:
            if self.enable_fallback:
                return self._fallback_cluster(genes)
            raise ImportError("mmseqs is required for schemefree clustering")

        # Exact DNA pre-deduplication: identical gene sequences always belong
        # to the same cluster and collapse N-genome redundancy by 3x-15x before
        # MMseqs2 touches disk or k-mer tables. Canonical sorting makes the
        # MMseqs2 input FASTA byte-identical regardless of CLI sample order,
        # and synthetic ``seq_<idx>`` headers isolate MMseqs2 from whitespace
        # or special characters in ``sample_id`` without changing DB key order.
        seq_to_keys: dict[str, list[str]] = {}
        for gene in genes:
            seq = gene.sequence.upper()
            seq_to_keys.setdefault(seq, []).append(gene.key)

        ordered_unique: list[tuple[str, str]] = []
        rep_to_members: dict[str, list[str]] = {}
        id_to_rep_key: dict[str, str] = {}
        for idx, seq in enumerate(sorted(seq_to_keys, key=lambda s: (-len(s), s))):
            members = sorted(seq_to_keys[seq])
            rep_key = members[0]
            fasta_id = f"seq_{idx}"
            ordered_unique.append((fasta_id, seq))
            rep_to_members[rep_key] = members
            id_to_rep_key[fasta_id] = rep_key

        mmseqs_subcmd = (
            "easy-cluster" if self.method == "sensitive" else "easy-linclust"
        )

        with temp_dir("gmlst_schemefree_") as tmp:
            temp_path = Path(tmp)
            input_fasta = temp_path / "genes.fasta"
            result_prefix = temp_path / "clusters"
            tmp_dir = temp_path / "tmp"

            self._write_unique_fasta(ordered_unique, input_fasta)

            cmd = [
                self.mmseqs_bin,
                mmseqs_subcmd,
                str(input_fasta),
                str(result_prefix),
                str(tmp_dir),
                "--min-seq-id",
                str(self.min_seq_id),
                "-c",
                str(self.coverage),
                "--cov-mode",
                str(self.cov_mode),
                "--cluster-mode",
                str(self.cluster_mode),
                "--threads",
                self._resolve_threads(),
            ]

            subprocess.run(
                cmd,
                check=True,
                capture_output=True,
                text=True,
                timeout=self.timeout_sec,
            )

            cluster_tsv = result_prefix.with_name(f"{result_prefix.name}_cluster.tsv")
            if not cluster_tsv.exists():
                if not self.enable_fallback:
                    raise RuntimeError("mmseqs did not produce a cluster TSV output")
                logger.warning(
                    "mmseqs produced no cluster TSV; "
                    "falling back to exact-hash clustering."
                )
                return self._fallback_cluster(genes)
            return self._parse_cluster_tsv(
                cluster_tsv,
                rep_to_members=rep_to_members,
                id_to_rep_key=id_to_rep_key,
            )

    def _resolve_threads(self) -> str:
        if self.threads == "auto":
            return str(max(1, os.cpu_count() or 1))
        return self.threads

    def _write_genes_fasta(self, genes: list[PredictedGene], path: Path) -> None:
        with path.open("w", encoding="utf-8") as handle:
            for gene in genes:
                handle.write(f">{gene.key}\n{gene.sequence}\n")

    def _write_unique_fasta(self, records: list[tuple[str, str]], path: Path) -> None:
        with path.open("w", encoding="utf-8") as handle:
            for key, seq in records:
                handle.write(f">{key}\n{seq}\n")

    def _parse_cluster_tsv(
        self,
        cluster_tsv: Path,
        *,
        rep_to_members: dict[str, list[str]] | None = None,
        id_to_rep_key: dict[str, str] | None = None,
    ) -> dict[str, str]:
        cluster_members: dict[str, list[str]] = {}
        assignments: dict[str, str] = {}

        with cluster_tsv.open("r", encoding="utf-8") as handle:
            for line in handle:
                stripped = line.strip()
                if not stripped:
                    continue
                representative, member = stripped.split("\t", maxsplit=1)
                if id_to_rep_key is not None:
                    if representative not in id_to_rep_key:
                        raise RuntimeError(
                            "Unknown representative ID in MMseqs2 output: "
                            f"{representative!r}"
                        )
                    if member not in id_to_rep_key:
                        raise RuntimeError(
                            f"Unknown member ID in MMseqs2 output: {member!r}"
                        )
                    representative = id_to_rep_key[representative]
                    member = id_to_rep_key[member]
                bucket = cluster_members.setdefault(representative, [])
                if rep_to_members is not None:
                    expanded = rep_to_members.get(member)
                    if expanded is not None:
                        bucket.extend(expanded)
                    else:
                        bucket.append(member)
                else:
                    bucket.append(member)

        # Canonical locus numbering: representatives are ordered by their
        # lexicographically smallest member gene key, so locus_1..locus_N are
        # independent of the order lines appear in the mmseqs cluster TSV.
        for locus_counter, representative in enumerate(
            sorted(cluster_members, key=lambda rep: min(cluster_members[rep])),
            start=1,
        ):
            locus_id = f"locus_{locus_counter}"
            for member in cluster_members[representative]:
                assignments[member] = locus_id
        return assignments

    def _fallback_cluster(self, genes: list[PredictedGene]) -> dict[str, str]:
        hash_to_locus: dict[str, str] = {}
        assignments: dict[str, str] = {}
        locus_counter = 1

        for gene in genes:
            seq_hash = hashlib.sha1(gene.sequence.encode()).hexdigest()
            locus_id = hash_to_locus.get(seq_hash)
            if locus_id is None:
                locus_id = f"locus_{locus_counter}"
                hash_to_locus[seq_hash] = locus_id
                locus_counter += 1
            assignments[gene.key] = locus_id
        return assignments
