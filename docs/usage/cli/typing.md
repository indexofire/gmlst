[← Command Reference](index.md)

# gmlst typing

Type FASTA or FASTQ samples with MLST, cgMLST, or scheme-free workflows.

## mlst

Type samples against MLST schemes only.

### Usage
```bash
gmlst typing mlst [OPTIONS] SAMPLES...
```

### Options

| Option | Description | Default |
| --- | --- | --- |
| `-s, --scheme TEXT` | Scheme name to type against. Optional: omit for species auto-detection, or use `-n`. | - |
| `-n, --organism TEXT` | Resolve the scheme by organism/scheme-name substring (unique match auto-selects). | - |
| `-g, --guess` | Unattended mixed-species typing: detect each sample's species, auto-select/download a scheme, route by `(scheme, provider)`. Incompatible with `-s`/`-n` and novel flags. | `False` |
| `-b, --backend [blastn\|kma\|minimap2\|nucmer\|strobealign\|minibwa\|bstrobealign]` | Alignment backend. | `blastn` |
| `--min-id FLOAT` | Minimum percent identity for confident allele calls. | `95.0` |
| `--min-cov FLOAT` | Minimum coverage fraction for confident allele calls. | `0.95` |
| `--min-depth FLOAT` | Minimum depth threshold for depth-aware workflows. | `10.0` |
| `--min-join-overlap INTEGER` | Minimum allele-coordinate overlap (bp) to join contig fragments of a split gene into one call. | `10` |
| `--format [tsv\|json\|pretty]` | Output format. | `tsv` |
| `-o, --output PATH` | Write results to a file instead of stdout. | - |
| `--cache-dir PATH` | Override the scheme cache directory. | - |
| `--force-reindex` | Rebuild cached indexes before typing. | `False` |
| `--no-header` | Omit the header row in TSV output. | `False` |
| `-t, --threads INTEGER` | Backend thread count. | `1` |
| `-j, --jobs INTEGER` | Number of samples to process in parallel. | `1` |
| `--count-same-copy` | Report same-allele multicopy events such as `1,1` when supported. | `False` |
| `-q, --quiet` | Reduce console output. | `False` |
| `--novel-allele` | Save novel allele candidates during typing. | `False` |
| `--novel-profile` | Save complete novel profiles. Requires `--novel-allele`. | `False` |
| `--data-dir, --output-dir PATH` | Directory for novel allele and profile outputs. | - |
| `-h, --help` | Show the help message and exit. | - |

### Examples
```bash
gmlst typing mlst -s saureus_1 sample.fasta
gmlst typing mlst sample.fna                    # auto-detect species and scheme
gmlst typing mlst --guess assemblies/*.fna      # mixed-species batch
gmlst typing mlst --guess assemblies/*.fna > results.tsv   # shell redirection (no -o needed)
gmlst typing mlst sample.fna --format json > results.json
gmlst typing mlst -s saureus_1 --format json samples/*.fasta -o results.json
gmlst typing mlst -s saureus_1 -b kma reads/sample_R1.fastq.gz reads/sample_R2.fastq.gz
gmlst typing mlst -s saureus_1 --novel-allele --novel-profile --data-dir novel_data sample.fasta
```

### Notes
- `typing mlst` accepts assembled FASTA input and backend-supported FASTQ input.
- Without `-o/--output`, results are written to stdout while candidate lists, interactive prompts, progress bars, status messages, and logs go to stderr, so `gmlst typing mlst ... > results.tsv` (or piping JSON/TSV) works without `-o` and stdout stays results-only.
- Without `-s`/`-n`, species auto-detection uses the first non-FASTQ (FASTA) sample to resolve **one** scheme for the whole invocation. The selected scheme is downloaded automatically when typing starts if it is not cached. All input files are then typed against that single scheme, so mixed-species batches without `--guess` will type later samples against the wrong scheme.
- Ambiguous detection prints candidates for interactive selection; non-interactive runs exit with status 2 and ask for `-s` / `-n`. Use `--guess` for unattended per-sample routing of mixed-species inputs: each assembly gets its own species detection, missing schemes auto-download, samples group by scheme/provider, TSV output contains one section per scheme, and unresolvable samples are skipped with reasons. `--guess` is incompatible with `-s`/`-n` and novel flags, and skips FASTQ inputs because species detection requires an assembly.
- Paired FASTQ files are auto-detected when names match common patterns such as `_R1/_R2`, `_1/_2`, or `.1/.2`, including `.fastq`, `.fq`, and `.gz` variants.
- `--novel-allele` saves high-coverage non-public calls for later review. `--novel-profile` adds complete novel profiles and only works together with `--novel-allele`.
- JSON output is the best input for downstream novel extraction with `gmlst utils extract`.

---

## cgmlst

Type samples against cgMLST/wgMLST schemes only.

### Usage
```bash
gmlst typing cgmlst [OPTIONS] SAMPLES...
```

### Options

| Option | Description | Default |
| --- | --- | --- |
| `-s, --scheme TEXT` | Scheme name to type against. Optional: omit for species auto-detection, or use `-n`. | - |
| `-n, --organism TEXT` | Resolve the scheme by organism/scheme-name substring (unique match auto-selects). | - |
| `-g, --guess` | Unattended mixed-species typing: detect each sample's species, auto-select/download a scheme, route by `(scheme, provider)`. Incompatible with `-s`/`-n` and novel flags. | `False` |
| `-b, --backend [blastn\|kma\|minimap2\|nucmer\|strobealign\|minibwa\|bstrobealign]` | Alignment backend. | `minimap2` |
| `--min-id FLOAT` | Minimum percent identity for confident allele calls. | `95.0` |
| `--min-cov FLOAT` | Minimum coverage fraction for confident allele calls. | `0.95` |
| `--min-depth FLOAT` | Minimum depth threshold for depth-aware workflows. | `10.0` |
| `--min-join-overlap INTEGER` | Minimum allele-coordinate overlap (bp) to join contig fragments of a split gene into one call. | `10` |
| `--format [tsv\|json\|pretty]` | Output format. | `tsv` |
| `-o, --output PATH` | Write results to a file instead of stdout. | - |
| `--cache-dir PATH` | Override the scheme cache directory. | - |
| `--force-reindex` | Rebuild cached indexes before typing. | `False` |
| `--no-header` | Omit the header row in TSV output. | `False` |
| `-t, --threads INTEGER` | Backend thread count. | `1` |
| `-j, --jobs INTEGER` | Number of samples to process in parallel. | `1` |
| `--count-same-copy` | Report same-allele multicopy events such as `1,1` when supported. | `False` |
| `-q, --quiet` | Reduce console output. | `False` |
| `--prefilter-k INTEGER` | K-mer size used by the prefilter. | `31` |
| `--prefilter-top-n INTEGER` | Number of candidate loci to keep during prefiltering. | `20` |
| `--prefilter-min-loci-fraction FLOAT` | Minimum retained locus fraction needed to keep the prefilter active. | `0.3` |
| `--no-prefilter` | Disable prefiltering explicitly. | `False` |
| `--novel-allele` | Save novel allele candidates during typing. | `False` |
| `--novel-profile` | Save complete novel profiles. Requires `--novel-allele`. | `False` |
| `--data-dir, --output-dir PATH` | Directory for novel allele and profile outputs. | - |
| `--cds-coordinates-out PATH` | Export predicted CDS coordinates as TSV. | - |
| `--call-policy [default\|chewbbaca]` | Per-locus reporting policy. | `default` |
| `--chew-cds-gate / --no-chew-cds-gate` | Enable or disable CDS-gated chewBBACA-style classification. | `chew-cds-gate` |
| `-h, --help` | Show the help message and exit. | - |

### cgMLST Modes

| Mode | Description |
| --- | --- |
| `fast` | Exact-hash + minimap2 prefilter with targeted rescue. |
| `ultrafast` | Aggressive speed profile with bounded second-pass rescue. |
| `balanced` | Hash-first with targeted `blastn` fallback. |

### Examples
```bash
gmlst typing cgmlst -s vparahaemolyticus_3 sample.fna
gmlst typing cgmlst sample.fna                    # auto-detect species and scheme
gmlst typing cgmlst --guess assemblies/*.fna      # mixed-species batch
gmlst typing cgmlst -s vparahaemolyticus_3 --cgmlst-mode fast sample.fna
gmlst typing cgmlst -s vparahaemolyticus_3 --prefilter-k 31 --prefilter-top-n 20 sample.fna
gmlst typing cgmlst -s vparahaemolyticus_3 --call-policy chewbbaca --cds-coordinates-out cds.tsv sample.fna
gmlst typing cgmlst -s vparahaemolyticus_3 -b kma -t 8 reads_R1.fastq.gz reads_R2.fastq.gz
```

### Notes
- `typing cgmlst` is tuned for large locus sets, where the per-locus profile matters more than a compact legacy ST.
- Without `-o`, TSV/JSON/pretty results go to stdout while prompts, candidates, progress, and status messages go to stderr, so shell redirection and pipes work directly (`gmlst typing cgmlst ... > results.tsv`).
- Species auto-detection without `-s`/`-n` resolves one scheme from the first non-FASTQ sample for the entire invocation; the chosen scheme auto-downloads on first use. For mixed-species FASTA batches use `--guess` so each sample is detected independently and routed to its own scheme (missing schemes auto-download, results group by scheme/provider, unresolvable samples are skipped with reasons; FASTQ samples are skipped in `--guess` mode).
- FASTA assemblies use the full cgMLST mode system. FASTQ input follows a KMA-first path. If you request `-b minimap2` with FASTQ files, `gmlst` auto-switches to `-b kma` and treats `--cgmlst-mode` as compatibility-only `fast` behavior.
- `--call-policy chewbbaca` requires FASTA assemblies and renders chewBBACA-compatible per-locus classifications (`LNF`, `NIPH`, `NIPHEM`, `ASM`, `ALM`, `PLOT3`, `PLOT5`, `LOTSC`, exact `<id>`, and inferred alleles).
- Inferred novel alleles follow real chewBBACA numbering per locus starting at `max_known_allele_id + 1`: the first sample carrying a distinct novel CDS sequence receives `INF-<new_id>`, subsequent samples in the same run carrying the exact same novel sequence receive `<new_id>`, and different novel sequences receive `INF-<new_id + 1>` (preventing false collisions in MST/clustering). Under `--chew-cds-gate` (default), non-exact calls are matched to overlapping predicted CDSs and evaluated against `mode_len ± 20%` (`ASM`/`ALM`). Use `--no-chew-cds-gate` only when you want classification without CDS gating.
- Prefiltering is most useful for FASTA assembly workflows. For `-b kma` and the default `-b minimap2` path, `gmlst` can skip prefiltering and use its persistent full-index route instead.

### Environment Variables

| Variable | Purpose |
| --- | --- |
| `GMLST_MINIMAP2_FASTA_SPEED_PROFILE` | Select minimap2 FASTA speed profile for cgMLST FASTA runs. |
| `GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI` | Control the rescue budget for the `ultrafast` second pass. |
| `GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS` | Auto-raise KMA threads for cgMLST FASTQ runs when possible. |
| `GMLST_CGMLST_KMA_FASTQ_MEM_MODE` | Toggle KMA `-mem_mode` for cgMLST FASTQ mapping. |
| `GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI` | Limit strict KMA confirmation after the FASTQ mem-mode pass. |
| `GMLST_CGMLST_PREFILTER_MAX_LOCI` | Auto-skip prefiltering above a configured locus count. |
| `GMLST_CGMLST_EXACT_HASH_PREFILTER` | Enable chewBBACA-style DNA exact-hash pre-resolution. |
| `GMLST_CGMLST_MINIMAP2_HASH_PREFILTER` | Enable experimental minimap2 hash-first prefiltering. |
| `GMLST_CGMLST_CDS_PREDICTION_MODE` | Set Pyrodigal CDS prediction mode. |
| `GMLST_CGMLST_CDS_TRAINING_FILE` | Use a fixed Pyrodigal training file. |
| `GMLST_CGMLST_CDS_CLOSED_ENDS` | Control Pyrodigal closed-end CDS prediction behavior. |
| `GMLST_CGMLST_CDS_COORDINATES_OUT` | Export predicted CDS coordinates through an environment override. |
| `GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI` | Limit second-pass minimap2 refinement when no mode override sets it. |
| `GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND` | Pick the targeted low-confidence fallback backend. |
| `GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI` | Limit how many loci go through targeted fallback. |

---

## tgmlst

Run scheme-free typing pipeline (tgMLST).

### Usage
```bash
gmlst typing tgmlst [OPTIONS] SAMPLES...
```

### Options

| Option | Description | Default |
| --- | --- | --- |
| `--min-id FLOAT` | Minimum percent identity (`50.0`–`100.0`) for locus clustering. | `95.0` |
| `--min-cov FLOAT` | Minimum sequence coverage (`0.1`–`1.0`) for locus clustering. | `0.8` |
| `--min-presence FLOAT` | Minimum fraction of samples carrying a locus to retain it when ≥3 samples are typed (`0` keeps all pan-genome loci). | `0.95` |
| `--prediction-mode [auto\|single\|meta]` | Pyrodigal gene prediction mode (`auto` trains one shared single-genome model on ≥20 kb assemblies, falling back to `meta` on short inputs). | `auto` |
| `--cluster-mode [fast\|sensitive]` | MMseqs2 clustering mode (`fast` = `easy-linclust`, `sensitive` = `easy-cluster`). | `fast` |
| `--format [tsv\|json\|pretty]` | Output format. | `tsv` |
| `-o, --output PATH` | Write results to a file instead of stdout. | - |
| `--no-header` | Omit the header row in TSV output. | `False` |
| `-q, --quiet` | Reduce console output and suppress progress bars. | `False` |
| `--hash-strategy [safe\|fast\|ultra\|strict\|blast]` | Hash strategy for allele identification. | `safe` |
| `--save-scheme PATH` | Save the discovered scheme JSON for reuse. | - |
| `--load-scheme PATH` | Reuse a previously saved tgMLST scheme JSON (exact allele hits skip clustering via Stage-0 hashing). | - |
| `--stats` | Print pipeline run stats (`gmlst-tgmlst-stats-v1`) to stderr. | `False` |
| `-j, --jobs INTEGER` | Number of samples to process in parallel (defaults to `1`, or `-t` if set). | `1` |
| `-t, --threads INTEGER` | Threads for MMseqs clustering / FASTQ assembly. | `1` |
| `--assemble-timeout FLOAT` | Timeout (seconds) for FASTQ assembly steps. | - |
| `--error-report PATH` | Write per-sample errors to a JSON report file. | - |
| `--fail-on-error` | Return non-zero if any sample fails. | `False` |
| `--summary-report PATH` | Write a machine-readable run summary JSON file. | - |
| `-h, --help` | Show the help message and exit. | - |

### Examples
```bash
# Fast core-genome de novo typing across a batch (directly compatible with gmlst visual)
gmlst typing tgmlst -j 16 assemblies/*.fna -o tgmlst.tsv
gmlst visual mst -i tgmlst.tsv --format summary

# Keep all pan-genome loci (disable core-presence filtering)
gmlst typing tgmlst -j 16 --min-presence 0 assemblies/*.fna -o pangenome.tsv

# Save and incrementally reuse a project-local scheme across batches
gmlst typing tgmlst -j 16 --save-scheme outbreak.json batch1/*.fna -o batch1.tsv
gmlst typing tgmlst -j 16 --load-scheme outbreak.json --save-scheme outbreak.json batch2/*.fna -o batch2.tsv

# Paired-end FASTQ input (auto-paired via _R1/_R2, _1/_2, .1/.2)
gmlst typing tgmlst -j 4 -t 4 reads/*_R1.fastq.gz reads/*_R2.fastq.gz -o tgmlst.tsv
```

### Notes
- **Unified TSV format**: `tgmlst` emits the same `FILE\tSCHEME\tST\tlocus_1\tlocus_2...` layout as `mlst`/`cgmlst` (`SCHEME=tgmlst`, `ST=-`, missing `-`, loci in natural numeric order), so outputs feed directly into `gmlst visual` and GrapeTree.
- **Core-locus filtering (`--min-presence`)**: For batches of ≥3 genomes, retaining loci present in ≥95% of samples prevents accessory/singleton locus explosion (keeping locus counts within `gmlst visual`'s 5,000-locus limit) and markedly improves outbreak MST clustering accuracy. Set `--min-presence 0` to keep all pan-genome loci.
- **Comparability across datasets**: Because de novo `tgmlst` has no public reference database, **independent de novo runs on different datasets are NOT directly comparable** (`locus_1` and allele `1` in batch A do not correspond to `locus_1` and allele `1` in batch B). For cross-laboratory surveillance or standardized ST/cgST nomenclature, use `mlst`/`cgmlst`. To compare sequential batches within one local project, share and update a single scheme file with `--save-scheme` / `--load-scheme`.
- **Reproducibility and distance invariance**: Rerunning the same batch with the same sample order and parameters is deterministic (identical locus/allele IDs across `-j` worker counts). Changing input file order or clustering/prediction parameters can permute locus and allele numbers, but **pairwise allelic distances and MST topology remain invariant** for the same genomes.
- **When to use `tgmlst`**: Ideal for species without public cgMLST schemes, novel/environmental pathogens, or rapid single-outbreak MST analysis (100 bacterial assemblies in ~4–10s with `-j 16`, zero database download required).

---

## Common typing notes

### Output format details

`typing mlst` and `typing cgmlst` use compact allele markers in TSV output.

| Marker | Meaning |
| --- | --- |
| `23` | Exact known allele call. |
| `~23` | Non-exact high-coverage call, usually the closest allele or a novel-style locus represented by the nearest allele ID. |
| `15?` | Partial call with insufficient coverage for a confident full call. |
| `-` | Locus not found. |

JSON output is the best choice when you need structured per-locus metadata, including `novel_sequence` fields for downstream extraction.

### Multicopy loci

- Conflicting multicopy calls can appear as comma-separated values such as `1,2`.
- Same-allele copy counts such as `1,1` are optional and currently exposed through `--count-same-copy`.
- When conflicting multicopy loci are present, `ST` is reported as `-` so the final profile is not overcalled.
- **How `gmlst visual` MST handles multicopy tokens**:
  - `23*` (same-allele multicopy under `--call-policy default`): trailing `*` is stripped to `23`, so it has **distance 0** against single-copy `23`.
  - `1,2` (conflicting multicopy) and `23,23` (`--count-same-copy`): treated as distinct allele states by default (`+1` vs single copy); pass `--multicopy-as-missing` to `gmlst visual mst` / `matrix` / `locus-diff` (or `multicopy_as_missing: true` on `/api/*`) to treat comma-separated multicopy calls as `NIPH`-like missing tokens.
  - `NIPH` / `NIPHEM` (`--call-policy chewbbaca`): treated as missing tokens (skipped with distance 0 under default pairwise-ignore-missing MST). For outbreak MSTs where assembly collapse of paralogs may occur, `--call-policy chewbbaca` avoids artificial `+1` distances from `1,2` vs `1`.
- A practical review pattern is a fast first pass, followed by a targeted `blastn` rerun with `--count-same-copy` for flagged samples.
