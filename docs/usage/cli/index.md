# Command Reference

This page documents the current `gmlst` CLI surface.

## Help Behavior

- `-h` and `--help` are equivalent at all levels.
- Running a command group with no subcommand prints its usage/help text:
  - `gmlst`
  - `gmlst scheme`
  - `gmlst utils`
  - `gmlst visual`

## Top-Level CLI

```bash
gmlst [OPTIONS] COMMAND [ARGS]...
```

Global options:

- `-V, --version`
- `-v, --verbose`
- `-q, --quiet`
- `-h, --help`

Top-level commands:

- `typing` - type FASTA/FASTQ samples against a scheme
- `scheme` - scheme/provider/cache management
- `utils` - extraction and sequence utility commands
- `config` - inspect and manage configuration variables
- `visual` - local web visualization tools

## typing

```bash
gmlst typing [OPTIONS] COMMAND [ARGS]...
```

Subcommands:

- `mlst` - MLST schemes only
- `cgmlst` - cgMLST/wgMLST schemes only
- `tgmlst` - scheme-free typing mode

Examples:

```bash
gmlst typing mlst -s saureus_1 sample.fna
gmlst typing mlst sample.fna                     # species auto-detection
gmlst typing mlst --guess assemblies/*.fna       # unattended mixed-species batch
gmlst typing cgmlst -s vparahaemolyticus_3 sample.fna
gmlst typing cgmlst -s vparahaemolyticus_3 --prefilter-k 31 --prefilter-top-n 20 sample.fna
gmlst typing tgmlst sample.fna
```

Legacy compatibility:

```bash
gmlst typing -s saureus_1 sample.fna
gmlst typing -s schemefree sample.fna
```

`mlst` and `cgmlst` common options:

- `-s, --scheme TEXT` — scheme name, e.g. `saureus_1`. Optional: omit it and gmlst detects the species from the genome, picks the matching scheme, downloads it, and types. Ambiguous cases fall back to an interactive selection.
- `-n, --organism TEXT` — resolve the scheme by organism or scheme-name substring (e.g. `bordetella`); a unique match auto-selects, multiple matches print a candidate table.
- `-g, --guess` — unattended mixed-species typing: detect each assembly's species, pick one scheme per organism (curated preference order, then a lone cached candidate, then natural order), download missing schemes, never prompt. Incompatible with `-s`/`-n` and the novel flags. TSV output carries one section per scheme; JSON is a single envelope; unresolvable samples are skipped with reasons.
- `-b, --backend [blastn|kma|minimap2|nucmer|strobealign|minibwa|bstrobealign]`
- `--minscore FLOAT` — drop samples whose quality score (0-100, JSON `score` field) is below this threshold; `0` keeps everything.
- `--min-id FLOAT` — minimum percent identity (default 95.0)
- `--min-cov FLOAT` — minimum allele coverage 0-1 (default 0.95)
- `--min-depth FLOAT` — minimum read depth, FASTQ only (default 10.0)
- `--min-join-overlap INTEGER` — minimum allele-coordinate overlap (bp) to join contig fragments of a split gene (default 10; `0` most permissive)
- `--format [tsv|json|pretty]`
- `-o, --output PATH`
- `--no-header` — suppress the TSV header line
- `--cache-dir PATH` — override cache directory
- `--force-reindex` — rebuild the aligner index
- `-t, --threads INTEGER`
- `-j, --jobs INTEGER` (sample-level parallel workers)
- `--max-depth FLOAT` — subsample FASTQ to this depth (default 100, `0` disables)
- `--count-same-copy` — expand same-allele multicopy (`23*`) into comma notation
- `--detail` — show contig position info in TSV output (FASTA only)
- `-q, --quiet`
- `--data-dir, --output-dir PATH` (preferred: `--data-dir`)
- `--novel-allele`
- `--novel-profile` (requires `--novel-allele`)
- `-h, --help`

Scheme auto-detection notes:

- With a unique detection and several same-type schemes, the lone cached candidate is auto-selected; otherwise gmlst lists candidates (cached ones marked) for interactive choice.
- Curated per-organism preference orders ship in `src/gmlst/data/scheme_preferences.json` and drive both `--guess` and auto-detection.
- The selected/auto-selected scheme is downloaded automatically when typing starts if not already cached; no separate `scheme download` step is needed. Ambiguous candidates in non-interactive stdin exit with status 2 before downloading; choose another run with `-s` / `-n` or interactively.
- Without `--guess`, multi-file invocations resolve one scheme from the first non-FASTQ (FASTA) sample and apply it to every input file; mixed-species files need `--guess`. With `--guess`, each FASTA assembly is detected independently, missing schemes auto-download, samples are grouped by `(scheme, provider)`, TSV output has one section per scheme, unresolvable samples are skipped with reasons, and FASTQ samples are skipped because detection needs an assembly.
- Without `-o`, results go to stdout while candidates, prompts, progress, status, and logs go to stderr, so shell redirection (`gmlst typing mlst ... > results.tsv`) and pipes work directly.

`cgmlst` prefilter options:

- `--cgmlst-mode [fast|ultrafast|balanced]`
- `--prefilter-k INTEGER`
- `--prefilter-top-n INTEGER`
- `--prefilter-min-loci-fraction FLOAT`
- `--cds-coordinates-out PATH` (export predicted CDS coordinates as TSV)
- `--call-policy [default|chewbbaca]` (chew-style output classification)
- `--chew-cds-gate/--no-chew-cds-gate` (only for `--call-policy chewbbaca`)

`cgmlst` defaults and performance notes:

- Default backend for `typing cgmlst` is `minimap2`.
- `--cgmlst-mode fast`: enables exact-hash + minimap2 hash prefilter plus automatic missing-locus minimap2 refinement (default cap: 500 loci), then targeted blastn evidence fallback for low-confidence loci (default cap: 500 loci).
- `--cgmlst-mode ultrafast`: same as `fast`, but uses representative-only main alignment, disables minimap2 FASTA CIGAR emission, applies an ultrafast minimap2 FASTA speed profile, performs a strict low-confidence rescue pass (default limit: 120 loci), and then runs a second targeted pass with an adaptive budget over remaining partial/closest loci.
- `--cgmlst-mode balanced`: enables exact-hash + minimap2 hash prefilter + targeted `blastn` fallback for low-confidence loci.
- For FASTQ inputs, `typing cgmlst` now auto-switches `-b minimap2` to `-b kma` and treats `--cgmlst-mode` as compatibility-only (`fast`) because chew-style mode optimizations are FASTA-oriented.
- `--call-policy chewbbaca` requires FASTA assemblies and renders chewBBACA-compatible per-locus classifications, including batch-unique inferred allele numbering per locus starting at `max_known_allele_id + 1` (`INF-<new_id>` on first discovery, `<new_id>` on exact repeat, `INF-<new_id+1>` on distinct novel sequences) and predicted-CDS overlap + ±20% length checks (`ASM`/`ALM`).
- By default, `--call-policy chewbbaca` enforces CDS-gated classification (`--chew-cds-gate`). Use `--no-chew-cds-gate` to allow classification without CDS gating.

Architecture lock:

- FASTA: chew-style mode branches are active and interpreted normally.
- FASTQ: KMA-first policy is enforced at CLI layer; mode-specific chew branches are not interpreted as FASTQ features.
- Full contract and flow diagrams: see `docs/architecture/typing-pipeline.md`.

Additional tuning:

- `GMLST_MINIMAP2_FASTA_SPEED_PROFILE=default|fast|ultrafast`
  - `default`: existing minimap2 behavior
  - `fast`: moderate seed/chaining acceleration (`-w 15 -e 1000 -K 1G`)
  - `ultrafast`: aggressive speed profile (`fast` + `-f 0.001 -U 50,1000`)

- `GMLST_CGMLST_MINIMAP2_ULTRA_SECOND_PASS_MAX_LOCI=adaptive|<int>`
  - `adaptive` (default): auto-scales second-pass budget by residual partial/closest burden
  - `<int>`: forces a fixed budget for the ultrafast second pass

- `GMLST_CGMLST_FASTQ_KMA_AUTO_THREADS=<int>`
  - Default: `8`
  - FASTQ cgMLST with KMA auto-raises per-sample threads from `1` to this value (capped by CPU count)
  - Set to `1` to disable auto-raise

- `GMLST_CGMLST_KMA_FASTQ_MEM_MODE=1|0`
  - Default: `1`
  - Enables KMA `-mem_mode` for FASTQ cgMLST to accelerate single-thread mapping.

- `GMLST_CGMLST_KMA_FASTQ_MEM_CONFIRM_MAX_LOCI=<int>`
  - Default: `64`
  - After mem_mode pass, re-check up to this many `closest` loci with strict KMA (without `-mem_mode`) to recover exact calls.
- Prefilter auto-skip threshold is controlled by `GMLST_CGMLST_PREFILTER_MAX_LOCI` (default: `3000`).
  - Set to `0` to disable auto-skip and always attempt prefilter.
- For `-b kma` and default `-b minimap2`, cgMLST prefilter is skipped and the persistent full-index path is used.
- Set `GMLST_CGMLST_EXACT_HASH_PREFILTER=1` to enable chewBBACA-style DNA exact-match pre-resolution (CDS hash first).
- Set `GMLST_CGMLST_MINIMAP2_HASH_PREFILTER=1` to enable experimental hash-first prefilter for minimap2 FASTA.
- `GMLST_CGMLST_CDS_PREDICTION_MODE=single|meta` controls Pyrodigal CDS mode for cgMLST exact-hash pre-resolution (default: `single`).
- `GMLST_CGMLST_CDS_TRAINING_FILE=/path/to/pyrodigal_training.trn` uses a fixed training file; if unset and mode is `single`, gmlst auto-creates and reuses `pre_computed/pyrodigal_training.trn` on first run.
- `GMLST_CGMLST_CDS_CLOSED_ENDS=1|0` controls Pyrodigal closed-end prediction behavior (default: `0`).
- `GMLST_CGMLST_CDS_COORDINATES_OUT=/path/to/cds_coordinates.tsv` exports predicted CDS coordinates for chewBBACA coordinate comparison.
- `GMLST_CGMLST_MINIMAP2_HASH_REFINE_MAX_LOCI` controls max missing loci for second-pass refinement when mode override does not set it (default: `0`, disabled).
- `GMLST_CGMLST_EVIDENCE_FALLBACK_BACKEND` enables evidence-based targeted fallback for low-confidence loci (`none`/`blastn`/`kma`/`minibwa`/`nucmer`/`strobealign`, default: `none`).
- `GMLST_CGMLST_EVIDENCE_FALLBACK_MAX_LOCI` limits fallback scope by locus count (default: `300`, set `0` for no limit).
- For large cgMLST schemes with `-b kma`, set `-t` (for example `-t 8` to `-t 16`); `-t 1` can be much slower.

`tgmlst` options (scheme-free):

- `--min-id FLOAT` (default `95.0`)
- `--min-cov FLOAT` (default `0.8`)
- `--min-presence FLOAT` (default `0.95` for ≥3 samples; `0` keeps all pan-genome loci)
- `--prediction-mode [auto|single|meta]` (default `auto`)
- `--cluster-mode [fast|sensitive]` (default `fast` = `easy-linclust`)
- `--format [tsv|json|pretty]`
- `-o, --output PATH`
- `--no-header`
- `-q, --quiet`
- `--hash-strategy [safe|fast|ultra|strict|blast]`
- `--save-scheme PATH`
- `--load-scheme PATH`
- `--stats`
- `-j, --jobs INTEGER`
- `-t, --threads INTEGER` (default `1`)
- `--assemble-timeout FLOAT`
- `--error-report PATH`
- `--fail-on-error`
- `--summary-report PATH`

Notes:

- JSON output includes per-locus `novel_sequence` data for downstream extraction.
- `--count-same-copy` expands same-allele multicopy (`23*`) into comma notation (`23,23`) for downstream tools. By default, same-allele multicopy is shown with `*` suffix (e.g. `23*`) and does not affect ST assignment.
- In `mlst/cgmlst` modes, FASTQ paired-end files are auto-detected and passed as paired input (no pre-merge) when naming matches common pairs:
  - `_R1` / `_R2`
  - `_1` / `_2`
  - `.1` / `.2`
  - Supports `.fastq`, `.fq`, and `.gz` variants.
- `minimap2` FASTQ mode uses a candidate pass plus targeted validation on uncertain loci.
- `GMLST_TMPDIR` can be set to control where temporary files are created.

## scheme

```bash
gmlst scheme [OPTIONS] COMMAND [ARGS]...
```

Subcommands:

- `list`
- `search`
- `show`
- `download`
- `update`
- `update-fingerprints`
- `remove`
- `create`
- `update-custom`
- `export`

### scheme download

```bash
gmlst scheme download SCHEME [OPTIONS]
```

Positional argument:

- `SCHEME` — scheme name (e.g., `saureus_1`)

Options:

- `-s, --scheme TEXT` (deprecated, use positional argument)
- `--force`
- `-q, --quiet`
- `--download-tool [auto|aria2c|curl|wget|httpx|requests]`
- `-x, --connections INTEGER` (default: 4)
- `--token TEXT`
- `--cache-dir PATH`

Examples:

```bash
gmlst scheme download saureus_1
gmlst scheme download vparahaemolyticus_3 --force -x 2
```

### scheme search

```bash
gmlst scheme search PATTERN [OPTIONS]
```

Search schemes by name, organism, description, or provider.

Positional argument:

- `PATTERN` — case-insensitive substring to search for

Options:

- `-p, --provider [<registered-provider>|local|all]`
- `-t, --type [mlst|cgmlst|wgmlst|rmlst|other|all]`
- `-l, --limit INTEGER` (show at most N schemes; no limit by default)
- `--cache-dir PATH`

Example:

```bash
gmlst scheme search saureus
gmlst scheme search "salmonella" -t cgmlst
```

### scheme list

```bash
gmlst scheme list [OPTIONS]
```

Typical options:

- `-p, --provider [<registered-provider>|local|all]`
- `-t, --type [mlst|cgmlst|wgmlst|rmlst|other|all]`
- `-n, --name TEXT`
- `-f, --format [text|table|csv|tsv|json]`
- `-a, --available` (only show schemes that are already downloaded/cached)
- `-l, --limit INTEGER` (show at most N schemes; no limit by default)
- `--pager` (interactive; requires a terminal)
- `--cache-dir PATH`

Blocked scheme configuration:

- `scheme list` filters entries using `src/gmlst/data/blocked_schemes.json`.
- `scheme show`, `scheme download`, and `scheme update` reject blocked schemes.
- Format: provider name → list of `scheme_name` values to hide.
- Template:

```json
{
  "_comment": "List of schemes that should be blocked/hidden from the user",
  "pubmlst": ["salmonella_1"],
  "pasteur": [],
  "enterobase": [],
  "cgmlst": []
}
```

Example (hide one scheme):

```json
{
  "pubmlst": ["vparahaemolyticus_3"],
  "pasteur": [],
  "enterobase": [],
  "cgmlst": []
}
```

Notes:

- Values must use canonical `scheme_name` (for example `saureus_1`, `vparahaemolyticus_3`).
- Filtering is currently applied to `scheme list` output.

### scheme show

```bash
gmlst scheme show [SCHEME] [OPTIONS]
```

Positional argument:

- `SCHEME` — scheme name (optional; without it gmlst shows guidance, then falls back to listing output)

Options:

- `-s, --scheme TEXT` (deprecated, use positional argument)
- `-a, --all` — show per-locus allele statistics (requires a downloaded scheme)
- `-f, --format [text|table|csv|tsv|json]`
- `--cache-dir PATH`

Behavior:

- With a scheme name: show detailed information for that scheme.
- Without a scheme name: show guidance, then fall back to listing output.

### scheme update

```bash
gmlst scheme update [OPTIONS]
```

Options:

- `-s, --scheme TEXT` — update one specific cached scheme
- `-a, --all` — update all cached scheme databases
- `-y, --yes` — skip the confirmation prompt when updating all schemes
- `-f, --force` — force refresh catalogs from providers before update actions
- `--download-tool [auto|aria2c|curl|wget|httpx|requests]` (default: `auto`)
- `-x, --connections INTEGER` (default: 4)
- `--token TEXT` (env fallback: `ENTEROBASE_TOKEN`)
- `--format [text|json]` — output format for the completion summary (default: `text`)
- `--cache-dir PATH`

Behavior:

- Without `-s`: refresh provider catalogs.
- With `-s`: provider-specific cached-scheme refresh/update (incremental; see the [providers page](../providers.md#update-mechanism-incremental)).

Provider endpoint override (for self-hosted BIGSdb):

- `GMLST_PUBMLST_BASE_URL` (default: `https://rest.pubmlst.org/db`)
- `GMLST_PASTEUR_BASE_URL` (default: `https://bigsdb.pasteur.fr/api/db`)
- `GMLST_PRIVATE_BIGSDB_URL` (register private BIGSdb provider)
- `GMLST_PRIVATE_BIGSDB_NAME` (optional, default: `private`)
- `GMLST_PRIVATE_BIGSDB_LABEL` (optional display label)

Example:

```bash
export GMLST_PUBMLST_BASE_URL="http://127.0.0.1:8000/api/db"
gmlst scheme list -p pubmlst

export GMLST_PRIVATE_BIGSDB_URL="http://127.0.0.1:9000/api/db"
export GMLST_PRIVATE_BIGSDB_NAME="labdb"
gmlst scheme list -p labdb
```

### scheme remove

```bash
gmlst scheme remove SCHEME [OPTIONS]
```

Remove a downloaded scheme from the local cache.

Positional argument:

- `SCHEME` — scheme name (e.g., `saureus_1`, `custom_1`)

Options:

- `-s, --scheme TEXT` (deprecated, use positional argument)
- `-p, --provider TEXT` (default: auto-detected from the cache)
- `-y, --yes` (skip confirmation prompt)
- `-f, --format [text|json]` (default: `text`)
- `--cache-dir PATH`

Behavior:

- Shows the scheme name, provider, path, and size before asking for confirmation.
- Custom local schemes (`custom_*`, provider `local`) are also removed from the local catalog.
- `--format json` prints a `gmlst-scheme-op-v1` envelope with `{"scheme", "provider", "path", "removed": true}` after removal.

Example:

```bash
gmlst scheme remove saureus_1 --yes
gmlst scheme remove custom_1 --format json
```

### scheme create

```bash
gmlst scheme create [OPTIONS]
```

Options:

- `-t, --type [mlst]` (required)
- `-s, --source TEXT` (required)
- `--data-dir, --datadir DIRECTORY` (required; preferred: `--data-dir`)
- `--desc TEXT`
- `--cache-dir PATH`

### scheme update-custom

```bash
gmlst scheme update-custom SCHEME [OPTIONS]
```

Positional argument:

- `SCHEME` — custom scheme name (e.g., `custom_1`)

Options:

- `-s, --scheme TEXT` (deprecated, use positional argument)
- `--data-dir, --datadir DIRECTORY` (required; preferred: `--data-dir`)
- `--cache-dir PATH`

### scheme export

```bash
gmlst scheme export SCHEME [OPTIONS]
```

Positional argument:

- `SCHEME` — scheme name (e.g., `custom_1`)

Options:

- `-s, --scheme TEXT` (deprecated, use positional argument)
- `--format [grapetree|original]` (required)
- `-o, --output PATH` (required)
- `--cache-dir PATH`

## utils

```bash
gmlst utils [OPTIONS] COMMAND [ARGS]...
```

Subcommands:

- `extract`
- `concat`
- `benchmark`
- `check`

### utils extract

```bash
gmlst utils extract [OPTIONS]
```

Primary modes:

1. Allele extraction from sample FASTA/FASTQ

```bash
gmlst utils extract -i genome.fasta -s ecoli_1 [--allele dnaN,tsvA]
```

2. Novel data extraction from typing JSON

```bash
gmlst utils extract -i typing_results.json --novel-allele --novel-profile --data-dir novel
```

3. TSV fallback for novel allele extraction (re-typing mode)

```bash
gmlst utils extract -i typing_results.tsv -s ecoli_1 --novel-allele --novel-profile \
  --samples-dir ./samples --data-dir novel
```

Key options:

- `-i, --input PATH` (required)
- `-s, --scheme TEXT` (required for allele extraction and TSV fallback re-typing)
- `-p, --provider TEXT`
- `--allele TEXT`
- `-b, --backend TEXT`
- `--novel-allele`
- `--novel-profile`
- `--data-dir PATH`
- `--samples-dir DIRECTORY` (TSV fallback with `--novel-allele`)
- `--cache-dir PATH`

### utils concat

```bash
gmlst utils concat -i genome_mlst.fasta [-o genome_mlst_concat.fasta]
```

Behavior:

- Concatenates input FASTA records in order into one FASTA sequence.

### utils check

```bash
gmlst utils check -b blastn
```

Behavior:

- Runs backend dependency check and reports availability.
- Exits with non-zero status if dependency is missing.

### utils benchmark

```bash
gmlst utils benchmark [OPTIONS] SAMPLES...
```

Options:

- `-s, --scheme TEXT` (required)
- `-b, --backends TEXT`
- `-r, --repeat INTEGER`
- `-f, --format [table|tsv|json]`
- `--cgmlst-gate`
- `--gate-max-mismatches INTEGER`
- `--gate-details-output PATH`
- `--gate-details-format [jsonl|tsv]`
- `-o, --output PATH`
- `--cache-dir PATH`
- `--force-reindex`
- `-h, --help`

## config

```bash
gmlst config [OPTIONS] COMMAND [ARGS]...
```

Inspect and manage gmlst configuration variables.

Subcommands:

- `env` — print all environment variables in shell format (sourceable)
- `show` — display configuration in a grouped table with current values
- `get` — get the current value of a single variable
- `set` — write a variable to the config file

### config env

```bash
gmlst config env
```

Prints `export NAME="value"` lines for every variable that is currently set in the environment. Output can be sourced directly:

```bash
eval "$(gmlst config env)"
```

### config show

```bash
gmlst config show
```

Displays all 29 configuration variables in a grouped table (Cache, Provider, Security, Auth, cgMLST). Shows the current value (or the default if unset) and a description for each.

### config get

```bash
gmlst config get NAME
```

Prints the current value of a single variable, or its default if unset.

```bash
gmlst config get GMLST_CACHE_DIR
```

Credential-bearing values (API keys, tokens) are masked by default so
secrets stay out of logs and terminal transcripts. Pass `--reveal` to
print the plaintext value (an explicit, auditable choice); the JSON
payload carries an `is_masked` field alongside `value`.

### config set

```bash
gmlst config set NAME VALUE
```

Writes `export NAME="VALUE"` to `~/.config/gmlst/env.sh` (mode 600). Source this file in your shell profile to apply the change:

```bash
gmlst config set GMLST_CACHE_DIR /data/gmlst-cache
source ~/.config/gmlst/env.sh   # optional: gmlst also reads this file itself
```

Omit VALUE to be prompted instead — secrets are prompted with hidden
input and confirmation so the value never lands in shell history, and
the confirmation output shows a masked form only.

**Note**: Provider URL variables (`GMLST_PUBMLST_BASE_URL`, `GMLST_PRIVATE_BIGSDB_URL`, etc.) are read at import time. You must `source` the config file before running gmlst for changes to take effect.

## visual

```bash
gmlst visual [OPTIONS] COMMAND [ARGS]...
```

Subcommands:

- `web` - start local HTTP app for minimal-spanning-tree visualization

### visual web

```bash
gmlst visual web [OPTIONS]
```

Options:

- `--host TEXT` (default: `127.0.0.1`)
- `--port INTEGER` (default: `8787`)
- `--open-browser`

Usage:

```bash
gmlst visual web --open-browser
```

Then paste or upload a cgMLST TSV file in the web UI and click **Build MST**.

Implementation:

- Backend: Flask routes (`/`, `/health`, `/api/mst`)
- Frontend: Vue 3 app built by Vite and served as static assets
  (`src/gmlst/web/frontend` -> `src/gmlst/web/static/visual/dist`)

Behavior:

- Builds an MST from profile distances (per-locus allele differences).
- Supports missing-token penalty toggle (`LNF`, `NIPH`, `NIPHEM`, etc.).
- Supports three layouts in UI: `grapetree` (default), `radial`, and `tree`.
- Supports metadata-based node coloring (from TSV metadata columns).
- Supports SVG export from the UI.
- Accepts both gmlst TSV and GrapeTree-style profiles (`#Strain` first column).

For development setup and extension notes, see the [development docs](https://github.com/indexofire/gmlst/tree/main/docs/development).

## JSON output envelope

Every JSON document that gmlst writes to stdout or to an output file is
wrapped in a versioned envelope so programs (and AI agents) can version-check
a payload before parsing it:

```json
{
  "schema_version": "<constant>",
  "data": <previous payload>
}
```

TSV/CSV/text/jsonl outputs are not enveloped.

Envelope constants (defined in `src/gmlst/schema_versions.py`):

| Constant | Applies to |
| --- | --- |
| `gmlst-typing-v1` | `typing mlst` / `typing cgmlst --format json` (list of sample results) |
| `gmlst-tgmlst-profiles-v1` | `typing tgmlst --format json` (list of profiles) |
| `gmlst-tgmlst-stats-v1` | `typing tgmlst --stats` (stderr stats document) |
| `gmlst-scheme-list-v1` | `scheme list` / `scheme search --format json` |
| `gmlst-scheme-show-v1` | `scheme show --format json` |
| `gmlst-scheme-op-v1` | `scheme download` / `update` / `create` / `update-custom` / `remove --format json` summaries |
| `gmlst-benchmark-v1` | `utils benchmark --format json` |
| `gmlst-visual-mst-v1` | `visual mst --format json` |
| `gmlst-visual-mst-summary-v1` | `visual mst --format summary` |
| `gmlst-visual-matrix-v1` | `visual matrix --format json` |
| `gmlst-visual-heatmap-v1` | `visual heatmap --format json` |
| `gmlst-visual-compare-v1` | `visual compare --format json` |
| `gmlst-visual-locus-diff-v1` | `visual locus-diff --format json` |

`visual export` uses its own pre-existing envelope (`gmlst-visual-export-v1`,
with `kind`/`payload` fields instead of `data`).

Round-trip compatibility: `utils extract -i <typing json>` accepts both the
enveloped form (`gmlst-typing-v1`, unwraps `data`) and the legacy bare list
emitted by older gmlst versions.
