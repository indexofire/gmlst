# Species Fingerprint Database

The fingerprint database enables `gmlst typing mlst sample.fna` (zero-argument species auto-detection) by matching genome k-mer sketches against per-organism fingerprints.

## Design Rationale

### MLST-Only Source (v0.3.2+)

Fingerprints are built exclusively from **MLST schemes** (7 housekeeping genes per organism). cgMLST schemes are deliberately excluded:

| Aspect | MLST source | cgMLST source |
|---|---|---|
| Download time | Seconds | Minutes per scheme |
| Disk usage | KB per scheme | Hundreds of MB |
| Species discrimination | Sufficient (housekeeping genes are species-specific) | No improvement for species-level ID |
| Fingerprint build | < 5 minutes total | 30+ minutes with rate-limit retries |

**Key insight**: For species *identification* (not typing), 7 housekeeping genes provide the same discrimination as 2000+ core genome loci. Using cgMLST data for fingerprints wastes download time and disk without improving detection accuracy.

### Organism Name Matching

The catalog groups schemes by exact `organism` string, and some organisms appear under different names across providers (e.g. "Escherichia coli" vs "Escherichia spp." vs "Escherichia"). The bundled `scheme_preferences.json` carries an `aliases` list per curated group: fingerprint building merges aliased keys onto one canonical organism (one E. coli fingerprint instead of three near-duplicates that deadlocked detection in ambiguity), and the `--organisms` filter accepts any alias. `scheme update-fingerprints` also prefers classic (~7-locus) MLST sources: Pasteur catalogs type several 2-5 locus partial schemes as `mlst`, and those are deprioritized because a handful of loci gives a weak species signal.

### Consensus k-mer fingerprints (v2)

A fingerprint is not taken from one arbitrary allele record. For each locus, the builder counts sampled 21-mers across all catalogued alleles and keeps only k-mers shared by at least a quarter of them (minimum two alleles when a locus has multiple records). The first record in an allele FASTA can be a divergent or mislabeled allele; using it alone drove species containment to near zero (e.g. *Yersinia enterocolitica* 8081 matched only 9/343 hashes of its scheme fingerprint and lost detection to unrelated species). Consensus k-mers stay present in any mainstream allele while still isolating the species signal, and keeping the quarter threshold avoids collapsing diverse schemes to only a handful of hashes. Fingerprint database format version 2 records this layout; older local databases are ignored in favour of the bundled v2 database and should be rebuilt with `gmlst scheme update-fingerprints`.

## Coverage

146 species (MLST scheme holders in the combined PubMLST + Pasteur + Enterobase + cgmlst.org catalog; 138 rebuilt with v2 consensus k-mers, 8 retained from the previous build).

The full species list is included in the bundled database file. See `src/gmlst/data/species_fingerprints.json.gz` (included in the package).

### Not Covered

Organisms without any MLST scheme in the catalog, including:

- cgMLST/wgMLST-only species (e.g., *Enterobacter hormaechei*, *Morganella morganii*)
- *Vibrio spp.* (its preferred Enterobase scheme requires an access token)
- *Plasmid MLST* — deliberately excluded: plasmid k-mers are shared across species and its fingerprint would create false species hits
- Organisms whose data requires PubMLST authentication or has been removed server-side

## Technical Parameters

| Parameter | Value | Description |
|---|---|---|
| k-mer size | 21 | Canonical (two-bit encoded) k-mers |
| Sample rate | 7 | Every 7th k-mer is hashed (reduces fingerprint size) |
| Allele selection | ≥25% support | K-mers shared by at least a quarter of each locus's catalogued alleles (min 2 when multiple exist) |
| Database version | 2 | Outdated local databases fall back to the bundled database |
| Scoring | Containment | \|query ∩ fingerprint\| / \|fingerprint\| |
| Unique detection | top ≥ 0.3 AND top ≥ 2×runner-up | Margin rule for unambiguous matches |

## File Locations

| Location | Path | Purpose |
|---|---|---|
| User-built | `<cache>/species_fingerprints.json.gz` | Freshest data (via `update-fingerprints`) |
| Bundled | `src/gmlst/data/species_fingerprints.json.gz` | Ships with package (~1 MB) |
| Format | zlib-compressed JSON | 80 MB raw → ~1 MB compressed |

## Lookup Order

When `typing` omits `-s`/`-n`:

1. `<cache>/species_fingerprints.json.gz` (user-built, current format version)
2. `src/gmlst/data/species_fingerprints.json.gz` (bundled, current format version)
3. Interactive prompt to build now (TTY only, declines to exit 2)

An outdated local database (for example v1 single-allele fingerprints) is skipped with a notice and the bundled database is used instead.

## Download and Multi-Sample Behavior

### When is a scheme downloaded?

- **Without `--guess`** (`gmlst typing mlst sample.fna` / `cgmlst`): species detection only reads the local fingerprint database. Once inference uniquely auto-selects a scheme, or you choose one from the interactive candidate list, the scheme is downloaded automatically on first use through `ensure_scheme` when the typing run starts. No separate `gmlst scheme download` step is required.
- If detection is ambiguous and stdin is not interactive, gmlst exits with status 2 and prints the candidates before any scheme download starts; re-run with `-s` / `-n` or interactively.
- **With `--guess`**: each sample's species is detected independently and any missing chosen scheme is downloaded automatically before typing starts. A download failure skips that sample with a reason instead of blocking the batch.

### Multiple input files (`*.fna`)

- **Without `--guess`**: species/scheme resolution runs once for the whole invocation, using the first non-FASTQ (FASTA) sample. The resulting single scheme is then used for every input file. If the files contain different species, later samples are typed against the wrong scheme with unreliable calls.
- **With `--guess` (`-g`)**: each sample is detected and distributed to its own `(scheme, provider)` route. Samples sharing a scheme are typed together, each route emits its own TSV section, JSON remains one envelope, and unresolvable samples are reported as skipped with a reason. The command exits 0 if at least one sample was typed, 1 otherwise. `--guess` is incompatible with `-s`/`-n` and novel allele/profile flags; FASTQ samples are skipped because species detection requires an assembly.

```bash
# Single species / single scheme (auto-detected from the first FASTA)
gmlst typing mlst sample.fna

# Mixed-species batch: per-sample detection and per-scheme routing
gmlst typing mlst --guess assemblies/*.fna
```

### Output and shell redirection

- Without `-o/--output`, typing results (TSV, JSON, or pretty) go to stdout. Candidate lists, interactive prompts, progress bars, status lines, warnings, and logs go to stderr, so stdout contains only the result payload.
- Shell redirection and pipes therefore work for any format:

```bash
gmlst typing mlst --guess assemblies/*.fna > results.tsv
gmlst typing mlst sample.fna --format json > results.json
gmlst typing cgmlst --guess assemblies/*.fna | head
```

- Interactive candidate selection still works while stdout is redirected because prompts and candidates are drawn on stderr. `-o PATH` remains an equivalent alternative that writes the result file directly.

## Regeneration

```bash
# Full rebuild (downloads missing MLST schemes)
gmlst scheme update-fingerprints -y [-x N]

# Specific organisms only
gmlst scheme update-fingerprints -o "Bordetella pertussis,Staphylococcus aureus"

# Add only organisms missing from the current database (keeps existing entries)
gmlst scheme update-fingerprints --missing-only
```

### Notes

- PubMLST API key recommended: `gmlst config set GMLST_PUBMLST_API_KEY <key>`
- Already-cached schemes are skipped (rebuilds are incremental)
- Rate-limited servers may cause transient failures; re-run to retry
- Build time: < 5 minutes when schemes are cached
