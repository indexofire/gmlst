# Novel and Scheme-free Workflows

How novel alleles become reusable custom schemes, and how the scheme-free `tgmlst` engine is structured.

## Novel allele workflow

Novel allele handling spans the typing and scheme commands.

### During typing

`src/gmlst/novel/service.py` collects novel alleles and novel profiles from typing results. Writers from `src/gmlst/novel/writer.py` persist:

- per-locus `*_novel.fasta`
- `profiles_novel.txt`

### During custom scheme creation

`src/gmlst/commands/scheme.py` uses those files to build local schemes named `custom_<n>` under the `local` namespace. Metadata is assembled with helpers from `src/gmlst/novel/service.py` and stored as `.meta.json` next to the allele FASTA and profile files.

This makes novel discovery part of a repeatable loop:

```text
typing result
  -> novel extraction
  -> local custom scheme creation
  -> later custom scheme update with more novel data
```

## Scheme-free typing, tgMLST

Scheme-free typing lives in `src/gmlst/schemefree/` and is separate from downloaded provider-backed schemes.

The main entry is `SchemeFreeTyper` in `src/gmlst/schemefree/typing_engine.py`. It coordinates:

1. optional assembly for FASTQ via `src/gmlst/schemefree/assembly_engine.py`
2. gene prediction via `src/gmlst/core/gene_predictor.py`
3. clustering via `src/gmlst/schemefree/cluster_engine.py`
4. allele hashing via `src/gmlst/schemefree/hasher.py`
5. scheme import and export via `src/gmlst/schemefree/io_handler.py`

This path is exposed from `src/gmlst/commands/typing.py` and does not depend on the provider cache model used by classic MLST and cgMLST typing.

## End-to-end novel allele loop

```bash
# 1. Type with JSON so novel sequences are captured
gmlst typing mlst -s saureus_1 --format json samples/*.fna -o results.json

# 2. Extract novel alleles and profiles
gmlst utils extract -i results.json --novel-allele --novel-profile --data-dir novel

# 3. Inspect what was written
ls novel/
# arcC_novel.fasta  aroE_novel.fasta  profiles_novel.txt

# 4. Build a local scheme
gmlst scheme create -t mlst -s saureus_1 --data-dir novel --desc "Lab 2026"

# 5. Type new samples against it
gmlst typing mlst -s custom_1 new_sample.fna
```

A novel allele record in typing JSON carries the extracted sequence:

```json
{
  "locus": "arcC",
  "call": "~23",
  "identity": 98.7,
  "coverage": 1.0,
  "novel_sequence": "ATG..."
}
```

## Scheme-free typing data flow

```text
reads/assemblies (FASTA or auto-paired PE FASTQ)
  -> (optional) MEGAHIT assembly (-1/-2 or -r)
  -> Pyrodigal gene prediction (shared single-genome TrainingInfo in auto mode,
     ProcessPoolExecutor across samples, input-order replay)
  -> Stage-0 exact scheme-allele hash shortcut (in --load-scheme mode)
  -> exact DNA hash pre-deduplication -> MMseqs2 clustering
     (easy-linclust in fast mode, easy-cluster in sensitive mode; hash fallback)
  -> core-locus presence filter (--min-presence, default 0.95 for >=3 samples)
  -> O(1) per-locus allele hashing
  -> unified TSV (FILE / SCHEME / ST / locus_1..N) or JSON
  -> optional --save-scheme JSON
```

### Comparability and reproducibility guarantees

- **Same-batch determinism**: Running the same batch in the same input order with the same parameters produces deterministic locus and allele numbering (byte-for-byte identical across `-j` worker counts).
- **Order/parameter invariance of distances**: Reordering input files or changing prediction/clustering modes can permute locus and allele IDs, but pairwise allelic distances and MST topology for the same genomes remain invariant.
- **Cross-dataset comparability**: Independent de novo runs on separate datasets do **not** share locus or allele ID spaces and cannot be merged directly. For cross-batch comparability within a project, persist and sequentially update a shared scheme JSON:

```bash
gmlst typing tgmlst -j 16 --save-scheme tgmlst_scheme.json batch1/*.fna -o batch1.tsv
gmlst typing tgmlst -j 16 --load-scheme tgmlst_scheme.json --save-scheme tgmlst_scheme.json batch2/*.fna -o batch2.tsv
```

## Where each step lives

| Step | Module |
| --- | --- |
| Novel collection during typing | `src/gmlst/novel/service.py` |
| Sequence and profile writers | `src/gmlst/novel/writer.py` |
| Custom scheme creation | `src/gmlst/commands/scheme_custom.py` |
| Gene prediction | `src/gmlst/core/gene_predictor.py` |
| Clustering | `src/gmlst/schemefree/cluster_engine.py` |
| Hashing | `src/gmlst/schemefree/hasher.py` |
| tgmlst orchestration | `src/gmlst/schemefree/typing_engine.py` |
