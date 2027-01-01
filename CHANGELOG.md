# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.6.6] - 2027-01-01

### Added

- **`strobealign` alignment backend (`-b strobealign`).**
  Strobealign (`>=0.20.0`) is wired through gseek with a compatibility shim
  for gseek 0.10.8 wheels. FASTQ input reuses the low-memory streaming SAM
  pileup path: modal representatives per locus, on-disk SQLite exact-hash
  lookup, bounded numpy pileup buffers, targeted Pass-2 rescue for divergent
  lineages, and a read-length-specific cached `.sti` target index reused across
  samples. FASTA input streams SAM hits into normalized allele matches with
  optional coordinate/sequence extraction. Added registry, index
  find/purge/staleness, CLI choice, FASTQ process-pool, and evidence-fallback
  integration plus unit tests.

- **`minibwa` alignment backend (`-b minibwa`).** Minibwa (`>=0.7`) is wired
  through gseek with a compatibility shim for gseek 0.10.8 wheels. FASTQ input
  uses the shared low-memory streaming SAM pileup path with a cached compact
  representative FM-index (`.mbw` + `.l2b`), SQLite exact-hash lookup, and
  bounded numpy pileup buffers. FASTA input builds a temporary sample FM-index
  and streams SAM hits into normalized allele matches. Added registry,
  index find/purge/staleness, CLI choice, FASTQ process-pool, and evidence
  fallback integration plus unit tests.

### Fixed

- **`gmlst visual`: MST output no longer depends on the row order of the input
  table.** The packed fast path (>=750,000 cells or >=2,500 samples) ordered
  profile groups by first appearance and broke tied edges by node position, so
  shuffling the rows of a table with tied distances could change the tree (8-15
  of 243 edges on a real 265-isolate cgMLST table). Both paths now order groups
  canonically (members by label, groups by their representative's label),
  duplicate groups are named by their smallest member, and the fast path's
  classic MST runs Prim under the string path's exact Kruskal edge order (ties
  beyond the capped eBURST histogram are resolved with exact counts), so the
  packed and string paths return identical payloads for `grapetree_classic`,
  `grapetree_v2` and `edmonds` at any input size. The classic string path breaks
  remaining cost ties by the truncated instead of the raw distance (same tree;
  only the order of equally costly edges can change).

- **Exact calls from joined fragments are now sound and hash-verified.**
  `calling/fragment_join.py` glues the partial hits of a gene split across
  assembly contigs back into one allele.  It used to accept any two pieces of
  one allele that overlapped on the allele with agreeing sequence, wherever
  they lay in the genome, and reported the reconstruction with the allele id
  of the pieces even when the tiled sequence was another allele.  Three
  changes: (1) a placement rule -- on one contig and strand the contig distance
  between consecutive pieces must equal their allele distance (10 bp
  tolerance), across contigs the earlier piece must run into its contig's end
  and the later one start at its contig's start (100 bp tolerance, reversed on
  the minus strand); contig lengths come from the fragments or, for aligners
  that do not report them (blastn, nucmer), from the assembly read once per
  sample (`pipeline._contig_lengths_for_joins`); (2) the tiled sequence is
  hashed against the scheme (`cluster_index.locus_hashes`) and a hit becomes a
  full-length exact match for *that* allele, so a split gene is called exactly
  even when its pieces hit different representatives of the locus; (3) when no
  single allele owns two pieces, pieces of different alleles are tiled by
  sequence (5' piece at a contig boundary, 3' piece at the complementary
  boundary, agreeing overlap) and accepted only when the tiling hashes to a
  scheme allele.  On the 100-genome *S. aureus* panel this removed 9 (blastn),
  4 (nucmer), 2 (minimap2) false exact calls per 171,300 cells -- pieces
  hundreds of bases to megabases apart on one contig -- and recovered 46
  (minimap2), 39 (blastn), 47 (nucmer), 24 (minibwa) true exact calls for
  genes split across contigs; all six back-ends now agree on every exact
  allele.  Fragment caps keep every distinct placement (`cap_and_select_fragments`).
- **Genes split across contigs are settled against the scheme and the
  assembly, and multi-copy loci are reported.**  The fragment join used to
  verify a cross-contig pair by hashing the *allele-read* sequences of the two
  pieces, so the call depended on where each aligner happened to clip its
  reads: a contig break inside a tandem repeat gave `72` from one back-end
  and `4367` from another for the same genome, and the repeat count the
  assembly leaves open was never reported.  A cross-contig pair is now read
  from the genome (`pipeline._contig_sequence_provider`): the 5' piece to its
  contig end and the 3' piece from its contig start, whatever the reads
  clipped or mis-matched, and every allele of the locus that reads as the
  genome does (`pipeline._locus_allele_sequences` from the per-locus `.tfa`,
  `fragment_join._consistent_with`) is an exact reading -- one allele, or
  several when the break hides repeat units or an insertion (`72,4367`);
  none when the genome at the break is no scheme allele.  All other verified
  readings of the locus among the fragments are reported like
  single-fragment multi-copy hits: a second split copy of the same allele
  gives a copy count (`5*`, or `5,5` with `count_same_copy`), a copy with
  another allele a conflicting call (`72,4367`), also next to an intact
  first copy.  Candidates are looked up by their first bases and the pieces
  are grouped by genomic placement, so the check costs ~0.3 ms per split
  locus.
- **strobealign: soft-clipped pieces of allele reads are re-aligned.** strobealign
  reports one alignment per read and leaves the rest of the read soft-clipped, so
  the other piece of a gene split across contigs never became a fragment and
  the locus stayed partial.  Clips of at least 200 bases are now written as
  their own queries (``<locus>_<allele>#c<start>``), aligned against the same
  assembly and returned as fragments with coordinates on the full allele
  (`StrobealignAligner._align_clipped_segments`, `_strobealign_sam.clipped_segments`).
  Because the aligned part and its clip are exactly adjacent, the fragment join
  also accepts two pieces with no overlap when their allele intervals touch and
  the concatenation hashes to a scheme allele (`fragment_join._verified_two_piece`).
- **cgMLST mode ladder unified across alignment back-ends.**  minimap2,
  minibwa, strobealign, blastn and nucmer all run the same ladder
  (`cluster_typing._LADDER_BACKENDS`): `ultrafast` reuses the Stage-1 hits,
  `fast` aligns the representatives of the unresolved loci (with the verified
  fragment join above), `balanced` adds selective full-`.tfa` rescue; KMA keeps
  its lossless full-`.tfa` Stage 2.  The `ultrafast` preset skips the Stage-0
  CDS hash pass for minimap2 only: for the other back-ends a full
  representative alignment costs more than the hash pass (blastn 0.64 vs
  1.20 s/sample on *S. aureus*).  Per sample on 100 *S. aureus* assemblies
  (fast): minimap2 0.47 s, minibwa 0.44 (was 1.56), strobealign 0.39 (1.05),
  blastn 0.47 (2.35), nucmer 1.11 (3.73); exact calls unchanged except for the
  split-gene recovery above.
- **minibwa: the assembly FM-index is built once per sample** and reused by the
  Stage-1 and Stage-2 alignments (`MinibwaAligner._sample_index_prefix`, at
  most 16 assemblies kept, removed at exit).
- **cgMLST: `minibwa` and `strobealign` now run through the clustered engine.**
  The two new back-ends were missing from the back-end set that selects the
  cluster index for FASTA cgMLST (`pipeline_setup.use_cluster_index`), so
  `typing cgmlst -b minibwa|strobealign` fell back to the legacy path, which
  maps the whole merged allele FASTA of the scheme against every assembly
  (13.9 GB / 10.5 M alleles for Enterobase `senterica_2`: 6-10 min per sample).
  With the clustered engine (Stage 0/1 + Stage 2 on representative subsets) the
  same call takes 2-4 s per sample; MLST is unaffected except for a small gain.

- **Memory of the full-``.tfa`` rescue paths.**  With honest partial calls for
  genes split across contigs, more loci reach the balanced-mode rescue and the
  evidence fallback, and a worker on a large scheme peaked at ~2 GB (OOM at the
  benchmark's 2.1-GB per-worker budget with 16 workers).  Full-``.tfa``
  alignments now keep, per locus, every exact hit, every partial hit and only
  the 24 best full-coverage non-exact hits (``allele.compact_alignment_matches``,
  applied per chunk in ``chunked_align``; calls are unchanged), the minimap2
  and blastn chunk budgets dropped to 64 and 24 MiB, and the per-locus allele
  table cache of the fragment join holds 6 loci instead of 24.
- **Multi-copy loci are reported the same way by every back-end.**  Stage 0
  (the pyrodigal CDS hash, shared by all back-ends) skipped any locus for
  which it saw more than one predicted CDS, leaving the call to the alignment
  stages -- and those differ: minimap2, minibwa, strobealign and blastn align
  every representative and see every copy, nucmer probes one exact register
  per hit region and KMA reports one consensus.  Stage 0 now reports every
  predicted CDS that is a scheme allele of the locus (one exact match per
  allele, with ``copy_count`` for an allele that recurs) and still sends
  such loci through the alignment stages, so a copy the gene predictor did
  not find (an overlapping gene in another frame) is added by the back-ends
  that align the representatives; nucmer's exact probe also reports the
  alleles in registers shifted by up to 30 bases, where an overlapping gene
  in another frame starts.  On 100 *S. enterica* genomes nucmer went from
  1,185 to 2,591 multi-allele cells (minimap2: 2,720; the 1,623 cells on
  which it called a single allele are down to 259) and on 100 *S. aureus*
  genomes KMA from 383 to 868 (minimap2: 871), the 416 cells on which KMA
  called a single allele down to 3; exact-allele conflicts between any two
  back-ends are 0-1 per panel.  A locus with two identical copies now yields
  ``5*`` (``5,5`` with ``count_same_copy``) from every back-end.
  ``call_best_allele`` counts the copies of the called allele as the largest
  copy count among the passing hits plus the copies reconstructed by the
  fragment join.
## [0.6.5] - 2026-12-18

### Added

- **Clustered `xxh3_128` cgMLST/wgMLST typing engine.** Introduced a 3-tier
  speed/accuracy ladder (`ultrafast`, `fast`, `balanced`) combining Stage-0
  Pyrodigal CDS exact-hash resolution, Stage-1 byte-sliced representative
  alignment, and selective Stage-2/3 rescue, backed by `ProcessPoolExecutor`
  with `-j/--jobs` multi-sample parallelism.
- **`minimap2` FASTQ backend & KMA memory/accuracy hardening.** Added native
  `minimap2` FASTQ typing (SQLite exact-hash + pileup consensus), KMA host-RAM
  pre-flight memory guard, and KMA `.fsa`/`.frag.gz` consensus post-processing.
- **chewBBACA call-policy parity.** Matched chewBBACA CDS-gated novel allele
  inference and unique `INF-<id>`/`<id>` numbering across multi-sample batches.
- **`tgmlst` CLI/TSV unification & 5×–9× acceleration.** Unified scheme-free
  CLI options and TSV output with `mlst`/`cgmlst`, added order-invariant
  clustering and multi-copy reporting, and accelerated backend execution.
- **Visual MST & frontend upgrades.** Aligned `grapetree_v2` with GrapeTree
  3.0.0, optimized Edmonds MST and 60fps canvas layout, added
  `--multicopy-as-missing`, redesigned matrix/heatmap/studio views, and added
  complete `zh`/`en` i18n.

### Changed

- **Unified on `gseek` alignment engine.** Removed the deprecated
  legacy/shadow alignment engine switch and refactored oversized core,
  aligner, calling, and visual modules into focused submodules.
- **CLI `-j/--jobs` option.** Renamed `--max-workers` to `-j/--jobs` (keeping
  a hidden backward-compatible alias).

- **Duplicate `sample_id` detection.** Passing inputs that resolve to the same
  `sample_id` (including same-named files across different directories) now
  raises a clean CLI error instead of silently overwriting or merging results.
- **Novel allele profile handling.** The novel allele workflow now records
  `closest`, `partial`, and sequence-less `novel` calls as `-` with a warning
  instead of substituting template allele IDs, and duplicate novel alleles
  return bare `nX` tokens.
- **Sample ID normalization for GenBank/EMBL and multi-suffix inputs.**
  GenBank/EMBL inputs now yield clean sample IDs without a temporary `0_`
  prefix or source extension, and multi-suffix filenames such as
  `strain.fa.fasta` strip at most one sequence suffix (`strain.fa`).
- **CLI option & output consistency.**
  - `gmlst utils benchmark` now forwards `-p/--provider` to scheme resolution.
  - `gmlst scheme list --available -f json` emits structured JSON consistently.
  - `gmlst scheme download -f json` includes consistent keys for already-cached schemes.
  - `gmlst scheme list --provider all` includes local custom schemes alongside remote catalogs, while `gmlst scheme update --all` skips local schemes instead of erroring.
  - Invalid `-t/--threads <= 0` and empty `-n/--name ""` fail early with standard usage exit codes; `gmlst typing tgmlst` validates input/option arguments before execution.
  - `gmlst typing --guess` forwards shared typing options (`--minscore`, policy/alignment flags) across species routes and isolates per-route errors.
- **Calling & FASTQ threshold enforcement.**
  - Full-coverage, depth-eligible hits with `identity < min_identity` are now classified as `novel` (`~X`) with gap-stripped `novel_sequence` extraction rather than `partial` (`X?`).
  - FASTQ partial calls below `--min-depth` are now gated to `-` (missing) instead of emitting low-depth `X?` calls.
  - `fragment_join._tile` rejects gapped/indel fragments during overlap tiling instead of concatenating mismatched intervals, preventing bogus `~X` calls and allowing balanced Stage-2b rescue to recover exact alleles.

### Fixed

- **Core pipeline & clustered cgMLST.** Serialized prefilter fallback index writes, fixed clustered representative offset parsing for underscore-containing locus names, enforced mmap bounds in `cluster_hash_store`, promoted exact matches in Stage-2a, and preserved Stage-2 `min_dp_score` defaults without overriding from Stage-1.
- **Refinement, indexing & ranking.** Fixed `indexing.py` staleness detection (missing `alleles.fasta`, `.gz` sizes, min-mtime across artifacts, partial-build cleanup, and concurrent build locking), wired `known_loci` in refinement passes, extended cgMLST mode overrides, clustered alignment, and all refinement passes (including KMA `mem_mode` strict confirmation for `>64 MB` indexes) to `wgmlst`, preserved multi-hit exact paralogs and partial-hit confidence ordering in `_call_rank`, and preserved KMA confirmation triage priority.
- **Aligner backends.** Hardened minimap2 FASTQ staleness/pileup handling, KMA consensus and fallback parsing, `nucmer` coordinate/fragment/score parsing, and `blastn` input guards; added overlapping FASTA contig windowing and single-thread `-asm` execution for KMA assemblies (eliminating multi-megabase chromosome stalls and `-t >= 2` lock-contention slowdowns), accelerated MUMmer4/`nucmer` with a zero-copy NumPy 15-mer MLST window locator, representative + exact-hash Stage-1/1.5, selective local-window Stage-2, and direct target execution, and wired `nucmer` into the clustered cgMLST engine (Stage-0 CDS exact hash + subset clustered reps).
- **chewBBACA policy & allele calling.** Fixed chewBBACA CDS-gate/size-check edge cases and inferred allele handling (improving concordance against chewBBACA while speeding up `chew100` runs by 11%–18%), wired `--minscore` end-to-end, and unified allele FASTA header parsing across modules.
- **Providers & tgMLST.** Hardened cgMLST.org `schema_id` handling, EnteroBase organism/SSRF guards, BIGSdb metadata classification, and tgMLST scheme anchors, thread budgeting, and hasher collision checks.
- **Visualization & frontend.** Hardened MST API error responses, packed MST/summary edge cases, Vue unmounted-SVG guards, cross-view stale-state resets, and PNG/storage/upload error handling.

### Security

- **Loopback `Host` allowlist for `gmlst visual web`.** When bound to
  `127.0.0.1`, `localhost`, or `::1`, the local web server enforces a loopback
  `Host` allowlist and returns a `403` JSON error for disallowed `Host`
  headers.
- **Authenticated downloads force `requests`.** Passing an explicit
  `--download-tool` with authentication headers now forces the Python
  `requests` backend, preventing credential leaks in process `argv` or
  silently dropped headers.

## [0.6.4] - 2026-12-06

### Changed

- **Repository layout moved to `src/gmlst/`.** Import paths and installed
  package metadata are unchanged; editable installs, wheels, sdists, CI,
  scripts and docs were updated. Tests now run against the installed
  package, which catches missing package data instead of silently using
  the working tree.

### Added

- Real-tool parity test for the gseek engine (`test/test_gseek_engine_parity.py`): a
  two-locus scheme with two alleles each is screened by every backend (blastn, minimap2,
  kma, nucmer) under `GMLST_ENGINE=legacy` and `GMLST_ENGINE=gseek`; the allele rows
  (identity, coverage, strand, depth) must agree and the designed alleles must come out
  as exact full-length matches. A backend skips when its binaries are missing. Verified
  against gseek 0.10.3 and 0.10.6.

### Fixed

- **Packed MST correctness.** Distance is `0.01 × loci` (not a full
  distance) when two profiles share no comparable locus, matching the
  string path. eBURST histograms now mirror the reference exactly below
  the 32-bin cap (distance `d` → bin `d+1`, truncation, diagonal
  excluded) and fold longer distances into the last bin instead of
  dropping them; this changes tie-breaking and topology for the better
  on cgMLST data. Above the locus-list cutoff the 20 longest edges keep
  their locus names so CLI summaries and Compare remain useful.
- **Fast parser parity.** Uses `csv.reader`, so quoted delimiters and
  embedded newlines work; blank lines no longer disable metadata
  auto-detection; a single free-text column is kept as a locus exactly
  like the string path; ragged rows are tolerated. `profile_scale`
  ignores blank lines and metadata columns, so guards no longer
  over-count. Non-classic methods reject oversized cell counts before
  parsing (edmonds 1M, v2 2M cells) and the pre-parse node guard respects
  `aggregate_profiles=True`.
- **Locus diff at large sizes.** `/api/locus-diff` and the CLI stream the
  table and keep only the two requested profiles, and accept the 50M-cell
  MST limit instead of the 2M payload limit.
- **Graph layout.** Leaf angles no longer map the last leaf onto the
  first; GrapeTree children fan relative to their parent (planar on the
  demo trees, 0 crossings); radial root edges use the child angle instead
  of `atan2(0,0)`; zero-weight chains and separate components get a
  radial floor/offset instead of collapsing onto the centre; the view is
  fitted after a rebuild/session restore rather than against the previous
  bounds.
- **Graph state.** A new dataset clears collapse/hide/custom colours/
  legend/search/selection state; Reset session clears tables and cached
  layouts; sessions keep the MST when the last view was matrix/heatmap,
  restore hidden nodes/custom colours and the new view scales, labels and
  branch-mode options; restoring a session applies its theme.
- **Graph UI details.** Search highlights the displayed label field (not
  just the sample ID); auto-hidden labels re-enable on smaller graphs and
  the edge-label toggle rebuilds labels; aggregate nodes keep their
  representative id and `cluster_id` (cluster filtering no longer blanks
  the graph) and null edges are filtered before cluster access; fit
  accounts for label width; legend hover uses the actual node classes;
  heatmap exports include all rows/loci rather than the display subset;
  pie filtering is O(V); edge-label collision detection is skipped above
  1500 nodes; node-size/drag redraws are coalesced; sortable headers are
  keyboard accessible.

## [0.6.3] - 2026-11-19

### Added

- **10,000-sample cgMLST runs.** Tables up to 50,000,000 cells
  (e.g. 10k samples × 3k loci) now build an MST in roughly 10–20
  seconds. Large inputs take a dedicated packed path: profiles are parsed
  straight into one-byte integer codes (no per-allele Python strings),
  pairwise distances run in a fused numba kernel over all cores, and
  Prim's algorithm builds the tree without materialising the 50M-edge
  list. On a 16-thread machine: 10k × 3k end to end in ~9 s (API) /
  ~12 s (browser, including upload and render), peak memory ~600 MB.
  This adds `numpy` and `numba` as runtime dependencies.

### Changed

- **Limits are now per view.** MST construction accepts up to 50M
  cells, while the distance-matrix and allele-heatmap payloads keep the
  2M-cell cap (their JSON and DOM grow with every cell). The rejection
  message now says which view is capped. The source-install upload cap
  is raised to 512 MiB, matching ~150 MB profile tables.

- **Large graphs stay responsive.** Above 1,500 nodes the workspace
  hides node/edge labels automatically (they are unreadable and
  expensive at that density; the toggles still work). The sample table
  renders the first 500 rows with a “Showing first 500 of N” banner
  (search/filter and export still cover the full table), and Newick
  export uses an iterative traversal so 10k-deep chains no longer
  overflow the call stack. Per-edge mismatch locus lists are omitted
  above 2,000 nodes; the tooltip shows the count and points to the
  Compare view.

- **Realistic cgMLST tables are no longer rejected.** The combined
  sample × locus cap moves from 250,000 to 2,000,000 cells: a
  605-sample × 1502-locus run (909k cells) now builds end to end in
  about 3 seconds instead of failing with “Combined scale too large”.
  The limit still guards against accidental genome-scale uploads; the
  sample cap rises to 20,000 (5,000 loci stay the per-table maximum).

- **Pairwise distances are computed with packed integers.** Profiles are
  encoded into big-integer lanes, so a pair's Hamming distance is a few
  bit operations instead of a per-locus Python loop (decorated and
  missing tokens behave exactly as before, verified against the old
  implementation). On the 605 × 1502 demo set: MST distance matrix
  10.3 s → 0.4 s, whole MST 11.2 s → 1.8 s, distance-matrix view
  71 s → 1.2 s.

- **Loading a multi-megabyte profile file no longer stalls the UI.** The
  full TSV used to be mirrored into the “paste profile text” textarea,
  which cost ~15 s of layout on first paint for a 4 MB file. Files are
  now kept in memory with a “Loaded from <file> — paste text here to
  replace it” placeholder; pasting still replaces the data as before.
  Restored sessions take the same path, and the graph view fit uses the
  drawn node bounds instead of `getBBox()` (another ~6 s saved on large
  trees).

- **Stroke width now encodes distance the intuitive way.** Near-distance
  links (0–1 alleles) are thin (1.2 px) and long inter-cluster jumps are
  slightly thicker (up to 2.2 px); previously the mapping was inverted,
  so identical-profile and 1-allele branches were the thickest strokes.

- **Radial branches encode length radially.** Radial edges were straight
  chords between ring positions, so a 1-allele branch and a 500-allele
  branch could look equally long (the chord is dominated by the
  tangential displacement). Edges are now polar elbows: the radial
  segment is the branch (7.4 vs 67.9 units for weight 1 vs ~580 in the
  demo tree) and the circular arc is thin, muted scaffolding.

- **Leaves spread over the full circle instead of stacking.** The
  GrapeTree layout used to inherit shrinking angular wedges, which packed
  siblings into narrow cones and piled nodes on top of each other. Edge
  directions now follow the tidy-tree leaf order (evenly spaced angles),
  and node radii shrink automatically above 400 nodes
  (`sqrt(400 / N)`, floor 0.55×) so dense graphs have more air; the node
  size slider still multiplies that factor. On the 605-sample demo this
  reduced overlapping node pairs by about 20% while keeping zero edge
  crossings.

- **View controls are grouped into an accordion.** The left rail's
  section 4 is now four collapsible panels — **Layout** (layout mode,
  cluster filter, fit/reset actions), **Node** (colour, shape, size,
  labels, search, collapse) and **Edge** (branch-length mode/scale,
  long branches, weight threshold, edge labels), plus **Display** — with
  a short open/close animation (disabled under reduced motion).

- **Branch lengths are locked to the allele distance.** The GrapeTree
  layout now places every child relative to its parent at
  `radius(parent) + radius(child) + gap(weight)`, so all edges of the
  same allele distance render at exactly the same visible length
  (verified to floating-point precision on the demo and the 605-sample
  set) and the drawn lengths are monotonic in the distance. Previously
  the global-polar layout produced chords whose length depended on the
  angle, so two 1-allele edges could look different. The old gamma
  compression is gone; lengths now follow the branch-length mode
  directly (`log` for cgMLST, `sqrt`, or `linear`), all sharing one
  global mapping and the “Branch length scale” slider. The layout stays
  crossing-free (0 crossings on the 403- and 603-node demo trees) and
  its hierarchy/walk are iterative, so 10k-deep chains do not overflow
  the stack.

- **Node size and branch length are user-scalable.** Section 4 has a
  “Node size scale” slider (0.5–2.0×); node radii and branch lengths are
  persisted in the URL (`node_scale`, `branch_scale`).

- **MST defaults to a GrapeTree-style layout.** The graph now opens in a
  new “GrapeTree layout”, modelled on GrapeTree’s own renderer
  (`d3_m_tree.js`): nodes are placed outward from their parent by
  *node radii + scaled allele distance*, so equal branches are equal
  gaps and near-identical profiles touch, while inter-cluster jumps stay
  long and readable. Distance → gap uses GrapeTree’s `max_link_scale`
  (500 units) with the chosen branch mode (log/sqrt/linear) and the
  branch-length slider, so a 2× slider gives 2× gaps. The planar
  “Radial layout” and the “Tree layout (cladogram)” remain selectable,
  and the MST backend is already GrapeTree-compatible
  (`grapetree_classic`: pairwise-delete Hamming distances + Kruskal;
  `grapetree_v2`: goeBURST v2 with harmonic/eBURST tie-breaking).

- **Web workspace: dark-theme graph canvas and independent view data.**
  The MST canvas, edges, labels, node halos and scale bar now use theme
  tokens (`--graph-*`) with a matching dark palette, and redraw when the
  theme changes (including OS `prefers-color-scheme` changes in auto
  mode). Building a distance matrix or allele heatmap no longer discards
  the MST result: Stats/Summary stay available and switching back to
  Graph re-renders from the retained payload, with matrix and heatmap
  data kept side by side. On phones (≤700px) the controls rail starts
  collapsed so the analysis canvas is visible immediately.

### Fixed

- **Node shapes stay attached to the tree.** Choosing “Shape nodes by”
  drew each symbol at the node's absolute layout coordinates inside a
  group that was already translated to that position, so shapes landed
  at twice the coordinates — a scaled copy of the node array detached
  from the unchanged MST. Shapes now use local coordinates, and the pure
  `nodeShapePath` helper is unit-tested to stay centred on the origin.

- **Switching layouts refits the view.** Each layout has its own coordinate
  space (ring radii, cladogram depth, GrapeTree gaps + node radii), so the
  zoom from the previous layout left the new drawing tiny or clipped. The
  layout selector now redraws and re-fits, and the chosen layout is
  persisted in the URL for every mode (previously “tree” was always
  dropped).

- **Zero-distance branches are drawn again.** Weight-0 edges (profiles
  that differ only at missing loci) had been filtered out during the
  crossing work, which left their “0” labels floating without a line. All
  edges are drawn again (tree layout only skips zero-length branches whose
  labels are skipped too).

- **Aggregation key normalizes missing tokens.** “-” and “LNF” (and the
  other missing markers) all mean absent, so profiles that differ only in
  the missing marker now merge under “Aggregate identical profiles”.
  Samples that differ in *which* loci are missing intentionally stay
  separate — missingness is information — and appear connected by a
  zero-distance branch.

- **Merged nodes are visibly larger.** Node radius scales with member
  count more strongly (7 + √count × 4.5, capped at 26 px) so aggregated
  groups are distinguishable at a glance; the label still carries
  “(+N)”.

- **Radial layout: crossing edges eliminated.** The hierarchy was built
  by comparing accumulated depths, so zero-weight edges (identical
  profiles) dropped whole subtrees into separate angular sectors; a
  force-based “overlap relief” pass then moved nodes off their rings
  (436 crossing pairs on a 403-node MST). The hierarchy now comes from a
  BFS spanning tree, angles follow the same tidy-tree ordering as the
  crossing-free tree view, force nudging is opt-in, and zero-weight edges
  are drawn as zero-length links. Geometric checks report no crossings
  above the sub-node-size scale.

- **Tree layout (cladogram): crossing-free, honest branch lengths.**
  Edges are oriented strictly parent→child (MST edges arrive in arbitrary
  order), the horizontal segment is the branch (every weight-1 edge
  measures identically) and the vertical connector is thin, muted
  scaffolding. Non-tree edges (grapetree shortcut chords) are omitted in
  tree mode with a notice — they cannot be drawn in a tree layout without
  crossing; the radial layout still shows them. A geometric check over
  all rendered edges reports 0 crossings.

- **Clicking a node no longer re-roots the tree.** A single click used to
  call `setManualRoot`, re-running the layout and visibly restructuring
  the graph under the cursor. Click now selects/inspects (highlight +
  table sync); re-rooting is explicit via “Set as tree root” in the
  Inspection details panel (the existing “Reset root” clears it).

- **Node labels: toggle and field selection.** The graph always rendered
  a label per node with no way to hide it. Section 4 now has
  “Show node labels” (off hides them entirely) and “Label nodes by”
  (Sample ID, Cluster ID, or any metadata field, e.g. country/ST;
  aggregated values use the first member). Search matches the displayed
  label as well as the sample ID.

- **MST rendering of large cgMLST tables.** Three issues made a 400-sample
  cgMLST tree look like a hairball:
  - Pairwise distance computation normalized every call token for every
    sample pair (~10^8 string operations; a 405 × 600 table took ~73 s).
    Profiles are now normalized/masked once per node — same distances,
    ~4 s per build (17× faster).
  - The default linear branch-length mode turned 500-allele inter-cluster
    edges into 25,000-unit branches, squashing clusters into a few pixels.
    Branch-length mode is now chosen automatically (`log` when the widest
    edge is ≥ 20 alleles, `linear` otherwise) and can still be overridden;
    the control shows "(auto)" while automatic.
  - Default coloring no longer picks high-cardinality fields (e.g. one ST
    per sample): fields with more than 30 distinct values are excluded
    from suggestions/defaults (still selectable manually), and the legend
    caps at 24 chips with a "+N more" indicator plus a scrollable max
    height, so it can no longer push the graph out of the viewport.
  - The scale bar is clamped to the observed edge-weight range (it could
    label a zoomed-out ruler "1000000 alleles" on a tree whose longest
    edge is ~600) and is hidden when it would be unreadably short.

### Security

- **Reject control characters in download URLs and file names.** A malicious
  BIGSdb server could embed newlines in `loci` URLs to inject `dir=`/`out=`
  option lines into the aria2c batch input file and write files outside the
  cache. `assert_public_url` now rejects whitespace and control characters
  (even with `GMLST_ALLOW_PRIVATE_URLS`), batch downloads validate
  destination file names, and BIGSdb locus names must pass the scheme
  identifier whitelist.

## [0.6.2] - 2026-11-15

### Changed

- **Download rate-limit protection for providers.** Sustained request bursts
  during `scheme download`/`scheme update` could get client IPs rate-limited
  or temporarily banned by PubMLST/Pasteur. Downloads are now polite by
  default: large batches (>500 files) pause 20 s between chunks
  (`GMLST_DOWNLOAD_CHUNK_PAUSE`, default 20), aria2c uses one connection per
  server instead of two (`--max-connection-per-server=1 --split=1`), retry
  waits grow exponentially (5 → 10 → 20 s) and honor server `Retry-After`
  headers, and a per-request throttle is available via
  `GMLST_DOWNLOAD_DELAY` (default 0 = off) for sequential walks such as
  `scheme update` locus checks.

- **Cache root now defaults to the shared XDG data directory.** Schemes
  download to `~/.local/share/gmlst` (or `$XDG_DATA_HOME/gmlst` when set)
  instead of following `CONDA_PREFIX`/`VIRTUAL_ENV` into each environment.
  pixi and conda projects previously cached data inside `.pixi/envs/*/share/gmlst`,
  which was silently wiped whenever the environment was rebuilt. The shared
  root is reused by every environment (consistent with bacmap and similar
  tools); legacy caches (`$CONDA_PREFIX/share/gmlst`, `$VIRTUAL_ENV/.cache/gmlst`,
  `~/.cache/gmlst`) are migrated automatically on first run — directories
  owned by other users are left untouched, and file conflicts keep the
  destination copy. `GMLST_CACHE_DIR` and `--cache-dir` overrides are
  unchanged.

- **Scheme type vs typing engine.** `scheme_type` is now the search/display
  category, and a new `compute_type` records the typing engine. Standard
  species-wide MLST stays `scheme_type: mlst`; lineage/genotype-scoped
  MLST-like schemes (e.g. Blastocystis ST3/ST4, *V. cholerae* O1/O139) are
  `scheme_type: other` with `compute_type: mlst`, so `scheme list -t mlst`
  shows only standard MLST while `gmlst typing mlst -s <scheme>` still works.
  Non-typing panels (virulence, resistance, serogroup PCR, etc.) are
  `scheme_type: other` with no compute type. Pasteur panels previously
  mislabelled as MLST are corrected. Cached catalogs are reclassified on
  load, so existing installs see the fix without a full catalog refresh.

### Fixed

- **The gseek engine now honors `-t/--threads`.** gmlst never forwarded
  the thread count to `gseek.align()`, whose default is 1, so the default
  gseek engine silently ran minimap2 single-cored while the legacy engine
  used all requested threads — `typing cgmlst -t 16` on a 3002-locus
  scheme took ~3m48s under gseek vs ~1m20s under legacy with otherwise
  99.93% identical calls (2/3002 ambiguous loci differ). Threads are now
  threaded through all four gseek backends (minimap2, blastn, nucmer,
  kma).

- **Large cgMLST schemes no longer fall back to a full-database scan per
  sample.** `GMLST_CGMLST_PREFILTER_MAX_LOCI` (default 3000) silently
  disabled the prefilter for schemes with more loci — e.g. Enterobase
  `senterica_2` (3002 loci, 13.9 GB merged alleles) typed one assembly in
  ~24 minutes. The cap only bounds the k-mer prefilter (which loads every
  allele); the minimap2 representative prefilter keeps one sequence per
  locus and is now exempt, cutting that run to ~4 minutes. Additionally,
  explicitly set `GMLST_CGMLST_MINIMAP2_HASH_PREFILTER` /
  `GMLST_CGMLST_EXACT_HASH_PREFILTER` values now override the
  `--cgmlst-mode` preset (previously the preset could not be turned off),
  so `GMLST_CGMLST_EXACT_HASH_PREFILTER=0` skips loading and hashing the
  full allele database entirely via the representatives-only path.
  Typing results are unchanged (verified identical on the 24-minute and
  fast runs).

- **Enterobase ST profiles conversion now streams instead of loading the
  whole archive into RAM.** cgMLST `profiles.list.gz` archives reach
  ~1.5 GB compressed (~14 GB raw, ~750k rows); the previous
  whole-file decompress + split briefly held several copies in memory
  (40+ GB peak on a 62 GB machine, at risk of OOM on smaller hosts).
  Conversion now reads the archive line by line into an atomic
  ``.tmp`` output with flat memory use, and a failed conversion keeps
  the downloaded ``.gz`` so retries resume instead of re-downloading.

- **Enterobase scheme downloads resume instead of re-downloading, and no
  longer stall after the download finishes.**
  `gmlst scheme download -s senterica_2` (and other Enterobase schemes)
  listed every locus's `.fasta.gz` on every run. Because the `.gz` is
  deleted after extraction to `.tfa`, any failure after partial
  decompression — e.g. one flaky request in the per-locus header walk —
  caused every extracted locus to be re-downloaded on each retry. Loci
  with an existing `.tfa` are now skipped. What looked like "slow
  decompression" after a finished download was actually one sequential
  HTTP HEAD per locus (3000+ network round trips for a cgMLST scheme);
  the initial download no longer probes per-locus fingerprints at all —
  the first `scheme update` records them in one parallel pass while
  trusting valid local files, halving the request count for a fresh
  download. Extraction itself is now parallel, HEAD probes honor
  `GMLST_DOWNLOAD_DELAY`, and re-downloaded loci correctly replace their
  previous `.tfa`.

- **Local/custom schemes are now resolvable by `typing` commands.**
  `DatabaseCache.detect_provider` never checked the `local` provider, so
  schemes created with `gmlst scheme create` could not be loaded by
  `gmlst typing mlst/cgmlst -s custom_N` without a provider flag. The
  provider scan now includes `local` after the registered providers, and
  `scheme show`/`scheme update` resolve local schemes too (include_local).

### Added

- **Custom-scheme provenance rule (AGENTS.md).** Local schemes must carry
  citation, source software/version, accessions, build date and license in
  `.meta.json`, plus the author-objection contact clause when redistribution
  rights are unclear.

## [0.6.1] - 2026-10-27

### Fixed

- MST Web: restored the documented 64 MiB client limit, aligned the Flask
  upload cap, fixed Newick forest termination and hidden-node export,
  restored single-node Stats/Summary, and made Session JSON round-trip
  color scheme/theme/table/timeline state.
- cgMLST chew classification: added PLOT5/minus-strand/LOTSC/ASM/ALM boundary
  coverage and cached allele length/hash/sequence metadata by file state.
- MST/Matrix API: added method-specific MST node limits and a 1000-node
  distance-matrix/heatmap cap.

### Changed

- Frontend tests now run every `*.test.js` suite instead of only
  `visualSelection.test.js`.

## [0.6.0] - 2026-10-26

### Added

- **Optional gseek engine for all four backends.** `GMLST_ENGINE=legacy|gseek|shadow`
  routes `blastn`, `kma`, `minimap2`, and `nucmer` through gseek; legacy stays
  the default and shadow compares calls and returns legacy. On 100
  *V. parahaemolyticus* genomes the batch TSV output is byte-identical for all
  four backends and the biological JSON fields (ST, allele calls, identity,
  coverage) are identical; aggregate batch wall time is ~5% slower.
- gseek dependency is now **>=0.10.2**.

### Fixed

- gseek BLASTN now receives `sseq`, so `--novel-allele` produces the same
  `{locus}_novel.fasta` content as legacy.
- minimap2 `fast`/`ultrafast` speed profiles are forwarded to gseek.
- KMA `mem_mode` is accepted by the gseek index path; FASTQ `-mem_mode` works
  with a fresh index.

## [0.5.5] - 2026-10-12

### Fixed
- `typing mlst --max-depth` was silently ignored: the option was accepted
  but never forwarded to the typing run, so FASTQ subsampling always used
  the default 100x. The value now reaches the engine (regression-locked
  by a CLI plumbing test).

### Changed
- Code quality pass: removed dead parameters
  (`render_scheme_show_table`'s `locus_stats`, `_suggestions`' `nodes`),
  renamed unused tuple-unpacks to underscore names, and annotated the
  scheme-free hash strategy registry as `ClassVar`.

## [0.5.4] - 2026-09-30

Retag of [0.5.3] for Zenodo metadata integration; the tag points at the same
commit and contains no additional changes.

## [0.5.3] - 2026-09-30

### Added
- `CITATION.cff` and `.zenodo.json` for GitHub-Zenodo release integration.
- CI coverage measurement with an 80% floor.

### Changed
- Internal restructuring, no CLI behavior changes:
  - `typing.py` split — `tgmlst` and `--guess` runners moved into their own
    modules (`typing_schemefree.py`, `typing_guess_run.py`), shared run
    helpers extracted; `TypingOptions` added for settings shared across
    `--guess` scheme routes.
  - `scheme.py` split — `update` and `update-fingerprints` moved into their
    own modules (`scheme_update.py`, `scheme_fingerprints.py`).
  - `visual`: `/api` routes moved into a Blueprint, hooks moved to module
    level.
- Documentation updated for the new command and visual module layout.

## [0.5.2] - 2026-09-27

### Added
- `scheme update-fingerprints --missing-only` sketches only organisms absent
  from the current database (local, else bundled) and merges them in,
  keeping existing entries — no full rebuild or overwrite prompt needed
  when catalogs gain species. Merging refuses payloads sketched with
  different k-mer parameters.

### Changed
- pyright runs in CI on `gmlst/` (0 errors); `pixi run typecheck` no longer
  ignores failures.
- `config get` masks credential-bearing values (API keys, tokens) by default;
  `--reveal` opts into plaintext as an explicit, auditable choice, and the
  JSON payload carries `is_masked` alongside `value`. `config set` no longer
  echoes secret values in its confirmation output, and omitting VALUE
  prompts with hidden input (plus confirmation for secrets) so credentials
  never appear in shell history or terminal transcripts. Together these
  keep secrets out of logs when driving gmlst from scripts or AI agents.

### Fixed
- Scheme short names are now stable across catalog refreshes. Names were
  re-derived from upstream listing order on every save, so an upstream
  insertion, removal or blocklisted entry shifted later names (e.g. every
  pubmlst name after a filtered `salmonella_1`) and a name could silently
  point at a different scheme's cached data. Catalogs now persist a
  `name_history` (upstream identity -> name: BIGSdb scheme URL, Enterobase
  directory, or type + display name): known schemes keep their names, only
  new schemes are numbered, retired names are never reused, and
  cross-provider renames stick. Existing catalogs seed the history from
  their current names on first save, so upgrading renames nothing.
- env.sh values for variables read at import time were ignored even after
  the startup fallback landed: provider base URLs
  (`GMLST_PUBMLST_BASE_URL`, `GMLST_PASTEUR_BASE_URL`,
  `GMLST_PRIVATE_BIGSDB_*`), `GMLST_MINIMAP2_FASTA_PRESET` and
  `GMLST_ALLOW_PRIVATE_URLS` were evaluated before env.sh was applied. The
  console script now goes through a stdlib-only entry
  (`gmlst._entry:main`) that applies env.sh before loading the CLI;
  `python -m gmlst` uses the same path.
- Config registry now matches what the code reads: registered
  `GMLST_MINIMAP2_FASTA_PRESET` and `GMLST_CGMLST_CANDIDATE_MAX_ALLELES`
  (previously invisible to `config show/set` and not applied from env.sh),
  removed the never-read `GMLST_MINIMAP2_KMER_ENGINE` (and its docs), and a
  test keeps registry and code in sync.
- `gmlst config set` wrote env.sh but nothing read it back unless the current
  shell had sourced the file: `config show`/`get` displayed empty values (and
  the `file` provenance in `config get --format json` could never appear),
  while authenticated PubMLST/Pasteur downloads silently ran without the
  configured API keys. The CLI now applies env.sh values into the
  environment at startup for keys not already set — explicit environment
  variables keep winning, and `X-API-Key` headers pick up file-configured
  credentials in unsourced shells.
- FASTQ depth subsampling returned paths into a temporary directory that was
  deleted before the typing run read them — deep Illumina runs (estimated
  depth above `--max-depth`, default 100x) failed with file-not-found.
  Subsampled files now live for the whole process (cleaned up at exit).
- Plasmid MLST schemes (`pmlst_1`..`pmlst_5`) were undownloadable: the
  scheme base "pmlst" is not a substring of any PubMLST database name.
  A seqdef alias resolves them to `pubmlst_plasmid_seqdef` — the audit
  across all 295 PubMLST/Pasteur catalog schemes now resolves 100%.

## [0.5.1] - 2026-09-25

### Added
- All 54 multi-candidate (organism, type) groups now carry curated scheme
  preferences. Highlights from the display-name review: A. baumannii MLST
  prefers the Pasteur scheme over Oxford; Bacillus cereus cgMLST picks the
  B. cereus scheme (the previous natural-order default resolved to the
  B. anthracis scheme); cgMLST v2 variants, pubmlst mirrors, and
  species-specific schemes are preferred over genus-wide ones.

### Changed
- Fingerprint database grows to 145 organisms (+7: Brachyspira spp.,
  B. cepacia complex, Ca. Liberibacter solanacearum, Cutibacterium acnes,
  Gallibacterium anatis, Glaesserella parasuis, Helicobacter pylori).
  Plasmid MLST is deliberately excluded: plasmid k-mers are shared across
  species and its fingerprint would create false species hits.

### Fixed
- PubMLST seqdef resolution for species grouped under shared REST orgs: a
  pinned database-alias table resolves bcepacia / cacnes / cliberibacter /
  ganatis / gparasuis / hpylori to their true databases regardless of the
  org's arbitrary database list order (cutibacterium lists cavidum before
  pacnes). This also unblocks plain `scheme download` for those schemes.
- Docker release builds retry pip against the PyPI index propagation lag
  and strip the leading ``v`` from release tag names.

## [0.5.0] - 2026-09-25

### Added
- `--guess/-g` on `typing mlst` / `typing cgmlst`: unattended mixed-species
  typing. Every assembly is detected against the fingerprint database, one
  scheme is chosen per organism (curated preference order, then a lone cached
  candidate, then natural order), missing schemes download automatically, and
  the run never prompts. TSV output carries one section per scheme; JSON is a
  single envelope. Samples that cannot be resolved (unidentified species, no
  scheme of the requested type, FASTQ input, failed download) are skipped
  with per-sample reasons; the exit code is 1 only when nothing typed.
- Bare auto-detection now auto-selects the lone cached candidate after a
  unique species detection instead of re-prompting for every genome of the
  same species; interactive candidate lists mark cached schemes.
- Bundled `scheme_preferences.json`: curated scheme order per
  (organism, type) with organism aliases. E. coli MLST ships curated
  (Achtman 7-gene via pubmlst first, the enterobase mirror as fallback,
  Pasteur 8-locus last) and unifies the three historical E. coli organism
  keys. Fingerprint building and `--guess` both consume it.

### Changed
- Fingerprint building merges alias groups (one E. coli entry instead of
  three near-duplicates that deadlocked detection in ambiguity) and prefers
  classic (≥6-locus) MLST sources over the 2-5 locus partial schemes the
  rebuilt Pasteur catalog types as `mlst`. The bundled database was rebuilt
  from the canonical catalogs (140 organisms; the dead `escherichia_20`
  source reference is gone).
- `-s` provider resolution is mode-aware: `typing cgmlst -s <name>` resolves
  to the cgMLST-typed catalog entry when a differently-typed same-name
  scheme exists or is downloaded (the abaumannii_1 case).
- Detection-quality gate remains the existing margin rule; calibration on
  real collections showed absolute scores are species-dependent
  (B. pertussis ≈0.99 vs V. cholerae ≈0.06-0.38 for correct matches), so no
  additional absolute-score threshold was added.

## [0.4.0] - 2026-09-24

### Added
- Pipeline integration docs and examples: Docker usage (persistent scheme
  cache, batch parallelism), a minimal Nextflow process, and a Snakemake
  rule set under `examples/pipelines/`; see the new
  `docs/en/pipelines.md` / `docs/zh/pipelines.md`.
- ONT (nanopore) guidance in the backend docs, based on measured validation
  against matched hybrid assemblies: classic 7-gene MLST calls 5-6/7 loci
  exactly from Q20+ reads, single-locus flips are methylation-motif basecall
  errors, KMA `-bcNano` was evaluated and changed nothing on Q20+ pairs
  (so it is not enabled), and assembly-first typing is recommended for
  definitive ST calls.

### Fixed
- Docker image: alignment backends were missing from the runtime `PATH`
  (`blastn`, `minimap2`, `nucmer`, `kma` not found by gmlst inside the
  published image); `/opt/conda/bin` is now on `PATH`, `kmc` is included,
  the `GMLST_VERSION` build argument is actually honored (it was silently
  ignored), and the build smoke-tests `gmlst`, `blastn`, `minimap2`, and
  `kma` before pushing. Verified end-to-end: typing inside the container
  matches host output.

## [0.3.5] - 2026-09-24

### Added
- Per-sample quality scoring for `typing mlst` / `typing cgmlst`: every JSON
  result now carries `score` (0-100, mean of per-locus scores — exact calls
  are 100, novel/partial calls scale with the caller's existing confidence,
  missing and conflicting multi-copy loci are 0) and `status` (PERFECT /
  NOVEL / MIXED / MISSING / BAD / NONE, tseemann/mlst-style semantics).
- `--minscore <float>`: drop samples below a quality threshold from TSV and
  JSON output alike (default 0 keeps everything; scores are additive fields,
  the JSON envelope stays `gmlst-typing-v1`).

## [0.3.4] - 2026-09-24

### Added
- GenBank/EMBL flat-file input for all typing commands (`typing mlst`,
  `typing cgmlst`, `typing tgmlst`) and the `utils extract` TSV fallback:
  `.gbk`, `.gb`, `.gbff`, and `.embl` files (optionally gzipped) are converted
  to FASTA automatically in a temporary directory. Pure-Python parser, no new
  dependencies; validated allele-identical against equivalent FASTA input on
  real genomes.

### Fixed
- `open_text` (the shared text I/O helper) raised `AttributeError` when called
  with a `str` path instead of `pathlib.Path`; it now accepts both.

## [0.3.3] - 2026-09-23

### Changed
- Species fingerprints now use MLST schemes exclusively (7 housekeeping genes
  per species). cgMLST sources are excluded: they take minutes to download vs
  seconds for MLST and offer no better species-level discrimination. Build
  time drops from 30+ minutes to ~2 minutes.
- Fingerprint database stored as zlib-compressed JSON (~415 KB for 144
  species vs 80 MB uncompressed). A pre-built copy ships with the package
  at  with fallback lookup:
  user-built cache, then bundled copy, then interactive build prompt.
- Per-species fingerprint hash cap of 5,000 for uniform database size.

### Added
- : design rationale, coverage list,
  technical parameters, and regeneration instructions.

## [0.3.2] - 2026-09-22

### Added
- Species auto-detection for `typing mlst` / `typing cgmlst`: omit `-s` and
  gmlst identifies the organism from the genome via a local k-mer fingerprint
  database, resolves the matching scheme for the command's scheme type,
  downloads it, and types — with the selection and confidence reported on
  stderr. Ambiguous detections or multiple candidate schemes fall back to an
  interactive numbered selection (non-interactive: candidate list + exit 2).
- `-n/--organism` on `typing mlst` / `typing cgmlst`: resolve the scheme by
  organism or scheme-name substring; a unique match auto-selects, multiple
  matches print the candidate table and exit 2. Mutually exclusive with `-s`.
- `gmlst scheme update-fingerprints`: builds the species fingerprint database
  (one small MLST scheme per unique catalog organism, sketched; per-organism
  `--organisms` filter for partial builds). `typing` offers to build it
  interactively when missing.

### Changed
- `-s/--scheme` on `typing mlst` / `typing cgmlst` is now optional (omission
  triggers species auto-detection; FASTQ-only input instead asks for `-s` or
  `-n`).

## [0.3.1] - 2026-09-17

### Fixed
- Loci split across more than two contigs no longer fall back to "missing":
  joint fragment evidence now supports the partial call even when every
  single fragment is below the single-match rescue gate.
- A fully contained middle fragment no longer breaks three-fragment chain
  reconstruction; chaining now tests overlap against the running union.
- Novel-ST collection guards are now identical across all four collection
  paths (live typing, JSON extraction, TSV re-typing, plain TSV): profiles
  with a resolved ST, incomplete profiles, or conflicting multicopy loci
  are skipped everywhere. JSON extraction previously only checked the ST.
- Plain-TSV novel extraction now normalizes rendered allele values
  (`23*` multicopy marker, `--detail` position suffixes) instead of
  writing them into profiles_novel.txt.
- `scheme search` accepts `-p local` and the full scheme-type list
  (`rmlst`, `other`), matching `scheme list`.
- `--min-join-overlap` is honored in refinement re-call paths instead of
  silently reverting to the default.
- Fragment evidence is preserved when merging exact-hash matches into the
  alignment result, and through refinement recompute paths.
- blastn fragment allele coordinates are defensively normalized.

### Performance
- Scheme loading is memoized per process (allele sequences, exact-hash
  index, profile tables): worker-mode batch typing no longer re-parses the
  profile TSV and allele FASTAs for every sample (measured: profile reload
  1.14 s -> 0.018 s; ~1.5 s redundant work per sample removed).
- `load_scheme` uses set membership for loci discovery instead of an
  O(n^2) list scan; alignment parsers drop dead allocations and defer
  minimap2 fragment sequence slicing to post-cap.
- tgmlst JSON output no longer round-trips through a serialize-parse
  cycle.

### Changed
- Shared aligner helpers (fragment capping, best-hit selection, result
  assembly) live in `gmlst/aligners/base.py`; typing CLI option groups are
  built from shared factories, removing ~90 lines of duplicated option
  declarations. Behavior is locked by golden parser fixtures and CLI help
  snapshots.

### Removed
- Dead code found by a project-wide scan: the unused
  `gmlst/calling/confidence.py` module, the unused `exit_with_error`
  helper, and the write-only legacy `dna_hash_index.pkl` double-write.

## [0.3.0] - 2026-09-17

### Added
- Split-gene fragment joining for `typing mlst`/`cgmlst` with the `blastn` and
  `minimap2` backends: when a locus has no single valid call because the gene
  is broken across assembly contigs, per-contig fragment alignments are joined.
  Contigs overlapping inside the gene with agreeing sequence are tiled into one
  reconstructed alignment that can be called exactly; disjoint contigs never
  yield an exact call (a junction indel is invisible) but the partial call
  reports the combined coverage of all fragments.
- `--min-join-overlap INTEGER` on `typing mlst`/`cgmlst`: minimum
  allele-coordinate overlap (bp) required to join fragments (default 10,
  `0` = most permissive; overlap sequence must still agree exactly).
- Typing JSON now lists per-fragment evidence (`contig`, `allele_start`,
  `allele_end`) and the combined coverage for loci informed by joint evidence.

### Fixed
- `--novel-profile` no longer records profiles that the scheme already knows:
  collection now skips samples whose ST resolved (and incomplete or conflicting
  profiles), so `profiles_novel.txt` only contains genuine novel ST candidates.

### Changed
- Documentation: batch-typing performance guidance now recommends
  `--max-workers` (measured on 639 assemblies: minimap2 55 s → 9 s, blastn
  97 s → 31 s, nucmer 270 s → 76 s, kma 330 s → 48 s with 16 workers) and
  corrects the earlier claim that KMA benefits from `-t` on assemblies.

## [0.2.1] - 2026-09-17

### Fixed
- `typing tgmlst` de novo locus numbering is now deterministic: two runs on
  identical input produce byte-identical profiles. Parallel sample processing
  no longer orders genes by completion time, and locus IDs are assigned by a
  canonical cluster key instead of the order mmseqs emits cluster lines.
- `typing tgmlst --load-scheme` was a no-op for typing results (scheme data was
  never consulted); saved schemes now store per-allele sequence hashes plus one
  representative sequence per locus, and load-mode anchors genes to scheme loci
  with allele-ID reuse for byte-identical alleles and continued numbering for
  novel alleles/loci. Legacy scheme files still load, with a warning that
  locus anchoring is disabled until re-export.
- Load-mode typing pins a gene to its scheme locus directly when its sequence
  hash matches a scheme allele exactly, so borderline cluster assignments
  between paralogous loci cannot displace byte-identical matches. Verified on
  real genomes: re-typing a scheme-building sample reproduces its de novo
  profile at 99.98% (5010/5011 loci; the single residual is a shadowed
  paralog whose sequence is not part of the scheme).

### Added
- `typing tgmlst --stats` now reports `scheme_loci_anchored` and `novel_loci`
  when typing against a loaded scheme.

## [0.2.0] - 2026-09-16

The AI-agent friendliness release. JSON output is versioned, stdout carries
data only, and exit codes are stable and machine-checkable, so scripts and
AI agents can drive the CLI programmatically without parsing human-oriented
chatter.

### Added

#### `scheme remove`
- New command: `gmlst scheme remove <SCHEME>` deletes a downloaded scheme from
  the local cache
- Confirmation prompt before deletion; `--yes` (`-y`) skips it
  (same flag as `scheme update -a`)
- `-p/--provider` override (auto-detected from the cache by default)
- `--format text|json` completion summary; the JSON form reports
  `{"scheme", "provider", "path", "removed": true}` in a `gmlst-scheme-op-v1`
  envelope
- For `custom_N` schemes the local-catalog entry is removed as well

#### JSON summaries for scheme write operations
- `scheme download`, `scheme update`, `scheme create`, and
  `scheme update-custom` accept `--format json` completion summaries
  (envelope `gmlst-scheme-op-v1`):
  - download: `{scheme, provider, scheme_type, path, n_loci}`
  - update single scheme: `{scheme, provider, changed}`
  - `update -a`: `{total, updated, unchanged, failed, results: [{scheme,
    provider, status, error}]}`
  - create: includes the generated `custom_N` scheme name
  - update-custom: `{scheme, new_alleles_added}`

#### `scheme update -a` confirmation
- Updating all cached schemes now shows an interactive Y/N confirmation that
  lists the cached schemes first
- `--yes` (`-y`) skips the prompt for non-interactive use

#### `scheme search --format`
- `scheme search` now supports `text|table|csv|tsv|json` (previously table-only),
  matching `scheme list`

#### Result truncation control
- `scheme list` and `scheme search` accept `--limit N` to cap the number of
  schemes shown; a truncation note is printed on stderr
- `scheme list --pager` is documented as interactive-only (requires a terminal)

#### `config get --format json`
- Emits an enveloped snapshot (`gmlst-config-get-v1`) with `{name, value,
  source, is_default}`
- `source` reports provenance: `file` when the value matches an export in the
  `env.sh` config file, `env` when set any other way, `default` when unset

#### Visual commands accept stdin
- `visual mst`, `matrix`, `heatmap`, and `locus-diff` read profiles from stdin
  with `--input -`
- `visual compare` reads either side from stdin with `--left -` / `--right -`
- Enables piping, for example:
  `gmlst typing cgmlst -s vparahaemolyticus_3 *.fna --format tsv | gmlst visual mst --input - --format summary`

#### MST summary provenance
- `visual mst --format summary` now includes a provenance block: `method`,
  `include_missing`, `aggregate_profiles`, `cluster_edge_threshold` (15),
  `outlier_weight` (50), `cluster_count`, `unclustered_samples`, `truncated`

### Changed

#### JSON output envelopes (BREAKING)
- Every JSON document written to stdout or an output file is now wrapped as
  `{"schema_version": "<constant>", "data": <payload>}` so programs can
  version-check a payload before parsing it
- Constants live in `gmlst/schema_versions.py`: `gmlst-typing-v1`,
  `gmlst-tgmlst-profiles-v1`, `gmlst-tgmlst-stats-v1`, `gmlst-scheme-list-v1`,
  `gmlst-scheme-show-v1`, `gmlst-scheme-op-v1`, `gmlst-benchmark-v1`,
  `gmlst-visual-mst-v1`, `gmlst-visual-mst-summary-v1`, `gmlst-visual-matrix-v1`,
  `gmlst-visual-heatmap-v1`, `gmlst-visual-compare-v1`,
  `gmlst-visual-locus-diff-v1`, `gmlst-config-get-v1`
- TSV/CSV/text output is unchanged and not enveloped
- `utils extract -i <typing json>` still accepts the legacy bare list emitted
  by older gmlst versions

#### Stream discipline (BREAKING for parsers)
- stdout now carries data only
- Warnings, progress bars, spinners, and "Results written to" notices moved to
  stderr
- `typing tgmlst --stats` prints its stats JSON document to stderr
  (`gmlst-tgmlst-stats-v1`), keeping stdout data-only

#### Exit codes (BREAKING)
- 0: success, including partial tgmlst failures without `--fail-on-error`
- 1: runtime failure
- 2: usage error, including an invalid regex in `scheme list --name`
- 3/4/5/6: tgmlst stage failure for input/assembly/prediction/unknown
  (shifted from the previous 2-5 range to avoid colliding with click's
  usage-error exit 2)
- `scheme update` now exits 1 when any provider or scheme update fails
  (previously exited 0)

#### Deterministic `scheme show --format json`
- Volatile fields (`scheme_dir`, `downloaded_at`, `updated_at`) are stripped
  from the JSON payload so repeated runs produce identical output; other
  formats are unchanged

#### Secret masking in `config show`
- Values of secret-looking variables (`*_API_KEY`, tokens, secrets, passwords)
  are masked as `first4****last4` (fully masked when short); unset secrets are
  not masked

#### Network error reporting
- Downloads emit concise retry lines on stderr, for example
  `retry 1/3 [connection timeout] bigsdb.pasteur.fr — adk`
- Final failures are prefixed with `[network:<reason>]` for reliable grepping

#### MST default method
- Default MST method is now `grapetree_classic` (previously `grapetree_v2`)

#### Web UI redesign
- Refreshed visual web app built on design tokens with dark mode support
- Added PNG export, multi-select sample compare, run statistics view, and a
  timeline view

### Fixed

- **MST correctness**: `grapetree_v2` no longer produces an incorrect
  super-root in tree construction
- **Flask visual API**: HTTP-level 404/405/413 errors now return JSON bodies
  instead of HTML error pages; export schema version string unified to
  `gmlst-visual-export-v1`
- **`-v/--verbose` help text**: now correctly states it enables INFO-level
  logging
- **WCAG contrast**: fixed contrast ratios in the web UI to meet accessibility
  guidelines

### Performance

- **cgMLST overhaul**: default `typing cgmlst` runs about 5x faster
- **`scheme update`**: fail-fast error handling and parallel locus counting
- **`grapetree_v2` backend**: about 44% faster MST computation

### Security

- Additional SSRF and path-traversal defenses beyond the 0.1.1 hardening
- Visual web app validates the HTTP `Host` header against a local allowlist
  (`127.0.0.1`, `localhost`, `[::1]`) to defend against DNS rebinding

### Removed

- Dead legacy CLI code paths

## [0.1.5] - 2026-07-22

### Changed

#### cgMLST: Mode rename and simplification
- Removed `standard` mode (baseline without hash acceleration)
- Renamed modes for clarity:
  - `chew-fast` → `fast` (new default)
  - `chew-ultrafast` → `ultrafast`
  - `chew-balanced` → `balanced`
- 3 cgMLST modes remain: `fast`, `ultrafast`, `balanced`
- All documentation, examples, and tests updated to use new names

## [0.1.4] - 2026-07-21

### Added

#### cgMLST: `--call-policy chew-exact`
- New call policy that forces Prodigal single mode + CDS gate + chewBBACA-style classification
- Produces all chewBBACA-compatible labels: EXC, INF-N, LNF, NIPH, NIPHEM, LOTSC, PLOT3, PLOT5, ASM, ALM
- Designed for maximum compatibility with chewBBACA databases

#### Benchmark script (`scripts/cgmlst_benchmark.py`)
- Automated gmlst vs chewBBACA comparison with BLAST verification
- Verdict system: gmlst_correct, chew_correct, cds_boundary_diff, NIPH verified/unverified
- Length-based allele evaluation (which allele is longer / substring relationship)
- Multi-copy (NIPH) BLAST verification
- Runtime comparison with speedup calculation

### Changed

#### cgMLST: Removed protein hash pre-resolution
- `chew-bsr` cgMLST mode removed (was the only consumer of protein hash)
- Protein hash index, translation, and CODON_TABLE code removed from `exact_hash.py`
- DNA hash matching retained as the sole pre-resolution mechanism
- 4 cgMLST modes remain: standard, chew-fast, chew-ultrafast, chew-balanced

#### cgMLST: Call policy is now orthogonal to mode
- `--cgmlst-mode` (speed/alignment strategy) and `--call-policy` (output format/classification) can be combined freely
- `--call-policy chewbbaca --no-chew-cds-gate` for format conversion without CDS gate
- `--call-policy chew-exact` for full chewBBACA-compatible behavior

### Documentation
- `dev/cgmlst_modes.md` updated with call policy section, classification type table, benchmark usage
- `dev/cgmlst_diff_analysis.md` created with gmlst vs chewBBACA difference analysis report
- `docs/en/cgmlst_guide.md` and `docs/zh/cgmlst_guide.md` updated with chew-exact policy section

## [0.1.3] - 2026-07-16

### Fixed

- **Dead code removed**: nucmer.py unreachable code after `return`, blastn.py wasted binary
  write overwritten by text write, `count_sequences` dead function
- **Provider silent exceptions**: 4 provider/cache sites escalated from `logger.debug` to
  `logger.warning` (bigsdb, enterobase, cache)
- **Exception handling**: 11 `except...: pass`/`suppress()` sites annotated with explanatory
  comments per AGENTS.md guideline; nucmer malformed-line handler now logs skipped lines
- **`novel/reader.py`**: bare `open()` replaced with `open_text()` (fixes `.gz` file support)

### Added

#### Novel Allele Detection & Custom Schemes
- **`gmlst typing --novel-allele`**: Detect and save novel allele sequences to `{locus}_novel.fasta` files
- **`gmlst typing --novel-profile`**: Generate novel ST profiles and save to `profiles_novel.txt`
- **`gmlst scheme create`**: Create custom schemes by merging public databases with novel data
  - Auto-numbering: custom_0, custom_2, ...
  - Based on existing schemes (e.g., saureus_0 → custom_1)
  - Stores metadata in `.meta.json`
- **`gmlst scheme update`**: Add more novel data to existing custom schemes
  - Continues numbering from where it left off (n2, n4... N3, N4...)
- **`gmlst scheme export --format grapetree`**: Export profiles for GrapeTree MST visualization

#### Custom Database Workflow
Complete pipeline for private/laboratory MLST databases:
```bash
# 0. Type samples and keep JSON output
gmlst typing -s saureus_0 --format json sample.fasta -o typing_results.json

# 1. Extract novel alleles/profiles from typing JSON
gmlst utils extract -i typing_results.json --novel-allele --novel-profile --data-dir novel_data/

# 2. Create custom scheme from novel data
gmlst scheme create -t mlst -s saureus_0 --data-dir novel_data/ --desc "Lab collection"

# 3. Update custom scheme with more data
gmlst scheme update-custom -s custom_0 --data-dir more_novel_data/

# 4. Export for GrapeTree analysis
gmlst scheme export -s custom_0 --format grapetree -o mst.tsv
```

#### Novel Sequence Extraction
- BLASTN aligner now extracts actual sequences from alignments
- Novel alleles (good coverage but low identity) capture sample sequence
- Sequences are saved in FASTA format: `>{locus}_n0 sample=isolate_001`

#### Local Provider Support
- Custom schemes use `provider: local`
- Listed in `gmlst scheme list -p local`
- Stored in `~/.cache/gmlst/local/custom_*/`

### Technical Details

#### Data Formats
- **Novel alleles**: `{locus}_n{number}` format (e.g., `dnaN_n0`)
- **Novel profiles**: `N{number}` ST format (e.g., `N0`, `N2`)
- **GrapeTree export**: TSV with `#Strain` header, compatible with MST visualization

#### File Structure
```
~/.cache/gmlst/local/custom_0/
├── {locus}.tfa          # Merged: original + novel alleles
├── custom_0.txt         # Merged: original + novel profiles
└── .meta.json           # Metadata: based_on, description, novel counts
```

### Code Quality Improvements

#### Security
- **Shell injection fix**: `gmlst config set` now uses `shlex.quote()` for config values
- **Credential file permissions**: `~/.config/gmlst/env.sh` is now created with `0600` permissions
- **SSRF gap closed**: `assert_public_url()` added to aria2c batch download path and all
  Enterobase direct `requests.get/head` calls (5 new guard points)
- **`gmlst config init` command**: Auto-adds source line to shell rc file (bash/zsh/fish),
  idempotent, for persistent environment variable loading

#### Test Quality
- **8 fake tests replaced**: `inspect.getsource()` string-matching tests rewritten as real
  behavior tests with mocked network calls (test_provider_errors.py, test_bigsdb_errors.py)
- **Pipeline tests added**: 9 behavior tests for core/pipeline.py orchestration functions
  (previously zero direct test coverage)
- **Aligner parsing tests**: 22 behavior tests for `_parse_coords` (nucmer) and
  `_parse_blast_output` (blastn) — previously completely untested
- **conftest.py created**: Shared test fixtures (DummyScheme, DummyCache, DummyAligner,
  DummySample) eliminating ~30 repeated class definitions
- **Frontend tests**: 27 new tests for mstApi.js, tableExport.js, sessionPersistence.js,
  fileInput.js (43→70 total frontend tests)

#### Code Deduplication
- `utc_now_iso()`: 6 inline copies → 1 shared helper
- `_load_blocked_schemes`: 2 implementations → 1 (common.py delegates to cache.py)
- `_env_int()` helper: 5 near-identical env-var parser functions → 1 helper
- `merge_fasta_files()`: 5 duplicated FASTA merge implementations → 1 shared helper
- Dead code removed: `count_sequences`, nucmer unreachable block, blastn wasted I/O

#### Modularity — God Module Split
- `visual/cli.py`: 995→689 lines (+ `_cli_helpers.py` 123 lines + `_cli_export.py` 210 lines)
- `commands/scheme.py`: 1588→896 lines (+ `scheme_common.py` 184 + `scheme_render.py` 133 + `scheme_custom.py` 423)
- `commands/utils.py`: 1006→365 lines (+ `utils_extract.py` 338 + `utils_benchmark.py` 343)

#### Type Safety
- **pyright errors: 121→0**
- `dict[str, object]` → `dict[str, Any]` across visual/app.py (65 errors fixed)
- `int(int|None)` → explicit None guards in chew_policy.py (12 errors fixed)
- 5 missing function annotations added
- ~27 bare `dict`/`list[dict]` generics annotated with type parameters
- All 7 `# type: ignore` comments now have explanatory notes

#### Error Handling
- 4 provider silent-exception sites escalated from `logger.debug` to `logger.warning`
- 11 `except...: pass`/`suppress()` sites annotated with explanatory comments
- `nucmer.py` malformed-line handler now logs skipped lines

#### Architecture
- **Layering violation fixed**: `ProdigalPredictor` moved from `schemefree/` to `core/`
  (eliminates core→schemefree circular dependency)
- Logger naming standardized to `logging.getLogger(__name__)` across 21 modules
- Schemefree temp directories now use `temp_dir()` (respects GMLST_TMPDIR)
- `print()` → `click.echo()` in benchmark report and output utilities
- Magic numbers extracted to named constants in allele.py, blastn.py, gene_predictor.py,
  assembly_engine.py

### cgMLST Improvements

#### New: `--call-policy chew-exact`
- Forces Prodigal single mode + CDS gate + chewBBACA-style classification
- Produces all chewBBACA-compatible labels: EXC, INF-N, LNF, NIPH, NIPHEM, LOTSC, PLOT3, PLOT5, ASM, ALM
- Use case: maximum compatibility with chewBBACA databases

#### Removed: protein hash pre-resolution
- `chew-bsr` cgMLST mode removed (was the only consumer of protein hash)
- Protein hash index, translation, and CODON_TABLE code removed from `exact_hash.py`
- DNA hash matching retained as the sole pre-resolution mechanism

#### Benchmark script (`scripts/cgmlst_benchmark.py`)
- Automated gmlst vs chewBBACA comparison with BLAST verification
- Verdict system: gmlst_correct, chew_correct, cds_boundary_diff, NIPH verified/unverified
- Length-based allele evaluation (which allele is longer / substring relationship)
- Multi-copy (NIPH) BLAST verification
- Runtime comparison with speedup calculation

#### Documentation
- AGENTS.md module structure tree updated with all new split files
- `docs/en/architecture.md` and `docs/zh/architecture.md` module trees synchronized
- `docs/en/configuration.md` and `docs/zh/configuration.md` updated with `config init` usage
- README.md updated with `config init` workflow
- `dev/code_quality_audit.md` created with full evaluation report
- `dev/cgmlst_modes.md` updated with call policy section and benchmark usage
- `dev/cgmlst_diff_analysis.md` created with gmlst vs chewBBACA difference analysis
- `dev/remain.md` created tracking deferred items for v0.2.0

## [0.1.2] - 2026-07-08

### Fixed
- **Download concurrency / 429 fix**: Decoupled aria2c `--split` and
  `--max-connection-per-server` from `--max-concurrent-downloads`. Previously a
  default of 8 concurrent files × 8 splits = 64 connections triggered nginx 429
  from PubMLST/Pasteur. Per-server connections are now capped at 2.
- **Partial-file cleanup**: `download_file_requests` and `download_required_files`
  now `unlink` partial/empty files on failure. `download_files_batch` skip logic
  checks `size > 0` instead of just `exists()`, preventing corrupt partial
  downloads from being treated as complete on retry.
- **Lowered default concurrency**: Provider defaults reduced from 8/16 to 4.
  CLI `--connections/-x` default changed from `None` (provider fallback) to `4`.

### Added
- **`gmlst config` command**: New command group (`env`, `show`, `get`, `set`)
  for inspecting and managing 29 environment variables. Writes to
  `~/.config/gmlst/env.sh`.
- **`gmlst scheme search` command**: Search across scheme name, organism,
  description, and provider with a positional PATTERN argument.

### Changed
- **Positional arguments**: `scheme download`, `export`, and `update-custom`
  now accept the scheme name as a positional argument. The `-s` flag is kept as
  a hidden deprecated alias for backward compatibility.
- **Scheme list highlighting**: Downloaded schemes are now shown in **bold**
  and sorted first in the table.

### Frontend
- Added `is_valid_fasta` to `fasta_io.py` for post-download validation.
- `scheme list` hint text updated to positional argument syntax.


## [0.1.1] - 2026-07-07

### Security
- **SSRF protection**: Added `url_guard.py` with private-network IP filtering for all
  outbound HTTP requests (`fetch_json`, `download_file`). Blocks loopback, RFC 1918,
  link-local, and metadata-service endpoints.
- **Path traversal fix**: `DatabaseCache.scheme_dir()` now validates scheme names and
  provider identifiers against a strict whitelist regex. Defense-in-depth check ensures
  `shutil.rmtree` can never operate outside the cache root.
- **Flask CSRF protection**: Added `before_request` Origin/Referer validation on all
  state-changing POST endpoints.
- **Security headers**: Added `Content-Security-Policy`, `X-Frame-Options: DENY`,
  `X-Content-Type-Options: nosniff`, `Referrer-Policy: same-origin` via `after_request`.
- **Flask SECRET_KEY**: Now set via `secrets.token_urlsafe(32)` at app factory time.
- **Docker non-root user**: Container now runs as `$MAMBA_USER` instead of root.
- **Client-side file size guard**: Frontend file inputs enforce 64 MiB limit before
  reading (`readFileWithSizeCheck`).

### Changed
- Split 3 core pipeline functions (301/282/272 lines) into focused phase helpers
  (orchestrators now 48–157 lines).
- Broke partial-initialization cycle in `core/adapters_*.py` — eliminated all 14
  deferred `import gmlst.core as core` statements across 4 adapter modules.
- Replaced `gzip.open`/`open` union pattern with typed `open_text` contextmanager,
  removing 6 `# type: ignore[call-overload]` comments.
- Promoted cross-module private symbols to public: `split_allele_id` → `aligners/base.py`,
  `generate_scheme_base_name` → `database/providers/base.py`.
- Converted 9-branch `elif` organism lookup in `enterobase.py` to ordered tuple table.
- Merged duplicate `_load_organism_mappings` functions and removed duplicate
  `_MAX_RETRIES` constant in `bigsdb.py`.

### Frontend
- Extracted 425 lines of pure functions from `App.vue` into `visualLayout.js` (with
  22 unit tests).
- Extracted file input and export logic into `fileInput.js` and `tableExport.js`.
- Extracted MST API fetch logic into `mstApi.js`.
- Extracted session persistence logic into `sessionPersistence.js`.
- Created 5 presentational Vue components: `EmptyState`, `DistanceMatrix`,
  `CompareTable`, `AlleleHeatmap`, `LegendBar`.
- `App.vue` reduced from 4176 → 3509 lines (−16%).

### Tests
- Added 84 path-traversal security tests (`test_cache_security.py`).
- Added 29 SSRF guard tests (`test_url_guard.py`).
- Added 8 Flask security header/CSRF tests.
- Total: 683 backend + 43 frontend tests, all passing.


## [0.1.0] - 2026-03-13

### Added
- Initial release of gmlst
- Multiple alignment backends: BLASTN, minimap2, nucmer
- Support for FASTA (assembled genomes) and FASTQ (raw reads) inputs
- Multiple database providers: PubMLST, Pasteur, Enterobase
- Batch processing capability
- CLI interface compatible with tseemann/mlst output format
- Configurable identity and coverage thresholds
- Thread support for BLASTN backend
- Caching system for schemes and alignment indexes

### Features
- **blastn**: NCBI BLASTN backend for assembled genomes
- **minimap2**: Fast aligner supporting both FASTA and FASTQ
- **nucmer**: MUMmer4 backend for sensitive distant matches
- **kmerhash**: Pure Python backend with no external dependencies (removed in later release)

[0.1.3]: https://github.com/indexofire/gmlst/releases/tag/v0.1.3
[0.1.2]: https://github.com/indexofire/gmlst/releases/tag/v0.1.2
[0.1.1]: https://github.com/indexofire/gmlst/releases/tag/v0.1.1
[0.1.0]: https://github.com/indexofire/gmlst/releases/tag/v0.1.0
