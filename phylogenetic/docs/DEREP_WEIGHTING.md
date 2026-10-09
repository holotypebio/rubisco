# Dereplication weighting + leaf-selection bitvectors

> Extracted from `CLAUDE.md` on 2026-09-17 (the 2026-07-24 and 2026-09-07 session entries). The
> entries this replaces are stubbed in `DIARY.md`.

## What this is

bac120 does **not** dereplicate at ingest: one tip = one deposited genome. A few pathogens are
hyper-sequenced (*E. coli* alone is 16.7 % of all pseudomonadota tips), so uniform sampling over
tips trains overwhelmingly on strain-level redundancy. Two artifacts correct for that, at two
different layers:

1. **Per-genome sampling weights** — a weight table so that **each GTDB species, not each deposited
   genome, drives sampling**. Three modes; **`w_sqrt` = 1/√(species_count) is the CHOSEN DEFAULT**
   (the loader reads that column, draws tips ∝ weight, normalises per tree; no regeneration
   needed).
2. **Selection bitvectors** — boolean leaf masks for *hard* selection (one-per-species, or
   ε-patristic thinning), because weights change the loss but not what the model sees.

### Where the artifacts live

| artifact | location |
|---|---|
| weights table (v2, live) | `s3://pegasus-training-data/trajectories/derep/derep_weights.tsv.gz` (+ `README.md`) |
| weights table v1 (BUGGY, preserved) | `s3://pegasus-rayan/archive/derep_backup/derep_weights_v1_jul2026_BUGGY.tsv.gz` |
| selection bitvectors | `s3://pegasus-training-data/trajectories/derep/bitvectors/` |
| local staging copy | `/data/bac120_derep/` (7.9 MB — **keep**) |
| builder scripts | `phylogenetic/scripts/derep/` (this repo — see **Tooling** below) |

**Schema.** 450,770 rows. v1 columns, **preserved in order** so positional readers still work:
`genome_id, phylum, gtdb_species, family, in_gtdb, is_gtdb_rep, keep, species_count, w_hard,
w_soft, w_sqrt`. v2 appends 5 provenance columns: `species, species_source, ncbi_taxid,
ncbi_species, family`.

**The three modes:**
- `w_hard` = keep 1 per species (GTDB rep if present, else lexicographically first). For hard
  derep, prune non-kept tips from the auspice à la `prune_bad_tips.py` — **there is no
  `--exclude-tips` flag on `main`.**
- `w_soft` = 1/count (fully flatten).
- **`w_sqrt` = 1/√count — the default.**

**Single source of truth = the one gz.** The redundant slim 2-column file was dropped per user
request; the loader does a column-select. Per-phylum `{phylum}.exclude_nonrep.txt` hard-derep lists
are kept **LOCAL only** (`/data/bac120_derep/`, 319,759 lines total), not uploaded.

---

## ⚠ The v1 defect (found 2026-09-07) — broken for 21.9 % of genomes

**The July weighting artifact silently failed on every genome not in GTDB r226.** Found while
building one-per-species selection masks at Trevor's request.

- **98,547 of 450,770 rows (21.9 %)** had `gtdb_species=NA` ⇒ `species_count=1`, `keep=1`, and
  **`w_sqrt = 1.0` — full weight, no downweighting at all.** They carried **64.6 % of total
  sampling mass.** Undownweighted share by phylum: pseudo 68.8 %, bacillota 66.5 %, actino 59.4 %,
  bacter 45.8 %, cyano 38.4 %.
- Worst case: ***E. coli* drew ~9,230 mass units — 6 % of the entire corpus** — against a design
  intent of 225. (41,725 genomes were GTDB-labelled and correctly damped to 204; 9,026 more sat
  outside GTDB at weight 1.0 each.) Same shape for *K. pneumoniae*, *S. enterica*, *P. aeruginosa*.
- ⇒ **Anyone who trained before 2026-09-07 believing species were downweighted was, for two thirds
  of the mass, training on undownweighted data.**

**Fix (published 2026-09-07, OVERWRITING the same key on Rayan's instruction):** species now
resolved from GTDB where available, NCBI taxonomy otherwise, with the two namespaces
**reconciled** on the normalised binomial (not merely prefixed — prefixing under-merges and leaves
5,761 spurious duplicates). v1 preserved at
`archive/derep_backup/derep_weights_v1_jul2026_BUGGY.tsv.gz`.

| | v1 | v2 |
|---|---:|---:|
| distinct species | 131,006 | **52,273** |
| total `w_sqrt` mass | 152,644 | **78,977** |
| `w_hard` retention | 29.06 % | **11.60 %** |
| mass on rows with no species key | **64.6 %** | **0.0 %** |

⚠ v1's 11 columns are preserved **in order**, so positional readers still work; 5 provenance
columns appended (`species, species_source, ncbi_taxid, ncbi_species, family`).

⚠ 16,893 name forms deliberately NOT merged — GTDB alphabetic splits (`s__Escherichia coli_D`)
encode a real ~95 % ANI distinction; `sp.`/`cf.`/`Candidatus` placeholders are not identities.

⚠ Where names agreed, the broader NCBI species maps onto the narrower GTDB cluster. Fine for
down-weighting; **do not reuse `species` as a taxonomic label.**

---

## Selection bitvectors

**`derep/bitvectors/` — hard selection, because weights cannot fix MLM context.** Trevor's
argument, and it is correct: down-weighting changes the *loss*, not what the model *sees*; three
correlated sequences at ⅓ each still present the correlation, so apparent epistasis that is really
shared ancestry survives.

Boolean leaf masks over all **13,936 published trees**, ordering `sorted(set(leaf_names))`
(**not** auspice traversal order, which is unstable across rebuilds). The bac120 species mask is
**derived from the published weights file**, so the two cannot drift.

| set | retained | % | eff. genera |
|---|---:|---:|---:|
| bac120 species | 5,710,703 | 12.00 | 421 |
| bac120 ε=0.1 / ε=0.3 | 1,264,041 / 459,642 | 2.66 / **0.97** | 1,447 / **1,814** |
| fungi species | 6,641,310 | 29.44 | 529 |
| fungi ε=0.1 / ε=0.3 | 2,627,858 / 1,180,745 | 11.65 / 5.23 | 828 / 784 |
| mammalia species | 9,079,422 | 91.34 | — |

⚠ **`odb-mammalia` is a no-op** — already one-per-species (largest species group across 12,265
trees is 6 genomes).

⚠⚠ **"% sharing a genus" is PIGEONHOLE-BOUNDED and is the wrong optimisation target.** With R
retained leaves over G genera, at least R−G must share one. bac120's species cut is 97.2 % against
a **floor of 92.8 %** — 4.4 points of slack exist in total. An earlier framing of ours treated
97.6 % as evidence of failure; it is mostly arithmetic. Run `floor.py` before treating a sharing %
as a target.

**What thinning buys is balance**: top family Streptomycetaceae 13.8 % → Flavobacteriaceae 4.5 %.
And a guarantee species cannot give: no two retained leaves within ε patristic distance — two
genomes of *different* species can be arbitrarily close.

⚠ **ε bounds.** Do not use ε ≥ 1.0 (effective diversity *falls*) or ε ≤ 0.003 (at ε=0.001 both
retain MORE than the species rule — **the two rules are not nested**).

⚠ **Bit ordering is `sorted(set(leaf_names))`, never auspice traversal order** — traversal order is
not stable across tree rebuilds, so a mask built one way and applied the other is silently wrong
with no error.

---

## The 2026-07-24 audit: how redundant is the corpus?

### Redundancy question: "am I at species level or individuals?"

Answer: **individual/strain level, strongly bimodal.** Mapped tree tips (union across all aa-core
marker trees) onto GTDB r226 species via `sp_clusters_r226.tsv` (downloaded from GTDB,
`data.gtdb.ecogenomic.org/releases/release226/226.0/auxillary_files/`; 732,475 genomes → 143,614
species; NOT on disk before). Strip `RS_`/`GB_` + version to match our `GC[AF]_` accessions.

Genomes/species: cyano **2.7**, bacter **4.6**, actino **4.5**, bacillota **17.3**, pseudo
**14.1**; but 52–68 % of species are singletons while a few pathogens are hyper-sequenced:
**E. coli 41,722** (16.7 % of all pseudo tips), **S. aureus 16,834**, **M. tuberculosis 7,215**.
Family view: Enterobacteriaceae = 144 genomes/species.

### Identity inside a hyper-cluster vs a singleton-rich family

(aa-core `aligned.fasta`, streamed from `/data/bac120_aacore_alignments_jul2026.tar.zst`): across
5 markers, **E. coli collapses 80–790×** to unique haplotypes (TIGR00006: 41,722 tips → **348**
unique, median pairwise %id **100**, 76 % of pairs byte-identical); **Sphingomonadaceae collapses
only 1.5–2.2×**, median %id **59–79** (each tip ≈ its own species). So most of E. coli's "signal
mass" is dozens–hundreds of haplotypes, not 41k.

### θ/site diversity index

(Watterson, dereplicated unique haplotypes): within-species π/site 0.6–2 % AA; between-species
(family) π/site **18–38 %** (~40× higher) — the singleton tail carries the real diversity. θ_W ≫ π
within every species (strongly negative Tajima's D = rare-variant excess). ⚠ Caveat: aa-core hides
synonymous variation, bac120 markers are under purifying selection → **θ is a floor.**

### Ne — computable but soft

Extracted a NUCLEOTIDE trimmed alignment (TIGR01079 `aligned_ancestral.fasta`, from S3
`phylogenetic_backup/bac120/actinomycetota.tar.zst`, 6 GB → one member; tarball layout
`actinomycetota/results/{marker}/`). nt π/site ~0.5–1.7 % across actino species → **Ne = π/(2μ) ≈
10⁶–10⁸, center ~10⁷** (right order vs literature 10⁷–10⁹). Almost all spread comes from μ
(1 decade) + estimator choice (derep vs freq-weighted π, ~1 decade), **NOT biology** →
order-of-magnitude is the ceiling. ⚠ **Report θ/π, not Ne.**

### Effect of the weighting

- `w_sqrt`: E. coli 16.7 % → **0.3 %** of pseudo anchor mass, keeps ~204 anchor-units (≈ its
  haplotype count).
- Hard derep would drop **70.9 %** of tips (450,770 → 131,011) — cyano 47 / bacter 62 / actino 52 /
  bacillota 77 / pseudo 73 %.

### Session artifacts

- **Findings artifact (published):**
  https://claude.ai/code/artifact/dfc175a4-e9c9-4ca8-9c87-c2401121887d — the redundancy → identity
  → θ/π → Ne → weighting write-up. ⚠ Source HTML is in the disposable session scratchpad, so
  **re-publishing requires passing that URL as `url`** or it mints a new one.
- Analysis scratch: `/tmp/claude-.../scratchpad/redund/` (disposable).
- **Disk added that session (reclaimable):** `/data/actino_nt.tar.zst` 5.7 GB (nt alignments for
  the Ne calc — re-downloadable from S3), `/data/smoke` 679 MB (cyano auspice + smoke-test
  workspace `/data/smoke/wf`, keep until the PRs merge), `/data/bac120_derep` 7.9 MB (**keep** —
  the weights table).

---

## Sampler support (`~/trajectories`)

The sampler has **NO built-in weighting/exclusion anywhere** on `main`: `branches.py` argparse is
`--json/--alignment/--output` only; the `--exclude-tips` / `qc/tip-filter` hook was documented but
**NEVER built**.

**Two STACKED branches**, both PUSHED to `pegasus-research` 2026-07-24 (per user go-ahead):

1. **`fix/sampling-determinism`** off `pegasus-research/main` (`9552e39` pairwise + `91249eb`
   forwards), 2 files, +12/−5 — the reproducibility fixes, independent of the feature.
2. **`feat/tip-weights`** off `fix/sampling-determinism` (`c71c30c`), 4 files, +280/−5 — the
   weighting feature. **Stacked deliberately**: weighted sampling's own reproducibility DEPENDS on
   the sorted tip lists, so the fix must land first.

Verified after the split: the fix branch alone carries zero feature surface (no `tip_weights.py`,
no new flags) and emits byte-identical archives across unpinned runs; the feature branch on top
still passes all 22 unit tests + exclude-tips + weighted-reproducibility.

### Feature detail — two **opt-in** hooks

(absent config key → no flag → byte-identical behaviour; verified `snakemake -n` exit 0 emitting
zero new flags)

- `pairwise_trajectory.py --tip-weights FILE --weight-column w_sqrt` → train pairs drawn ∝ w_i·w_j
  instead of uniformly. **This is the one that matters**: pairwise pairs are sampled AT GENERATION
  (100k/marker), so a loader cannot reweight them after the fact. Measured: E. coli 16.6 % →
  **0.10 %** of pair slots. (Forwards trajectories are one-per-tip, so those stay loader-side
  reweightable.)
- `branches.py --exclude-tips FILE` → the never-built flag, now written. Drops branches to listed
  tips; **childless ancestors cascade out** (else a node whose children were all dropped is misread
  as a tip, since tips = nodes never appearing as a parent); single-child ancestors kept (real
  nodes on the path).
- `scripts/tip_weights.py` (new) = shared loaders. Lookup tries tip name → embedded `GC[AF]_`
  accession → unversioned form (tolerates assembly-version drift); unlisted tips keep weight 1.0;
  a missing weight column **raises** instead of silently falling back to uniform.

⚠ **Deliberately did NOT add a `weight` column to `branches.tsv`**: `train_test_split.py` still
parses it POSITIONALLY (`parts[3]`, rewrites a hardcoded 4-col header), so a new column shifts
`train_test` exactly like the 5-col mammalia bug. The same latent collision applies to
`feat/divergence-truncation`'s `div` column — **fix `train_test_split.py` to be header-based before
adding any branches.tsv column.**

### Tests

22 unit tests pass (`/tmp/claude-.../scratchpad/redund/test_tip_weights.py`, disposable): real
450k-row gz load, accession-variant resolution, backward-compat (weights=None byte-identical),
determinism, composition shift, pruning cascade.

**END-TO-END SMOKE TEST PASSED** on real data (cyano TIGR00006, 2,457 tips; workspace
`/data/smoke/wf`, auspice restored from `phylogenetic_backup/bac120/cyanobacteriota.tar.zst` →
`alignment.py` → `branches.py` → `train_test_split.py` → `pairwise_trajectory.py`).
`--exclude-tips` with the real cyano list: 2,457 → 1,301 tips, 1,156 dropped, 0 excluded genomes
leaked, 0 `NODE_` misread as tip, single root preserved, hamming unchanged on survivors.
`--tip-weights w_sqrt`: all 2,208 train tips resolved; mean genomes-per-species of a sampled tip
**8.43 → 3.56 (−58 %)**, share of slots from species with ≥10 genomes **24.5 % → 8.0 %**, ≥30
genomes **10.6 % → 2.7 %** — and cyano is the MILDEST phylum.

⚠ **Critical: tip names are `cyanobacteriota_GCF_...` while the derep lists/table are bare
`GCF_...`** — exact matching would silently no-op; the `_ACCESSION_RE` embedded-accession lookup is
what makes both flags work at all.

### ⚠ Pre-existing bug found + fixed (`22c5a29`): pairwise pair selection was NOT reproducible

`find_tips()` returns a **set of strings**; Python randomises string hashing per process, so the
train/test tip lists were ordered differently every run. `generate_pairs()` draws deterministic
pair *indices* but maps them onto that list → the same `--seed` picked different pairs each run.
Measured on `pegasus-research/main` itself: two identical invocations at seed 42 shared **74 of
20,000** train pairs; with `PYTHONHASHSEED=0` pinned they shared **20,000/20,000**, confirming the
mechanism. Fixed by sorting the tip lists (both runs now share 21,265/21,265 unpinned, weighted and
unweighted).

**Consequences:** (a) the "trajectory generation is seeded/deterministic" premise from the
2026-07-08 session holds for per-node *sequences* but **NOT for pairwise pair selection** —
production pairwise shards cannot be regenerated identically from the same inputs; (b) the fix
changes which pairs a seed selects, so it reproduces no particular historical run (those were never
reproducible).

### Audit of the other two scripts for the same set-ordering pattern

(done, empirically + by reading)

| script | verdict |
|---|---|
| `pairwise_trajectory.py` | **SEVERE** — set order changes *which pairs* are selected (74/20,000 shared). Fixed `22c5a29`. |
| `trajectory.py` (forwards) | **MILD** — same root cause, but each trajectory depends only on its own tip's path, so all 2,369 files were byte-identical across runs; only the ShardWriter **packing order** varied → byte-different `.tar.zst` from identical inputs (defeats checksum audits). Fixed `9d5bab4`; archives now byte-identical run-to-run, per-trajectory content unchanged by the sort. |
| `train_test_split.py` | **CLEAN** — verified identical output over repeated unpinned runs. Its tip order comes from `get_all_tips_iterative`, an iterative DFS over a `defaultdict(list)` built in TSV row order, **not** a set. Only latent risk: the multi-root tie-break in `build_tree()` (`max()` over the `root_candidates` set), unreachable for a well-formed tree. |

**Rule of thumb for this repo:** any `set` of node names that feeds ordered output or index-based
sampling must be `sorted()` — `find_tips()` returns a set and is the recurring source.

### PR state (verified 2026-09-17)

All four were pushed 2026-07-24; all six pairwise combinations test-merged CLEAN, so they could
land in any order.

| PR | branch | what | state (2026-09-17) |
|---|---|---|---|
| **#7** | `fix/sampling-determinism` | pairwise+forwards reproducibility (the set-ordering bug) | ✅ **MERGED** |
| **#8** | `feat/tip-weights` | derep weighting; base was `fix/sampling-determinism`, auto-retargets to main when #7 merges | ⚠ **OPEN** |
| **#9** | `fix/trajectory-provenance-race` | silent train/test mislabel + summary.json flock + 3 fixes | ✅ **MERGED** |
| **#1** | `feat/divergence-truncation` | the only one that CHANGES existing output (main has no truncation) | ⚠ **OPEN** |

(#6 `cutoff` is open but not ours.)

⚠⚠ **Because #8 is still open, the tip-weights feature is NOT on `main`.** A regeneration run from
`main` has no `--tip-weights` and no `--exclude-tips`: sampling is uniform over tips and the
weights table is inert. The determinism fix (#7) *is* on main. This mirrors the defect-A trap —
`main` lacking a feature the published data depends on.

⚠ PR #8's body was corrected via **REST PATCH** — `gh pr edit` fails silently on this repo with a
Projects-classic GraphQL error; always verify a body edit landed.

---

## Tooling — `phylogenetic/scripts/derep/`

16 committed stdlib-only scripts (+ `README.md`). Kept in the repo because this is **not** a
twenty-minute rebuild: the thinning needs a subtree-diameter collapse plus a refinement loop to a
fixed point, and the taxonomy path needs accession → tax_id → species-rank resolution through the
NCBI tree. The one-shot campaign scripts are deliberately *not* here (see
`PUBLISHING_OPS.md`); these are. Inputs are S3 + a local NCBI taxdump.

⚠ Nothing else in the repo currently references this directory — which is part of why this doc
exists.

### 1. Weights: give every bac120 genome a real species key

| script | one-liner |
|---|---|
| `build_weights_v2.py` | GTDB where covered, NCBI otherwise, namespaces reconciled on the normalised binomial. Recomputes `species_count`/`keep`/`w_hard`/`w_soft`/`w_sqrt`. |
| `taxlib.py` | accession → tax_id → species-rank ancestor (NCBI taxdump). |
| `make_lineage.py` | materialise the lineage table `taxlib` needs. |
| `mktaxpkl.py` | accession → (genus, family) pickle, from the published v2 weights. |
| `parse_gsum.py` | parse NCBI assembly summaries. |

### 2. Per-tree leaf sets

| script | one-liner |
|---|---|
| `extract_leaves.py` | stream one `auspice.json` from S3 → sorted leaf names. |

### 3. Selection masks

| script | one-liner |
|---|---|
| `build_bac120_v2.py` | **CANONICAL.** Reads species/keep OUT OF the published weights file so the two artifacts cannot drift. Per-tree fallback when a species' global representative is absent from that tree. |
| `build_odb.py` | same for `odb-{mammalia,fungi}`, species via NCBI. |
| `split_keep.py` | split a selection TSV into per-analysis keep sets. |

### 4. Distance thinning

| script | one-liner |
|---|---|
| `thin.py` | **THE ALGORITHM.** Two O(n) passes per tree: subtree-diameter collapse, then a refinement DP to a fixed point. |
| `emit_thin.py` | selection TSV + packed bitvector + index from `thin.py` output. |
| `agg_thin.py` | aggregate the ε sweep. |

⚠ **The collapse alone does NOT give a pairwise guarantee** — measured, 420 of 532 kept leaves on
one fungal tree still had a neighbour closer than ε. Audited over 1,671 trees × 8 ε: **0 separation
violations.** 21 s at 249k leaves.

### 5. Measurement

| script | one-liner |
|---|---|
| `residual.py` | residual non-independence after selection. |
| `share.py` | share of retained leaves co-occurring at each rank. |
| `floor.py` | ⚠ the **PIGEONHOLE FLOOR** — minimum possible genus-sharing at a given corpus size. Use this before treating a sharing % as a target. |
| `verify_bitvector.py` | reference reader. Shipped alongside the artifacts. |

### Not here, on purpose

`build_bac120.py` (GTDB-only) and `build_bac120_aug.py` (prefixed namespaces) are superseded by
`build_bac120_v2.py`. They produce selections inconsistent with the published weights file —
12.88 % retention against 11.60 % — and their outputs were quarantined rather than shipped.
