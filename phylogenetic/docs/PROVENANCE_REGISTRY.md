# The Universal Provenance Registry

> Extracted from `CLAUDE.md` on 2026-09-17. Everything here was scattered across session-log
> entries (2026-07-08/09, 2026-08-06, 2026-09-04→06, 2026-09-10, and the START HERE block);
> this file is the consolidated record. Numbers, warnings and corrections are carried verbatim.

---

## 1. What it is, where it lives, current state

**Artifact:** `s3://pegasus-training-data/trajectories/provenance.ndjson.zst`

One NDJSON line per tree node, across every published trajectory analysis. It is the mapping
from a stable `node_id` to the tree node it came from, so a consumer holding a FASTA record's
node-name can recover its analysis, its parent, its depth, and its node attributes.

**Current state (live since 2026-09-10):**

| | |
|---|---|
| analyses | **14,174** |
| records | **105,455,432** |
| compressed size | **1.94 GB** / **1.95 GiB** (was 2.46) |
| uncompressed size | **32,845,361,188 B** (32,845,359,990 B before the 2026-09-10 publish, **+1,198 B**) |

⚠ The compressed size **fell 21 %** across the 2026-09-10 publish while the record count was
unchanged. This is compression level, not data loss — see §5.

**As originally SHIPPED (2026-07-08/09):** **14,009 trees, 116,788,906 node records, 3.0 GiB**
= 3,183,875,586 bytes. Coverage at that point: **1,729** (bac120 5-phyla 608 + odb-fungi-nt-full
1,121) + **6 viral** (cytb / flu-h3 / n450 / rdrp×3) + **12,274 odb-mammalia-nt-full**. Did NOT
include `spike-lg`.

**Per-family record counts as of 2026-09-10** (verified unchanged across the bac120 replacement):
odb-mammalia 17,988,371 · odb-fungi 31,898,515 · card 487,410 · other 47,717 · plus the 572
bac120-nt-full analyses rebuilt that day (**55,033,419 nodes**).

**Registry census 2026-08-06:** 116,788,906 records / 14,009 analyses, of which **bac120 =
67,489,855 (57.8 %)**.

### Backups / predecessors on S3

| artifact | location |
|---|---|
| predecessor to the card publish | `s3://pegasus-rayan/archive/registry_backup/provenance_precard_sep05_2026.ndjson.zst` |
| predecessor to the 2026-09-10 flank publish | `s3://pegasus-rayan/archive/registry_backup/provenance_preflank_sep10_2026.ndjson.zst` |
| build record + exact method | `s3://pegasus-rayan/archive/build_records/registry_build_record_20260907.md` |

⚠ **Build records live in `pegasus-rayan`, NOT in the production bucket** (moved 2026-09-07 — the
production bucket holds trajectory data only). `archive/build_records/` also holds `code/` = the
`integrate/trunc-codon` git bundle + worktree that produced all four published trajectory
collections, restore-tested from that location (clone reaches `ab2c745`). ⚠ **`main` contains
neither of its two features** (PR #1 truncation, PR #12 `codon_trim`, both still open), so
regenerating from `main` yields output that differs from S3 with no commit recording why.

---

## 2. Schema

Each line is a JSON object:

```
node_id          sha256("{analysis}|{name}")[:20]
analysis         the trajectory config key (see §3)
name             the tree node name (tip name or NODE_xxxxxxx)
node_type        "tip" | "internal"
parent_node_id   node_id of the parent
depth            = div (divergence)
```

plus **node_attrs** flattened onto the record: `train_test, genome_id, marker_id, phylum,
length`, … and (where present) `confidence` — see §7.

### ⚠⚠ Records are NOT homogeneous — sample EVERY `node_type` before describing the schema

Both agents got this wrong **in opposite directions** by generalising from one record (verified
2026-09-07 by counting keys per `node_type` over all 487,410 card records):

| | internal | tip |
|---|---|---|
| odb / bac120 | 8 keys, **has** `phylum` | 11 keys, has `phylum` **and** `marker_id` |
| card | **7 keys, NO `phylum`** | **18 keys**, has `phylum`, **no** `marker_id` |

card tips additionally carry `aro`, `contig`, `cut_off`, `drug_class`, `gene_name`,
`pct_identity`, `pct_length`, `resistance_mechanism`.

⇒ **two distinct consumer hazards, and neither warning substitutes for the other**: code assuming
`phylum` exists on every record breaks on card's *internal* nodes; code assuming a narrow fixed
key set breaks on card's *tips*.

⚠ An earlier note read "card's records are 7 keys, no phylum — narrower". That is true of
**internal nodes ONLY**; the sample was `NODE_0000000` and it was generalised.

---

## 3. `node_id` semantics

```
node_id = sha256("{analysis}|{name}")[:20]
```

**`analysis` IS the trajectory config key.** The Snakefile passes `--analysis {wildcards.analysis}`
→ `label_auspice_json.py`. So the hash input is a *configuration string*, not a property of the
tree.

### ⚠ Renaming an analysis orphans its records

PR #10 (`resync-bac120`, merged 2026-08-05 by trvrb, config-only, 5 × `defaults/bac120-*.yaml`,
+1566/−1606, no code; main became `56e8360`) renamed every bac120 analysis key to carry its size
tier (`bac120-cyano-TIGR00006` → `…-xs`) so the key == the real S3 prefix. Entries went 609 → 599
(+6 actino, −1 cyano, −1 bacillota, −14 pseudo).

**Consequence: the rename orphans 67.5 M provenance records.** Of the 116,788,906 records /
14,009 analyses in the shipped registry, bac120 = **67,489,855 (57.8 %)**, and **ZERO carry a tier
suffix**. So any republished bac120 marker's node_ids no longer join `provenance.ndjson.zst`.

**Twist that resolves the old open question:** `tests/test_provenance.py` pins the **SUFFIXED**
form (`bac120-actinomycetota-PF00380.20-sm` → `d5b1dfbcba105d89c01c`), added `ea552f6` on
2026-07-03 — *before* the registry was built on 07-08/09. So the new config matches the frozen
cross-repo contract and **the shipped registry is the off-contract artifact**. Decide canonical
naming, then rebuild + republish in one window.

### The pseudo no-tier key

**pseudo `node_id` uses the NO-TIER key** `bac120-pseudomonadota-{marker}` (the `-md` in the config
key was stripped, per the uniform "no tier" rule). **If the eval/consumer side hashes pseudo WITH
`-md`, ~11 M pseudo node_ids won't join** — was to be confirmed with Zehui/Trevor. After PR #10
this is no longer a pseudo-specific question: it is **the general case for all of bac120**.

### A changed flavour also changes the ids

bac120's trajectory collection changed **FLAVOUR**, not just content: nt-core (MAFFT, own
topology) → **nt-full** (pal2nal codon-aware, aa-core topology). Different analysis names ⇒
different `node_id`s ⇒ it was an **addition** first and a replacement only once nt-core was
retired.

### ⚠⚠ If you consume node_ids: invalidate caches WHOLESALE, never merge

**"New trees ⇒ new node_ids" is only half true** — and the half that is false is the dangerous one.
The ids can be byte-identical while their *meaning* changes. Four measured shapes, none of which
generalises to the others:

- **fungi** (121 retained analyses): node COUNT unchanged, so the node_id **set is byte-identical**
  — yet ~70 % have a different parent, ~100 % a different depth, **~11 % a different train/test
  label**.
- **mammalia** (3 markers, card agent): the set is **NOT** identical — corrected trees resolve
  nodes the damaged ones collapsed (**801→1013, 853→1160, 930→1013**), only ~62-80 % of names
  recur. ⚠ **So "identical set" does NOT generalise** — do not rely on either shape.
- On names present in both builds: **0 of 627/700/741 have an identical sequence.** ⚠ Confounded
  by `codon_trim`, which re-cuts every record by construction, so this is NOT evidence about
  topology — but it does mean a cached `node_id -> sequence` is stale in *content*, not just
  metadata.
- **bac120-nt-full, 2026-09-10:** the node_id SET is **byte-identical** (per-analysis: 0 old-only,
  0 new-only) and `parent_node_id`/`depth` are largely unchanged, because the topology was reused.
  What moved is record CONTENT — `confidence` (dropped, then restored) and `train_test` (a small
  number of nodes flip, e.g. **2/3327** on cyano PF00380.20) — plus **every emitted SEQUENCE**,
  which `codon_trim` re-cuts by construction. A stale `node_id -> sequence` cache silently serves
  the flank-damaged sequence.

⇒ **Same id, same name, different data, and NO lookup miss to warn you.** Treat wholesale
replacement as an **invariant, not a recommendation.**

⚠ Note the converse case, so this is not over-applied: the **2026-09-16 bac120-nt-full aa track**
(derived amino-acid mutations + `mlm_species`/`mlm_eps0.1`/`mlm_eps0.3` leaf labels) left the
registry **unaffected** — `branch_attrs` is never read — so that change needed **no cache
invalidation**.

---

## 4. Building and rebuilding it

**Builder:** `~/trajectories/scripts/build_provenance.py`, aggregating **labeled auspice JSONs**.

⚠ **It derives the analysis name from the parent directory**, so labeled auspice MUST live at
`labeled/{analysis}/auspice.json`.

⚠ It requires an `auspice.json`. That is why `spike-lg` cannot join (§6).

### ⚠⚠ No merge mode, and NO shrink guard

- **`build_provenance.py` has NO refuse-to-shrink guard and no `--force`** (verified 2026-09-04:
  zero references to force/shrink/refuse in the file). Earlier entries in `CLAUDE.md` said a
  rebuild needs `--force`; **it does not**. The guard is in `upload-to-s3.py` and applies to
  **uploads**, not to registry builds.
- **A rebuild will silently shrink.** Verify **set-equality against S3** instead of trusting the
  run.
- It **writes a fresh file from the trees it is given** and has **no merge mode**.

### The 2026-09-10 stream-and-replace method

A full rebuild was not possible: it would have needed labeled auspice for all 14,174 analyses, and
odb-mammalia's 12,265 are not on disk. So:

1. Built the **572 bac120 trees** (**55,033,419 nodes**) from corrected labeled auspice.
2. **Streamed the old registry**, dropping every line matching `"analysis": "bac120-nt-full-`.
3. **Appended** the new records.

The registry was rebuilt **from the corrected labeled auspice** rather than patched independently,
so the served artifact and the registry agree by construction.

### Verified by CONTENT, not size

- **14,174 analyses and 105,455,432 records both before and after.**
- **analysis-set difference 0 in both directions.**
- **per-family counts unchanged**: odb-mammalia 17,988,371 / odb-fungi 31,898,515 / card 487,410 /
  other 47,717.
- **re-streamed from S3 after upload = 105,455,432 lines.**
- **Registry vs S3 set-equality**: the only difference is **`spike-lg`** — the known documented gap.

---

## 5. ⚠⚠ NEVER SIZE-CHECK THIS FILE

The compressed size is **not** a proxy for content, because the builder and the merge use
different zstd levels.

- `build_provenance.py` uses `zstd.ZstdCompressor()` = **level 3**.
- The 2026-09-10 merge used **`-19`**.

Measured across that publish:

| | before | after |
|---|---:|---:|
| records | 105,455,432 | **105,455,432** |
| uncompressed bytes | 32,845,359,990 | **32,845,361,188** (+1,198 B) |
| compressed | 2.46 GB / 2.46 GiB | **1.94 GB / 1.95 GiB** (−21 %) |

⚠ Same effect, recorded on the previous publish: **the registry is SMALLER in bytes than its
predecessor (2.64 vs 2.85 GiB) while holding MORE records.** Compression level, not data loss.

⇒ **A size-based sanity check will misfire.** It would have misfired on 2026-09-10, exactly as
warned. Verify by record count, analysis set, and per-family counts.

---

## 6. Known gaps

**`spike-lg` — the only remaining registry gap.** On S3, not in the registry. It is an **UShER**
dataset: only `branches.tsv`, **no `auspice.json`** — which `build_provenance.py` requires;
`usher`/`matUtils` are not installed; the source is the full Viridian 202409 tree, i.e. a
day-scale reconstruction. **14,175 published analysis prefixes vs 14,174 registry analyses; that
difference is spike-lg alone.**

⚠ That difference previously read as a **±2 rounding artifact because two faults pointed opposite
ways** — two mammalia analyses were in the registry with **no S3 data at all**, and those have now
been dropped.

**`cytb-xs` — silently dropped from the registry** (10,117 mappings): no S3 prefix, in no config.

⚠⚠ **CORRECTION: the registry's missing 6th viral is `cytb-xs`, NOT `spike-lg`.** Both are absent,
for **different reasons** (cytb: no prefix, no config; spike-lg: UShER, no auspice, `matUtils`
absent). The registry was described at ship time as "6/7 viral by necessity" with spike-lg named as
the omission; that naming was wrong.

---

## 7. Consumer notes

### What is safe to read

- `node_id`, `analysis`, `name`, `node_type`, `parent_node_id`, `depth` are present on every record.
- **Nothing else is.** See the §2 heterogeneity table before assuming `phylum` or `marker_id`.
- `node_id` reaches the **JSONL / auspice only, NOT the FASTA shards** — which is why the registry
  exists: node_id is *derivable* from existing FASTA node-names via the registry, rather than being
  stored alongside the sequences.

### The `confidence` attribute — BRANCH SUPPORT, not trait confidence

Dropped by the 2026-09-10 publish, then **RESTORED the same day**. ✅ Live now. Recorded in full
because the drop was decided on a **wrong description** and a future session must not re-derive it.

*What it is.* A **top-level auspice coloring** (`meta.colorings` = `gt, phylum, confidence`) holding
the **phylogenetic branch support of each internal split**, carried from the tree builder through
refine/export. Measured on pseudo `PF00380.20`: present on **0.0 % of tips** and **70.6 % of
internal nodes**, values spanning **0.0-1.0, median 0.803, mean 0.658, 16.4 % exactly 0.0, only
1.8 % exactly 1.0**. The `phylum` attribute is `{"value": "Pseudomonadota"}` with **no nested
confidence**.

⚠⚠ **Do NOT repeat the reasoning "bac120 workspaces are single-phylum, so the mugration model has
one state and confidence is trivially 1.0 and carries no information."** It is **wrong on both
halves** — not a trait posterior, and not constant. It distinguishes a well-supported split from an
unresolved one. The field was briefly dropped on exactly that mistaken description; once measured,
the decision was reversed and the values were restored.

*Scope, measured against the registry backup — not sampled.* In the pre-publish registry
**18,732,578 records over 14,012 analyses** carried it, across every collection (odb-mammalia
**6,847,895** / odb-fungi **6,617,571** / bac120-nt-full **5,087,138** / card **179,974**). bac120's
share is **5,087,138 records over 536 analyses**, and **all 536 sit inside the 572 rebuilt**
(0 outside; 36 of the 572 never had it) ⇒ the loss was caused by that publish, not inherited. Other
collections were never touched.

*How it was restored.* A **keyed join on node name** against the Sept generation
(`*_auspice_fixed_sep2026.tar.zst`), which still carried the values — no re-export, no rebuild. The
key was **verified rather than assumed**: on cyano nt+aa the node-name sets are **identical**
(455,196 = 455,196, zero mismatches on 246 datasets). Applied to all **1,300** exported datasets
(**10,181,986** values joined, **0 missed**) and to the **572** labeled
`results/<analysis>/auspice.json` copies that feed the registry (**5,087,138 joined**, exactly the
old registry population; **2,984** source values fell on tips the bad-tip QC prunes, which is why
the labeled copies are ~5 nodes smaller per marker). The registry was then rebuilt from the
corrected labeled auspice rather than patched independently, so the served artifact and the
registry agree by construction.

*⚠ The durable lesson, which stands regardless of the reversal.* `branch_lengths.json` /
`traits.json` / `colors.tsv` were **never backed up**, so the export scaffold had to be
reconstructed from published auspice (`scaffold_from_auspice.py`). It reproduces `div` exactly but
carried **no `confidence`**, which is how the field went missing in the first place. **Back up
refine/export intermediates, not only the auspice.** Here the gap was recoverable only because the
previous generation's auspice still held the values; on a collection whose trait is *informative*
the same gap would destroy the trait with nothing to join against.

### ⚠ Upstream hazards that reach the registry's contents

These are not registry bugs, but they corrupt what the registry records, so they belong here.

- **`branches.tsv` 5-column bug (SILENT data corruption).** Mammalia `branches.tsv` (on the
  div-truncation branch) has 5 cols `parent,child,hamming,div,train_test`; older ones have 4 (no
  `div`). `label_auspice_json.py` hard-read **index 3 = `train_test`** → on a 5-col file that is
  `div` → would have labeled **every mammalia node "train"**. Fixed to resolve columns **by HEADER
  name**. Any consumer of `train_test` from a July-era label pass should treat it as suspect.
- **`summary.json` write race.** Every `trajectory.py` / `pairwise_trajectory.py` job
  read-modify-writes ONE shared `results/summary.json`; under 48-way parallelism it corrupts →
  `JSONDecodeError` → job fails (`--keep-going` does **NOT** retry in-run). `main` has an
  `fcntl.flock` fix (commit `7570973`) in `trajectory.py` but **NOT in `pairwise_trajectory.py`**,
  and the div-truncation branch lacks both. Fixed by porting the flock to pairwise; a
  `--rerun-incomplete` sweep then recovered the ~8,000 race-failed pairwise cleanly (0 errors).
  ⚠ Separately, as of 2026-09-10 **bac120's entries in the shared `summary.json` are stale** —
  `upload-to-s3.py`'s refuse-to-shrink guard fired correctly (local 650 < 12,507 on S3) and
  `--force` was deliberately not passed, since forcing would have discarded 11,857 other
  collections' entries. Fixing it needs a **cross-collection** rebuild, not a bac120 run.
- **`scripts/upload-to-s3.py` is too slow at 12k prefixes** (serial delete-then-upload ≈ 0.13/s →
  days). Replaced with parallel `aws s3 sync … | xargs -P16` ≈ 3/s (~1 h). It also did **NOT** ship
  `branches.tsv`.
- **`build_provenance.py --from-file` + skip-bad-tree** and **`label_auspice_json.py` header-based
  columns** are part of the `fix/trajectory-provenance-race` branch (GitHub **PR #9** on
  `pegasus-research/trajectories`, opened 2026-07-24). ⚠ That branch was formerly called "PR #1" in
  these notes — a shorthand that collides with the REAL GitHub PR #1 (divergence-truncation). **Use
  branch names, not PR numbers.**

### How the registry was first populated without recomputing anything

The July build deliberately **did not recompute existing shards**: per-node sequences ARE
seeded/deterministic (byte-identical), but `pegasus-research/main` had **dropped
divergence-truncation**, so a naive regen would silently change forwards (truncated → full) and
pairwise sampling would differ. The clean path was to only *add* the registry. **Existing bac120 /
odb-fungi / viral trajectory SHARDS were left byte-for-byte untouched on S3.**

Method per analysis: download auspice (nextstrain) + **REUSE the existing S3 `branches.tsv`** →
label → aggregate. **72 auspice came from S3 fallback** (61 odb oversize + 11 pseudo reconstructed
from `branches.tsv`, each flagged **`div_approx:true`**). The 6 viral needed their `branches.tsv`
*regenerated* (seeded split, deterministic) — the split, not the shards.

⚠ Records carrying **`div_approx:true`** have an approximated `depth`; do not treat those 11 pseudo
analyses' depths as exact.
