# bac120 Project Diary

Historical session notes moved out of `CLAUDE.md` on 2026-08-29, so that file stays
small enough to load every session. **Nothing here was deleted — it is the same text,
relocated.**

⚠ Unlike `~/odb/DIARY.md`, this file **is committed**. The content was previously inside
the tracked `CLAUDE.md`, so gitignoring it would have removed it from the repo for anyone
cloning.

**What stayed in `CLAUDE.md`:** anything that constrains action today — the open defects
(the aa-core ACGT trim bug, the off-frame trajectories), the PR #10/#11 consequences, the
provenance-registry contract, the dereplication weighting, long-branch QC, and the
operational Best Practices / Known Issues sections. **What is here:** how the datasets
were built, in chronological order, newest first.

Related detail docs: `phylogenetic/docs/AA_TRIM_ACGT_BUG.md`,
`phylogenetic/docs/NT_FULL_FRAME_NOTES.md`, `phylogenetic/docs/ANCESTRAL_ASR_NOTES.md`,
`phylogenetic/docs/NT_RUNTIME_NOTES.md`, `phylogenetic/docs/aa_full.md`,
`phylogenetic/docs/frameshift_investigation.md`.

---

## Aug–Sep 2026 campaign — session log

Relocated verbatim from `CLAUDE.md` on 2026-09-17 during the restructuring, and re-sorted into
strict reverse chronology (the source file had 09-03 filed between two 09-01 entries, and the
09-08 DMS / 09-07 derep entries filed after 08-06). **Nothing was deleted; the durable findings
were additionally promoted into `CLAUDE.md` or a topic doc, which are listed per entry below.**

Three odb-specific entries left this repo entirely — they describe `~/odb`, not bac120:

| entry | now lives in |
|---|---|
| 2026-09-10→14 — fungi re-ingest, mammalia costing, compleasm intermediate archive | `~/odb/docs/REINGEST.md` |
| 2026-09-01 — odb-fungi aa-core 1,099/1,122, the 23 unbuildable markers | `~/odb/CLAUDE.md` + `~/odb/phylogenetic/docs/FUNGI_UNBUILDABLE_MARKERS.md` |
| 2026-09-01 — odb Snakefile tree-rule thread coupling | `~/odb/CLAUDE.md` |

⚠⚠ **FIVE CLAIMS IN THE ENTRIES BELOW WENT STALE BETWEEN 2026-09-10 AND 09-17. They are left as
written — this is a log — but do not act on them:**

| the entries say | true as of 2026-09-17 |
|---|---|
| "PRs #1 and #12 are both still open"; "`main` contains neither of its two features" | **PR #12 (`codon-trim-mechanism`) MERGED 2026-09-09**, with #13 and #14. `pegasus-research/main` **has** `codon_trim`. **PR #1 is still open**, so `main` still has **no divergence truncation** — and merging #1 alone would break `main`; see `CLAUDE.md` §"The branch trap on A" |
| odb `fix/ingest-model-selection-and-flank` is "NOT pushed, no PR" | **pushed.** odb `main` == that branch == `932c5f0` |
| the derived aa mutations / `mlm_*` labels "are a post-hoc patch [a] re-export silently drops" | **RESOLVED 2026-09-17** — they are `rule annotate` in `~/odb/phylogenetic/Snakefile.export`, with 22 tests and byte-identical reproduction of the published data |
| `bac120-nt-full` is "646", or "644 patched + 2 stale", and a `bac120-nt-full-pilot` collection exists | **644 live and uniform.** The 2 over-ceiling datasets and the whole pilot collection were deleted 2026-09-17 |
| "the ~16 MB gzip ceiling" / "bounded below at 19.75 MB" | **exactly 20,000,000 B of gzipped body**, bisected 2026-09-16 |

Two topical (not episodic) entries became standalone docs and are not duplicated here:

| entry | now lives in |
|---|---|
| 2026-09-08 — which bac120 markers have published DMS | `phylogenetic/docs/DMS_MARKER_OVERLAP.md` |
| 2026-09-07 — derep_weights v2 + selection bitvectors | `phylogenetic/docs/DEREP_WEIGHTING.md` |
| 2026-07-24 — genome-redundancy audit + GTDB-rep weighting | `phylogenetic/docs/DEREP_WEIGHTING.md` (same doc, §"The 2026-07-24 audit") |

---


### 2026-09-18 (evening): flaviviridae republished — the last of defect A, and only where it existed

`rdrp-flaviviridae-xs` republished from `integrate/trunc-codon` at `ab2c745` with `codon_trim: true`
and **no divergence truncation**. **99.85 % → 0.00 %** off-frame on `forwards-train-000`, 85.72 % →
0.00 % pooled, with composition preserved exactly: 4,956 trajectories / 123,897 records, identical
trajectory-name sets, unchanged train/test split. Verified **on the live S3 object after upload**,
not on the local copy: 0 off-frame, 8 distinct widths all ≡ 0 mod 3, 14/14 objects md5-matched.

**`codon_trim` alone was sufficient.** The truncated variant (1.0 / 3) was built first and rejected:
truncation contributes nothing to frame, and `min_nodes: 3` falls almost entirely on the TEST split
(153/154, 110/112, 170/178 of dropped tips), shrinking test by 31.8-46.6 % while train loses
0.03-0.16 %. It is preserved at `/mnt/raid/rdrp_regen/truncated/` but was not published.

**Paramyxo and picorna were deliberately NOT republished**, and this is the part worth remembering.
They never had defect A — their alignments are effectively gapless (2 gap characters across 8,023
sequences; zero), so `trim_path_gaps` was always a no-op on them. Verified rather than argued: their
forwards objects are **byte-identical** to the regeneration, member for member (3,608 / 356 and
2,336 / 236, 0 differing). Republishing would have swapped their pairwise train *and* test pairs for
a ~0.05 %-overlapping resample in exchange for nothing. ⇒ **"Regenerate the collection" was the wrong
unit of work; one of three datasets needed it.**

An assessment agent was asked specifically to argue the case against publishing, and the strongest
one it produced — publish all three for provenance uniformity — was rejected on the project's own
precedent: the 199 odb-fungi datasets were left internally inconsistent because the inconsistency was
the only in-band warning. Stability of data beats uniformity of provenance, provided the boundary is
documented, which it now is.

**Pre-publish archive first, and it was not ceremonial.** All 39 April-2026 objects (all three
prefixes) copied to `s3://pegasus-rayan/archive/trajectories_backup/rdrp/apr2026_pre_codontrim/` with
a README, verified byte-for-byte against the local copy **and** against live production by ETag/md5
(39/39, 0 differing). ⚠ The production bucket versions objects but **expires noncurrent versions
after 30 days** — without that archive the republish would have become a one-way door on day 31.

⚠ **The pipeline's own upload path deletes the prefix before uploading** (`delete_s3_prefix`), the
same destructive shape as `upload_granular`. This publish used object-by-object `aws s3 cp`.

⚠ **Two things a consumer could trip on.** (1) `node_id` and node names are byte-identical across the
republish while flavi's sequences changed underneath them — the tree is unchanged and
`node_id = sha256("{analysis}|{name}")[:20]`, so there is no lookup miss to warn anyone; caches must
be invalidated wholesale. (2) Pairwise pair sampling drifted between April 2026 and `ab2c745`
(4/10,000 flavi pairs shared, test pairs ~45-52 % retained), so pairwise objects are not comparable
record-for-record across that boundary — and flavi is now on the far side of it while its two
siblings are not.

⚠ **`len % 3` understates the old damage.** `AJ238799.1` was 1,374 nt — a multiple of 3, so the metric
called it clean — yet it agrees with the corrected sequence only for its first 63 characters, because
66 *interior* gap columns had been deleted and everything after was read in a shifted frame. The
April defect rate for flavi is ≥ 99.85 %, not exactly it.

⚠ **A 14th object went up that I had decided to exclude.** A `sed` meant to drop `auspice.json` from
the publish list failed with "unknown option to `s'" and the script ran unchanged, so the flavi prefix
now holds 14 objects where its siblings hold 13. It is defensible — bac120 prefixes carry
`auspice.json` too, and this one is the labeled tree from the same run — but it was not a decision.
**A failed `sed` in a compound command does not stop the command that follows it.**
**Rayan ratified keeping it** — so the 14th object stays, and a future session should not delete it
to "restore" the 13-object shape.

Registry and `summary.json` needed no change: the registry stores no sequences, and the tree, node
names and train/test split are unchanged; rdrp has never been in `summary.json`. The published
Nextstrain auspice needed no republish either — it was the regeneration's input.

---

### 2026-09-18 (later): `*-untangled` retired, and `summary.json` was ABSENT for bac120, not stale

**Retired `bac120-nt-untangled` + `bac120-aa-untangled`** (3 cyano markers each). Archived to
`s3://pegasus-rayan/archive/auspice_untangled_retired_sep2026/` with a README carrying the full
provenance, each of the 6 verified by streaming back and byte-comparing, then deleted from
Nextstrain; a live listing afterwards shows 0 remaining. **The archived copies are the only ones.**

Checked before deleting, rather than assumed: **no trajectory prefixes on S3, no registry analyses,
no trajectory config blocks** reference them — nothing downstream consumed them.

Two things the retirement turned up:
- **The nt and aa halves are from different generations** (exported 2026-04-11 and 2026-06-06), so
  the tanglegram "pair" was never a controlled comparison — on top of both halves standing on the
  pre-August damaged topology.
- **Their leaf sets are NOT all 2,367.** `CLAUDE.md` had said "leaf sets exactly nt-core ∩ aa-core =
  2,367"; that is true of TIGR00006 only — the three are 2,386 / 2,367 / 2,374. Corrected.
- The aa half was the last place the aa CDS defect lived; it was deliberately left unpatched in the
  28,280-dataset repair because patching a stale tree makes it look current. Retiring it closes that.

**`summary.json`: the note that bac120's entries were "stale" was wrong — there were NONE.** The live
object held 12,507 keys, all `odb-mammalia-nt-full` (12,274) and `card-nt-full` (233), and **zero**
bac120. The Sep-10 publish had correctly refused to replace a 12,507-entry shared file with the run's
own 650-entry one, and the consequence was not a stale bac120 section but no bac120 section at all.

Fixed by **merging rather than replacing**: 12,507 + 650 = **13,157**, with assertions that there
were 0 key collisions and that no pre-existing entry changed value, then verified by reading the
object back from S3 and byte-comparing. Pre-merge copy archived first to
`archive/registry_backup/summary_json_sep2026/`.

A cross-check fell out of it: exactly **572 of the 650** bac120 entries have a live S3 prefix —
matching the published trajectory count precisely, which is independent evidence the merge was
aligned to reality.

⚠ **Still uncovered: `odb-fungi-nt-full` — 1,099 prefixes with no summary entry at all**, plus the 6
small viral sets. Their run data is not on this box.

⚠ Method note: the run's own 650-entry file at `/mnt/raid/traj_integrate/results/summary.json` was
copied out to safety FIRST, because an agent was concurrently running in that same worktree.

---

### 2026-09-18: every aa collection's CDS repaired — 28,280 datasets, 27,397 re-download-verified

The aa CDS coordinate defect, scoped the day before, was repaired across **every remaining
protein-only collection**: `bac120-aa-core` 650, `odb-fungi-aa-core` 1,099, `odb-fungi-aa-full`
1,100, `odb-mammalia-aa-core` 12,274, `odb-mammalia-aa-full` 12,274 — 27,397 datasets, on top of
the 883 (`bac120-aa-full` 650 + `card-aa-core` 233) done on 09-17. Total **28,280**.

**⚠ The scoping was wrong by 2× and it was an omission, not a miscount.** The plan of record listed
~14,000 datasets because the two odb `*-aa-core` collections had been recorded as "unmeasured" — and
they turned out to be the two largest, 13,373 between them, every one broken. *An unmeasured
collection is not a small one by default.* A 15-dataset random sample across the three unfixed
aa-core collections came back 15/15 broken with byte-identical shape to the already-fixed ones.

**Mode split across the 27,397: 18,342 Mode A (CDS deleted) / 9,055 Mode B (silently truncated).**
`odb-mammalia-aa-full` landed on exactly the 8,242 / 4,032 predicted from the sample.

**Method** (`/mnt/raid/cdsfix_aa`, reusable): download → back up to
`archive/phylogenetic_backup/aa_cds_pre_fix_sep2026/` → verify the backup by streaming it back and
byte-comparing → byte-splice the `genome_annotations` value → size-gate with the `memLevel=9`
replica → upload. Three assertions per file (reverse-splice must reproduce the original byte-for-
byte; nothing outside the span moves; the reparsed file differs only at `meta.genome_annotations`),
and preconditions that refuse any shape but the known-bad one, so a surprise fails closed.
Five collections ran concurrently at P=8–16; ~2h45m wall for the patch phase.

**Verification was a full re-download of all 27,397**, not upload exit codes: live bytes == patched
bytes, `end == 3N` re-derived from each live file's own `root_sequence`, every byte outside the
annotation value still == the pre-fix original. **27,397/27,397, 0 failures**, and 0 in both
directions of the set difference against live Nextstrain listings. 17 transient stage failures
(13 download, 4 upload) were retried and re-verified rather than written off; all 17 passed.

Promoted to `CLAUDE.md` open item 1 and `phylogenetic/docs/AUSPICE_ANNOTATION_NOTES.md` §3/§3.1
(which also **retracts** that doc's old "450 of 650 are dropped" line — `% 3` separates the two
failure modes, it does not find correct datasets; no aa dataset was ever right). The same retraction
was applied to `~/odb/phylogenetic/docs/AUSPICE_ANNOTATIONS.md`, which carried the stale figure too.

⚠ Not patched: `bac120-{nt,aa}-untangled` (3+3) — they stand on the damaged pre-August topology and
are slated for rebuild or retirement, so the aa pair still carries the defect.

---

### 2026-09-17: the two derived auspice annotations are now PIPELINE code (odb repo), reproducing the published bytes exactly

The AA mutations and `mlm_*` labels applied 2026-09-16 existed only as a patch over published
data, so the next re-export would have dropped them silently — the `confidence` failure mode again.
Now `rule annotate` in **`~/odb/phylogenetic/Snakefile.export`**. ⚠ **COMMITTED, NOT PUSHED**
(odb `932c5f0`). Full write-up: `~/odb/phylogenetic/docs/AUSPICE_ANNOTATIONS.md`.

⚠ **The code is in odb even though the collections are bac120's** — `~/bac120/phylogenetic/` has
only the core `Snakefile`; the full-CDS chain (`Snakefile.fullcds` → `Snakefile.export`) lives in
odb and is driven against bac120 inputs. Deliberately **not** symlinked into bac120: `trim_alignment.py`
is shared that way and the coupling already cost one incident (push order, or every odb trim job fails).
⚠ **odb's own collections inherit this on their next regeneration** — intended, and fungi/mammalia
have published masks to point at, but an odb re-export must either point `selection_mask_dir` at
prepared `odb-*-nt-full` masks or leave it unset.

**✅ Byte-identical reproduction of the live data**, which was the acceptance bar: cyano
`PF00380.20` on both the labeled-S3 and the Nextstrain surface, a strip-and-rederive round trip on
3 further live datasets (cyano TIGR03654, bacter TIGR00460, actino TIGR00006), and the same again
through Snakemake end to end. `rule export` now writes `export/{marker}.json`; `rule annotate`
writes the published `auspice/{marker}/{marker}.json`, so **the final path is unchanged**.

**The masks are a DECLARED INPUT and the step FAILS CLOSED.** `scripts/prepare_selection_masks.py`
slices the published `derep/bitvectors/` artifacts into one **name-keyed** file per analysis
(`leaf_name, species, eps0.1, eps0.3`), verifying each analysis by **re-packing its columns against
the published `.bitvectors.bin`**: all **572/572** bac120 analyses pass and the totals reproduce the
published figures exactly (species **5,710,703**, ε=0.1 **1,264,041**, ε=0.3 **459,642**).
⚠⚠ **Name-keyed, not bit-packed, on purpose** — the packed bit order is `sorted(leaf_names)` of the
tree the mask was built on, and the exported tree is a SUPERSET (bad-tip QC prunes after export), so
keying on it frame-shifts the whole mask with **no lookup miss to warn anyone**. Name-keying removes
the failure mode rather than guarding against it. Three checks: mask dir without `analysis_template`
→ error at workflow load; mask dir matching **zero** markers → error at workflow load (a typo would
otherwise cost the collection its labels on every marker, silently); a mask naming a leaf the tree
lacks → **error, no output written**. A marker with *no* mask is reported, not fatal (below the
trajectory publish floor ⇒ never in an MLM selection).

**Tests:** `~/odb/phylogenetic/tests/test_annotate_auspice.py`, 22 pass (odb ingest's 14 still pass).
Pins the nucleotide-space CDS, augur's `safe_translate` rule, root-emits-nothing, leaves-only `mlm_*`,
the superset case, the stale-mask refusal, and order-independence of the mask.

⚠ **Found, NOT fixed (both noted in the doc):** the `"OrthoDB Marker Gene Phylogeny"` title fallback
in this same rule, and `bac120-aa-full`'s residue-space CDS (450/650 datasets silently dropped by
Auspice).

### 2026-09-16: bac120-nt-full gains DERIVED aa mutations + `mlm_*` labels; ⚠⚠ the upload ceiling is EXACTLY 20,000,000 B; ⚠ `bac120-aa-full`'s CDS is silently dropped by Auspice

Two additive changes applied to every `bac120-nt-full` artifact in ONE pass per dataset.
**Nothing pre-existing was altered** — asserted per dataset, not sampled.

| surface | n | changes |
|---|---:|---|
| labeled auspice `s3://…/bac120-nt-full-{ph}-{mk}/auspice.json` | **572/572** | aa + `mlm_*` |
| live Nextstrain `bac120-nt-full/{ph}/{mk}` | **644** (was 646; the 2 over the ceiling were patched to S3 and their stale live copies DELETED 2026-09-17, so the collection is uniform) | aa + `mlm_*` on 566, aa-only on 78 |
| S3-only oversize `nt-full_oversize_sep10_2026/` | **4/4** | aa + `mlm_*` |

**0 failures across all three stages.** Verified against FRESH listings, not tallies: all 572 S3
objects grew (raw 1.15-1.36x, none unchanged/smaller/missing); a 100-dataset random live sweep
(seed 2026) returned **100/100 SWEEP-OK**; 18 further S3 objects and all 4 oversize parse-checked.

**⚠⚠ AA MUTATIONS ARE DERIVED FROM EACH TREE'S OWN NUCLEOTIDES, NOT IMPORTED from `bac120-aa-full`.**
Reconstruct node nuc = `root_sequence.nuc` + cumulative branch `nuc` mutations, translate frame 0,
diff parent vs child. Guarantees the two mutation tracks in one file agree — **verified: 0 mismatches
over all 3,327 nodes** of cyano PF00380.20 between "reconstruct from derived aa muts" and "translate
that node's nuc directly". Importing would have been self-contradictory (nt and aa are independent
ASR runs over a shared topology): measured agreement with aa-full is only **81.0 % / 76.6 %**
(excluding X/gap), root proteins 99.28 % identical. **That disagreement is expected, not a bug.**

*Rule adopted, read off `augur/translate.py` — not guessed.* `safe_translate()`: `---`→`-`, any
other untranslatable codon (partial gap, ambiguity)→`X`. `assign_aa_fasta()`: emit at **every**
position where parent≠child, **no** filtering on `X`/`-`. Auspice's `categoriseMutations` buckets
`-` into gaps/undeletions and shows `X` normally (its `N` suppression is `isNuc`-only), so nothing
is hidden. Additions per dataset: `meta.genome_annotations[<marker>]`, `root_sequence[<marker>]`,
`branch_attrs.mutations[<marker>]`. **`branch_attrs.labels.aa` deliberately OMITTED collection-wide**
(Rayan, 2026-09-16): +10.3 % gzipped, display-only, unaffordable where it matters.

⚠ **`start`/`end` MUST be NUCLEOTIDE space (1..3L).** Auspice `cdsFromAnnotation()` computes
`length = end-start+1` and returns `invalidCds` when `length % 3` — it logs a console error and
**silently drops the CDS**; the dataset loads and renders nothing.

**⚠⚠ NEW DEFECT FOUND, NOT FIXED — `bac120-aa-full` declares `end` in RESIDUE space, so Auspice is
dropping its CDS on ~69 % of datasets TODAY.** aa-full sets `end = len(protein)` (e.g. cyano
PF00380.20 `end: 139`), so its CDS survives only when `len(protein) % 3 == 0`. Since
`len(protein) == nuc_len/3`, the condition is `nuc_len % 9 == 0`. Computed exactly over all 650
markers: **450 of 650 (69.2 %) are dropped** — actino 85, bacillota 102, bacter 88, cyano 84,
pseudo 91. Confirmed on 6 live aa-full datasets (2 dropped, 4 fine). **Same class as the tip_label
bug. Scope separately; nothing in aa-full was changed.**

**⚠⚠ THE MASKS DO NOT ALIGN TO THE NEXTSTRAIN TREES — they align to the LABELED trees.** The
bitvector bit order is `sorted(leaf_names)` of the *trajectory-collection* tree; the live Nextstrain
tree for the same marker is a **SUPERSET** (bad-tip QC prunes tips before trajectory generation) —
e.g. pseudo TIGR01391 mask 248,761 vs live 248,832, **71 extra, 0 missing**. Using the Nextstrain
tree's own sorted leaves would have applied a **frame-shifted mask to every pseudo dataset, silently
and undetectably downstream.** Caught only because the code asserted the counts and **failed closed**.
Fix: key on the labeled tree's sorted leaf names (cached during the S3 pass); the **13,179** extra
leaves collection-wide get **no `mlm_*` key at all** — they were never MLM candidates, same reasoning
as internal nodes. ⇒ **"0 unmapped leaves" is true of the labeled trees ONLY.**
✅ Independent confirmation the masks were applied correctly: summed `mlm_kept` over the 572 equals
the published bitvector stats **exactly** — species **5,710,703**, ε=0.1 **1,264,041**, ε=0.3 **459,642**.

**⚠⚠ THE NEXTSTRAIN UPLOAD CEILING IS EXACTLY 20,000,000 BYTES OF GZIPPED BODY.** Bisected with
padded valid datasets (a 413 is non-destructive): **19,998,998 OK / 20,000,998 → 413**. The
documented "~16 MB" was wrong by 25 %, and yesterday's "bounded below at 19.75 MB" is now closed.
⚠ **Gate with a byte-exact replica of the CLI's own compressor, NOT `gzip -c`** — `nextstrain remote
upload` gzips the body itself via `GzipCompressingReader` = `zlib.compressobj(wbits=16+MAX_WBITS,
memLevel=9)`, which is ~2 KB smaller than `gzip -c` at this size. `scratchpad/aaderive/wiresize.py`.

**Size cost, measured over all 650:** gzipped median **2.08 → 2.40 MB**, growth **median 1.263x,
p95 1.449x, max 1.529x**. ⚠ The "+42.5 % median" in the task brief was well above the truth, and
growth is too variable (1.18-1.53x) to predict per dataset — **gate at runtime, never estimate**.
**Only 2 datasets breach**: pseudo `TIGR02432` 15.11→**21.96 MB** and pseudo `TIGR01391` 15.25→**20.60 MB**,
now at `phylogenetic_backup/bac120/nt-full_oversize_aaderive_sep2026/`.
⚠⚠ **Those 2 are STILL LIVE ON NEXTSTRAIN IN PRE-PATCH FORM** — the collection is mixed: 644 patched
+ 2 stale-but-valid. Nothing on the dataset marks the difference. Deleting them is Rayan's call.

**⚠ IN-FRAME STOPS NOW RENDER AS `*` MUTATIONS — a known artifact made publicly legible for the
first time.** Over the 650: **41,886 `*` mutations on 37,560 branches, in 584 of 650 datasets
(89.8 %)**; 12 datasets carry a stop in the ROOT protein (bacillota 10, bacter 2).

| phylum | datasets | aa muts | → `*` | datasets w/ any `*` | root `*` |
|---|---:|---:|---:|---:|---:|
| actino | 127 | 40,285,535 | 3,642 | 121 | 0 |
| bacillota | 151 | 24,821,227 | 15,549 | 120 | 10 |
| bacter | 124 | 18,551,499 | 9,608 | 121 | 2 |
| cyano | 123 | 3,682,940 | 1,330 | 115 | 0 |
| pseudo | 125 | 52,682,577 | 11,757 | 107 | 0 |
| **TOTAL** | **650** | **140,023,778** | **41,886** | **584** | **12** |

Rare in absolute terms (**0.030 %** of mutations; gap 19.30 %, `X` 0.438 %) but near-universal per
dataset. ⚠ Per the 2026-09-08/09 entries bac120's internal stops are **pipeline-introduced, not
biological** (Prodigal-called source CDS cannot carry one), so these are visible artifacts.
**Consumers should be told before they read them as biology.**

**Registry: unaffected, verified rather than assumed.** `build_provenance.py` reads `tree` +
`node_attrs` only, never `branch_attrs`, and `node_id = sha256("{analysis}|{name}")` depends on
neither. **No rebuild needed, no cache invalidation** — unlike the Sept rebuilds, node ids AND
record content are untouched; this is purely additive.

**Backups (taken and verified BEFORE any overwrite).** `s3://pegasus-rayan/archive/auspice_aaderive_backup_sep2026/`:
`labeled/` **572/572**, name+size set difference **0** vs a fresh source listing, 10 random objects
downloaded and parsed; `oversize_sep10_2026/` **4/4** (the sole copy — backed up, re-downloaded,
**parsed and sha256-compared** before overwrite).
⚠ `upload_granular` was never used; only targeted `aws s3 cp` of the single `auspice.json` key, so
the trajectory shards and the 13 `derep/bitvectors/` objects are untouched.

**⚠ OPERATIONAL TRAP THAT COST A RESTART: a Monitor timing out KILLED the stage it had launched.**
Stage B was started with `nohup` from inside a `Monitor` command; when the monitor hit its 1 h
timeout the whole process group died at 82/646, leaving **no failure line and no sentinel** — the
logs just stopped. Relaunched with **`setsid`** (own session) and with stage C chained *inside the
script* rather than from the monitor. ⇒ **Launch long work with `setsid`, chain stages in-script,
and use monitors to REPORT ONLY, never to launch.** Same family as the sentinel-lied lesson.
⚠ Also re-hit the documented `pgrep -f` self-match bug: two waiter loops matched their own command
lines and span forever (exit 144 when killed). Gate on files or explicit PIDs.

Tooling (disposable, scratchpad `aaderive/`): `derive.py` (single-pass patcher, O(mutations) with
undo-on-ascent so memory is O(len+depth)), `verify.py` (additive-only assertions), `wiresize.py`
(exact CLI gzip replica), `aggregate.py`, `w_labeled.sh`/`w_ns.sh`/`w_oversize.sh`/`finalsweep.sh`.
⚠ **These are a post-hoc patch.** To survive the next regeneration, `label_auspice_json.py` in the
trajectories repo needs a generic `--leaf-labels FILE` flag and the export needs to emit the CDS,
or a re-export silently drops both changes — exactly how `confidence` went missing in Sept 2026.

⚠ The ceiling bisection created 9 `bac120-nt-full-pilot/sizeprobe/*` datasets but only **5 ever
existed** — the 4 probes above the ceiling 413'd and were never created. Those 5 were **deleted
2026-09-16** (verified: the collection now holds only the two worked references,
`bac120-nt-full-pilot/{cyano,cyano-aaderive}/PF00380.20`). ✅ **The whole `bac120-nt-full-pilot`
collection was DELETED 2026-09-17** once `bac120-nt-full` was verified to carry the same content
(live check: `mlm_*` keep counts 1,144/160/39 on all 2,475 leaves, CDS 417 = 3x139, 4,503 aa
mutations — matching the pilot exactly, plus `confidence` and `genome_id` which the pilot lacked).
⚠ Any link to a `bac120-nt-full-pilot/...` URL is now dead; the real dataset is
`bac120-nt-full/{short-phylum}/{marker}`.

### 2026-09-15: tip labels were silently broken on ALL 70,027 datasets; ⚠⚠ the 16 MB gzip limit is WRONG

**The bug.** Every published auspice set `meta.display_defaults.tip_label = "genome_id"` while **never
declaring `genome_id` in `meta.colorings`**. Auspice builds its tip-label options from the colorings
list, so an undeclared key resolves to nothing and **no tip labels render — silently, no error**.
Censused, not sampled: all **13,936** S3 files range-read (first 8 KB) — **13,936/13,936** affected,
zero variation. Same on every Nextstrain collection.

**Fixed across 70,027 files** — 56,032 Nextstrain (14 collections) + 13,936 S3 labeled auspice + 59
archive sole-serving copies. **0 unprocessed on every collection, verified against live
`nextstrain remote list`, not against our own tallies.** A single 58-byte insertion
(`,{"key":"genome_id","title":"Genome","type":"categorical"}`) located by bracket-matching, with
`len(new)==len(old)+58` and byte-equality of the remainder asserted BEFORE upload. Backups at
`s3://pegasus-rayan/archive/auspice_tiplabel_backup_sep2026/` (106,025,313,980 B verified both sides)
and `.../_oversize_preedit/` for the 59 sole copies. ⚠ Registry untouched **by proof, not assumption**:
`build_provenance.py` walks `tree` only and never reads `meta`; `node_id` unchanged on 500/500.

⚠⚠ **THE ~16 MB NEXTSTRAIN LIMIT IS WRONG — DO NOT GATE AT 16 MB.** Measured over 56,032 uploads:
**highest SUCCESSFUL upload 19.75 MB gzipped** (`odb-fungi/3482729at4751`), and **not one genuine 413
occurred**. The 2026-09-03 bracketing ("16.37 MB OK, 19.71 MB -> 413") **does not hold today**. A
conservative 16 MB gate initially skipped 11 bac120 nt-core pseudo datasets **that were already live
above it** — i.e. the gate would have left broken exactly the files it was meant to protect. The true
ceiling is still unknown, only bounded **below at 19.75 MB**; bisect it deliberately (a 413 is
non-destructive) rather than guessing. ⚠ Still gate on `gzip -c | wc -c`, never `stat -c%s`.

**Headroom is very unevenly distributed** (gzipped MB): odb-mammalia max **10.66** (p95 <= 2.51, 88 % of
the estate — trivially safe); bac120 max **15.96**; **odb-fungi is the constraint** — `odb-fungi-nt-full`
p95 **15.82**, 66 datasets >15 MB, max 19.61; `odb-fungi-aa-full` 40 >15 MB. Any future addition to
these files should be sized against fungi's upper decile, not bac120's.

⚠ **Transient upload/download failures run 0.66-0.94 % per collection and are INVISIBLE in an OK
tally.** 218 across the odb run; all recovered on retry (`unresolved=0`). At odb scale that was ~360
datasets that would have sat broken behind a clean-looking log. **Always add a retry pass and verify
against the live listing.** Two separate bookkeeping errors in this task's own reporting were caught
only by that external check, never by self-consistent logs.

**⚠ Titles are wrong on 1,300 bac120 datasets** (`bac120-aa-full` 650 + `bac120-nt-full` 650, plus 572
labeled S3 + 4 oversize): they carry `"OrthoDB Marker Gene Phylogeny"`. The pattern is exact — **every
`*-full` collection carries the odb title, every `*-core` a correct per-marker one** — because
`~/odb/phylogenetic/Snakefile.export` (the full-CDS exporter) passes `--auspice-config` but **no
`--title`**, so `augur export` falls back to the title in the resolved `defaults/auspice_config.json`,
which for these runs was odb's (`"OrthoDB Marker Gene Phylogeny"`). Both *core* Snakefiles pass
`--title` explicitly (`bac120/phylogenetic/Snakefile:603`), which is why every `*-core` dataset is
correct. ⚠ The fix belongs in `Snakefile.export`, **NOT** in `Snakefile.fullcds` — that file contains
no title at all. NOT fixed; scoped only.
⚠ Separately, `odb-fungi` nt-core is **internally inconsistent**: 199 of 1,120 carry the odb title,
921 per-marker — a different defect, suggesting those 199 came from another export run.

### 2026-09-15: bac120-nt-full carries NO amino-acid mutations; aa-full is node-for-node joinable

Nextstrain shows "no amino-acid mutations" on every nt tree branch. Cause: nt-full's
`genome_annotations` declares only `{"nuc": ..., "type": "source"}` — a **source** feature, not a CDS —
and `branch_attrs.mutations` carries only `nuc`. Auspice **never translates**; it renders
`branch_attrs.mutations[gene]` verbatim, so with no CDS there is nothing to show.

**`bac120-aa-full` IS node-for-node joinable with `bac120-nt-full`** — measured on all 572 published
analyses, not sampled: node counts equal, node NAME SETS identical (0 nt-only, 0 aa-only), **preorder
traversal order identical**, `len(root_sequence.nuc) == 3 * len(protein)` and `% 3 == 0` on **572/572**.
55,053,519 nodes matched 1:1. Coverage reconciles at 650/650 with the same 78 `<100`-tip markers
filtered on both sides. ⚠ **The labeled auspice is a STRICT SUBSET of the exported one** (median 9
nodes smaller, max 155) because bad-tip QC prunes after export — a join onto labeled files must
tolerate **extra** aa nodes, never missing ones. Compare exported-with-exported or the delta looks
like a correspondence failure.
⚠ **Node names and traversal order are GENERATION-STABLE; alignment width is NOT** — cyano PF00380.20
is 417 nt live vs **423** in the Sept tarballs, because the defect-B flank fix moved it. The tarball
pair is internally consistent (423 = 3x141), so a tarball-based measurement gives the right answer
about the **wrong generation**.

⚠⚠ **But the two collections' mutations DISAGREE, so do not merge aa-full's into nt-full naively.**
Over 625,941 branches / 753,124 AA mutations (15 markers, all 5 phyla): **18.4 %** of aa-full's AA
mutations are **not implied** by the nuc mutations on the same branch, **20.9 %** of implied AA changes
are absent from aa-full, and only **55.4 %** of branches agree exactly. The **states** agree at
**99.83 %** of residues — what differs is *which branch* a substitution is placed on, the expected
signature of two independent ASR runs over a shared topology. ⇒ Importing would put two mutually
contradictory mutation tracks in one file with nothing marking it. **Deriving AA mutations from the nt
tree's own sequences is the self-consistent option**, and that machinery already exists as a byproduct
of this measurement.

⚠ **If you ever add a CDS: `start`/`end` MUST be in NUCLEOTIDE space (1..3L), not residue space.**
From Auspice source: if `(end-start+1) % 3 != 0` it logs a warning and **silently drops the CDS** —
the dataset still loads and renders nothing. `type` is never read (the parser is positional:
`key === 'nuc'` is the genome, everything else is a CDS); `strand` IS required.

⚠ **`bac120-{nt,aa}-untangled`** (3 markers each, cyano) are a **tanglegram pair** — leaf sets measured
as exactly nt-core ∩ aa-core (2,367), identical in both. Built from the **checkM** repo, dated
2026-04-11 / 2026-06-06 ⇒ **they predate the August aa-core trim fix and stand on the damaged
topology.** Fixed for tip labels, but stale. Rebuild or retire.

### 2026-09-10: ✅ bac120 DEFECT-B REBUILD PUBLISHED — nt-full + aa-full replaced in place

The flank defect (**B**) is gone from every live bac120 full-CDS artifact. Built from odb
`fix/ingest-model-selection-and-flank` (`4a68bc5`) with `fullcds_keep_overhangs=true` and
`fullcds_floor_frac=0.02`; trajectories from the `integrate/trunc-codon` worktree (`ab2c745`),
`codon_trim: true`, `--max-divergence 1.0 --min-nodes 3`. No tree rebuild (aa-core topology reused).

| layer | before | after (verified from a FRESH listing) |
|---|---|---|
| `bac120-nt-full` auspice (Nextstrain) | 650 | **646** + 4 S3-only |
| `bac120-aa-full` auspice (Nextstrain) | **658** | **650** |
| `bac120-nt-full` trajectories (S3) | 572 prefixes / 14,832 obj | **572 / 13,658 obj, 68.0 GB** |
| provenance registry | 14,174 analyses / 105,455,432 rec | **identical counts, bac120 records replaced** |

**Measured effect (three-frame test read off the ALIGNED string).** Paired on the same 22 markers,
published vs rebuilt emitted records: **17.06 % -> 1.43 % corrupted (11.9x)**, 19/22 improved.
Over 280 markers of rebuilt records: mean **2.02 %**, median 0.39 %, **tips 0.00 %**, off-frame
**0.00 %**. Ancestral over the 572 publishable markers: mean **0.79 %**. AA (three-frame does not
apply to protein): the decisive check is reconstructed-protein length vs the genome's own protein —
published inflated **96.2 % of tips** (median +23 residues, max +385); rebuilt inflates **0.00 %,
max 0.00 %, across all 650 markers in all five phyla**. Source-anchored NT check: 0.0 % of tips
carry extra bases. The 146-nt shared-prefix artifact is gone (cyano TIGR02012: 52 -> 944 distinct
prefixes; most common now 46 tips and starts with a real ATG).

⚠ **Cost of `floor_frac=0.02`, measured:** the MEDIAN tip loses **0 %** of its own CDS (p90 0.5-0.7 %,
only 1.3-1.8 % of tips lose >5 %). A probe at `floor_frac=0.0` gave byte-identical corruption on all
3 cyano test markers ⇒ **`--keep-overhangs` carries essentially all of the fix**; the floor only buys
alignment width and TreeTime memory.

**⚠⚠ CORRECTION — the "S3-only" split recorded in the 2026-09-03/04 entries was STALE.** Those said
nt-full 546 + 104 and aa-full 552 + 98. The 2026-09-06 re-upload (which fixed the raw-size gating
bug) had already restored the oversize datasets to Nextstrain, so the true live counts before this
publish were **650 nt-full and 658 aa-full**. Verified by `nextstrain remote list`, not inferred.
⇒ **Read counts back from a live listing; do not trust the split recorded here.** Applying the
correct `gzip -c | wc -c` gate to the rebuilt files yields only **4** oversize datasets, all nt-full
(actino TIGR02397 18.40 MB, pseudo TIGR00487 17.39, pseudo TIGR02386 18.36, pseudo TIGR02397 21.54),
now at `phylogenetic_backup/bac120/nt-full_oversize_sep10_2026/`. aa-full has **zero** oversize.
⚠ Rebuilt files are NOT systematically smaller — on identical datasets they are 0.97-1.08x.

**⚠ COVERAGE DELIBERATELY DROPPED (Rayan, 2026-09-10): 11 datasets over 8 markers, DELETED.**
nt-full `bacillota/{TIGR00020,TIGR00362,TIGR00398}` and aa-full those 3 plus
`pseudo/{TIGR00194,TIGR00344,TIGR00459,TIGR00460,TIGR00928}`. These are exactly the outstanding
regressions of the Aug aa-core rebuild — **verified to have no corrected aa-core tree** (the fixed
tree tarball holds exactly 650: 123/124/127/151/125), so they stood on the damaged topology and
could not be rebuilt. Deleting them avoids a mixed collection with nothing on the dataset marking
the difference. **This is dropped coverage, not attrition.** Recoverable from
`phylogenetic_backup/bac120/stale_no_corrected_tree_sep10_2026{.tar.zst,/}` (11 raw JSONs + tarball,
verified by streaming back = 11 members). ⚠ They were **NOT** in the Sept auspice tarballs (those
hold exactly the 650 rebuildable markers) — captured fresh from Nextstrain before deletion.

**⚠ `confidence` — BRANCH SUPPORT, NOT TRAIT CONFIDENCE. Dropped by this publish, then RESTORED the
same day. ✅ Live now.** Recorded in full because the drop was decided on a wrong description and a
future session must not re-derive it.

*What it is.* A **top-level auspice coloring** (`meta.colorings` = `gt, phylum, confidence`) holding
the **phylogenetic branch support of each internal split**, carried from the tree builder through
refine/export. Measured on pseudo `PF00380.20`: present on **0.0 % of tips** and 70.6 % of internal
nodes, values spanning **0.0-1.0, median 0.803, mean 0.658, 16.4 % exactly 0.0, only 1.8 % exactly
1.0**. The `phylum` attribute is `{"value": "Pseudomonadota"}` with **no nested confidence**.
⚠⚠ **Do NOT repeat the reasoning "bac120 workspaces are single-phylum, so the mugration model has
one state and confidence is trivially 1.0 and carries no information."** It is **wrong on both
halves** — not a trait posterior, and not constant. It distinguishes a well-supported split from an
unresolved one. The field was briefly dropped on exactly that mistaken description; once measured,
the decision was reversed and the values were restored.

*Scope, measured against the registry backup — not sampled.* In the pre-publish registry
**18,732,578 records over 14,012 analyses** carried it, across every collection (odb-mammalia
6,847,895 / odb-fungi 6,617,571 / bac120-nt-full 5,087,138 / card 179,974). bac120's share is
**5,087,138 records over 536 analyses**, and **all 536 sit inside the 572 rebuilt** (0 outside; 36
of the 572 never had it) ⇒ the loss was caused by this publish, not inherited. Other collections
were never touched.

*How it was restored.* A **keyed join on node name** against the Sept generation
(`*_auspice_fixed_sep2026.tar.zst`), which still carried the values — no re-export, no rebuild. The
key was verified rather than assumed: on cyano nt+aa the node-name sets are **identical**
(455,196 = 455,196, zero mismatches on 246 datasets). Applied to all **1,300** exported datasets
(10,181,986 values joined, **0 missed**) and to the **572** labeled `results/<analysis>/auspice.json`
copies that feed the registry (**5,087,138 joined**, exactly the old registry population; 2,984
source values fell on tips the bad-tip QC prunes, which is why the labeled copies are ~5 nodes
smaller per marker). The registry was then **rebuilt from the corrected labeled auspice** rather
than patched independently, so the served artifact and the registry agree by construction.
⚠ The re-upload rewrote every dataset with compact JSON separators, so **file bytes changed on all
1,296** — the gzip gate was re-run and the split is **unchanged** (646 nt-full + 4 oversize, 650
aa-full, same four datasets).

*⚠ The durable lesson, which stands regardless of the reversal.* `branch_lengths.json` /
`traits.json` / `colors.tsv` were **never backed up**, so the export scaffold had to be
reconstructed from published auspice (`scaffold_from_auspice.py`). It reproduces `div` exactly but
carried no `confidence`, which is how the field went missing in the first place. **Back up
refine/export intermediates, not only the auspice.** Here the gap was recoverable only because the
previous generation's auspice still held the values; on a collection whose trait is *informative*
the same gap would destroy the trait with nothing to join against.

**⚠⚠ FOR ANYONE CONSUMING `node_id`: invalidate caches WHOLESALE, never merge.** Measured on
bac120-nt-full: the node_id SET is **byte-identical** (per-analysis: 0 old-only, 0 new-only) and
`parent_node_id`/`depth` are largely unchanged, because the topology was reused. What moved is
record CONTENT — `confidence` (dropped) and `train_test` (a small number of nodes flip, e.g. 2/3327
on cyano PF00380.20) — plus **every emitted SEQUENCE**, which `codon_trim` re-cuts by construction.
⇒ **Same id, same name, different data, and NO lookup miss to warn you.** A stale
`node_id -> sequence` cache silently serves the flank-damaged sequence.

**Registry method (no full rebuild was possible).** `build_provenance.py` writes a fresh file from
the trees it is given and has **no merge mode**, and a full rebuild would need labeled auspice for
all 14,174 analyses (odb-mammalia's 12,265 are not on disk). So: built 572 bac120 trees
(**55,033,419 nodes**), then streamed the old registry dropping every
`"analysis": "bac120-nt-full-` line and appended the new ones. Verified by CONTENT, not size:
14,174 analyses and 105,455,432 records both before and after, analysis-set difference 0 both
directions, per-family counts unchanged (odb-mammalia 17,988,371 / odb-fungi 31,898,515 /
card 487,410 / other 47,717), and re-streamed from S3 after upload = 105,455,432 lines.
⚠ The new file is **1.94 GB vs 2.46 GB** purely from `zstd -19` — **a size check would have
misfired**, exactly as warned. Registry vs S3 set-equality: the only difference is **`spike-lg`**
(on S3, no auspice.json ⇒ not registrable), the known documented gap. Predecessor at
`archive/registry_backup/provenance_preflank_sep10_2026.ndjson.zst`.

**⚠ CORRECTION — `branches.tsv` does NOT exist at any live `bac120-nt-full` prefix** (0 of 14,832
objects). The anticipated "existing prefixes have it, regenerated ones won't" inconsistency **does
not arise** for this collection; that was true of the retired nt-core prefixes. Nothing was added,
consistent with trvrb closing PR #3 and stripping the same commit from PR #9 twice.
⚠ **`upload_granular` also drops `.trajectories.done`/`.pairwise.done`** — it deletes the prefix and
re-uploads only `*.tar.zst` + `auspice.json`, so 1,144 sentinel objects that were live are now gone.
Harmless (snakemake sentinels, not consumer artifacts) but it is why live went 14,832 -> 13,658.
⚠ **13 objects under `trajectories/derep/bitvectors/` carry `bac120-nt-full` in their FILENAME** but
are not trajectory prefixes — a naive `--include "bac120-nt-full*"` on a destructive upload would
catch them. They were preserved (verified 13 after). They also remain VALID: the rebuild reuses the
topology and tip-count delta is 0, so the leaf sets they index are unchanged.
⚠ **The shared `summary.json` was NOT updated** — `upload-to-s3.py`'s refuse-to-shrink guard fired
correctly (local 650 < 12,507 on S3) and `--force` was deliberately not passed, since forcing would
have discarded 11,857 other collections' entries. **bac120's entries in `summary.json` are now
stale** — a follow-up, and it needs a cross-collection rebuild, not a bac120 run.

**Backups taken and verified BEFORE anything was overwritten** (order: back up -> verify -> replace):
the 572 live trajectory prefixes -> `trajectories_backup/bac120/ntfull_sep2026/`, verified
**14,832 objects / 81,494,309,605 bytes / 572 prefixes with a per-object name+size set difference of
0** (this collection had NO prior backup — `trajectories_backup/bac120/` held only Apr-2026 and the
retired nt-core); the registry; the 202 oversize datasets; and the 10 Sept auspice tarballs
re-verified by **streaming back and counting members** (650 nt + 650 aa).

### 2026-09-10→14 (odb): fungi RE-INGEST RUNNING with fix C; mammalia COSTED (~16.7 core-h/genome); compleasm intermediates archived

→ **Moved out of this repo.** Full entry, verbatim, at **`~/odb/docs/REINGEST.md`**. It holds the
fungi cost model (1.05 → 1.218 core-h/genome, the 8×4 → 24×4 resize), the mammalia costing
(16.7 core-h/genome, 19,163 core-h, memory-capped at ~6 workers), the withdrawn "120× discrepancy"
parse error, the compleasm-intermediate archive design, and the failed-download resume bug.
Durable cross-project lessons promoted to `CLAUDE.md`: CPU vs memory oversubscription, the
four-instance measurement-discipline list, and the S3 `StorageClass`-is-`None` trap.

### 2026-09-09: ✅ DEFECTS B AND C ARE FIXED IN CODE AND VERIFIED; A needs no code. Rebuilds NOT started
Committed on odb branch **`fix/ingest-model-selection-and-flank`** (`4a68bc5`, NOT pushed, no PR):
`ingest/scripts/collect_compleasm.py`, `phylogenetic/Snakefile.fullcds`, and a new
`ingest/tests/test_collect_compleasm.py` (7 tests, the repo's first). Nothing has been rebuilt or
republished — the published collections still carry all three defects.

**⚠⚠ TWO CORRECTIONS TO THE 2026-09-08 ENTRY ABOVE.**
1. **`FLOOR` defaults to 15, not 2.** The `floor=2` in that entry is only the small-marker branch
   (`[ "$n" -lt 30 ] && floor=2`). Everything written as "`floor`-2" meant floor-15. The mechanism
   is unchanged but the number was wrong, and 15 is *worse*, not better: it is an ABSOLUTE count,
   so it is 0.6 % occupancy at cyano's 2,475 tips and **0.006 % at pseudomonadota's 249k**.
2. **⚠⚠ THE ROOT CAUSE WAS INCOMPLETE, AND THE MISSING HALF IS THE ACTUAL FIX.** The old entry
   blamed the surviving sparse columns alone. Measured directly: **TreeTime fills terminal gaps
   unless told not to, and it fills them ASYMMETRICALLY — tips get `N`, internal nodes get real
   ACGT.** A tip therefore records *no mutation* across its own overhang, so anything that
   rebuilds a tip as root+mutations (auspice export, the trajectory pipeline) hands it **the
   ROOT's bases** there. That is exactly why three unrelated cyano genomes shared a
   byte-identical 146-nt prefix found in none of their source CDS. **The one-line fix is
   `treetime ancestral --keep-overhangs`.**

**Measured on cyano TIGR02012** (2,475 tips, real corrected aa-core tree from
`bac120_aacore_fixed_trees_aug2026.tar.zst`, source CDS from `cyano_markers.tar.gz`, rebuilt
through the real translate -> FAMSA -> pal2nal -> floor -> TreeTime chain). Internal nodes with no
reading frame free of internal stops:

| floor | terminal gaps | internal corrupted |
|---|---|---:|
| 15 (as shipped) | **filled (shipped)** | **85.20 %** |
| 15 | `--keep-overhangs` | **0.46 %** |
| 2 % occupancy | filled | 1.11 % |
| 2 % occupancy | `--keep-overhangs` | **0.46 %** |

⇒ **the flag carries almost all of it (185x); the floor is a distant second and mostly buys
alignment width and TreeTime memory.** Neutral on an already-clean marker (TIGR03654 0.41 ->
0.66 %). ⚠ **Tips measure 0.00 % corrupted in ALL FOUR configurations** — because the metric skips
`N` codons. Do NOT read that as "tips are fine": the tip damage is inflicted *downstream*, when a
consumer resolves those `N`s to the root's bases. Verified end-to-end through the real Snakefile.

**Fix B shipped as two knobs**, both in `Snakefile.fullcds`:
- `fullcds_keep_overhangs` (**default true**) -> `--keep-overhangs`. This is the correctness fix.
- `fullcds_floor_frac` (**default 0.0 = byte-identical to the old behaviour**) -> effective floor
  `max(FLOOR, ceil(frac * n_seqs))`. At 2 % the MEDIAN tip loses **zero** real columns; the loss
  falls on the long-tail sequences that created the sparse columns in the first place.

**Fix C — matching on `Target` == `Best gene`.** miniprot writes `Target=<variant>` on every mRNA;
compleasm's `full_table.tsv` col 11 names the variant it scored best. Same namespace, so match on
those and skip coordinates entirely. On the 3 surviving fungi genomes this resolves **100 % of
markers uniquely — 0 overlap fallback, 0 unmatched, no marker lost**, and cuts internal stops
**7.6/9.4/15.8 % -> 2.0/3.1/4.3 %**. Overlap survives only when `Best gene` is absent from the GFF
and now ranks by miniprot `Identity`, never by span. Per-genome match provenance is now printed,
so a silent fallback cannot hide the way the dead exact-match did.

**⚠⚠ THE BLOCKER NOBODY HAS COSTED: applying fix C REQUIRES RE-RUNNING COMPLEASM FROM GENOMES.**
`s3://pegasus-rayan/archive/ingest_backup/{fungi,mammalia}/` holds only `*_markers.tar.zst` — the
**already-collected, already-defective** output. The compleasm outputs (`miniprot_output.gff`,
`full_table.tsv`) and the genomes were reclaimed; **exactly 3 fungi genomes survive**, in
`~/odb/ingest/results/compleasm/fungi/`. So odb's rebuild starts at *genome download*, not at
collection: ~813 mammalian genomes (~3 Gbp each) and ~22k fungal genomes, then miniprot on every
one, then aa-core trees (the multi-day step), then fullcds, export, trajectories, registry.
⇒ **odb is a multi-week, multi-TB job.** Do not start it casually.

**⚠⚠ CORRECTIONS TO THE PARAGRAPH ABOVE (measured 2026-09-09, later the same day). Its
conclusion "do not start casually" stands; three of its supporting facts do not.**

1. **"~813 mammalian genomes" is wrong — 813 is the mean TIPS PER MARKER, not a genome count.**
   The real corpus is **1,163 mammalia genomes** (the original run's own `accession_list.txt`
   says 1,159; the union of `metadata.tsv` `genome_id` columns across all 12,276 markers says
   1,163) and **24,502 fungi genomes**, not "~22k". A marker averages 813 of the 1,163 because
   compleasm calls it Single-and-frameshift-free in only ~70 % of genomes.
2. **⚠⚠ "multi-TB" is wrong, and it misdescribes the shape of the job.** odb ingest does not run
   `download_all → extract_all → collect_all`; it runs **`rule stream_all` →
   `ingest/scripts/stream_genomes.py`**, which fuses download → compleasm → gffread → collect →
   **delete**, one genome at a time, across N worker threads. Only one genome per worker is ever
   on disk. The 24,518-genome fungi run left behind a marker tree measured in GB. **Disk is a
   non-issue (`/mnt/raid` has 4.6 TB free); the cost is CPU-time.** Budget cores, not terabytes.
3. **The fix reaches that path, but its verification did not.** `stream_genomes.py` imports
   `match_markers_to_cds` from `collect_compleasm`, so fix C applies — but it called the matcher
   **without a stats dict**, so the `matched_by_target`/`matched_by_overlap`/`unmatched` counters
   were computed and discarded on the only path a production ingest runs. Fixed in odb `e869bc1`
   (same branch, unpushed): every genome now prints its own match provenance.

**✅ AND THE GENOMES ARE RE-DOWNLOADABLE — the accession manifests are not lost.** This was the
open risk that would have changed the whole plan, and it did not materialise:
- The **mammalia tarball carries the original run's own records**: `mammalia/accession_list.txt`
  (1,159 accessions), `mammalia/logs/stream.log`, `stream_processed.log`, the two retry logs, and
  three `stream_stats*.txt` (10 workers × 10 threads; 1,082 + 62 + 4 successes). Copied out to
  `/mnt/raid/odb_ingest_backup_sep2026/original_mammalia_run_logs/`. ⚠ `stream.log` records only
  download progress — compleasm's stdout is captured and dropped — so it gives **no per-genome
  timing**. ⇒ mammalia was costed by a fresh pilot instead; see the 2026-09-10→14 entry.
- Both manifests are independently reconstructible from the tarballs' `metadata.tsv` columns.
- **Checked against NCBI today**: mammalia 1,149 / 1,163 still at the exact version, 12 superseded,
  **2 gone**; fungi 24,435 / 24,502 exact, 65 superseded, **2 gone**. ⇒ **99.8 % recoverable.**

**⚠ Cost: fungi is anchored, mammalia is NOT.** The fungi figure is historical fact, not an
estimate — `~/odb/LOCAL-CLAUDE.md` records **~25 days wall** for 24,518 genomes at 20 workers ×
4 threads (80 cores), across 3 runs, 23 permanent NCBI failures. Downloads total ~880 Gbp of
assembly ≈ 260 GB of transfer. With trees (~1-2 d), fullcds aa+nt **run concurrently** (17.5 h)
and export+trajectories (~1 d), **fungi is ~4 weeks end to end**.
⚠⚠ **EVERYTHING THIS PARAGRAPH USED TO SAY ABOUT MAMMALIA'S COST IS WITHDRAWN (2026-09-14).** It
recorded a discarded contended pilot, a "~175 h/genome" projection, a ~40x disagreement with the
historical record, and an instruction to re-run the pilot on an idle box. **The disagreement never
existed** — it was a misread of miniprot's per-batch `mapped N sequences` line. Mammalia is now
**costed at ~16.7 core-h/genome, 19,163 core-h total, memory-capped at ~6 workers**; see the
2026-09-10→14 (odb) entry, which is the only live account. Download is not the bottleneck
(2,604 Gbp ≈ 780 GB; one genome fetched in 63 s).

**✅ Fix C re-verified independently 2026-09-09** on the 3 surviving fungi genomes through the real
`parse_full_table → match_markers_to_cds` chain (`/mnt/raid/odb_ingest_backup_sep2026/collect_check.py`):
**2,566/2,566 markers matched by `Best gene`, 0 overlap fallback, 0 unmatched, no marker lost**;
internal stops 2.0/3.1/4.3 % as the commit claims, and **no-clean-frame 3.0 % against the 23.2 %
fungi population census — a 7.7x reduction**. ⚠ 3 genomes: a mechanism check, not a population
estimate.

**Backup state (Phase 0 complete).** `/mnt/raid/odb_ingest_backup_sep2026/` holds
`odb_ingest_results_sep2026.tar.zst` (242 MiB, **verified by decompressing and counting: 6,259
members, all 6 `full_table.tsv`/`miniprot_output.gff` present**) — the only compleasm output that
exists anywhere — plus both accession manifests, the recovered original run logs, and the pilot
logs. The two S3 marker tarballs were verified the same way (stream back, count members):
mammalia **36,846 members / 12,276 markers**, fungi **3,369 / 1,122**. ⚠ The validation tarball is
**local only** — an S3 copy was proposed and is awaiting Rayan's go-ahead.

**bac120 by contrast is cheap and unblocked** — it needs **B only** (its Prodigal ingest measured
0.0 % broken, and C is odb-only), and **no tree rebuild** (topology is hmmalign aa-core, upstream
of the floor). Everything required is on S3 and totals **~5 GB**: the five
`*_markers*.tar.{gz,zst}` (cyano 55 MB, bacter 533 MB, actino_only 692 MB, bacillota 1.75 GB,
pseudo_only 1.74 GB) + `bac120_aacore_fixed_trees_aug2026.tar.zst` (175 MB). ⚠ Use the
`*_markers_only.*` variants for actino/pseudo — the full ones are **250 GB and 398 GB**.
⇒ re-floor -> ancestral -> export -> trajectories, ~1.5 days. ✅ **DONE AND PUBLISHED 2026-09-10 — see that entry.**

**Defect A needs no code.** Verified this session: `integrate/trunc-codon` (head `ab2c745`) carries
both `codon_trim` and divergence truncation; `main` carries **neither** (0 references to either in
`scripts/trajectory.py`). ⚠ `~/trajectories` is checked out on `feat/divergence-truncation`, NOT on
the integration branch. **Any regeneration must explicitly check out `integrate/trunc-codon`.**
(The `/mnt/raid/traj_integrate` worktree was reclaimed on 2026-09-09 and RE-CREATED the same day; it
is live at `ab2c745` and is what the Sep-10 rebuild ran from.)

⚠ **`augur ancestral` has the same `--keep-overhangs` default**, and it is what the *core* (aa/nt)
rules in both `bac120/phylogenetic/Snakefile` and `odb/phylogenetic/Snakefile` call. Deliberately
NOT changed — out of scope for B, and it would move published aa-core/nt-core output. But
bac120 nt-core's retired 76.2 % corruption is very likely the same mechanism, and any future
core-representation rebuild should set the flag.

### 2026-09-08: ⚠ Sanjay's frameshift thread RE-MEASURED on the rebuilt data — bac120 fixed, rdrp is not
Resurrected the Slack thread (Sanjay 2026-05, internal stops + frameshifts in spike-xs/rdrp/cytb).
Measured the **live** collections with the three-frame test read off the **aligned** string
(a codon containing a gap is skipped). 40 of 572 bac120 markers, 8/phylum, seed 99,
`forwards-train-000`, 496,142 records; all 6 viral sets. Scripts were disposable (scratchpad).

**bac120 nt-full + `codon_trim` vs the retired nt-core — the campaign delivered:**

| metric | nt-core (retired) | nt-full + codon_trim (live) |
|---|---:|---:|
| off-frame (`len % 3 != 0`) | 62.9 % | **0.00 %** (40/40 markers) |
| corrupted (three-frame) | 76.2 % mean / 80.5 % med | **20.6 % mean / 13.3 % med** |
| markers < 10 % corrupted | 1 of 44 | **19 of 40** (14 under 5 %) |

Per phylum (mean corrupted): actino 4.3 · pseudo 17.3 · bacter 21.8 · bacillota 21.9 · **cyano 37.8**.
Range 0.07-94.1 %, sd 23.7. ⇒ **the collection is now triageable by marker**, which nt-core never was.

**⚠ The residual 20.6 % is STOPS, not frame, and it is NOT the tree inference.**
Pooled **tips 18.4 % (2,938/16,000) vs internal 20.8 % (99,938/480,142)** — 2.4 points apart.
Independently replicates the r=0.90 leaves-vs-internal result in `ANCESTRAL_ASR_NOTES.md` on a
third collection. Rayan's and Trevor's original guesses in the thread (ancestral imputation /
"overly simple ancestral state reconstruction") are **not** the cause; the cause was
`trim_path_gaps` dropping a non-×3 column set per trajectory, i.e. the trajectories repo.

**⚠⚠ NEW, and it changes how consumers must read these records: `codon_trim` fixed the COLUMN
MASK, not the individual gap runs.** Partial-gap ("mixed") codons persist at a mean **44.3 per
1,000 codons** (median 13.2, max 472). Gap-run lengths mod 3 are ~55 %/37 %/8 % for 1/2/0 in the
bad markers, and **tips and internal nodes have near-identical distributions** ⇒ TreeTime emits
isolated single-base gaps into tip rows too, exactly as recorded 2026-08-29.
⇒ **Degapping then translating REINTRODUCES frameshifts that are not in the data.** Read codons
column-wise off the aligned string. This is the likely explanation for part of what Sanjay saw
(his method: first ATG, then translate).

**Viral sets — measured on the identical metric, none were ever regenerated:**

| dataset | corrupted | `len%3!=0` | note |
|---|---:|---:|---|
| `spike-lg` | **0.00 %** | 0.00 % | ✅ Trevor's Viridian swap WORKED — gapless, in frame, zero stops |
| `flu-h3-xs` | **0.00 %** | 0.00 % | clean |
| `n450-xs` | **0.00 %** | 0.00 % | clean |
| `rdrp-paramyxoviridae-xs` | 32.0 % | 0.00 % | stop burden only |
| `rdrp-picornaviridae-xs` | 36.3 % | 0.00 % | stop burden only, 0 mixed codons |
| `rdrp-flaviviridae-xs` | 50.3 % | **99.85 %** | ⚠ full `trim_path_gaps` defect, unfixed |

- **`spike-xs` no longer exists** — the dataset Sanjay originally flagged was dropped, and
  `cytb-xs` is off S3 entirely (consistent with the registry note).
- ⇒ **rdrp is the ONLY collection still carrying the defect.** Regeneration is cheap (trees are
  unchanged; trajectory generation is hours) but needs `integrate/trunc-codon` — `main` has
  neither PR #1 nor PR #12, so a regen from `main` reproduces the defect.

**⚠⚠ ROOT-CAUSED 2026-09-08 (same session, supersedes the "residual is real biology" reading
above): the residual 20.6 % is a SPARSE-FLANK IMPUTATION artifact, and ~none of it is biological.**

> ✅ **APPROVED FOR FIX (Rayan, 2026-09-09) — supersedes the 2026-09-08 deferral.** The earlier
> ⛔ "not being fixed" decision applied when this looked like a bac120-only cosmetic residual; the
> odb ingest root-cause (below) changed the picture. **Both defect B (this one, the imputed flank)
> and defect C (odb `collect_compleasm.py`) are now to be fixed.** The historical deferral is kept
> only so the reversal is legible — do not treat it as current.

**⚠⚠ THREE DISTINCT DEFECTS HAVE BEEN CONFLATED AS "the frameshift problem". Each needs a
different fix and NONE fixes another. Read this before planning any rebuild:**

| | defect | lives in | state as of 2026-09-09 |
|---|---|---|---|
| **A** | `trim_path_gaps` drops a non-x3 column set per trajectory | trajectories repo | fixed **in published bac120/odb/card data only** — see the trap below |
| **B** | TreeTime fills terminal gaps; sparse flank columns survive the occupancy floor | `Snakefile.fullcds` | ✅ **FIXED 2026-09-09**; **bac120 REBUILT AND PUBLISHED 2026-09-10** (nt-full + aa-full). odb still carries it — subsumed by C there |
| **C** | marker->CDS matching picks the wrong gene model | odb `collect_compleasm.py` | live in all odb collections; **dominant defect there** |

Severity ranks **C > A > B**.

**⚠⚠ THE TRAP ON A — it is NOT fixed in the codebase.** `codon_trim` and divergence truncation
live on the LOCAL branch `integrate/trunc-codon` (PRs #1 and #12 both still OPEN, `main` has
neither). The published collections are clean only because they were generated from that branch.
**Any regeneration for B or C MUST be run from `integrate/trunc-codon`, or defect A returns
silently.** ⚠ And **rdrp was never regenerated at all** — `rdrp-flaviviridae-xs` is still 99.85 %
off-frame. It is the cheapest outstanding fix (trees unchanged; regeneration is hours).

**SEQUENCING — this is two rebuilds, not four:**
1. **odb: C subsumes B.** C is an ingest fix, so everything downstream moves anyway, and B's stage
   (floor -> ancestral -> export -> trajectories) is strictly downstream of ingest. Fix
   `match_markers_to_cds` **and** the occupancy floor, then rebuild **once**. Expensive: full
   re-ingest of mammalia (12,276) + fungi (1,122).
2. **bac120: B only.** C is odb-only — bac120 ingest is GTDB-Tk/Prodigal, not compleasm. And the
   floor fix does **not** require a tree rebuild: bac120 topology comes from hmmalign-based
   aa-core, which is upstream of the floor. So re-floor -> ancestral -> export -> trajectories.
⚠ Both rebuilds move `node_id`s ⇒ the provenance registry must be rebuilt in the same window, and
July/Sep caches invalidated WHOLESALE (see the START HERE warning).

Traced end-to-end on cyano TIGR02012 (94.1 % corrupted, the worst in the sample):
1. **The source CDS is clean.** All 124 cyano markers, **289,445 records: 0 internal stops, 0
   off-frame.** ⚠ And this is true *by construction* — the source is Prodigal's
   `{genome}_protein.fna` gene calls (`ingest/scripts/collect_markers.py:170`), and Prodigal only
   emits called ORFs, so a source CDS **cannot** carry an internal stop. A real nonsense mutation
   shows up as a short/absent marker, never as an internal stop. ⇒ **every internal stop in the
   published data is pipeline-introduced.** This is the strongest form of the claim and it is free.
2. **The flank columns come from a 1-3 % long tail.** cyano TIGR02012 source lengths: p50 1,083 nt,
   p99 1,317, max 1,437, against an alignment **1,515** wide. Only 31 of 2,475 (1.25 %) exceed
   1,300 nt. So ~140 leading columns are occupied by a few dozen sequences. `Snakefile.fullcds`'s
   `floor` rule drops columns held by **< 2** sequences, so they survive.
3. **Ancestral reconstruction then fills those columns for the other ~97 %.** Verified against the
   published auspice: the root sequence carries bases there, and a tip that should be gapped
   receives 43 substitution mutations at positions <= 150 rather than gaps.
4. **Measured on the emitted records:** three unrelated cyano genomes have a *byte-identical*
   146-nt prefix that appears in none of their source CDS; each genome's real CDS begins at
   offset 146 and matches at **99.9 %**. That prefix contains the `TAA` at codon 21 which alone
   condemns **87.8 %** of this marker's records.

**Why this reads as "stops", and why the metric misleads.** Corrupted records carry **exactly one**
internal stop (not a shredded frame); median **50 %** of a marker's stops sit in a **single codon
column**, 82.9 % in the top three, and only **3.75 %** of columns ever carry one. The stop is the
*ancestral state* of an imputed column, so every descendant inherits it — one bad column condemns
most of a tree under a binary per-record metric. That is how a 0.69-per-1,000-codon stop rate
yields 20.6 % "corrupted".

⚠⚠ **This also explains, and retracts, the tips ~ internal argument.** 18.4 % vs 20.8 % rules out
*ancestral reconstruction of substitutions* as the source but does **NOT** establish biology — a
fixed imputed column produces exactly that equality, because tips inherit it too. Do not re-derive
"the stops are in the observed genomes" from that number; the source data cannot contain them.

⚠ **`codon_trim` cannot remove these and neither can `trim_path_gaps`** — the flank columns hold
*imputed bases*, not gaps, so the all-gap column test never fires. **The fix is an occupancy
floor** (drop columns held by < ~0.1-1 % of sequences, as `ancestral_trim_threshold: 0.001`
already does elsewhere), not more codon-awareness. Raising `floor` from 2 is the one-line version.
**⚠⚠ THE FLANK IS ON ~EVERY RECORD; 20.6 % IS THE DETECTION RATE, NOT THE PREVALENCE.**
Measured by anchoring each tip's own source CDS inside its emitted record (exact 30-mer at the
CDS start; records where the anchor fails are excluded, not guessed) over 8 cyano markers,
~250 tips each:

| marker | % tips w/ 5' tail | med 5' | max 5' | % w/ 3' tail | med 3' | corrupted |
|---|---:|---:|---:|---:|---:|---:|
| TIGR02012 | 99.6 % | 142 nt | 718 | 99.6 % | 55 | 94.11 % |
| TIGR02013 | 100.0 % | 108 nt | 1087 | 95.1 % | 57 | 86.66 % |
| TIGR00442 | 99.6 % | 46 nt | 343 | 98.8 % | 44 | 39.76 % |
| TIGR00456 | 98.8 % | 54 nt | 582 | 0.4 % | -3 | 25.31 % |
| TIGR02273 | 97.2 % | 39 nt | 195 | 92.8 % | 9 | 34.32 % |
| TIGR01017 | 98.8 % | 33 nt | 45 | 1.2 % | -3 | 13.70 % |
| TIGR00138 | 94.0 % | 40 nt | 110 | 89.9 % | 15 | 8.12 % |
| TIGR03654 | 99.6 % | **6 nt** | 201 | 93.2 % | 17 | **0.11 %** |

⇒ **94-100 % of records carry foreign sequence in every marker checked, including the ones that
score ~0 % corrupted.** Identity over the anchored source span is 99.9-100 %, so the *interior*
is the genome's own; it is the ends that are manufactured. A median 3' of `-3` means the source's
terminal stop codon was trimmed, not that a tail is absent.
⚠ **Corruption rate tracks TAIL LENGTH, not marker biology** — 6 nt -> 0.11 %, 142 nt -> 94.1 %.
A random-sequence Poisson model (expected in-frame stops ~ T/64) matches the long tails but
**over-predicts the short ones 30-300x** (TIGR03654: predicts ~30 %, observes 0.11 %), because the
imputed tail is neither random nor fully ungapped — gappy tail codons are skipped by the metric.
So use tail length as a qualitative ordering only; do not fit a rate to it.
⚠ **A superseded intermediate had a 3' tail of "2169 nt" for TIGR02013 — that was an artifact** of
locating the 3' end with `rfind(source[-30:])`, which returns -1 when the record carries a
mutation in that window; the -1 was then arithmetically turned into a large offset. Anchor at the
5' end and derive the 3' tail as `len(record) - (offset + len(source))`.
⚠ Chain verified in full on ONE marker (cyano TIGR02012); the column-concentration and
terminal-flank statistics above are what generalise it across the 40.

**SEVERITY (assessed 2026-09-08): MODERATE — bounded, consumer-fixable, but it lands on the
frame-sensitive use cases.** Recorded so the deferral is an informed one.
- *Mitigating:* the record INTERIOR is intact (99.9-100 % identity to the genome's own CDS over
  the anchored span) — material is **appended, not substituted**, nothing is lost. The tail is
  **near-constant**: measured on TIGR02012's auspice, the flank carries **5.5 mutations/column vs
  65 in the gene body (10x lower)**, so it is a fixed motif, not a generator of fabricated
  substitution events. It is 3-18 % of record length. And it is **deterministic and strippable
  post-hoc by anchoring on the source CDS — no rebuild of trees, export or trajectories needed.**
- *Aggravating:* **the offset is per-record and variable** (0-718 nt within one marker; median
  6-142 across markers) ⇒ **there is no constant correction**, and anyone mapping model positions
  to protein residues is wrong by a different amount on every record unless they anchor. 20 % of
  records put a stop mid-"protein", teaching a model that internal stops are normal — the same
  failure class Sanjay reported downstream. And an artifactual block that looks perfectly
  conserved reads as maximal purifying selection to any constraint/variant-effect scorer.
- **⇒ The recommended (deferred) action is NOT a rebuild** — it is a documented anchor-and-strip
  recipe for consumers.

⚠⚠ **SCOPE IS PROBABLY ~26,000 DATASETS, NOT 572 — INFERRED FROM THE SHARED CODE PATH, NOT
MEASURED.** The flank is produced by `Snakefile.fullcds`'s terminal-gap imputation + `floor` rule,
and that one file emits **both** `aa-full` and `nt-full` via `full_mode=aa|nt`, for bac120 **and**
odb. So `bac120-aa-full`, `odb-mammalia-{aa,nt}-full` and `odb-fungi-{aa,nt}-full` are all
expected to carry the same tails. **Only bac120-nt-full (cyano) was actually measured.** Verify
before quoting the wider number.
**✅ odb-mammalia CHECKED 2026-09-09 (6 markers, seed 99, `forwards-train-000`, source from
`ingest_backup/mammalia/mammalia_markers.tar.zst`). The flank defect IS present — but it is NOT
mammalia's main problem, and mammalia is NOT fixable the same way.**

*(a) The imputed flank is present but HETEROGENEOUS*, unlike bac120's near-uniform ~99 %:

| marker | rec/src median len | distinct 5' 80-mers /150 tips | top 5' 80-mer shared by | corrupted |
|---|---:|---:|---:|---:|
| 17890at40674 | **3.32x** | 20 | **104 / 150** | 68.7 % |
| 16088at40674 | 1.48x | 36 | 31 | 89.0 % |
| 167762at40674 | 1.19x | 29 | 33 | 87.4 % |
| 387964at40674 | 1.06x | 37 | 17 | 41.4 % |
| 385855at40674 | 1.03x | 73 | 12 | 50.0 % |
| 5339at40674 | 1.01x | 102 | 7 | 78.5 % |

⇒ one of six is severe (**70 % of the record is not that genome's sequence**; 104/150 unrelated
mammals share a byte-identical 80-nt prefix), three are ~1.0x with diverse prefixes ⇒ little
flank. **Corruption does NOT track flank inflation here** (5339 is 1.01x yet 78.5 % corrupted) —
so the bac120 mechanism does not explain mammalia.

*(b) ⚠⚠ THE REASON: **odb-mammalia's SOURCE CDS IS ITSELF FRAME-BROKEN.** This is the opposite of
bac120, where Prodigal makes an internal stop impossible by construction.*

| marker | src `len%3!=0` | src w/ internal stop | src with **NO clean frame** |
|---|---:|---:|---:|
| 16088at40674 | 38.4 % | 61.8 % | 56.9 % |
| 167762at40674 | 36.1 % | 62.3 % | 49.3 % |
| 17890at40674 | 26.7 % | 48.4 % | 45.9 % |
| 385855at40674 | 15.3 % | 79.1 % | **78.4 %** |
| 387964at40674 | **56.0 %** | 79.6 % | 64.9 % |
| 5339at40674 | 33.4 % | 43.5 % | 20.4 % |

Source lengths are wildly dispersed (17890: p50 1,416 nt, p99 5,662, **max 14,057**), consistent
with genomic/intron-bearing rather than clean CDS. **This is an INGEST defect, upstream of
alignment, trimming, TreeTime and the trajectory code.** It independently confirms and sharpens
the card agent's odb decomposition ("~75 of 87 points pre-exist in the SOURCE, only ~12 are
trimmer-attributable") by measuring the source directly.
⚠ **Soft-masking is NOT the explanation — tested and rejected.** 79-100 % of source records carry
lowercase (median 42-80 nt), but stripping all lowercase makes frame **worse, not better**
(16088: 56.9 % -> 90.5 % with no clean frame; 5339: 20.4 % -> 95.1 %), so the lowercase is
interspersed masking, not a removable 5' UTR block. Do not "fix" mammalia by stripping it.

⇒ **CONSEQUENCE: the anchor-and-strip recipe proposed for bac120 does NOT rescue odb-mammalia,
and neither would an occupancy floor.** bac120's stops are 100 % pipeline-introduced and therefore
fully recoverable; mammalia's are substantially inherited from ingest and are not recoverable
without re-doing the odb CDS extraction. **Severity for odb-mammalia is HIGHER than for bac120
and of a different kind.** ✅ **NOW APPROVED FOR FIX (Rayan, 2026-09-09)** — via defect C's ingest
fix, which subsumes B for odb; see the sequencing note above. (This line previously read "Still
DEFERRED"; that was the 2026-09-08 position, superseded.)
**✅ FULL CENSUS 2026-09-09 — EVERY marker of all three ingest tarballs scanned (300 records/marker
cap), so these are population figures, not samples:**

| ingest source | markers | `len%3!=0` | internal stop | **NO clean frame** | markers >50 % broken |
|---|---:|---:|---:|---:|---:|
| **bac120** bacteroidota (control) | 140 | **0.0 %** | **0.0 %** | **0.0 %** | **0 / 140** |
| **odb-fungi** | 1,122 | 8.0 % | 23.9 % | **23.2 %** (med 19.0) | 75 / 1,122 (6.7 %) |
| **odb-mammalia** | 12,276 | **37.2 %** | **59.5 %** | **54.5 %** (med 58.0) | **7,313 / 12,276 (59.6 %)** |

⇒ **odb-mammalia's ingest is the worst defect on this project: more than half of all source
sequences cannot be read in ANY frame**, 59.6 % of markers have >50 % of their records broken, and
only 2.3 % of markers come in under 5 %. **odb-fungi is ~2.4x milder but still bad** (only 8 of
1,122 markers under 5 %). **bac120 is exactly 0.0 % on all 140 bacteroidota markers** —
independently confirming on a second phylum that Prodigal-called ORFs cannot carry an internal
stop, so bac120's published stops are 100 % pipeline-introduced while odb's are mostly inherited.
⚠ **Length bias does NOT explain the odb figures.** The three-frame test is length-biased, but
bac120's markers are *comparable in length* (nt-core median 849 codons) and score exactly 0.0 %.
⚠ **Source length dispersion is NOT the main story** — mammalia's lmax/lmed is a median of only
**1.3x** (p90 3.5x). The 14,057 nt case quoted above is a genuine outlier, not typical; do not
generalise it.
**✅ ROOT-CAUSED 2026-09-09 — the odb ingest defect is in `collect_compleasm.py`'s marker-to-CDS
matching, NOT in compleasm, miniprot, gffread, or the OrthoDB data.**

*The pipeline is* compleasm (miniprot) -> `miniprot_output.gff` -> `gffread -x` -> per-genome
`{genome}.cds.fasta` -> `collect_compleasm.py` picks one transcript per marker.
**`gffread -x` is the correct flag and its output is CLEAN** — measured on the 3 surviving fungi
genomes: **0.5-1.6 % non-x3, 1.3-2.9 % internal stops** over ~107k transcripts each. The damage is
introduced by the *selection* step downstream of it.

**Two faults compounding, both in `match_markers_to_cds()`:**
1. **The exact-coordinate match is DEAD CODE — it succeeds 0.0 % of the time.** compleasm's
   `full_table.tsv` gene span and miniprot's GFF `mRNA` span differ by a systematic small offset
   (start delta -1 in 731/847 markers, +2 in 116; end delta 0 in 743, -3 in 104 — an off-by-one
   plus strand-dependent stop-codon handling). **0 of 847 markers match on both ends.**
2. ⇒ **100 % of markers fall through to the max-OVERLAP fallback**, which picks the transcript
   with the largest genomic-span intersection. miniprot emits **~107,000 overlapping models per
   genome**, so this selects a **length-biased** model — the one spanning the most DNA, i.e.
   favouring intron-spanning and run-on alignments — rather than the best-scoring one.
   **90.1-92.7 % of markers are matched to a DIFFERENT OrthoDB protein than compleasm's own
   `Best gene` column names.**

**Measured cost of the wrong pick** (3 fungi genomes, Single + no-frameshift markers):

| genome | as collected: non-x3 / internal stop | if `Best gene` had been used |
|---|---|---|
| GCF_000002515 | 1.8 % / **7.9 %** | 1.0 % / **2.0 %** |
| GCF_000026945 | 2.1 % / **9.6 %** | 0.8 % / **3.1 %** |
| GCF_000091025 | 6.2 % / **15.8 %** | 1.4 % / **4.3 %** |

⇒ **the bug roughly triples-to-quadruples the internal-stop rate.**

**THE FIX** is available and free: the GFF already carries `Target=<marker>_<variant>` on every
mRNA, and `full_table.tsv` column 11 (`Best gene`) already names the correct variant. **Match on
`Target == Best gene` instead of on coordinates.** Falling back to overlap is only defensible
after an identity match fails, and should prefer the highest `Identity=`/`Score`, never the
largest span.
⚠ **The fix REDUCES but does not eliminate** — the `Best gene` model still shows 2.0-4.3 %
internal stops, so some residual is genuine (pseudogenes, assembly error, distant orthologs at
~33 % identity).
⚠ **Verified on fungi only** — the 3 fungi genomes are the only surviving compleasm output on
disk; mammalia's was reclaimed. Mammalia runs the **same code path**, and its worse rates are
consistent with more paralogs and larger introns making the length-biased pick wrong more often,
but that is **inference, not measurement**.
⚠ This is an INGEST fix: it requires re-running collection (and everything downstream), so it is
**not** a cheap repair of the published collections.
⇒ **No downstream change rescues odb.** `codon_trim`, an occupancy floor and the bac120
anchor-and-strip recipe all operate below this; the defect is in the input. **`odb-mammalia-nt-full`
is 12,265 published trajectory prefixes — the largest collection — built on this.**

⚠ **`aa-core` is EXEMPT** — hmmalign trims to HMM match states, which is also why that collection
is stop-free (`frameshift_investigation.md` §5). Do not generalise this defect to aa-core.

**⚠ Caveats on these numbers.** 40 of 572 markers ⇒ per-phylum means carry real sampling error.
Internal-node percentages are **row** counts (a node recurs in every trajectory through it), so
they are blast-radius-weighted, not per distinct node — the same denominator trap that inflated
the old audit 349× (`frameshift_investigation.md` §2). "Tips" are alignment rows for tip taxa,
not raw assemblies. `spike-lg` headers are lowercase `node_N`, so its tip/internal split was not
resolved (the 0.00 % total is unaffected).

### 2026-09-08: which bac120 markers have published DMS (lit search)

→ **Became a topic doc: `phylogenetic/docs/DMS_MARKER_OVERLAP.md`** (method, the 2 full-length
scans, the 4 Tsuboyama fragment scans, the confirmed-absent list, and the `~/dms` false-negative
correction — never test deep orthology at the nucleotide level).

### 2026-09-07: derep_weights was BROKEN for 21.9 % of genomes — replaced; + selection bitvectors
### 2026-07-24: Genome-redundancy audit + GTDB-rep dereplication weighting for the trajectory sampler

→ **Both became `phylogenetic/docs/DEREP_WEIGHTING.md`**, which also cross-links the 17 tracked
scripts in `phylogenetic/scripts/derep/`. It holds the v1→v2 defect and its numbers, the bitvector
design and the pigeonhole caveat, the redundancy/θ/π/Ne analysis, and the `feat/tip-weights`
sampler support.

### 2026-09-04→06: trajectories regenerated + published; nt-core retired; registry rebuilt
Only the corrections that outlive the run are recorded here; the blow-by-blow is not.

**Final production state** is in START HERE above. What changed conceptually:
- **bac120's trajectory collection changed FLAVOUR**, not just content: nt-core (MAFFT, own
  topology, 76 % of records failing a three-frame test) → **nt-full** (pal2nal codon-aware, aa-core
  topology, 0 % off-frame). Different analysis names ⇒ different `node_id`s ⇒ it was an **addition**
  first and a replacement only once nt-core was deleted.
- **Trajectory generation is cheap; tree building is not.** fungi 1,099 markers in **71 min**,
  bac120 650 in 1h54m, mammalia 12,274 in ~5 h — against 17-26 h for the corresponding tree builds.
  This is why the tree-only S3 backups exist, and why re-deciding `codon_trim`/truncation later is
  an afternoon, not a week.

**⚠ CORRECTIONS to earlier entries in this file:**
- **`build_provenance.py` has NO refuse-to-shrink guard and no `--force`.** Earlier entries said
  a rebuild needs `--force`; it does not. The guard is in `upload-to-s3.py` and applies to
  **uploads**. A rebuild will silently shrink, so verify set-equality against S3 instead.
- **"New trees ⇒ new node_ids" is only half true** — see the START HERE warning. The ids are
  byte-identical; their *meaning* changed. This is the more dangerous failure mode.
- **The registry's missing 6th viral is `cytb-xs`, not `spike-lg`.** Both are absent, for
  different reasons (cytb: no prefix, no config; spike-lg: UShER, no auspice, `matUtils` absent).

**⚠⚠ THE UPLOAD-GATE BUG THAT COST TWO PASSES.** The Nextstrain 413 is on the **gzipped body**
(~16 MB), not raw file size — already recorded 2026-09-03, but I then gated on **raw >71 MB** for
the bac120 auspice upload. Result: **199 of 202 bac120 datasets were diverted to S3-only that fit
comfortably** (bac120 compresses ~25x, fungi only ~3x), leaving their damaged predecessors live.
Re-uploaded 2026-09-06. **Always gate on `gzip -c file | wc -c`.**

**⚠⚠ SENTINEL FILES LIED THREE TIMES.** Watchers gated on `until [ -f <sentinel> ]` where only a
*successful* run writes the sentinel: two watchers slept for days after their jobs were killed, and
— the costly one — **hand-creating a `.done` to release a gate let a still-draining upload loop
re-publish 7 of 9 prefixes behind their deletion.** Caught only because a subagent treated S3 as
source of truth and got a count that disagreed with mine. **Gate on the process
(`while kill -0 $PID`), never on a file, and never forge the sentinel.**

**Resource lesson (third instance in this project).** The `trajectories` rule booked
`10 x alignment_GB + 5`; measured peak RSS is **2.2-3.5x** the alignment, a median **4.5x**
over-booking. Snakemake schedules on the *booking*, so 8 jobs held 233 GB of a 240 GB cap while
using 42.8 GB, with 20-100 jobs queued and the box 93 % idle. Fixed to `4x + 2` on
`integrate/trunc-codon`; `benchmark:` directives added to both heavy rules because **the absence of
per-job `max_rss` is why this survived three encounters**. `pairwise`'s 6x is still UNMEASURED —
retune from the benchmarks, not by analogy.

### 2026-09-03: ⚠⚠ TWO UPLOAD TRAPS — both cost a re-run. See `phylogenetic/docs/NEXTSTRAIN_DATASET_PATHS.md`
**1. bac120 paths are phylum-scoped; odb paths are flat.** `bac120-{rep}/{SHORT-phylum}/{marker}`
vs `odb-{taxon}-{rep}/{marker}`. bac120 marker names **collide across phyla** (`PF00380.20` is in
all five), so a flat bac120 path makes each phylum overwrite the last. An uploader of mine emitted
flat paths and created **267 junk datasets**; no published data was lost (distinct namespace) but
they had to be deleted. ⚠ The phylum segment is short-form and **differs from the workspace
directory name in 3 of 5 cases**: bacteroidota→`bacter`, actinomycetota→`actino`,
pseudomonadota→`pseudo`. ⚠ And nt-core uses a THIRD convention — long form + tier
(`actinomycetota-sm`, `bacillota-md`, `cyano-xs`). Always copy the shape from a live listing.
**How it was caught:** a `live=0 built=167` line that made no sense — 650 datasets had collapsed
to 167 unique names under `sort -u`. **A count that collapses is a naming collision**, and a set
comparison with a wrong denominator reports `stale=0` and looks reassuring while being meaningless.

**2. ⚠⚠ The 413 upload limit is on the GZIPPED body, not the file size.** Measured:
| file | raw | gzip | result |
|---|---:|---:|---|
| bac120 pseudo TIGR01632 | 67.6 MB | **2.4 MB** | uploads fine |
| odb-fungi 1168888at4751 | 64.6 MB | **21.6 MB** | **413** |
A *smaller* raw file was rejected while a *larger* one succeeded — bac120 trees compress ~25x,
fungi only ~3x. Threshold bracketed on adjacent fungi markers: **gzip 16.37 MB OK, 19.71 MB 413**.
**Gate on `gzip -c file | wc -c`, never `stat -c%s`.** A 71 MB raw gate sent 8 fungi datasets to a
guaranteed 413 and would have wrongly diverted bac120 files that upload fine.
**258 datasets went to S3 instead** under `{rep}_oversize_sep2026/` ⚠ **most were re-uploaded to Nextstrain on 2026-09-06; the bac120 halves of these dirs are archival, NOT the live split — see 2026-09-10** (not overwriting the July
damaged copies): 98 bac120-aa-full, 104 bac120-nt-full, 44 fungi-nt-full, 12 fungi-aa-full.

### 2026-09-01→04: ✅ THE ENTIRE aa-core CASCADE IS REBUILT AND PUBLISHED — 6 collections
**The "aa-full/nt-full stand on damaged trees" gap is CLOSED on both projects.** Every
collection now carries a topology built from the full alignment.

| collection | Nextstrain | S3-only (too large) | note |
|---|---:|---:|---|
| `bac120-aa-core` | 650 | — | published 2026-08-31 |
| `bac120-aa-full` | 552 | 98 | **rebuilt this session** ⚠ **STALE — see 2026-09-10**: the 09-06 re-upload restored the oversize ones, so live was 658 before the defect-B publish, now 650 |
| `bac120-nt-full` | 546 | 104 | **rebuilt this session** ⚠ **STALE — see 2026-09-10**: live was 650 before the defect-B publish, now 646 + 4 S3-only |
| `odb-mammalia-aa-core` | 12,274 | — | built Aug-18, published now |
| `odb-mammalia-aa-full` | 12,274 | — | **rebuilt this session** |
| `odb-mammalia-nt-full` | 12,274 | — | **rebuilt this session** |
| `odb-fungi-aa-core` | 1,099 | — | **rebuilt this session** |
| `odb-fungi-aa-full` | 1,087 | 12 | **rebuilt this session** |
| `odb-fungi-nt-full` | 1,055 | 44 | **rebuilt this session** |

**⚠ `bac120` nt-core (605 live, 608 S3 trajectory prefixes) was deliberately NOT touched** —
independent MAFFT topology, never exposed to the ACGT predicate. Its separate frame defect
(76.2 % of records corrupted by the three-frame test) is unresolved and needs `nt-full`-sourced
regeneration, not `codon_trim`. Tied to the 67.5 M provenance records ⇒ still its own decision.

**Corrected vs damaged, measured on the output** (6 random mammalia nt-full markers):
**tips +0, internal nodes +413** (e.g. 3525at40674 1070→1232), root_sequence length unchanged
on every marker. Same leaves, more internal structure — the corrected trees resolve nodes the
damaged ones collapsed. ⇒ more per-tree training content, and **new `node_id`s for the added
nodes**, so the registry delta is NOT zero even where the analysis set is unchanged.
The card agent independently confirmed `seq_length changed: 0` across all 12,274 by a
different route (ancestral FASTA width vs auspice root sequence).

**Wall-clock, and the one lesson that generalises:**
| stage | July (sequential) | this session (concurrent) |
|---|---|---|
| mammalia fullcds aa+nt | 76.2 h + 78.5 h | **4h51m + 4h56m** (~15x) |
| mammalia export | — | 34 min |
| fungi fullcds aa+nt | — | 17.5 h |
| bac120 all 5 phyla | — | 25h53m |

Running the aa and nt phases **concurrently** rather than one after the other is the whole
15x. Both were always independent (separate workspaces, shared read-only inputs).
⚠ pseudomonadota took **20h25m** of bac120's 25h53m — its last two markers ran 3-4 h each at
**60-74 GB RSS**. That is the only place the AA ancestral-memory warning came close to real;
mammalia's TreeTime averaged 0.22 GB, fungi peaked ~39 GB.

### 2026-09-01: odb-fungi aa-core = 1,099/1,122 — 23 markers resist every tool

→ **Moved out of this repo** to `~/odb/CLAUDE.md`; full trail in
`~/odb/phylogenetic/docs/FUNGI_UNBUILDABLE_MARKERS.md`. The one reusable finding — **raxml-ng
writes a deduplicated `*.reduced.phy` and then searches the FULL taxon set anyway, so dedup must be
done up front** — is kept in `CLAUDE.md`'s resource section.

### 2026-09-01→04: backups, and the ordering bug that nearly made them useless
All corrected artifacts are on S3 under `*_fixed_sep2026.tar.zst` (auspice per collection, plus
the corrected **aa-core trees** — tiny to store, multi-day to recompute; aa-full/nt-full trees are
byte-identical copies so they need no separate backup).
⚠ **The bug worth remembering:** the backup's phase B waited on the *bac120* chain while bac120
waited only on the *odb* chain — so fungi would have been backed up **after** its 1.27 TB was
reclaimed. Unrecoverable, not merely wrong. Rewritten so the order is
**back up → verify → reclaim → next stage**, where *verify* means **streaming the tarball back
from S3 and counting its members**, not trusting an exit code. It then reclaimed 1,263 G → 1,989 G
immediately before bac120 needed the space.
⚠ Deletions are gated three ways: the collection's own uploads must be clean, the stale set is
**recomputed from a fresh listing**, and it must intersect a **pinned** list with a hard count cap.
Worst case is under-deleting, never over-deleting.

### 2026-09-01: odb Snakefile — the tree rule's fallback stages were coupled to its thread count

→ **Moved out of this repo** to `~/odb/CLAUDE.md`. bac120 fixed the same coupling in `da8a802`.
The durable half — **`--set-threads tree=1` silently starves the RAxML rescue when both stages read
`{threads}`** — is kept in `CLAUDE.md`'s resource section.

### 2026-09-01: trajectories — local integration branch (NOT pushed, no PR)
**`integrate/trunc-codon`** in worktree `/mnt/raid/traj_integrate`, off `pegasus-research/main`:
`codon-trim-mechanism` (PR #12, MERGEABLE) fast-forwarded, then `feat/divergence-truncation`
(PR #1, **CONFLICTING/DIRTY** — stale since #7/#9 merged Aug 18/19, *not* because of codon_trim)
merged and resolved. 63/63 tests pass; both features opt-in, so unset = byte-identical to main.
- ⚠ **`pairwise_trajectory.py` unpacked 3 values from a `parse_branches` that now returns 4** —
  every pairwise job died instantly. Found by the card agent, reproduced here, their fix
  cherry-picked as `3519139`. **My 63/63 tests passed and proved nothing** — they never exercise
  pairwise end-to-end against a PR#1-shaped `parse_branches`. The July run hit this same bug and
  fixed it *uncommitted*, in a worktree later marked for reclamation.
- **`5c1a524` — `--max-divergence` now FAILS on a `branches.tsv` with no `div` column.** It was
  silently inert: div_of parses empty, every cumulative divergence is 0.0, nothing truncates, and
  the run reports success. **That is exactly how odb-fungi shipped untruncated.** ⇒ truncation
  requires branches.tsv to be **REBUILT, never adopted** from cache/S3/a copied workspace.

### 2026-09-01: ⚠ MEASURED — fungi was the ONLY untruncated collection, by accident
| collection (TRAIN shards) | frames min/med/max | tree depth (med) | truncated |
|---|---|---:|---|
| bac120 cyano (n=2,121) | **3** / 14 / 31 | 42 | yes |
| odb-mammalia (n=461) | **3** / 17 / 32 | 29 | yes |
| odb-fungi (n=221) | **9** / 94 / 160 | 104 | **no** |
Truncation lives only on PR #1; fungi was generated 2026-07-03 from `main`, mammalia 07-08 from a
worktree on that branch. **Five days and a branch checkout apart.**
⚠ **The valid test is the frame-count floor** (`--min-nodes 3` makes a <3-frame trajectory
impossible), **NOT the `branches.tsv` column count** — bac120 ships 4 columns, no `div`, and *is*
truncated; the `div` column is a later generation of the same feature.
⚠ **Compare TRAIN shards only.** Test trajectories are short by construction (never rooted:
fungi test 0/1,582 start at root). Comparing fungi's *test* against others' *train* manufactures a
~50 % drop rate that does not exist; on train, **0 %** of fungi trajectories are under 3 frames.
**Decision (Rayan): truncate fungi too** — `--max-divergence 1.0 --min-nodes 3` across the three
published collections (bac120-nt-full, odb-mammalia-nt-full, odb-fungi-nt-full), plus
`codon_trim: true` on both regenerated nt-full trajectory sets. Fungi's median trajectory is 94
frames vs bac120's 14, so the shortening is large and should be measured on the first regenerated
marker before committing the full run.
⚠ **"everywhere" means those three, NOT card.** `card` was regenerated 2026-09-07 on the same
`integrate/trunc-codon` code but is **deliberately UNTRUNCATED** — the card agent measured the cost
as sharply bimodal (median family loses 0.2 % of nodes, the big efflux families lose 48-80 %),
because card's long tail is small shallow trees where cumulative divergence never reaches the
cutoff. So the cost lands almost entirely on the families carrying most of the data. Argued in
`~/card/docs/JOINT_MEMO.md` §5c. The four collections differ on this axis **by choice, not
oversight** — do not "fix" card to match.

### 2026-08-31: ⚠ bac120 aa-full AND nt-full INHERIT THE DAMAGED aa-core TOPOLOGY — verified live
**Fixing aa-core alone does NOT reach the products built on it.** After publishing the
corrected aa-core, the collection on Nextstrain is now MIXED:

| group | datasets live | topology |
|---|---:|---|
| `bac120-aa-core` | 650 | ✅ CORRECTED (published 2026-08-31) |
| `bac120-aa-full` | 625 | ⚠ still the DAMAGED aa-core tree |
| `bac120-nt-full` | 530 | ⚠ still the DAMAGED aa-core tree |
| `bac120` (nt-core) | 605 | ✅ unaffected — independent topology |

**Measured, not inferred** (cyano/TIGR00006): the live nt-full tree has **2,367 tips with tip
order byte-identical to the DAMAGED aa-core**, and differs from the corrected aa-core, which
has **2,457 tips**. So the fullcds pipeline copies the aa-core tree rather than inferring one
— same as on the odb side — and ⚠ **the damaged build was also dropping 90 genomes**, so this
is not only a branching difference.
- **Their SEQUENCES stay clean** (`fullcds/trim_floor.py` uses the correct `!= '-'` predicate).
  It is purely the topology that is inherited.
- ⇒ **Remaining work is not "odb-fungi then done"**: it is **re-export everything downstream of
  aa-core on BOTH projects** — bac120 aa-full + nt-full, and odb aa-full + nt-full. That
  re-export is also exactly what the card agent's config generator is blocked on.

### 2026-08-31: odb-fungi aa-core rebuild RUNNING
`/mnt/raid/fungi_rebuild/wf_aa_fixed`, 1,122 markers, driver `run_fungi.sh`, log `fungi.log`.
⚠ **Deeper than the bac120 rebuild**: the odb archive kept only the damaged `aligned.fasta`
(no `aligned_raw.fasta`), so this reruns the FULL chain including **hmmalign** — translate →
filter → hmmalign vs `fungi_odb12/hmms` → trim (`--alphabet aa`) → VFT `tree=1` → refine →
ancestral → export. Inputs: 959 of 1,122 marker dirs survived locally, so the rest came from
`s3://pegasus-rayan/archive/ingest_backup/fungi/fungi_markers.tar.zst` (4.2 GB, 1,124 markers).
Expected recovery ~17.4 % of columns (median 16.9 %, max 54.7 %, zero markers unaffected).
Resource lessons pre-applied: `--set-threads tree=1`, `--set-resources tree:mem_gb=3`,
`--cores 80 --resources mem_gb=300`.

### 2026-08-30/31: ✅ bac120 aa-core REBUILT with the fixed trim — 650 markers, +27.7 % columns
**Workspaces: `/mnt/raid/aacore_rebuild/wf_{cyano,bacteroidota,actinomycetota,bacillota,pseudomonadota}`.
NOT deployed, NOT uploaded to Nextstrain, NOT wired to anything.**

| phylum | built | shipped | delta | old cols | new cols | recovery |
|---|---:|---:|---:|---:|---:|---:|
| cyanobacteriota | 123 | 123 | +0 | 28,596 | 42,470 | **+48.5 %** |
| bacteroidota | 124 | 124 | +0 | 34,397 | 46,550 | +35.3 % |
| actinomycetota | 127 | 121 | **+6** | 36,807 | 43,458 | +18.1 % |
| bacillota | 151 | 134 | **+17** | 41,571 | 53,326 | +28.3 % |
| pseudomonadota | 125 | 123 | **+2** | 40,175 | 46,034 | +14.6 % |
| **TOTAL** | **650** | **625** | **+25** | **181,546** | **231,838** | **+27.7 %** |

**50,292 alignment columns recovered.** Recovery is inversely proportional to tip count, as
predicted: cyano (2.5k tips) +48.5 %, pseudo (249k) +14.6 %.

- **Method**: re-trimmed `aligned_raw.fasta` from `bac120_aacore_alignments_jul2026.tar.zst`
  (no hmmalign rerun needed) with `--alphabet aa`, then tree → refine → ancestral → export.
  `tree_builder=vft`, **`--set-threads tree=1` for reproducibility** (multithreaded VFT is
  nondeterministic). Metadata restored from the ingest `*_markers*.tar.*` tarballs.
- **⚠ The rebuild is a SUPERSET, not a like-for-like reproduction** (+25 markers). So the
  success test is **"no regressions"**, NOT "matches the shipped count". The 25 extra are
  ordinary markers (~122k tips, median width 434 vs 202 for shipped) that build cleanly on
  VFT first try — **0 of 20 bacillota extras needed the RAxML rescue**. Why the original
  build lacked them is **unexplained** and not recoverable from what is on disk; it is NOT
  the trim bug (their old column counts were healthy) and NOT the rescue change.
- **Outstanding regressions: 5, all pseudomonadota** — TIGR00194, TIGR00344, TIGR00459,
  TIGR00460, TIGR00928. Plus 3 bacillota retries left unfinished (TIGR00020/00362/00398).

**⚠⚠ THREE RESOURCE TRAPS COST MOST OF THE WALL-CLOCK — all mis-settings, not workload:**
1. **`tree_builder` defaults to `raxml-ng`**, giving `threads: 32` + a **50 GB/job** booking →
   **2 concurrent trees**. `vft` is the right builder for AA (its rule comments name cyano
   TIGR00435/00634/01128). Switching gave **30 concurrent and 124 trees in <1 min** vs 1 tree
   in 24 min.
2. **Phyla were run sequentially**, so the box idled at load 18/96 while one phylum's tail
   finished. Running them concurrently tripled throughput.
3. **`tree:mem_gb=20` against `--resources mem_gb=140` capped pseudo at 7 concurrent jobs**
   while each actually used ~2.6 GB. Rebooked to 4 GB/320 GB → **7 → 71 concurrent**, and
   pseudo went 2 → 125 auspice in ~100 min.

- ✅ **The ancestral memory trap did NOT materialise**: peak RAM **39 GB of 369**, not the
  feared approach to the 157 GB untrimmed figure. The warning is over-cautious for AA.
- **⚠ `raxml_rescue_threads` does NOT take effect at pseudo scale** — RAxML ran `nlwp=1`
  despite `--threads 8`, because ~850 sites over 8 threads is below its sites-per-thread
  floor. The 5 pseudo regressions spun single-threaded in parsimony for 76+ min with a frozen
  internal timer and no checkpoint. **The real remedy is de-duplicating the alignment**
  (their logs are 20k "sequences are exactly identical" warnings at 248k tips), not more wall.
- Two Snakefile fixes committed: `colors` rule resolved its script by bare relative path
  (`f1aac1b`, broke any `--directory` run) and the RAxML rescue's threads/wall are now
  decoupled from the rule's thread count (`da8a802`).

- ⚠ **The damaged aa-core is ALREADY fully backed up on S3 — verified, do not re-upload.**
  `bac120_aacore_alignments_jul2026.tar.zst` (2,139 members = 713 markers × raw/trimmed/
  ancestral), `bac120_aacore_trees_jul2026.tar.zst` (625 `tree.nwk`) and
  `bac120_aacore_auspice_jul2026.tar.zst` (625 auspice with inline `root_sequence` +
  per-branch mutations). Confirmed damaged by measurement (cyano TIGR00006 backed-up
  `aligned.fasta` 237 cols vs raw 310 = 23.5 % destroyed; pseudo 295/310 = 4.8 %) and
  **byte-identical to what is live on nextstrain** (two datasets hash-matched). The only
  unbacked artifacts are per-marker intermediates (`aa_muts.json`, `branch_lengths.json`,
  `traits.json`, `raxml.*`) — unbackupable (the June workspaces are gone) and unnecessary
  (their content is reconstructible from the auspice JSON).
- ⚠⚠ **The published aa-core path is `bac120-aa-core/{phylum}/{marker}`, NOT `bac120-aa/`**
  (which 404s), and the phylum segment is **short-form** (`actino`, not `actinomycetota`).
  Verified live. Earlier notes had this wrong.

### 2026-08-29 (later): ⚠⚠ THE 608 PUBLISHED bac120 nt-core DATASETS ARE 62.9 % OFF-FRAME
**The main bac120 production set — worse than either odb collection, and `codon_trim` does NOT fix it.**
Measured because the joint memo flagged it as the largest unmeasured published surface.
- **Method:** stratified census, 8 markers per phylum across the 608 prefixes, seed 99,
  record-weighted, `forwards-train-000`, off-frame iff `len(seq) % 3 != 0`. 40 markers,
  **10,044,464 records**.

  | phylum | records | pooled off-frame | mean | sd | range |
  |---|---:|---:|---:|---:|---|
  | actinomycetota | 2,366,528 | 60.0 % | 55.2 % | 10.7 | 40.3-71.3 % |
  | bacillota | 2,525,527 | 57.8 % | 53.0 % | 17.3 | 30.5-78.1 % |
  | bacteroidota | 2,008,565 | 61.5 % | 62.7 % | 19.5 | 15.3-86.4 % |
  | cyano | 286,244 | 68.6 % | 67.9 % | 10.2 | 52.6-81.6 % |
  | pseudomonadota | 2,857,600 | 70.1 % | 70.5 % | 10.5 | 51.0-82.3 % |
  | **ALL** | **10,044,464** | **62.9 %** | 61.9 % | 15.8 | 15.3-86.4 % |
- **No clean subset: 0 of 40 markers under 10 %**, min 15.3 %, every phylum 57.8-70.1 %.
  mod-3 split near-balanced (3.21 M rem-1 / 3.10 M rem-2) ⇒ **genuine frame loss, not a
  uniform offset**.
- **⚠⚠ `codon_trim` WILL NOT FIX THESE.** The flag rounds the trim mask up to codon
  boundaries, which preserves frame **only if the input is codon-aligned**. nt-core comes
  from MAFFT, which has no codon model — **only 10-37 % of its gap runs are codon-clean**
  and the sequences are already out of frame **before** TreeTime (see
  `phylogenetic/docs/NT_FULL_FRAME_NOTES.md`). There is no frame in the input to preserve.
- **⇒ The remedy is different in kind: regenerate from nt-full (codon-aware) inputs**, which
  is what PR #11's config repoint already points at. **This substantially strengthens the
  case for PR #11** — the earlier objection was that its alignment-stage benefit did not
  survive to the emitted records; with `codon_trim` it does. The two are **complements**,
  neither sufficient alone.
- **⇒ Published exposure to the frame defect is 14,003 datasets, not 13,395** (13,395 odb
  nt-full + 608 bac120 nt-core). ⚠ The 608 are also the artifact the **67.5 M bac120
  provenance records** are tied to, and repairing them changes the trees and therefore
  `node_id`s — so it cannot be sequenced behind the aa-core rebuild to avoid a double
  regeneration. Scope and cost it separately.
- ⚠⚠ **THE 76.2 % IS AN UPPER BOUND — the binary three-frame metric is LENGTH-BIASED.**
  "Clean" requires **zero** internal stops in some frame, so a single biological or
  annotation stop condemns a whole record, and the bias grows with gene length. The card
  agent decomposed their odb 87 %: **~75 points pre-exist in the SOURCE, only ~12 are
  trimmer-attributable.** ⚠ They assumed bac120 was less exposed because its markers are
  short — **it is the opposite**: bac120 nt-core median **2,548 nt / 849 codons** vs odb's
  ~1,970 nt / 656, with **63 % of 599 markers longer than odb's**, p90 7,634 nt, max 18,215.
  ⚠ **And no source baseline was ever taken for bac120 nt-core**, so 76.2 % is an upper bound
  of unknown tightness. **The defensible frame claim is the length-normalised one: the
  trimmer roughly DOUBLES the internal-stop rate (4.40 → 7.27 per 1,000 codons, +83 %,
  positive 7/7 markers)**, ~40 % of stops in published records, on a larger pre-existing
  burden that is nobody's defect. ⚠ Their source diagnostics confirm odb nt-full alignments
  are correctly codon-phased (frame 0 lowest in 7/7 by 1.2-15x) and that stops are in the
  OBSERVED sequences — an independent replication of our ANCESTRAL_ASR r=0.90 leaves-vs-nodes
  result on a second collection.
- **⚠⚠ RE-MEASURED WITH A VALID METRIC: 78.4 % of records are genuinely CORRUPTED**, not
  62.9 %. `len % 3` only asks "whole number of codons" and says nothing about frame. The
  three-frame test (corrupted = **no** reading frame free of internal stops; an internal
  shift randomises downstream codons) over 20 markers (actino/bacillota/bacter, published
  `forwards-train-000`): **mean 78.4 %, median 83.4 %, range 26.2-100.0 %, sd 20.0, 0 of 20
  under 10 %**. The proxy **understates by 21 points** and is wrong in BOTH directions
  per marker (-68.0 to +30.6), so it cannot be rescaled — replace it, do not adjust it.
  Method from the card agent (who found the same on odb); reimplemented independently here.
  ⚠ **"~100 % not codon-interpretable" is WITHDRAWN** — range across 22 markers is 2.5-100 %
  (one cyano marker is genuinely in frame with ragged ends). ⚠ **No relation to alignment
  width mod 3** (75.9 / 67.2 / 86.5 % for mod 0/1/2). **PSEUDOMONADOTA measured too**
  (n=12): **73.4 % corrupted**, median 79.3 %, range 48.3-93.9 %, 0 under 10 % — an earlier
  guess of ~85-90 % assumed the 21-point proxy gap was uniform; **it is not** (pseudo's gap
  is 6.3 pts), so the proxy's error varies by STRATUM as well as by marker.
  **CYANO measured too** (n=12): 75.4 % mean / 81.7 % median.
  **ALL 5 PHYLA, n=44: 76.2 % mean / 80.5 % median corrupted vs 63.0 % proxy (+13.2 pts),
  range 2.5-100 %, 13/44 above 90 %, and 1 of 44 BELOW 10 %.** ⚠ Proxy-error gap by stratum
  = +21.0 (actino/bacillota/bacter) / +6.3 (pseudo) / +7.2 (cyano) — the first is the
  outlier, so **never carry a correction factor across strata**. ⚠ That single clean marker
  (cyano TIGR00092-xs, 2.5 %) is why the correct phrasing is **"too few to triage", NOT
  "zero clean markers"** — clean markers exist at ~2 % and cannot be found without measuring
  each one. Scanner: `scratchpad/frame3.py` (scan the ALIGNED string —
  stripping gaps destroys the signal, since `codon_trim` restores phase by re-adding gap
  columns).
- **PAIRWISE measured on the same 40 markers (2026-08-29): 62.8 % pooled**, 765,924 records
  — against forwards' 62.9 %. Per phylum: actino 65.2, bacillota 61.9, bacter 57.7, cyano
  66.7, pseudo 63.1. **⇒ the 62.9 % headline is representative of both record families for
  bac120.** ⚠ But per-marker the two families diverge hard: deltas **−43.8 to +31.7 pts**,
  |delta| > 10 on **15 of 40 markers** (e.g. actino TIGR00483 43.8 → 0.0; bacillota
  TIGR00083 33.5 → 65.3). **A marker's forwards rate does not predict its own pairwise
  rate** — only the aggregate is stable. The one pairwise marker under 10 % has 72 records
  (degenerate). mod-3 split near-balanced (233,522 / 247,570).
- **✅ REMEDY DEMONSTRATED END-TO-END (2026-08-29).** Three cyano markers taken from the
  nt-full auspice JSONs through the real pipeline (`alignment.py` → `branches.py` →
  `train_test_split.py` → `trajectory.py`) on `card-trajectories` (`e28549c`), run twice:

  | marker | published nt-core | nt-full, flag OFF | nt-full + `codon_trim` |
  |---|---:|---:|---:|
  | cyano TIGR02386 | 61.97 % | 0.00 % | **0.00 %** |
  | cyano TIGR00436 | 72.57 % | 61.33 % | **0.00 %** |
  | cyano TIGR00092 | 81.58 % | 75.26 % | **0.00 %** |

  **`codon_trim` on codon-aware input → exactly 0.00 % off-frame** (166k records). **nt-full
  alone is NOT sufficient** — 2 of 3 markers stay at 61-75 %, reproducing the "benefit does
  not reach the emitted records" finding. The two changes are **complements**. Output is
  well-formed: identical record counts flag-on vs flag-off (nothing dropped), every length
  ×3, no empty sequences, median length only **+0.3 % to +1.4 %** (the mask rounds *up*).
  ⚠ 3 markers, all cyano (smallest phylum) — proves the mechanism, not the rate over 608.
  Branch has no divergence truncation, so record *composition* differs from production; the
  frame *rate* does not depend on truncation. Source: `bac120_ntfull_auspice_jul2026.tar.zst`.
- Full write-up: `~/card/docs/JOINT_MEMO.md` §3a (commit `2187c30`).

### 2026-08-29: ⚠⚠ PUBLISHED odb-mammalia-nt-full TRAJECTORIES ARE 59 % OFF-FRAME (codon-blind trimmer)
**A SECOND, INDEPENDENT defect from the aa-trim bug — and this one is in shipped training data.**
Found by a concurrent card-project agent, **independently reproduced here** (separately written
counter, byte-exact agreement on the overlapping marker).
- **The mechanism.** `trajectory.py::trim_path_gaps` / `pairwise_trajectory.py::trim_pair_gaps` drop
  gap columns **individually**, so a non-×3 column set shifts the reading frame. nt-full alignments
  arrive codon-aligned (pal2nal), but **TreeTime's ancestral output introduces isolated single-base
  gaps — in TIP sequences as well as ancestral ones** — and the trimmer then splits codons. Traced on
  card TEM: `codon_aln` has 0 non-codon-aligned gap runs, the column floor splits 0 codons, and the
  length-1 gaps first appear in TreeTime output at positions 86/109/111/113. This corroborates the
  2026-08-06 bac120 finding that the nt-full residual is a **root/TreeTime** channel, not alignment.
⚠ **SAMPLING CORRECTION (2026-08-29).** The 59.4 % / 66.2 % figures below are **6-marker
pooled point estimates from a high-variance distribution** and must NOT be quoted as
population values. Two independent censuses now exist per collection:

| collection | card agent (seed 17) | this side (seed 99) | combined | quote |
|---|---|---|---|---|
| odb-mammalia-nt-full | 50.5 % pooled, n=40, sd 22.9 | **45.9 % pooled, n=20, sd 22.4** | ~50 % | **"about half"** |
| odb-fungi-nt-full | 61.3 % pooled, n=40, sd 9.7 | **67.0 % pooled, n=12, sd 5.6** | ~63 % | **"about three fifths"** |

Mammalia **agrees** (overlapping CIs, near-identical spread) — the 59.4 % is confirmed
biased high. Fungi shows residual tension but the intervals **overlap** once the better
sd estimate is used; the two collections differ in opposite directions, which argues for
sampling noise rather than a method difference. **Quote the verbal form, not a point
estimate.** ⚠ Shard scope is NOT the explanation (measured: ~1 point); estimator choice
spans 3.9 points (record-weighted 60.3 % vs unweighted-over-shards 56.4 %, because test
shards are 2.2 % of records but 33 % of shard files).

**What both censuses agree on, and the only part the decision turns on: there is NO clean
subset.** Mammalia 1 of 20 markers under 10 % off-frame (none under 5 %); fungi 0 of 12.
Triage is off the table. See `~/card/docs/JOINT_MEMO.md`.

- **MEASURED ON THE PUBLISHED S3 DATA** — 6 markers sampled across the 12,274 prefixes (positions
  1/500/2000/5000/9000/12000), `forwards-train-000`, counting `len(seq) % 3 != 0`:
  | marker | records | off-frame |
  |---|---:|---:|
  | 10004at40674 | 7,094 | **57.1 %** |
  | 11023at40674 | 12,761 | 43.2 % |
  | 14118at40674 | 9,817 | 55.4 % |
  | 321609at40674 | 1,704 | **4.5 %** |
  | 402894at40674 | 16,708 | **76.2 %** |
  | 9547at40674 | 8,392 | 68.4 % |
  | **TOTAL** | **56,476** | **59.4 %** |
  Objects dated **2026-07-08** — generated long before any codon-aware trimming existed. ⚠ **Verified
  independently in this session**: `10004at40674` → 7,094 records, 4,053 off-frame, **57.1 %**, exact match.
  Strongly marker-dependent (4.5–76.2 %), so **a small sample reads clean** — only 1 of 6 was near-clean.
- **⇒ `odb-mammalia-nt-full` carries TWO independent defects**: its topology came from aa-core trees built
  on ~57 % of the columns (the trim bug), and **59 % of its emitted records are not a whole number of
  codons**. It is 12,274 datasets on S3 and IS in the provenance registry.
- **`odb-fungi-nt-full` MEASURED — and slightly WORSE than mammalia.** 6 prefixes across the 1,121
  (positions 1/150/400/700/950/1100): **2,249,965 of 3,398,460 records off-frame = 66.2 %**, range
  50.5–78.2 %. mod-3 split {1: 1,313,049, 2: 936,916} — both classes present, so genuine frame loss, not
  a uniform offset. Uploaded 2026-07-03, same pipeline/trimmer. ⚠ **Independently verified here**:
  `100036at4751` → 903,087 records, 633,962 off-frame, **70.2 %**, exact match.
- **⇒ SCOPE OF THE PUBLISHED OFF-FRAME EXPOSURE = the odb nt-full collections ONLY, 13,395 prefixes**
  (12,274 mammalia + 1,121 fungi; verified `aws s3 ls | grep -c 'odb.*nt-full'` = 13,395).
  **⚠ There are ZERO `bac120-nt-full` trajectory prefixes on S3** (`grep -c 'bac120.*nt-full'` = 0). The
  608 bac120 prefixes are the **nt-core** production set, whose frame issues are the separate,
  MAFFT-driven ones documented in the 2026-08-06 entry. So PR #11 repointed the bac120 *configs* at
  nt-full but **no bac120 nt-full trajectories were ever generated** — the bac120 risk is
  **prospective** (the next regeneration would inherit the defect unless `codon_trim` is set), not
  existing published data.
- **The fix EXISTS but is OFF by default.** The card agent implemented opt-in `codon_trim` on branch
  `card-trajectories` (`e28549c`): `np.repeat(mask.reshape(-1,3).any(axis=1), 3)` guarded by
  `mask.size % 3`, wired through both scripts + Snakefile as `--codon-trim` / `codon_trim:` per analysis.
  Default off **by design**, since enabling it changes emitted lengths and therefore the training data.
  Hamming distances are unchanged either way. ⚠ **PR #11 merged 2026-08-09**, so bac120 configs already
  point at nt-full — a bac120 regeneration today reproduces the defect unless the flag is set.
- ✅ **`fullcds/trim_floor.py` is exonerated** — the card agent retracted an earlier claim that it splits
  codons. pal2nal gaps are whole codons, so all three columns cross the threshold together and the column
  and codon rules give byte-identical output. aa-full / nt-full **sequences** remain clean.

### 2026-08-18→21: ⚠ aa-core trimmed with an ACGT occupancy predicate — FIX PUSHED 2026-08-29, odb-mammalia REBUILT but wired to nothing
**Full detail, method and caveats: `phylogenetic/docs/AA_TRIM_ACGT_BUG.md`.** Summary only here.
- **The defect.** `phylogenetic/scripts/trim_alignment.py` counted column occupancy as **A/C/G/T only**.
  On protein that means just Ala/Cys/Gly/Thr count, so any column whose residues exclude those four is
  deleted — **including fully variable ones** (L/I/V/R/K); conservation was never required. It hits
  `rule trim` → `aligned.fasta`, i.e. the **tree builder's input**, not only the ancestral trim.
  `~/odb/.../trim_alignment.py` is a **symlink to bac120's copy**, so one bug, two projects.
- **Scope: aa-core ONLY.** NT-core is correct (ACGT is right for nucleotide); **aa-full / nt-full are
  clean** via `~/odb/phylogenetic/scripts/fullcds/trim_floor.py` (`!= '-'`). `~/card` deliberately uses
  its own `trim_columns.py`. ✅ **No bac120 training data affected — zero AA trajectories exist.**
- **Severity is predicted by per-marker TIP COUNT, not taxonomy** (exact censuses, zero markers spared):
  | dataset | tips/marker | columns destroyed |
  |---|---:|---:|
  | odb-mammalia (12,276) | ~813 | **42.7 %** |
  | bac120 cyano | 2,475 | 23–44 % |
  | odb-fungi (1,121) | ~22k | **17.4 %** |
  | bac120 bacteroidota | 22k | 18–25 % |
  | bac120 pseudomonadota | 249k | 5–7 % |
- **✅ THE DAMAGE — quote this.** 1,200 odb-mammalia markers, columns matched position-by-position:
  **43.7 % of the ancestral protein is ABSENT**, and **6.96 %** of surviving residues disagree with the
  corrected reconstruction. Direct, needs no control, lands where the data is consumed.
- **⚠⚠ DO NOT quote RF for this bug — the topology argument is WITHDRAWN.** Dropping a **random 5 %** of
  columns from the *correct* alignment gives RF **0.499**; the bug gives 0.435 at <10 % loss and 0.563
  overall. RF ~0.5 is the baseline for trees this under-determined, not damage. Only the **slope**
  survives (0.435 → 0.671, r=0.379, n=12,205) — marginal. Rebuild justification is **"built on a
  fraction of the data"** (collection-specific: ~57 % odb-mammalia, 93–95 % bac120 pseudo), NOT "the
  trees are wrong."
- **⚠ Independent finding: the SHIPPED TREES ARE NOT REPRODUCIBLE.** Multithreaded VeryFastTree is
  nondeterministic (RF **0.000** at `-threads 1`, **0.462** at `-threads 2`); production builds at
  `tree=2`. Defeats checksum audits. Unrelated to the trim bug.
- **✅ FIX PUSHED 2026-08-29** (bac120 `e6a9a29`, then odb `69da9dd`): `--alphabet {nt,aa}` in `trim_alignment.py`, default `nt`
  **byte-identical** to old behaviour (a blind swap would make `N` count as occupied and change
  NT-core), wired through both bac120 trim rules and odb's single one. Caller audit: **no remaining
  protein-feeding caller omits the flag**. ⚠ **Pushed bac120 BEFORE odb** — odb's script is a symlink, so
  odb's wiring alone makes `--alphabet` unrecognised and **every odb trim job fails**.
- **⚠ MEMORY TRAP for any rebuild:** AA mode's `ancestral_trim_threshold: 0.001` is justified by a
  157→15 GB drop **measured with the broken predicate**. Post-fix almost nothing is dropped, so AA
  ancestral memory lands far closer to the untrimmed figure. Budgeting off that comment will OOM.
- **State:** odb-mammalia rebuilt → `/mnt/raid/odb/mammalia/wf_aa_fixed` (12,274/12,276, `tree=1`,
  3.15 M columns recovered) but **wired to nothing**; `wf_aa` still canonical and still feeds aa-full,
  nt-full and the shipped trajectories. **NOT rebuilt: bac120 (625), odb-fungi (1,121).** Regenerating
  downstream perturbs `node_id` in the provenance registry — see the 2026-07-08 entry.

### 2026-08-06: Trevor's PR #11 — bac120 configs → bac120-nt-full (MERGED 2026-08-09)
**Detail moved to `phylogenetic/docs/NT_FULL_FRAME_NOTES.md`** — unit tables, the MAFFT-vs-TreeTime
decomposition, and the per-marker measurements. Summary:
- **PR #11's arithmetic is correct, but "strictly better" is NOT supported.** nt-full genuinely fixes
  frame/stops **at the alignment stage** (actino PF00380.20: 24.93 % → 0.02 % of sequences; ~1,300×
  cleaner per codon). The problem is what happens downstream.
- **⚠⚠ THE BENEFIT DOES NOT REACH THE TRAINING RECORDS.** `trajectory.py::trim_path_gaps` and
  `pairwise_trajectory.py::trim_pair_gaps` drop gap columns **individually**, an arbitrary non-×3 set
  per trajectory, destroying the codon phase nt-full establishes: actino PF00380.20 **0.02 % → 42.02 %
  of emitted records**, and nt-full is **worse than nt-core on 3 of 4 cyano markers** per codon.
  Confirmed live on published data in the 2026-08-29 entry (odb 59–66 % off-frame).
- **The causal story is not ancestral reconstruction.** Source CDS is 0.00–0.01 % affected; the effect
  appears at the **nt MSA + column-trim** step (only 10–37 % of MAFFT gap runs are codon-clean), and
  internal nodes are consistently *cleaner* than tips. In nt-full the residual instead traces to
  **non-×3 gap runs in TreeTime's inferred ROOT** (root flagged → median 50.7 % of internal nodes
  flagged vs 5.2 % when clean).
- **⚠ COUNTING UNITS — the same marker is "24.93 % of sequences" AND "0.041 % of bases" (~600× apart).**
  Never quote a rate without its denominator. Per-sequence is binary and flatters nt-core; per-codon
  flatters nt-full. Both are in the doc.
- **The swap also changes the TREE and costs internal nodes**: nt-full is byte-identical to aa-core
  (RF 0.000) while nt-core is an independent topology; actino PF00380.20 internal nodes
  **24,706 → 9,480 (−62 %)**, a direct cut in per-tree training content.
- **⚠ Coverage:** 87 of the 136 markers PR #11 drops **do have nt-full data** — they are oversize
  exports in `s3://pegasus-rayan/archive/phylogenetic_backup/bac120/nt_full_oversize/`. Only 49 are
  genuinely absent. **Recommendation stands: do NOT delete the nt-core S3 data** — it carries an
  independently inferred topology that nt-full does not reproduce, and it is the only artifact tied to
  the 67.5 M bac120 provenance records.
- **Trevor's tip QC (`prune_tree.py`, per-branch div > 1.0 with a ≤20-tip clade guard) MEASURED SAFE**
  on 342 markers: median per-branch div 0.0004–0.004, so the threshold sits 240–1800× above a typical
  branch; median tips lost 0.03–0.37 %, zero cyano markers losing >5 %. One flag: pseudo `PF00687.22`
  loses 13.46 % (p99 = 1.002, sitting on the threshold) — worth a per-marker log line, not a redesign.
  ⚠ Naming collision: PR #1's `--max-divergence 1.0` (cumulative from tip) vs PR #11's
  `max_branch_divergence: 1.0` (single branch) mean different things.

### 2026-08-06: Trevor merged PR #10 (bac120 config resync) — two silent consequences + all four of our PRs rebased
- **PR #10 `resync-bac120` MERGED 2026-08-05 by trvrb** (config-only, 5 × `defaults/bac120-*.yaml`,
  +1566/-1606, **no code**). Main is now `56e8360`. It renames every bac120 analysis key to carry its
  size tier (`bac120-cyano-TIGR00006` → `…-xs`) so the key == the real S3 prefix, repoints `dataset:`
  at tiered Nextstrain paths, and re-derives `seq_length` from live root sequences. 609 → 599 entries
  (+6 actino, −1 cyano, −1 bacillota, −14 pseudo). **Independently verified**: 0/609 OLD keys existed on
  S3 vs 593/599 new ones; `seq_length` checked against real cyano auspice 5/5 exact. The +6 actino adds
  reconcile with the documented "actino NT 118–125" gap (phylo built 125, trajectories only ever 118).
- **⚠ CONSEQUENCE 1 — the rename orphans 67.5M provenance records.** `node_id = sha256("{analysis}|{name}")`
  and `analysis` IS the config key (`Snakefile` passes `--analysis {wildcards.analysis}` →
  `label_auspice_json.py`). Registry census: 116,788,906 records / 14,009 analyses, of which **bac120 =
  67,489,855 (57.8%)**, and **ZERO carry a tier suffix**. So any republished bac120 marker's node_ids no
  longer join `provenance.ndjson.zst`. **Twist that resolves the old open question:**
  `tests/test_provenance.py` pins the SUFFIXED form (`bac120-actinomycetota-PF00380.20-sm` →
  `d5b1dfbcba105d89c01c`), added `ea552f6` on 2026-07-03 — *before* the registry was built on 07-08/09.
  So the new config matches the frozen cross-repo contract and **the shipped registry is the off-contract
  artifact**. The old "does the eval side hash pseudo WITH `-md`?" item is now the general case for all of
  bac120. ⚠⚠ **CORRECTED 2026-09-04: `build_provenance.py` has NO refuse-to-shrink guard and no
  `--force`** (verified: zero references to force/shrink/refuse in the file). A rebuild will silently
  shrink — verify set-equality against S3 instead. The guard is in `upload-to-s3.py` and applies to
  uploads. Decide canonical naming, then rebuild+republish in one window.
- **⚠ CONSEQUENCE 2 — `upload_granular` is now DESTRUCTIVE on production.** It `delete_s3_prefix()`s then
  re-uploads only `*.tar.zst` + `auspice.json` (`_is_uploadable`). **`branches.tsv` is NOT in that set**
  and exists at all 608 prefixes. Before #10 the delete hit nonexistent *bare* prefixes and was harmless;
  now it hits the real ones → **a bac120 upload on today's main deletes all 608 `branches.tsv` sidecars.**
  The refuse-to-shrink guard covers only root rollups + `pooled/`, NOT per-analysis prefixes.
  ⚠⚠ **THE "HARD ORDERING CONSTRAINT" HERE IS WITHDRAWN (2026-09-04).** This entry used to say
  "PR #9 must land before ANY bac120 upload run". **Wrong — the omission is deliberate upstream.**
  trvrb closed PR #3 (`upload-branches-tsv`) on 2026-07-08 and explicitly stripped the same commit
  from PR #9 on 08-19: *"All this looks great except for the upload of branches.tsv ... I stripped
  this commit."* His invariant is that `results/` locally == what gets uploaded, and `branches.tsv`
  lives in `data/`; PR #5 (merged) is the sanctioned replacement, relocating the labeled
  `auspice.json` into `results/` as a superset. **The published prefixes are the anomaly** — they
  carry the file only because the July run executed an uncommitted local patch, one day after #3
  was closed. Proposed three times, declined three times. Do not re-add it.
  ⚠ Still genuinely open, and a human's call: (a) trvrb *suspects* but nobody has verified that
  `auspice.json` subsumes `branches.tsv`; (b) existing prefixes have the file and regenerated ones
  will not — raise that inconsistency rather than letting it appear silently in a re-upload.
- **⚠ BUG IN OUR OWN PR #9, not caught by git:** main gained `--dry-run` in `d952311` *after* #9 branched;
  #9's `branches.tsv` upload calls `s3.upload_file(...)` **unconditionally**, so post-merge
  `upload-to-s3.py --dry-run` would really upload. Needs a one-line `if not args.dry_run:` guard. NOT yet
  fixed.
- **Other findings from the #10 review (agent, read-only):**
  - `_alignment_mem_gb` regression risk: new `seq_length`s are much smaller (bacillota median **0.24×**,
    actino 0.38×; pseudo unchanged 1.00×). The old inflation was load-bearing slack — jobs now book ~4×
    less and pack ~4× denser under `--resources mem_gb=160`, and `alignment.py` is a documented OOM /
    deceleration hotspot at bacillota+pseudo scale. Re-tune before a large rebuild.
  - **15 live prefixes now orphaned** (on S3 + in the registry, in no config): `bac120-bacillota-TIGR00580-md`
    + 14 `bac120-pseudomonadota-{TIGR00344,00392,00396,00472,00487,00580,00593,00634,00643,00963,01391,02013,02397,02432}`.
  - ⚠ **Contradiction to check:** #10 drops `bacillota TIGR00580` as "no root sequence", but the 2026-05-20
    entry says it was rebuilt with `--include-root-sequence-inline` and re-uploaded — to the **UNTIERED**
    URL `bac120/bacillota/TIGR00580`, whereas #10 checked the **tiered** `bac120/bacillota-md/…`. Likewise
    the 3 pseudo exclusions match the documented 14-marker root-sequence omission, which is fixable via the
    `auspice_raw_root-sequence.json` sidecar path (still wired: `Snakefile`, `alignment.py`). So "not
    buildable" may mean "not buildable from Nextstrain alone". Needs an authenticated NS check (the review
    had no NS auth, so ALL live-URL claims in #10 are unverified).
  - `snakemake … upload` does NOT work for bac120 (no `pooled:` block; inherits `source_filter.phylo:
    ".*-phylo$"` → matches 0 analyses). **Use `upload_granular`.**
  - README.md is stale (actino 118 / bacillota 122 / pseudo 122, "608 datasets", untiered URL pattern).
- **ALL FOUR OF OUR PRs REBASED onto `56e8360` + force-pushed 2026-08-06** (`--force-with-lease`, no
  conflicts, tests pass on each: #7/#8/#9 54 passed, #1 60 passed). All report **MERGEABLE/CLEAN**:
  | PR | branch | new head | base |
  |---|---|---|---|
  | #7 | `fix/sampling-determinism` | `99d0b6e` | main |
  | #8 | `feat/tip-weights` | `b68288d` | `fix/sampling-determinism` (still stacked) |
  | #9 | `fix/trajectory-provenance-race` | `4ec2577` | main |
  | #1 | `feat/divergence-truncation` | `7a926b5` | main |

### 2026-07-08 to 07-09: Universal provenance registry + odb-mammalia trajectories (the "regen everything" that became provenance-only)
- **Universal provenance registry SHIPPED** → `s3://pegasus-training-data/trajectories/provenance.ndjson.zst`
  (**14,009 trees, 116,788,906 node records, 3.0 GiB** = 3,183,875,586 bytes). One NDJSON line per
  tree node: `node_id = sha256("{analysis}|{name}")[:20]` + `analysis, name, node_type,
  parent_node_id, depth`(=div) + node_attrs (`train_test, genome_id, marker_id, phylum, length`…).
  Built by `~/trajectories/scripts/build_provenance.py` aggregating labeled auspice JSONs (it derives
  the analysis name from the parent dir → labeled auspice MUST live at `labeled/{analysis}/auspice.json`).
  Covers **1,729** (bac120 5-phyla 608 + odb-fungi-nt-full 1,121) + **6 viral** (cytb/flu-h3/n450/
  rdrp×3) + **12,274 odb-mammalia-nt-full**. Does NOT include `spike-lg` (see open items).
- **The regen-that-wasn't (key decision).** User asked to "regen trajectories for everything" (traj code
  changed). A delegated pre-check REFUTED a naive regen: per-node sequences ARE seeded/deterministic
  (byte-identical), BUT `pegasus-research/main` **dropped divergence-truncation** → forwards would
  silently change (truncated→full) + pairwise sampling differs, and `node_id` only reaches the JSONL/
  auspice, NOT the FASTA shards. So the clean path = **do NOT recompute existing shards**; only *add*
  `provenance.ndjson.zst` (node_id is derivable from existing FASTA node-names via the registry).
  **Existing bac120/odb-fungi/viral trajectory SHARDS were left byte-for-byte untouched on S3.**
  Method per analysis: download auspice (nextstrain) + **REUSE existing S3 `branches.tsv`** → label
  → aggregate. 72 auspice came from S3 fallback (61 odb oversize + 11 pseudo reconstructed from
  branches.tsv, each flagged `div_approx:true`). The 6 viral needed their `branches.tsv` *regenerated*
  (seeded split, deterministic) — the split, not the shards.
- **odb-mammalia-nt-full TRAJECTORIES — the first-ever mammalia trajectories** (were "deferred").
  12,274 markers, div-truncated **`--max-divergence 1.0 --min-nodes 3`** (matching bac120/fungi),
  `pairwise_train_limit` 100k. Generated on a git **worktree** `/mnt/raid/traj_mammalia` checked out on
  `feat/divergence-truncation` (`d59cfa8`) so it wouldn't disturb `~/trajectories` (on `main`, in use by
  the provenance build). Config fed from LOCAL auspice `/mnt/raid/odb/mammalia/wf_ntfull_export/auspice/
  {marker}/{marker}.json`. Uploaded to `s3://…/odb-mammalia-nt-full-{marker}/` (forwards+pairwise shards
  + branches.tsv), then folded into the provenance registry. **odb/CLAUDE.md still says mammalia
  "trajectories deferred" — now DONE; update it.**
- **Gotchas hit (all worth knowing for any future div-truncated regen):**
  - **`summary.json` write race.** Every `trajectory.py`/`pairwise_trajectory.py` job read-modify-writes
    ONE shared `results/summary.json`; under 48-way parallelism it corrupts → `JSONDecodeError` → job
    fails (`--keep-going` does NOT retry in-run). `main` has an `fcntl.flock` fix (commit `7570973`) in
    `trajectory.py` but **NOT in `pairwise_trajectory.py`**, and the div-truncation branch lacks both.
    Fixed by porting the flock to pairwise; a `--rerun-incomplete` sweep then recovered the ~8,000
    race-failed pairwise cleanly (0 errors).
  - **`scripts/upload-to-s3.py` is too slow at 12k prefixes** (serial delete-then-upload ≈ 0.13/s → days).
    Replaced with parallel `aws s3 sync … | xargs -P16` ≈ 3/s (~1h). It also did NOT ship `branches.tsv`.
  - **`branches.tsv` 5-column bug (SILENT data corruption).** Mammalia branches.tsv (div-truncation
    branch) has 5 cols `parent,child,hamming,div,train_test`; older ones have 4 (no `div`).
    `label_auspice_json.py` hard-read index 3 = `train_test` → on 5-col that's `div` → would have
    labeled **every mammalia node "train"**. Fixed to resolve columns by HEADER name.
- **Two-PR plan for the trajectory-repo fixes (NOTHING PUSHED):**
  - **`fix/trajectory-provenance-race` = GitHub PR #9** (opened 2026-07-24, rebased onto main, 0 behind /
    4 ahead, 5 files). ⚠ Formerly called "PR #1" in these notes — that shorthand collides with the REAL
    GitHub PR #1 (divergence-truncation); use branch names. Test-merges cleanly against #7 and #8. The clean, low-risk subset that applies to main:
    `alignment.py` `.get('mutations')` guard · `build_provenance.py --from-file` + skip-bad-tree ·
    `label_auspice_json.py` header-based columns · `pairwise_trajectory.py` summary.json flock ·
    `upload-to-s3.py` ship branches.tsv. (Excluded on purpose: the pairwise **4-tuple `parse_branches`
    unpack** — would BREAK main's 3-tuple; and `trajectory.py` flock — main already has it.)
  - **divergence-truncation → main.** ⚠ **Naming trap (corrected 2026-07-24): this is GitHub PR #1 on
    `pegasus-research/trajectories`, ALREADY OPEN since 2026-06-03** — do NOT confuse it with the
    July "PR #1" shorthand for `fix/trajectory-provenance-race`, which has no PR at all. Use branch
    names, not PR numbers. **REBASED + force-pushed 2026-07-24** → head `c0526cd`, now 0 behind / 3 ahead
    of main, GitHub reports MERGEABLE/CLEAN, 60/60 tests pass, and a real cyano round-trip confirms
    4-col `branches_raw.tsv` → 5-col `branches.tsv` with div populated on all rows and the same 345 test
    labels main produces. ⚠ The stale LOCAL branch (2 old commits, 25 behind the remote) was discarded —
    backup ref `backup/dt-local-stale` (`5ce3975`); always take the REMOTE head for this PR.
    ⚠ **`main` has NO divergence truncation at all.** All production forwards (bac120/fungi/mammalia) rely on it, but it only lives on
    `feat/divergence-truncation`, which is **4 commits BEHIND main** + carries the feature
    (`a7431f0`/`c29419a`/`d59cfa8`: truncation logic + branches.tsv `div` column + Snakefile
    `--max-divergence`/`--min-nodes` wiring) + the 4-tuple `parse_branches`. Needs a rebase-forward +
    careful merge. The consequential PR.
- **Open items:**
  - **`spike-lg`** (7th viral) genuinely can't join cheaply: it's an **UShER** dataset (only branches.tsv,
    no auspice.json — which build_provenance requires; `usher`/`matUtils` not installed; source is the
    full Viridian 202409 tree = day-scale reconstruction). Registry is 6/7 viral by necessity.
  - **pseudo `node_id` uses the NO-TIER key** `bac120-pseudomonadota-{marker}` (the `-md` in the config
    key was stripped, per the uniform "no tier" rule). **If the eval/consumer side hashes pseudo WITH
    `-md`, ~11M pseudo node_ids won't join** — confirm with Zehui/Trevor.
  - **Cleanup pending on `/mnt/raid` (~1.9 TB reclaimable):** `traj_mammalia` worktree (983 G, shards on
    S3 — `git worktree remove` after PR fixes are safe), mammalia workspace (892 G, backed up),
    `provenance_build` (labeled/ + the 3 GB registry).

---


### 2026-07-03: NT-full completion (odb + bac120), odb trajectory upload, div-outlier pruning, 4-rep slide deck
- **bac120 NT-full — DONE, all 5 phyla / 625 markers.** Restored bac120 nt CDS from S3
  `ingest_backup`, ran `Snakefile.fullcds` (`full_mode=nt`) per phylum reusing the bac120
  aa-core trees → export → `prune_bad_tips.py` → deployed to
  `nextstrain.org/groups/trajectories-private/bac120-nt-full/{phylum}/{marker}`
  (phylum sub-dirs: cyano/bacter/actino/bacillota/pseudo). **530 to nextstrain + 95 oversize
  to S3** (`phylogenetic_backup/bac120/nt_full_oversize/{phylum}/`). Full pruned-auspice
  backup: `bac120_ntfull_auspice_jul2026.tar.zst` (1.58 GB). Workspace
  `/mnt/raid/bac120_ntfull/wf_{phylum}_export/` (auspice + pruned/). Bacterial trees are
  shallow → nt ancestral is small/fast (vs the odb fungal wall).
- **odb-fungi NT-full TRAJECTORIES generated + uploaded — the session's main deliverable.**
  1121 markers, forwards + pairwise, from the div-pruned nt-full auspice via `~/trajectories`
  (config `/mnt/raid/trajectories/odb_ntfull/odb-ntfull.yaml`, analyses `odb-fungi-nt-full-{marker}`).
  **366 GB / 21,445 objects → `s3://pegasus-training-data/trajectories/odb-fungi-nt-full-{marker}/`**
  (each prefix has forwards/pairwise shards + a `branches.tsv` sidecar). Verified S3-object
  count == local exactly. Gotchas: (a) transient `pairwise` JSON races under heavy
  parallelism → retried to success by `--keep-going`/`--rerun-incomplete` (all 1121 complete);
  (b) `scripts/upload-to-s3.py` hard-requires `AWS_ACCESS_KEY_ID`/`AWS_SECRET_ACCESS_KEY` as
  **env vars** — this box uses IAM *user* rayan.chikhi via `~/.aws/credentials`, so export them
  (`aws configure get …`) before the `upload` rule; (c) one uncommitted local fix to
  `~/trajectories/scripts/alignment.py` — `node.branch_attrs['mutations']` → `.get('mutations', {})`
  — needed because `Snakefile.export` emits zero-mutation nodes without the key (correct: a
  no-mutation node inherits its parent). NOT pushed (never-push rule) — candidate PR.
- **Div-outlier LEAF pruning for odb (robust threshold).** odb fungal trees are deep/saturated;
  a few long-branch tips (root-to-tip div) compress the whole tree view. Pruned by **root-to-tip
  divergence, not terminal branch length** (terminal-bl misses internal-branch + deep-baseline
  outliers, and `preserve_branch_length` relocates hidden internal long branches onto survivors).
  Flat `div>20` **over-prunes deep-baseline markers** (100952 median div 26.9 → gutted to 3 tips),
  so switched to **robust `thr = max(20, 4×median_div)` per marker** (`flag_div.py`, K=4). Only
  ~24 aa + 2 nt markers actually needed the robust re-run; shallow markers (median<5) keep thr=20
  unchanged. Pruning changes the ancestral (treetime is deterministic; re-run confirmed a real
  ~3.5% shift) so we **re-ran refine→ancestral→export**, not display-prune. Scripts folded
  into the repo `~/odb/phylogenetic/scripts/prune/` (`flag_div.py`, `rerun_job.sh`,
  `mem_launcher.sh`, `upload_pruned.sh`, + `slides_4rep.html`); the `/mnt/raid/odb/fungi/prune/`
  workspace is disposable. bac120 was
  **scanned and did NOT need pruning** (shallow, max-div ~10–70, no saturation caps).
- **Mem-aware oversubscribing launcher** (`mem_launcher.sh`) — packs the 128 cores by launching
  1-thread treetime jobs until MemAvailable hits a reserve floor, with a hard concurrency cap +
  swap brake + live-tunable control files (cap.txt/reserve.txt/pace.txt). Playbook + the
  ramp-lag OOM failure mode written up in `~/odb/MEM_AWARE_LAUNCHER.md`.
- **4-representation slide deck** (`/mnt/raid/odb/fungi/prune/slides_4rep.html`, published as a
  claude.ai Artifact). Thesis: **two trees (nucleotide + protein), four ancestral representations** —
  NT-core is an *independent* topology (RF **0.587** from the aa-core tree that aa-core/aa-full/nt-full
  share; measured this session). Key correction captured in the deck: **nt-full is clean/in-frame**
  (~2 stops in 6591 aa — it's the codon back-translation of the clean aa-full protein), NOT frame
  garbage like NT-core; its cost is DNA/codon width (3×), its gain is synonymous signal.
- **Legacy odb Nextstrain datasets retired** — 1113 old MAFFT-era `odb/{marker}` datasets deleted
  from nextstrain (remote only, 0 local); `odb-fungi*` is now the sole odb view.

### 2026-06-22 to 06-24: full-CDS ancestral, nextstrain rename, branches.tsv sidecars
- **Full-CDS AA ancestral rebuild → `phylogenetic/docs/aa_full.md`.** All **625** AA
  trees re-aligned over the ENTIRE CDS (not just the hmmalign conserved match
  columns), on the *fixed* conserved-AA topology, ancestral by TreeTime
  (gap-aware; IQ-TREE is wrong here — fills gaps → bloat). Recovers full-length
  ancestral proteins (≈ leaf length vs conserved's ~55–85%), 0 internal stops,
  core 0.84–1.00 preserved. Output `/mnt/raid/fullcds_rebuild/{phylum}/{marker}/tt15/`.
  Method, the ≥15-genome column floor (6 markers relaxed to ≥250), the X→gap and
  tiny-marker fixes, and the terminal-`*` caveat are all in `phylogenetic/docs/aa_full.md`.
- **nextstrain now carries THREE parallel views** (groups/trajectories-private):
  `bac120` (NT codon, production) · `bac120-aa-core` (conserved match columns —
  **RENAMED from the old `bac120-aa`**) · `bac120-aa-full` (full-CDS, **new**).
  AA sets are 625 each; `-core` and `-full` share the topology, only the
  ancestral *sequence* differs (core vs whole protein). Build path: reuse the
  conserved workspace's `branch_lengths.json`/`metadata`/`traits`/`colors`, swap
  in full-CDS muts via `treetime_to_node_data.py`, `augur export v2
  --include-root-sequence-inline`, then `prune_bad_tips.py`.
- **`NT-full` = the 4th cell of the {NT,AA}×{core,full} matrix. DONE for both odb AND bac120
  (2026-07-03) — see the 2026-07-03 session entry below.**
  The other three: NT (0.001-trimmed codon space, production) · aa-core (conserved
  match cols) · aa-full (full-length protein). NT-full = **full-length nucleotide
  ancestral**: back-translate the aa-full protein alignment to codons (pal2nal: each
  aa column → its 3 nt cols from the original CDS), then nucleotide ancestral over the
  full length. The protein alignment is **re-derived with FAMSA** (deterministic →
  byte-identical to aa-full's, so logically the same alignment but recomputed — which
  is why the **nt CDS is a required input**, not literally "free"); protein-guided
  codon alignment still beats direct nt FAMSA/MAFFT (4-letter alphabet inflates). Densest trajectory data of the four (synonymous subs + full
  length; aa-full collapses synonymous changes). **Catch:** sits on aa-full's
  conserved-AA topology, not an independent NT tree (independent full-length NT would
  mean nt ancestral on the ~70k-col inflated alignment = the ~150 GB/marker wall we
  trim to avoid).
  - **Polished pipeline: `~/odb/phylogenetic/Snakefile.fullcds`** — does aa-full AND
    nt-full via `full_mode=aa|nt` (rules: proteins → FAMSA → backtranslate[nt] →
    floor+treetime), reusing per-marker aa-core trees. Validated (codon root = exactly
    3× aa-full's floored aa cols). **RUNNING for odb** (`/mnt/raid/odb/fungi/wf_ntfull`).
  - **bac120 NT-full DONE (2026-07-03)** — ran the same Snakefile with bac120 inputs
    (`markers_dir` = bac120 nt CDS restored from S3 `ingest_backup`, `aa_tree_dir` = bac120
    aa-core trees per phylum). All 625 exported + bad-tip-pruned + deployed to nextstrain
    `bac120-nt-full/{phylum}/{marker}` (530 nextstrain + 95 oversize→S3). Auspice backed up:
    `s3://pegasus-rayan/archive/phylogenetic_backup/bac120/bac120_ntfull_auspice_jul2026.tar.zst`.
    Ran FAST for bac120 (shallow bacterial trees, small ancestral). See the 2026-07-03 entry.
- **`branches.tsv` sidecars on S3.** Every production trajectory prefix
  (`s3://pegasus-training-data/trajectories/bac120-{phylum}-{marker}[-tier]/`) now
  has a `branches.tsv` = the tree as `parent·child·hamming·train_test`.
  Trajectories→tree is **not invertible** (forwards div-truncated, pairwise
  capped), so this is the recoverable tree + the exact clade-level split, for
  population-level model evaluation. Regen recipe (deterministic): post-prune NT
  auspice → `scripts/alignment.py` (reconstruct all nodes) → `branches.py` →
  `train_test_split.py --seed 42` (bac120 uses the default split params:
  test 0.1, mutations_back 5, max_clade 0.01). 14 pseudo + bacillota TIGR00580
  had no usable nextstrain auspice (the documented root-sequence omission) →
  re-exported from the phylo backup's `nt_muts.json`
  (`s3://pegasus-rayan/archive/phylogenetic_backup/bac120/{phylum}*.tar.zst`,
  layout `results/{marker}/`; bacillota tarball has a `bacillota/` top prefix).
  Going forward `upload-to-s3.py` ships branches.tsv automatically
  (pegasus-research/trajectories PR #3).

### 2026-06-08 to 2026-06-11: AA full rebuild — all 5 phyla COMPLETE
All 5 phyla rebuilt as **amino-acid protein trees** (hmmalign + LG+G), full
tip counts (no subsampling), bad-tips pruned, uploaded to nextstrain
`bac120-aa`. **625 markers total** live at
`nextstrain.org/groups/trajectories-private/bac120-aa/{phylum}/{marker}`:

| Phylum    | AA markers | NT (production) | notes |
|-----------|-----------:|----------------:|-------|
| cyano     | 123 | 123 | full parity |
| bacter    | 124 | 124 | full parity |
| actino    | 121 | 118-125 | ~NT parity |
| bacillota | 134 | 122 | **+12 over NT** (markers NT couldn't tree) |
| pseudo    | 123 | 122 | ~NT parity (249k tips) |

Phylum sub-dirs differ from the NT nextstrain naming: AA uses bare phylum
(`bac120-aa/cyano/`, `/bacter/`, `/actino/`, `/bacillota/`, `/pseudo/`),
NT uses size-tier (`bac120/cyano-xs/`, `/bacteroidota-sm/`, etc.).

**Working dirs** (per phylum, `/mnt/raid/`): `cyano_aa_phylo`,
`bacter_aa_full`, `actino_aa_full`, `bacillota_aa_full`, `pseudo_aa_full`.
Pruned auspice JSONs were collected at
`/mnt/raid/aa_vs_nt_report/auspice_pruned_full/{phylum}/` (local dir
deleted 2026-07-26; regenerable from the `bac120-aa` nextstrain
datasets). Markers-only
S3 backups written for actino + pseudo:
`s3://pegasus-rayan/archive/ingest_backup/bac120/{actinomycetota,pseudomonadota}_markers_only.tar.zst`
(660 MB / 1.7 GB — vs 250 / 398 GB full reingest tarballs).

**Snakefile patches (committed):**
- `f554336` — VFT 5-min timeout + RAxML-NG `--search1` + `bestTreeCollapsed`
  fallback. Non-pathological VFTs finish p95 ~125s even at 53k tips;
  pathological ones spin forever, so timeout → RAxML rescue.
- `f447eef` — AA mode defaults `ancestral_trim_threshold: 0.001` (157→15 GB
  ancestral memory at bacillota scale) + 2 h timeout on the RAxML rescue.

**Scaling lessons (hard-won):**
- **`--set-threads tree=4`** is essential. Default `threads:16` lets only
  3-6 trees run at once; tree=4 → 12-24 concurrent. Without it, refines
  starve and the run stalls for hours.
- **`--set-resources tree:mem_gb=3`** at pseudo scale. The tree rule's
  `mem_gb=15` formula (tuned for NT) over-reserves; at 249k tips 20 trees ×
  15 GB = 300 GB booked, blocking all refine jobs. RAxML parsimony actually
  uses ~1-2 GB. Override frees the budget so refines schedule.
- **RAxML `--search` (full) eats ~100 GB RSS per process at 249k taxa** —
  only 2 concurrent safely on a 369 GB box. `--search1` (1 parsimony tree)
  is far lighter and the only viable rescue at that scale.
- **VFT `-fastest`** rescues ~25 % of pathological markers in minutes;
  the rest resist every tool. Different random seeds sometimes succeed where
  a prior run spun (actino TIGR00006 finished in 79 s on a later attempt
  after timing out earlier).

**Pathological markers** (VFT spins, internal timer freezes while wall
climbs): ~2-3 per small phylum, up to ~18-23 at pseudo (249k) scale. The
`bestTreeCollapsed` workaround is critical — collapsing RAxML's tens of
thousands of near-zero branches into polytomies drops tree depth from
~7000 to ~70, which lets the downstream Bio.Phylo `ladderize`/`dfs` calls
(O(N²) on caterpillar trees) finish in seconds instead of hanging for hours.

**Deliverables:**
- NT-vs-AA comparison report (9 markers: PF00380.20, TIGR00006, TIGR03625 ×
  cyano/bacter/actino). Archived at
  `s3://pegasus-rayan/archive/reports/aa_vs_nt_report_jul2026.tar.zst`
  (12 MB — contains `report.html`, `report_standalone.html` [4.4 MB,
  base64-embedded screenshots, offline-portable], `images/`, `full_images/`,
  `auspice_screenshots/`). Local `/mnt/raid/aa_vs_nt_report/` deleted
  2026-07-26 after upload. Real auspice screenshots via headless playwright
  against a local `auspice view` server. Bipartition concordance 67-80 %
  of splits shared, those splits holding 78-91 % of tree length — deep
  backbone agrees, tip-level low-signal terminals differ.
- NT runtime audit in `phylogenetic/docs/NT_RUNTIME_NOTES.md`.

**Sanjay NONSENSE_FRAMESHIFT audit + AA-fixes (the key result):** moved to
`phylogenetic/docs/ANCESTRAL_ASR_NOTES.md`. Production NT trajectories have ancestral nodes whose
translated sequence carries internal stops / in-frame deletions (453,394 distinct
faulty nodes; the root is flagged in 95% of trees → ~100% trajectory
contamination, though <1% of nodes by raw count). AA trees have 0 such faults by
construction (hmmalign absorbs stops at the alignment step). Full recount,
truncation-doesn't-fix-it analysis, and 10-combo multi-marker reproduction there.

### 2026-06-06 to 2026-06-07: AA + hmmalign rebuild pilot
- Added `seq_type: "aa"` pipeline path behind a config flag (commit `e0b761c`,
  `c03d282` drops VFT `-gamma` to avoid PairLogLk numerical hang on certain
  markers). Code in `phylogenetic/Snakefile` + `phylogenetic/scripts/`:
  `hmm_align_postprocess.py`, `treetime_to_node_data.py`, `translate_markers.py`.
- Pipeline: back-translate per-marker NT FASTAs (table=11) → hmmalign vs
  per-marker GTDB-Tk HMM → VFT LG / RAxML-NG LG+G → augur refine with
  `--branch-length-inference input` (keeps tree-builder's branch lengths,
  bypasses TreeTime's AA-as-unknown ambiguity) → `treetime ancestral --aa`
  + `treetime_to_node_data.py` converter (augur ancestral has no AA-only
  path) → augur export.
- Pilot results (PF00380.20, TIGR00006, TIGR03625 × cyano/bacter/actino):
  AA vs production NT trees share **67-80% of bipartitions** and those
  shared splits hold **~75-91% of total tree length** — agreement on the
  deep backbone, disagreement at tip-level low-signal terminals. RF distance
  alone (which read ~30%) was misleading on this point.
- Markers-only S3 backup written for actino at
  `s3://pegasus-rayan/archive/ingest_backup/bac120/actinomycetota_markers_only.tar.zst`
  (660 MB — vs 250 GB full reingest). Should do the same for pseudo.
- AA auspice JSONs uploaded to nextstrain at
  `nextstrain.org/groups/trajectories-private/bac120-aa/{phylum}/{marker}`.

#### Pathologies surfaced
- **VFT `-gamma` numerical hang** on certain AA markers (TIGR00435,
  TIGR00634, TIGR01128 in cyano; TIGR00396, TIGR00580, TIGR01953 in actino):
  internal timer freezes early in NNI, wall climbs forever. Patch dropped
  `-gamma` from AA mode in `c03d282`; some markers still spin even without
  gamma. RAxML-NG `--search1 --model LG+G` is the reliable fallback for
  these pathological alignments.
- **`-fastest` doesn't always escape it** at large scale (53k actino
  TIGR00006 still spun).
- **Bio.Phylo O(N²) hot loops on unbalanced trees**:
  - `augur refine` hangs in **`Bio.Phylo.ladderize()`** → recursive
    `count_terminals()` is O(N²) on caterpillar/unbalanced trees. Production
    runs at 49k/122k/249k tips refined in 7-20 seconds because their trees
    (VFT or full RAxML `--search`) were balanced enough to stay in the
    O(N log N) regime. Our actino TIGR00006 came out of RAxML-NG `--search1`
    with **36,086 near-zero branches out of 53k** — comb-like — triggering
    the worst case. py-spy showed pure `ladderize`→`count_terminals` recursion
    for 70+ minutes.
  - `treetime ancestral --aa --method-anc ml` similarly hangs in
    **`Bio.Phylo.BaseTree.dfs()`** recursion on the same unbalanced tree.
  - Workaround: skip `augur refine` for the pathological tree. ete3 reads
    the 53k-tip newick in 2 seconds, names internal nodes, and emits a
    minimal `branch_lengths.json` (`{"nodes": {name: {"branch_length": ...}}}`).
    Then run `treetime ancestral` with a faster method (`--method-anc
    parsimony` or `fitch`) and feed augur export directly.
- **augur filter `--min-length` only counts ACGT** → silently drops every AA
  sequence. Fix in the Snakefile: override `min_length: 0` in AA mode (done).
- **`subsample_max: 5000` default** in `defaults/config.yaml` was inherited
  into the first AA workspaces; production NT had overridden it to 0 per
  phylum. For fair AA-vs-NT comparison, override `subsample_max: 0` in
  per-marker `default_marker_config`.
- **`prune_bad_tips.py` was not applied to AA outputs** in the first pass
  — bad-tip lists in `phylogenetic/qc/{phylum}-bad-tips.txt` need to be
  applied to the AA auspice JSONs to match production NT (which already had
  them removed).

### 2026-05-16 to 2026-05-20: Divergence-Truncated Trajectory Regen
- Regenerated all bac120 trajectories with new trajectory-pipeline code:
  PR #19 (alignment.py O(n) reconstruction, 300x speedup) + PR #20
  (divergence-based truncation of forwards trajectories)
- Truncation params: `--max-divergence 1.0 --min-nodes 3` (forwards
  trajectories truncated at cumulative `node_attrs.div` <= 1.0 from the tip;
  trajectories with <3 nodes after truncation are dropped, never extended)
- Input: post-prune auspice JSONs from `phylogenetic/qc/prune_bad_tips.py`
  (long-branch bad tips removed) — see Long-Branch Outlier QC section
- **Final: 608/608 markers** on S3. `bac120-cyano-TIGR00020` excluded (stale,
  not on nextstrain). `bac120-bacillota-TIGR00580` initially dropped — its
  phylo `augur export` had produced a broken auspice (no root sequence AND no
  `nuc` branch mutations; live nextstrain dataset was broken the same way) —
  then **rebuilt 2026-05-20** by re-exporting from phylo intermediates in
  `bacillota_full.tar.zst` (tree.nwk + branch_lengths.json + nt_muts.json +
  traits.json) with `augur export v2 --include-root-sequence-inline`,
  re-pruning with `prune_bad_tips.py`, regenerating trajectories the same way
  as the other 607. 121,228 tips → 104,951 train + 8,419 test trajectories,
  uploaded as `bac120-bacillota-TIGR00580-md/` (759 MB). Rebuilt+pruned auspice
  also uploaded to `nextstrain.org/groups/trajectories-private/bac120/bacillota/TIGR00580`
  — live dataset now fixed.
- **Root-sequence omission**: 14 pseudomonadota markers' phylo auspice JSONs
  lacked inline `root_sequence` (exported without `--include-root-sequence-inline`).
  Fixed by extracting root sequences from phylo `nt_muts.json` (in S3
  `phylogenetic_backup/bac120/pseudomonadota_apr2026.tar.zst`), writing
  `auspice_raw_root-sequence.json` sidecars; each verified by reconstructing a
  leaf from root + branch mutations
- Regen ran on 16-core/61 GB box, `--resources mem_gb=55` (caps ~6 concurrent
  heavy jobs); ran ~overnight
- Output: `/mnt/raid/trajectories_regen/results/` (88 GB), uploaded to S3
- S3 prefix naming uses size tiers: cyano `-xs`, bacteroidota/actinomycetota
  `-sm`, bacillota `-md`, pseudomonadota bare suffix. Trajectory config
  `target_analyses` names differ (pseudo has `-md`, others bare) — upload
  remaps local dir name -> S3 prefix per phylum
- PR #19 also: dropped dead `sys.setrecursionlimit()` from alignment.py (it
  was overwritten by the augur import, which sets the limit from
  `AUGUR_RECURSION_LIMIT` env var; default 10000)

### 2026-04-05 to 2026-04-27: Pseudomonadota Processing
- 249,229 genomes, 122 markers with >=100 sequences (largest phylum, 2x Bacillota)
- GTDB-Tk batched processing (13 batches, ~21 hours) — fixed ARG_MAX bug in `run_gtdbtk_batched.sh` (`mv` glob exceeded 2.6 MB limit with 20k dirs, switched to `find -exec mv -t`)
- Added `start_batch` resume param and per-batch `collect_markers` to batched script
- MAFFT `--parttree` for 249k sequences, VeryFastTree for all 122 trees
- Dynamic `resources: mem_gb` added to trim (5x filesize) and tree (4x filesize) rules
- 8 markers needed serial retry (MAFFT/VFT OOM from concurrent memory pressure)
- VFT SPR takes 8-18h per tree at 249k taxa; largest markers (40 GB alignment) need 60+ GB RSS
- N→gap conversion: `sed -i '/^>/!s/N/-/g'` on all aligned.fasta + aligned_ancestral.fasta, then reran ancestral + export only (trees unaffected by N vs gap)
- Caution: `--rerun-triggers mtime` after touching alignments triggers tree rebuilds; use `--allowed-rules` or `touch` tree files
- Killing snakemake doesn't kill child processes (VFT, augur) — must kill children separately
- alignment.py in trajectory pipeline decelerates on deep tree nodes (~75 nodes/s → 1.5 nodes/s); 280k-node tree took 17h
- Ancestral memory: ~30x aligned_ancestral.fasta size (134 GB RSS for largest marker)
- 54 GB on S3, all 122 auspice JSONs on nextstrain
- Phylo config: `phylogenetic/configs/pseudomonadota.yaml`

### 2026-03-13: Bacillota Processing
- 122,669 genomes, 122 markers with >=100 sequences
- GTDB-Tk batched processing (7 batches, ~10.5 hours) via `run_gtdbtk_batched.sh`
- MAFFT `--parttree` for 122k sequences (standard MAFFT OOM'd on O(n²) distance matrix)
- VeryFastTree for all 122 trees (4-36 GB RAM each, 16 threads)
- Two-stage trimming: `ancestral_trim_threshold: 0.001` reduces 57k→6k columns for ancestral
- Dynamic `resources: mem_gb` based on alignment filesize (refine: 15x, ancestral: 33x multiplier)
- Multiple OOM episodes resolved by increasing mem_gb and switching to serial for large jobs
- All 122 auspice JSONs completed
- Phylo dir: `/mnt/raid/bac120/phylogenetic/bacillota/`
- Trajectory dir: `/mnt/raid/trajectories/bacillota/`
- Trajectory config: `bacillota_config.yaml` (seq_length from aligned_ancestral.fasta)
- Trajectory data setup: `data/{analysis}/auspice_raw.json` symlinked from phylo auspice dir

### 2026-02-22: VeryFastTree Integration
- Installed VeryFastTree 4.0.5 (`/usr/local/bin/VeryFastTree`), built from source (OpenMP+AVX512)
- Benchmarked on 5 bacteroidota markers (22k seqs) and 1 actinomycetota marker (50k seqs)
- VFT finds best lnL on all markers, uses 4-9x less memory than IQ-TREE, 2-5x less than RAxML-NG
- At 50k taxa: 101 min / 1.7 GB (vs RAxML-NG 4.5h / 17 GB, IQ-TREE OOM)
- Added `tree_builder` config option to Snakefile: `"raxml-ng"` (default) or `"vft"`
- Added VFT trees + Auspice JSONs to tree_comparison for all markers
- Created `scripts/alignment_identity_mmseqs.py` for MMseqs2-based pairwise identity (results in `results/identity_mmseqs.tsv`); MSA-based approach preferred at 22k scale (MMseqs2 prefilter misses 50-70% of pairs)

---

# Appendix — the pre-2026-09-17 `CLAUDE.md` header and tail sections, verbatim

⚠⚠ **This appendix is a SNAPSHOT, not current state.** It is the text of every non-session-history
section of `CLAUDE.md` as it stood immediately before the 2026-09-17 restructuring. Those sections
were **condensed** into the new `CLAUDE.md` or distributed into `phylogenetic/docs/*`, so most of
this is either duplicated there in tighter form or deliberately superseded. It is kept verbatim so
that nothing paraphrased during the restructuring can have been lost, and so a reader can always
recover the exact earlier wording of a claim.

**Where to look for the current version of each:** live state and open items → `CLAUDE.md` §START
HERE · the three defects → `phylogenetic/docs/DEFECTS_ABC.md` · registry → `.../PROVENANCE_REGISTRY.md`
· uploads and the <100-tip filter → `.../PUBLISHING_OPS.md` · derep → `.../DEREP_WEIGHTING.md` ·
odb → `~/odb/CLAUDE.md` + `~/odb/docs/REINGEST.md`.



## Appendix: Header, repository structure and related repositories

# bac120 Development Notes

Internal documentation for Claude Code sessions. For user documentation, see README.md.

## Project Overview

Extracts GTDB bac120 bacterial marker genes from diverse phyla and builds phylogenetic trees for ML training data generation.

## Repository Structure

```
bac120/
├── ingest/                     # Genome download + marker extraction
│   ├── Snakefile
│   ├── scripts/
│   │   ├── download_genomes.py
│   │   └── collect_markers.py
│   ├── data/ -> /data/bac120/ingest
│   └── results/ -> /data/bac120/ingest_results
│
├── phylogenetic/               # Tree building (augur workflow)
│   ├── Snakefile
│   ├── scripts/
│   ├── results/
│   ├── auspice/
│   └── tree_comparison/        # IQ-TREE vs RAxML-NG vs VeryFastTree comparison
│       ├── Snakefile
│       ├── scripts/
│       └── auspice/
│
└── CLAUDE.md
```

## Related Repositories

### ~/rdrp - Viral RdRp Pipeline
- Nextstrain workflow for RNA-dependent RNA polymerase
- 3 viral families: Paramyxoviridae, Flaviviridae, Picornaviridae
- ~5,000 paramyxo, ~5,500 flavi, ~2,600 pico sequences

### ~/trajectories - ML Training Data Generator
- Converts phylogenetic trees to evolutionary trajectories
- Forwards (root-to-tip) and pairwise (tip-to-tip) modes
- Intelligent train/test split using phylogenetic clades
- Auto-discovers trees from ../rdrp/ and ../bac120/
- **REPO SPLIT (June 2026): production pipeline now lives on the
  `pegasus-research/trajectories` remote, NOT `blab/trajectories`.** blab's
  `main` was slimmed to a public example repo — it dropped the bac120 configs,
  `scripts/upload-to-s3.py`, and ALL S3-upload + pooled rules. For any bac120
  trajectory work (regen, upload, PRs) use `pegasus-research/main`. The local
  `~/trajectories` has both remotes; production = `pegasus-research`. Do **not**
  plain `git pull` main (local main may track blab's slim version).

## Appendix: Current Data Status, and the <100-tip publish filter

## Current Data Status

⚠⚠ **RETIRED 2026-09-04. The nt-core trajectory prefixes below NO LONGER EXIST on S3.**
All 608 were deleted from `pegasus-training-data` and archived to
`s3://pegasus-rayan/archive/trajectories_backup/bac120/ntcore_sep2026/` (608/608 verified on
object count AND bytes). Kept here only so the old prefix shapes are still decodable:
`bac120-cyano-{marker}-xs` · `-bacteroidota-…-sm` · `-actinomycetota-…-sm` · `-bacillota-…-md` ·
`-pseudomonadota-{marker}` (**bare, no tier**). Genome counts per phylum: cyano 2,492 ·
bacteroidota 22,236 · actinomycetota 49,808 · bacillota 122,669 · pseudomonadota 249,229.

⚠ **44 markers lost all bac120 trajectory coverage** in that retirement (32 never built in
nt-full — no corrected aa-core tree; 12 filtered as <100 tips). Rayan chose this knowingly over
keeping a mixture.

**The live bac120 trajectory collection is now `bac120-nt-full-{short-phylum}-{marker}`, 572
prefixes** — codon-aware (pal2nal), frame-clean, on corrected trees. See the 2026-09-04→06 entry.

### The <100-tip publish filter: what it cost (MEASURED 2026-09-07) — ✅ DECIDED, CLOSED

⚠⚠ **DECISION (Rayan, 2026-09-07): the 44 markers stay dropped. Do not restore them, do not
re-open this.** The measurement below stands as the record of what was traded and is kept so the
cost is legible — it is NOT an open action item. The trees are still on S3 if anyone ever
reverses this, but nobody should re-raise it without a new reason.


78 of 650 built nt-full analyses were withheld at publish time for having <100 tips. The filter was
applied as a **volume** criterion and described as removing a "degenerate tail". Measured against
the corrected nt-full trees, that description is wrong for most of them:

| over the 78 excluded | count | |
|---|---:|---:|
| mean path depth >= 3 **after** div-1.0 truncation | 65 / 78 | **83.3 %** |
| emits nothing (no tip reaches `--min-nodes 3`) | 3 / 78 | 3.8 % |

tips among the 78: min 3, **median 9**, max 78 — these are *tiny*, not "just under the line".
Together they would have contributed **1,057 forwards trajectories**.

⚠⚠ **The breadth cost was never measured and is larger than the marker count suggests:**

    distinct markers with a corrected nt-full tree      167
    distinct markers with a published trajectory set    123
    ⇒ markers with ZERO published prefix in ANY phylum   44   = 26 % of marker breadth

**19 of those 44 were built in more than one phylum**, so exclusions are *correlated* across phyla
(a marker small in bacillota is small in pseudo too) — cross-phylum coverage does NOT rescue them.
So the trade was **26 % of marker breadth for ~0.1 % of trajectory volume**.

⚠ **This 44 is NOT the 44 above.** That one counts markers that lost all coverage when nt-core was
retired (32 never built + 12 filtered), against a different denominator. Two distinct quantities
that coincidentally share a value; the overlap has not been checked.

**Rule for any future filter:** *depth* answers "is each trajectory long enough to emit"; *tips*
answers "how many does this marker yield". State which one is being applied. The proxy is only
valid for bac120 because bac120 does **not** dereplicate — one tip = one genome = one forwards
trajectory. It is invalid wherever tips are haplotypes (card dereplicates at ~25x, so a 10-tip
card family carries ~250 sequences; the card agent measured a <100-tip cut removing **52 %** of
that collection).

⚠ Method note: bac120's `summary.json` did not survive the 2026-09-06 reclaim (it lived in
`/mnt/raid/bac120_regen`, is not shipped by `upload-to-s3.py`, and was not archived), so the above
was recomputed from the corrected trees by reproducing the truncation rule
(walk rootward from each tip while `div(tip) - div(node) <= 1.0`; emit iff `>= 3` nodes kept).
Faithful reproduction, not the run's own record. **fungi's and mammalia's `summary.json` are both
gone** — `/mnt/raid/odb_regen/` no longer exists (verified 2026-09-16; no mammalia `summary.json`
anywhere under `/mnt/raid`). ⚠ bac120 HAS one again: the Sep-10 regen's own 650-entry record at
`/mnt/raid/traj_integrate/results/summary.json` (123/124/127/151/125) — that is the input for the
stale-`summary.json` follow-up.

## Appendix: Alignment inflation and two-stage trimming

## Alignment inflation (historical, fixed)

Pre-2026-04-11 the Snakefile converted alignment gaps to N (`augur align --fill-gaps` for small phyla, `sed 's/-/N/g'` after parttree for large), then `augur ancestral` imputed those Ns to ACGT — polluting up to ~90% of each tip's sequence with imputed bases. Patched 2026-04-11: gaps now stay as `-` so TreeTime treats them as missing data. See `~/dms/CLAUDE.md` Section D for the discovery + scope, and `~/dms/PLAN.md` for the rebuild deployment.

Two-stage column trimming (still current) still applies for large phyla:

**Two-stage trimming (Bacillota and large phyla):**
- Stage 1 (`trim` rule, `trim_threshold: 0`): Minimal trim → `aligned.fasta`, used by VFT for tree building (VFT handles N columns internally)
- Stage 2 (`trim_for_ancestral` rule, `ancestral_trim_threshold: 0.001`): Aggressive trim → `aligned_ancestral.fasta`, used by refine/ancestral/export
- `threshold: 0.001` keeps columns with bases in ≥0.1% of sequences, drops singleton/noise columns
- Effect on Bacillota (122k seqs): 57k→6k columns, 6.7 GB→0.7 GB alignment, ancestral memory 157 GB→15 GB
- Tree topology is unaffected (built on full alignment); ancestral reconstructions are more accurate (fewer imputed positions)

## Appendix: Long-Branch Outlier QC

## Long-Branch Outlier QC (May 2026)

Identified ~3-4 % of genomes per phylum as "bad tips" — long-branch outliers
that contribute disproportionate fake substitutions to the trees (saturated
branches, often pegged at RAxML-NG's `--blmax=6.0` cap; likely contaminated
MAGs, misassemblies, or misclassified genomes).

QC scripts and bad-tip lists in `phylogenetic/qc/`:
- `make_exclude.py` generates per-phylum lists from per-marker tree.nwk
  files (flag tips with terminal bl > 50× marker median, in ≥50/{N} markers)
- `{phylum}-bad-tips.txt` — one genome ID per line, with annotations

**Tree-length reductions when these tips are removed (post-QC vs pre-QC,
across all markers):**

| phylum   | bad tips | % dataset | tree-length reduction |
|----------|---------:|---------:|---------------------:|
| cyano    |       90 |   3.6 %  | **30-45 %** |
| bacter   |       15 |   0.07 % | 2.0 % |
| actino   |      210 |   0.42 % | **10.2 %** |
| bacillota |    1214 |   1.0 %  | TBD |
| pseudo   |      490 |   0.20 % | ~1-2 % (pilot) |

The relationship between fraction-of-tips-removed and fraction-of-tree-length-removed
is highly non-linear: in cyano, 3.6 % of leaves carry ~30 % of the tree's
substitutional content. Most striking case: 38 actino genomes had terminal
branches at exactly bl=5.994 (RAxML-NG's `--blmax` cap = "the optimizer gave up").

**Filter mechanism**: bad tips are removed by pruning the **auspice JSON**
upstream with `phylogenetic/qc/prune_bad_tips.py` (bac120 repo) *before*
trajectory generation — so anchors at flagged tips never exist. ⚠ **Correction
(verified 2026-07-24 via git+authed gh on both remotes):** the previously-
documented `qc/tip-filter` branch / `--exclude-tips FILE` flag in
`~/trajectories scripts/branches.py` **was never built** — no such branch on
blab or pegasus-research, and `exclude_tips` only ever existed as an
`exclude_tips:` YAML key in `defaults/bac120-*.yaml` (added `9d31900`, stripped
`d9fbb23`), never read by any code. On `pegasus-research/main` `branches.py`
argparse takes only `--json/--alignment/--output`. **Now written fresh** on the
local branch `feat/tip-weights` (2026-07-24, NOT pushed) — see the 2026-07-24
session entry.

**Plan**: see `phylogenetic/qc/LONG_BRANCH_QC.md`. Cyano + actino warrant the full ancestral rerun
(big improvement); bacter, pseudo only need tip exclusion at trajectory regen.

## Appendix: ⚠ START HERE IF RESUMING (snapshot, 2026-09-14/16)

## ⚠ START HERE IF RESUMING

**The campaign is COMPLETE, and bac120's defect-B rebuild is PUBLISHED (2026-09-10).** The aa-core trim defect is fixed; every collection downstream was
rebuilt, republished, regenerated and re-keyed. Production state as of **2026-09-10**:

| layer | state |
|---|---|
| Nextstrain auspice | **13 collections, 56,271 datasets** (verified live 2026-09-07). 9 rebuilt on corrected trees; 3 nt-core untouched (independent topology, never affected); `card-nt-full` 233. ⚠ An earlier note here said card was S3-only — **wrong**, it is on Nextstrain at `card-nt-full/{marker}` |
| Trajectories (S3) | `odb-mammalia-nt-full` 12,265 · `odb-fungi-nt-full` 1,099 · `bac120-nt-full` 572 · **`card-nt-full` 233** (published 2026-09-07 by the card agent). First three are `codon_trim: true` + `--max-divergence 1.0 --min-nodes 3`; ⚠ **card is UNTRUNCATED by design** |
| Registry | **14,174 analyses / 105,455,432 records, live since 2026-09-10** (bac120-nt-full records replaced by the defect-B rebuild; counts unchanged because the topology was reused). ⚠ Now **1.95 GiB** (was 2.46) — **PROVEN compression, not loss**: records **105,455,432 on both sides**, and after the `confidence` restore the UNCOMPRESSED size is back to **32,845,361,188 B vs 32,845,359,990 B before the publish (+1,198 B)** while compressed is 21 % smaller, because `build_provenance.py` uses `zstd.ZstdCompressor()` = **level 3** and the merge used **-19**. **Never size-check this file** |
| bac120 full-CDS (2026-09-10) | `bac120-nt-full` **646** Nextstrain + **4** S3-only · `bac120-aa-full` **650** · trajectories **572 prefixes / 13,658 objects**. Flank defect B removed; 11 datasets over 8 markers deliberately deleted (no corrected aa-core tree). ✅ the `confidence` attr (**branch support**) was dropped by this publish and then **RESTORED** the same day (18,732,578 registry records, back to the pre-publish figure); ⚠ `summary.json` bac120 entries stale |
| bac120 nt-core | **RETIRED** — 0 trajectory prefixes; auspice still live (605) |
| bac120-nt-full aa track (2026-09-16) | **ADDITIVE, live.** Every nt-full artifact now carries **derived** amino-acid mutations (from its own nucleotides, NOT imported from aa-full) + `mlm_species`/`mlm_eps0.1`/`mlm_eps0.3` leaf labels. 572 labeled S3 · **644 Nextstrain (uniform — every live dataset is patched)** · 6 S3-only oversize. Registry unaffected (`branch_attrs` is never read), **no cache invalidation**. ⚠ In-frame stops now render as `*` — 41,886 over 584 of 650 datasets, **pipeline artifacts, not biology** |
| ⚠ NEW UNFIXED DEFECT | **`bac120-aa-full` declares `genome_annotations` `end` in RESIDUE space**, so Auspice silently drops the CDS on **450 of 650 (69.2 %)** datasets. Same class as the tip_label bug. Nothing changed — scope separately. See the 2026-09-16 entry |
| ⚠ Nextstrain upload ceiling | **EXACTLY 20,000,000 B of gzipped body** (bisected: 19,998,998 OK / 20,000,998 → 413). The "~16 MB" figure is wrong. Gate with a byte-exact replica of the CLI's own compressor, **not `gzip -c`** |

⚠ **The registry is SMALLER in bytes than its predecessor (2.64 vs 2.85 GiB) while holding MORE
records** — compression level, not data loss. A size-based sanity check will misfire.
Build record + the exact method: `s3://pegasus-rayan/archive/build_records/registry_build_record_20260907.md`.
⚠ **Build records live in `pegasus-rayan`, NOT in the production bucket** (moved 2026-09-07 — the
production bucket holds trajectory data only). `archive/build_records/` also holds
`code/` = the `integrate/trunc-codon` git bundle + worktree that produced all four published
trajectory collections, restore-tested from that location (clone reaches `ab2c745`). ⚠ **`main`
contains neither of its two features** (PR #1 truncation, PR #12 `codon_trim`, both still open),
so regenerating from `main` yields output that differs from S3 with no commit recording why.
Predecessor preserved at `s3://pegasus-rayan/archive/registry_backup/provenance_precard_sep05_2026.ndjson.zst`.

⚠⚠ **Provenance records are NOT homogeneous — sample EVERY `node_type` before describing the
schema.** Both agents got this wrong in opposite directions by generalising from one record
(verified 2026-09-07 by counting keys per `node_type` over all 487,410 card records):

| | internal | tip |
|---|---|---|
| odb / bac120 | 8 keys, **has** `phylum` | 11 keys, has `phylum` **and** `marker_id` |
| card | **7 keys, NO `phylum`** | **18 keys**, has `phylum`, **no** `marker_id` |

card tips additionally carry `aro`, `contig`, `cut_off`, `drug_class`, `gene_name`,
`pct_identity`, `pct_length`, `resistance_mechanism`. ⇒ **two distinct consumer hazards, and
neither warning substitutes for the other**: code assuming `phylum` exists on every record breaks
on card's *internal* nodes; code assuming a narrow fixed key set breaks on card's *tips*.
⚠ I previously wrote "card's records are 7 keys, no phylum — narrower". That is true of internal
nodes ONLY; I had sampled `NODE_0000000` and generalised.

⚠ **The only remaining registry gap is `spike-lg`**: on S3, not in the registry (UShER — no
`auspice.json`, which `build_provenance.py` requires; `matUtils` absent). 14,175 published analysis
prefixes vs 14,174 registry analyses; that difference is spike-lg alone. It previously read as a
±2 rounding artifact because two faults pointed opposite ways — two mammalia analyses were in the
registry with **no S3 data at all**, and those have now been dropped.

✅ **STATUS 2026-09-14 — bac120 DONE AND PUBLISHED; odb fungi RE-INGESTING; odb mammalia COSTED, not started.**
**B** is fixed in code and **published for bac120** (nt-full + aa-full + trajectories + registry, see
the 2026-09-10 entry). **C** is fixed in code and **fungi re-ingest is RUNNING** (started 2026-09-10
11:58, ~40.7 days projected). **A** needed no code but is **still not on `main`** — any regeneration
must run from `integrate/trunc-codon`. ⚠ **`odb-mammalia` and `odb-fungi` published collections
still carry C (and B).** ⚠ `rdrp` still carries A untouched and remains the cheapest outstanding fix.
✅ **odb-mammalia re-ingest is COSTED and schedulable: ~16.7 core-h/genome, 19,163 core-h total,
8.3 d @96 cores / 12.5 d @64 / 25 d @32 — but capped at ~6 WORKERS by memory (~39-65 GB each), not
by cores. NOT started; sequencing vs fungi is Rayan's call.** See the 2026-09-10→14 (odb) entry.

**Original approval (Rayan, 2026-09-09) — two rebuilds, sequenced:** ~99 % of `bac120-nt-full`
records carry a tail of *imputed* flank that is not the genome's own sequence (defect **B**,
`Snakefile.fullcds` terminal-gap imputation + a non-scaling occupancy floor); and odb's ingest picks the **wrong gene
model** for 90-93 % of markers (defect **C**, `collect_compleasm.py`), leaving **54.5 % of
odb-mammalia source records unreadable in any frame**. See the 2026-09-08/09 session entry for
the root causes, the severity ranking (**C > A > B**), the sequencing (odb = C+B in one rebuild;
bac120 = B only, no tree rebuild), and ⚠ **the trap that defect A is NOT fixed on `main`** — any
regeneration must run from `integrate/trunc-codon`. ⚠ `rdrp` still carries A untouched and is the
cheapest outstanding fix.

**What is actually left:**
1. ~~22 fungi markers lost~~ — **SETTLED 2026-09-06: nothing to restore, and this is correct.**
   The archived copies are the **July generation**, measured: **70.7 % off-frame**, median 123
   frames (untruncated), on the trim-damaged tree — three defects, i.e. exactly what the campaign
   removed. ⚠ Their S3 objects are dated 2026-09-04 because copying resets `LastModified`; the
   content is from 2026-07-03. Those 23 markers have no correct version and cannot get one (their
   aa-core trees defeated four escalations incl. two deterministic RAxML core dumps). The real
   choice was "lose them" vs "serve 680k defective records beside a clean collection".
2. **59 datasets are Nextstrain-absent, S3-only** (4 bac120 + 55 fungi) — genuinely over the
   413 limit. Corrected copies in `*_oversize_sep2026/`. Their stale damaged copies were deleted
   2026-09-06 so nothing silently-wrong is served.
3. **`integrate/trunc-codon`** (`~/trajectories`, worktree `/mnt/raid/traj_integrate`, head `ab2c745`,
   9 commits ahead of `pegasus-research/main`):
   the truncation+codon_trim merge, a pairwise arity fix (`3519139`), the div guard (`5c1a524`),
   and the memory-booking fix (`4c3375a`). ⚠ **DECIDED 2026-09-06 (Rayan): stays LOCAL — do not
   open a PR.** It is not abandoned: all three published trajectory collections were generated
   from it, so it is the code of record for what is live. Do not "tidy" it away.
4. **`cytb-xs`** silently dropped from the registry (10,117 mappings) — no S3 prefix, in no
   config. ⚠ Our notes said the missing 6th viral was spike-lg; it was cytb.

⚠⚠ **If you consume node_ids: invalidate July caches WHOLESALE, never merge.** Measured two ways:
- **fungi** (121 retained analyses): node COUNT unchanged, so the node_id **set is byte-identical**
  — yet ~70 % have a different parent, ~100 % a different depth, **~11 % a different train/test
  label**.
- **mammalia** (3 markers, card agent): the set is **NOT** identical — corrected trees resolve
  nodes the damaged ones collapsed (801→1013, 853→1160, 930→1013), only ~62-80 % of names recur.
  ⚠ **So "identical set" does NOT generalise** — do not rely on either shape.
- On names present in both builds: **0 of 627/700/741 have an identical sequence.** ⚠ Confounded
  by `codon_trim`, which re-cuts every record by construction, so this is NOT evidence about
  topology — but it does mean a cached `node_id -> sequence` is stale in *content*, not just
  metadata.

⇒ Same id, same name, different data, **no lookup miss**. Treat wholesale replacement as an
invariant, not a recommendation.

## Appendix: Pointers to DIARY and the ancestral/frameshift docs

### Older session history → `DIARY.md`
Build history for every phylum (VeryFastTree integration 2026-02, Bacillota 2026-03,
Pseudomonadota 2026-04, the divergence-truncated regen 2026-05, the AA/hmmalign rebuild
2026-06, full-CDS ancestral 2026-06, NT-full completion 2026-07) now lives in
**`DIARY.md`** at the repo root. Scaling lessons that still bind a rebuild are kept below
under Best Practices.

### Frameshift / ancestral-reconstruction deep-dives → `phylogenetic/docs/ANCESTRAL_ASR_NOTES.md`
The detailed analysis of the NT nonsense/frameshift artifact and ancestral-
reconstruction accuracy — Sanjay's NONSENSE_FRAMESHIFT audit, the TreeTime ASR
accuracy validation + Gascuel majority-rule test (2026-06-11), and the
dataset-wide AA-vs-NT node + leaf comparison (2026-06-17; 559 markers /
3.17 M shared internal nodes / 44.7 M leaf tips) — now lives in
`phylogenetic/docs/ANCESTRAL_ASR_NOTES.md`. **Bottom line:** AA and NT reconstruct the SAME
protein (~97-99% core identity, leaves and internal nodes alike); the NT
stop-codon/frameshift artifact is in the OBSERVED data (≈equal stop-rate at
leaves and ancestral nodes, r=0.90), not produced by TreeTime; AA is stop-free
from ingest (0 of 44.7 M tips) because hmmalign absorbs the stop-bearing flanks
at the alignment step. AA is the structural fix at the representation layer, not
a different estimator.

## Appendix: S3 Backups

## S3 Backups

Two buckets:

**`s3://pegasus-training-data/trajectories/`** — production trajectory data (used by ML training)
- `bac120-{phylum}-{marker}-{xs|sm|md|lg}/` — sharded forwards/pairwise trajectories per marker (size suffix per phylum, see "Current Data Status")
- `provenance.ndjson.zst` — universal per-node provenance registry (see 2026-07-08 entry)
- `derep/derep_weights.tsv.gz` (+ `README.md`) — GTDB-rep dereplication weighting, per-genome sampling weights (`w_hard`/`w_soft`/**`w_sqrt`=default**) to correct strain-level redundancy; see 2026-07-24 entry

**`s3://pegasus-rayan/archive/`** — pre-deletion backups

| Prefix | Contents |
|--------|----------|
| `ingest_backup/bac120/{phylum}_markers.tar.zst` | Raw genomes + extracted markers per phylum |
| `gtdbtk_backup/gtdbtk.tar.zst` | GTDB-Tk reference database (release 226) |
| `phylogenetic_backup/bac120/{phylum}_{apr,may15}_2026.tar.zst` | Phylogenetic results from the clean rebuilds (dated by month) |
| `phylogenetic_backup/{bac120,odb}/*_fixed_sep2026.tar.zst` | ✅ **CORRECTED (post-alphabet-fix) auspice + aa-core trees, Sep-2026.** Verified by streaming back and counting members. The `*_jul2026` tarballs are the DAMAGED predecessors — keep both |
| `phylogenetic_backup/{bac120,odb}/*_oversize_sep2026/` | The **258** corrected datasets too large for Nextstrain (gzip >~16 MB ⇒ 413), as raw `.json` |
| `phylogenetic_backup/bac120/bac120_aacore_trees_jul2026.tar.zst` | **All 625 bac120 aa-core `tree.nwk`** (209 MB; per-phylum `{workspace}/results/{marker}/tree.nwk`, workspaces `cyano_aa_phylo`/`{bacter,actino,bacillota,pseudo}_aa_full`). See "Tree-only backups" below |
| `auspice_polluted/{phylum}/` | Old polluted auspice JSONs (N-imputed) |
| `trajectories_polluted/bac120-{phylum}.tar` | Old polluted trajectory shards |

### Tree-only backups (2026-07-04) — cheap insurance for the expensive compute
The `tree.nwk` files are the crown jewels: tiny to store, but they encode the
multi-day tree-building (FAMSA/VFT/RAxML). Everything downstream (align → floor →
treetime ancestral → export) is fast and deterministic, so backing up **just the
newicks** decouples cheap-storage from expensive-rebuild. Two tarballs on
`s3://pegasus-rayan/archive/phylogenetic_backup/`, per-marker paths preserved:
- `bac120/bac120_aacore_trees_jul2026.tar.zst` — 625 bac120 aa-core trees (209 MB).
  These are the shared topology for bac120 aa-core / aa-full / nt-full.
- `odb/odb_trees_jul2026.tar.zst` — 2243 odb trees (344 MB): 1121 aa-core (`wf_aa`)
  + 1122 NT-core (`wf_nt`, the *independent* topology, RF 0.587). The current NT-core
  trees (dated Jun 28) were **not** on S3 before — the `fungi_phylo_results` tarballs
  are the earlier Jun-5 generation.

Note: the `wf_ntfull` / `bac120_ntfull/wf_*` `tree.nwk` are byte-identical **copies**
of the aa-core trees (the fullcds pipeline `cp`s the aa-tree), so they're already
covered — no separate backup. Pruned/refined trees are regenerable deterministically
from these + `flag_div.py` (in the odb repo), so they're not backed up.

The `polluted` markers refer to data with N→ACGT imputation at gap positions (the pre-2026-04-11 TreeTime artifact). Current production trajectories (no suffix in the name) are all clean.

## Appendix: Best Practices

## Best Practices

### Rebuild scaling lessons (AA mode) — these still bind the pending rebuilds
Narrative in `DIARY.md` (2026-06-08→11); the operationally load-bearing parts:
- **`--set-threads tree=4` is essential.** The rule's `threads:16` lets only 3-6 trees run at once;
  tree=4 gives 12-24 concurrent. Without it refines starve and the run stalls for hours.
  ⚠ **But use `tree=1` when reproducibility matters** — multithreaded VeryFastTree is nondeterministic
  (RF 0.462 between replicate runs at threads=2). The odb-mammalia rebuild used tree=1 and cost little:
  12,276 markers in 8h34m, only 1.7 % needing a fallback.
- **`--set-resources tree:mem_gb=3` at pseudo scale.** The `mem_gb=15` formula was tuned for NT; at
  249k tips, 20 trees × 15 GB books 300 GB and blocks every refine. RAxML parsimony actually uses 1-2 GB.
- **RAxML `--search` eats ~100 GB RSS per process at 249k taxa** — only 2 concurrent on a 369 GB box.
  `--search1` is the only viable rescue at that scale.
- **Pathological markers** (VFT spins, internal timer freezes while wall climbs): ~2-3 per small phylum,
  up to 18-23 at pseudo scale. `-fastest` rescues ~25 %; the rest resist every tool. **Always wrap VFT
  in `timeout`** — a raw call with no cap will clog the whole job pool indefinitely.
- **`bestTreeCollapsed` is critical** where RAxML emits tens of thousands of near-zero branches:
  collapsing them into polytomies drops tree depth ~7000 → ~70, which is what lets Bio.Phylo's
  `ladderize`/`dfs` (O(N²) on caterpillar trees) finish in seconds instead of hanging for hours.
- **`augur filter --min-length` counts ACGT only** → silently drops every AA sequence. AA mode must
  override `min_length: 0`.
- ⚠ **Memory trap after the trim fix:** AA mode's `ancestral_trim_threshold: 0.001` is justified by a
  157→15 GB drop measured **with the broken predicate**. Post-fix almost nothing is trimmed, so budget
  far closer to the untrimmed figure or the ancestral step will OOM.

### ⚠️ Self-note: Claude's recurring `pgrep -f`/`pkill -f` self-match bug
Claude repeatedly writes watchers/cleanup that match their own command line via `-f`, so `pkill -f <pat>` self-kills the launching shell (exit 143/144) and `until [ "$(pgrep -cf '<pat>')" = 0 ]` loops forever (the watcher counts itself). Gate watch loops on a file/log sentinel or a captured PID (`kill -0 $PID`), and kill only by explicit PID — never `pkill -f`.

### Always use latest trajectory repo (from pegasus-research)
Before bac120 trajectory generation, sync from the **production** remote, not
blab's slimmed `main`:
```bash
cd ~/trajectories && git fetch pegasus-research && git checkout pegasus-research/main
```
Plain `git pull` on `main` may pull blab's public slim version (no bac120
configs / upload infra). Past bugs (PR #9 duplicate sequences, PR #15
frame-skip) caused data quality issues that required regeneration.

### ⚠ `~/trajectories` is a SENSITIVE repo — do not freely open PRs, never merge
The repo is shared and production-critical. Production work targets
`pegasus-research/trajectories` (blab/trajectories is the public slim version —
see Related Repositories).

- **Never commit or push directly to main.** Never push *anything* — any branch —
  without explicit permission.
- **Do NOT open pull requests freely. Ask first, every time.** A PR here spends a
  human's review attention on shared production code, and a stack of
  agent-authored PRs is a burden, not a contribution. One PR per change that has
  been explicitly agreed.
  ⚠ **This supersedes the earlier note that said "creating branches and PRs is
  fine"** — it is not.
- **Never merge a pull request**, here or on any other repo — not even one that
  is green, approved, and obviously correct. Merging is a human's call.
- Local branches and worktrees for experimentation are fine and need no
  permission. It is *publishing* — pushing, and opening a PR — that requires a
  green light.

### Keep CLAUDE.md current
Update CLAUDE.md with session discoveries, new phyla completions, and any pipeline changes. This is the primary knowledge transfer mechanism between sessions.

## Appendix: Known Issues and Workarounds

## Known Issues and Workarounds

### Alignment Inflation
See "Alignment Inflation" section above. With 22k+ sequences, MAFFT alignments inflate 10-15x. Consider trimming before tree building for speed.

### NCBI Download Failures
Large phyla downloads can fail. Use dehydrated mode with retry:
```yaml
dehydrated: true
max_workers: 10
```

### GTDB-Tk Memory Requirements
Requires 128GB+ RAM. Use all available cores:
```bash
snakemake results/gtdbtk/.done --cores 128
```

### Disk Space
Merged genomes require ~2.2TB. Clean after GTDB-Tk:
```bash
snakemake clean_merged
```

Trajectory generation can fill root disk. Use /mnt/raid for workspace.

### Snakemake Parallelization
Use `--cores 96` (not 8!) to run multiple trees in parallel. Each tree uses 32 threads, so `--cores 96` = 3 trees simultaneously.

## Appendix: Configuration Notes

## Configuration Notes

### ingest/config.yaml
- `samples_per_phylum: 0` for unlimited downloads
- `genome_type: all` includes all assemblies (not just complete)
- GTDB-Tk reference: `/data/gtdbtk/release226`

### phylogenetic/defaults/config.yaml
- `subsample_max: 5000` default (set to 0 for no subsampling)
- `min_length: 100` (markers are amino acids, augur counts nucleotides)
- Traits: phylum-level inference only
- Tree builder: configurable via `tree_builder` in config.yaml
  - `raxml-ng` (default): `--model GTR+G --threads 32 --seed 42 --opt-topology nni`
  - `vft` (VeryFastTree 4.0.5): `-gtr -nt -gamma -threads 16`, best lnL, lowest memory
- VeryFastTree recommended for large phyla (50k+): 10x less memory than RAxML-NG, better likelihood
- `ancestral_trim_threshold: 0.001` for large phyla (trims alignment before refine/ancestral, keeps tree on full alignment)
- Dynamic `mem_gb` on refine/ancestral rules: scales with alignment filesize, run with `--resources mem_gb=160`

### Trajectory pipeline (~/trajectories) — pairwise_train_limit
- bac120 uses **`pairwise_train_limit: 100000`** (100k pairwise pairs per marker)
  across the board, all 5 phyla. This is the trajectories Snakefile default —
  the bac120 marker configs (`defaults/bac120-*.yaml`) deliberately do NOT
  set `pairwise_train_limit`, so it falls through to 100k. Production bac120
  pairwise data was generated at 100k (verified: 10 pairwise-train shards ×
  10k per marker on S3). Keep it at 100k for any bac120 regen.
- The `pairwise_train_limit: 10000000` in `defaults/config.yaml` is scoped to
  the **spike-lg** analysis block ONLY — it is NOT a bac120 setting and must
  not be assumed to apply to bac120.

## Appendix: Data Paths

## Data Paths

⚠ **STALE (verified 2026-06-29): the local bac120 working dirs below are GONE** —
`/mnt/raid/bac120_prune/`, `/mnt/raid/bac120/phylogenetic/`, and the per-phylum AA
source dirs (`aa_smoketest/markers`, `*_aa_workspace/markers`) no longer exist on
disk; the data was archived to S3 (`s3://pegasus-rayan/archive/...`, see S3 Backups).
What SURVIVES locally: the AA tree workspaces `/mnt/raid/{cyano_aa_phylo,bacter_aa_full,
actino_aa_full,bacillota_aa_full,pseudo_aa_full}/results/{marker}/tree.nwk` (the aa-core
trees) and the full-CDS aa-full outputs `/mnt/raid/fullcds_rebuild/{phylum}/`. To get
the nt CDS again (e.g. for bac120 NT-full), restore from S3
`ingest_backup/bac120/{phylum}_markers.tar.zst`. The historical layout (now archived):

All bac120 working data lived under `/mnt/raid/bac120_prune/` (renamed from the legacy `/mnt/raid/bac120/` after the pollution cleanup). Per-phylum ingest results, phylogenetic workspaces, and prune QC outputs were organized as subdirs there.
