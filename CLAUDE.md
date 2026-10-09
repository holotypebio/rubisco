# bac120 Development Notes

Internal documentation for Claude Code sessions. User docs: `README.md`.
**This file is loaded into every session's context. Keep it under ~400 lines.** Anything longer than
a paragraph belongs in a doc under `phylogenetic/docs/` with a one-line pointer from here. Episodic
"what happened on day X" belongs in `DIARY.md`.

---

## ⚠ START HERE

Nothing is mid-flight in this repo. The one thing running is odb's fungi re-ingest, in `~/odb`.

| layer | state (verified 2026-09-17) |
|---|---|
| bac120 trajectories (S3) | `bac120-nt-full-{short-phylum}-{marker}` — **572 prefixes / 13,658 objects, 68 GB**. Codon-aware (pal2nal), flank-clean, on corrected aa-core trees |
| bac120 auspice (Nextstrain) | `bac120-nt-full` **644, live and uniform** (+ 6 S3-only oversize) · `bac120-aa-full` **650** · `bac120-aa-core` 650 · `bac120` (nt-core) 605 |
| bac120 nt-core trajectories | **RETIRED 2026-09-04** — 0 prefixes on S3, all 608 archived to `trajectories_backup/bac120/ntcore_sep2026/` (verified on object count **and** bytes). Old prefix shapes, kept only so they stay decodable: `bac120-cyano-{marker}-xs` · `-bacteroidota-…-sm` · `-actinomycetota-…-sm` · `-bacillota-…-md` · `-pseudomonadota-{marker}` (**bare, no tier**) |
| provenance registry | **14,174 analyses / 105,455,432 records**, live since 2026-09-10 at `s3://pegasus-training-data/trajectories/provenance.ndjson.zst` |
| odb fungi re-ingest | **RUNNING** — 6,501 / 24,502 (26.5 %), ~13 days left. `~/odb/docs/REINGEST.md` |
| odb mammalia re-ingest | **COSTED, NOT SCHEDULED** — 19,163 core-h, memory-capped at ~6 workers. Rayan's call |
| `bac120-{nt,aa}-untangled` | **RETIRED 2026-09-18** — 6 datasets off Nextstrain, archived to `archive/auspice_untangled_retired_sep2026/`; nothing downstream consumed them |
| `summary.json` | **13,157 entries** — bac120's 650 merged in 2026-09-18 (they had been absent, not stale). ⚠ `odb-fungi-nt-full` 1,099 still uncovered |
| `rdrp` | **flavi REPUBLISHED + FIXED 2026-09-18** (99.85 % → 0.00 % off-frame, composition unchanged). paramyxo/picorna deliberately untouched — they never had the defect |

**Open items, in priority order.** ⚠ As of 2026-09-18 **nothing on this list is ours to act on**:
items 1, 2, 4, 5 and 6 are closed; 3 belongs to the odb rebuild session; 7 is not this project's.
The one thing running is odb's fungi re-ingest, which is also that session's.

1. ✅ **THE aa CDS COORDINATE DEFECT IS FIXED ON EVERY aa COLLECTION (2026-09-17/18).** Every
   protein-only dataset this project has ever published carried it; **28,280 datasets are now
   patched and verified**, and none is known to remain. Keep this entry: the *rule* below is what
   stops it coming back at the next rebuild.

   Patched: `bac120-aa-full` 650 · `card-aa-core` 233 · `bac120-aa-core` 650 · `odb-fungi-aa-core`
   1,099 · `odb-fungi-aa-full` 1,100 · `odb-mammalia-aa-core` 12,274 · `odb-mammalia-aa-full` 12,274.
   Across the 27,397 re-verified: **18,342 Mode A (CDS deleted), 9,055 Mode B (silently truncated)**.
   Per-collection split: `phylogenetic/docs/AUSPICE_ANNOTATION_NOTES.md` §3.1.

   ⚠ The two odb **aa-core** collections were missed by the first scoping pass — they were recorded
   as "unmeasured" and are the two largest. **A collection nobody has measured is not a small one
   by default.** ⚠ `bac120-{nt,aa}-untangled` (3+3) were NOT patched — they carried the defect to the
   end and were **RETIRED instead on 2026-09-18** (item 6).

   **Method and verification evidence**: `phylogenetic/docs/AUSPICE_ANNOTATION_NOTES.md` §3.1 —
   reusable tooling at `/mnt/raid/cdsfix_aa`; the 2026-09-18 pass verified **27,397/27,397** by
   re-download, 0 failures, 0 in both set directions against live listings.

   **The rule** — verified independently against **Auspice v3.0.0 source** (the version nextstrain.org
   pins) by type-stripping its real parser and **executing it on the published bytes**, not by
   inference: `genome_annotations` is ALWAYS 1-based closed **nucleotide** GFF coordinates, even when
   the dataset holds no nucleotides. A CDS over an N-column protein needs `end - start + 1 == 3*N`,
   where **N is `len(root_sequence[cds])`** (the alignment width — ⚠ odb-fungi rows are gap-bearing,
   median 4,021 columns, so N is NOT a protein length and cannot be derived from a reference).
   ⚠⚠ **`nuc` MUST BE ABSENT** — `proteinOnly` is *defined* as its absence
   (`entropyCreateStateFromJsons.ts:181-187`), and adding one hides the protein-only behaviour and can
   split the CDS if it does not span it. An earlier instruction of ours to add `nuc` was WRONG.
   ⚠ `strand` is required; ⚠ `type` is **never read by Auspice** (0 references in `src/`) — it reads
   as a correctness signal and is not one.

   **Two failure modes, both silent:**
   - **A — span not a multiple of 3 ⇒ the CDS is DELETED** (`:334-337`). Chromosome range becomes
     `[Infinity, 0]`, the entropy panel renders "No nucleotide mutations", and the genotype gene
     dropdown is empty but still offered.
   - **B — span a multiple of 3 but 3x too short ⇒ SILENT TRUNCATION to N/3.** Bars beyond the domain
     are removed by `clip-path`; the axis is still labelled "AA pos". **Measured: in every Mode-B
     dataset the largest real AA mutation position exceeds the capacity, so DATA is clipped, not empty
     space** (`maxMutPos > capacity` in 0/393 of the correct datasets).
   ⇒ **`% 3 == 0` does NOT mean correct.** It means Mode B instead of Mode A. **No aa dataset on this
   project was ever right**, and nothing on a dataset distinguishes a working CDS from a broken one.

   ⚠ **Why it survived: branch hover and the click mutation table read `branch_attrs` DIRECTLY and
   work on a fully broken dataset** — hovering a branch concludes it is fine. Check the entropy panel
   and the genotype dropdown. ⚠ Nothing upstream catches it (Augur's own protein-only fixture is
   itself Auspice-invalid). ⚠ **Landmine:** `cdsFromAnnotation` guards on `annotation.start &&
   annotation.end`, a truthiness test, so a 0-based rewrite emitting `start: 0` fails into Mode A.

   **Root cause, fixed and COLLAPSED TO ONE COPY (2026-09-18):**
   `treetime_to_node_data.py:84-85` wrote `end = len(root_seq)` with `root_seq` the protein. It used
   to exist TWICE — `~/odb/phylogenetic/scripts/` (symlinked into card) and a separate
   near-duplicate here feeding bac120's aa-core — so the same defect had to be found and fixed twice
   (odb `634597f` + 22 tests; bac120 `b4ddd5f`). ✅ **There is now exactly ONE regular file,
   `~/bac120/phylogenetic/scripts/treetime_to_node_data.py`; odb and card are symlinks to it** (same
   direction as `trim_alignment.py`/`assign-colors.py` — bac120 is the root of the cross-repo
   dependency graph and symlinks outwards to nothing, so there is no cycle). The canonical content is
   odb's superset with `--mode aa|nt`; `aa` is the default, which is what bac120's and odb's aa-core
   Snakefiles rely on. Equivalence was proven before the swap — both copies produced **byte-identical**
   node-data on a shared fixture — and odb's 22 tests pass through the symlink.
   ⚠ Its tests live in `~/odb/phylogenetic/tests/` (odb has the pytest setup), so **a change made
   from bac120 is only covered if you run odb's tests**.
   Detail: `phylogenetic/docs/AUSPICE_ANNOTATION_NOTES.md` §3.
2. ✅ **The bac120 title mislabel is FIXED, in code and on the live data (2026-09-17).** Every
   `bac120-*-full` dataset read `"OrthoDB Marker Gene Phylogeny"`. Cause: **`~/odb/phylogenetic/Snakefile.export`
   passed `--auspice-config` but no `--title`**, so `augur export` fell back to the resolved
   `defaults/auspice_config.json` — odb's. ⚠ The fix belongs in `Snakefile.export`, NOT
   `Snakefile.fullcds`, which contains no title. Code: odb `59d1b8d` (project-aware: the prefix comes
   from `analysis_template`'s leading token, falling back to `config["title_prefix"]` only when that
   is absent, because defaulting off this pipeline's own config *is* the bug). Data: **1,872 objects**
   retitled, verified by set difference against live listings, 0 both ways; backups at
   `s3://pegasus-rayan/archive/title_fix_sep2026/pre_retitle/`.
   ⚠ **odb's own collections were deliberately left** — its `*-full` are uniformly generic, and the
   199 internally-inconsistent `odb-fungi` nt-core datasets are LEFT ON PURPOSE: all 199 also lack
   `meta.description` and `confidence`, so the odd title is the only in-band signal that 18 % of that
   collection holds less data. Retitling would delete the warning. See `~/odb/CLAUDE.md`.
   ✅ **The `os.path.basename()` footgun is FIXED (odb `3aeb395`, 2026-09-18)** — it collapsed
   `mammalia/auspice_config.json` to `defaults/auspice_config.json`. ⚠ It turned out to be **two
   independent bugs**: the core `Snakefile` never read `config["auspice_config"]` either, hard-coding
   the filename (same for `description`, `color_ordering`, `color_schemes`). So every file in
   `defaults/mammalia/` had been unused since July, in both chains. An unresolvable path is now a hard
   error. ⚠ **Live consequence, still unfixed in published data**: mammalia datasets label their main
   coloring `"Phylum"` where mammalia's config says **`"Order"`** (the column is named `phylum` but
   holds orders). **Decided: do NOT patch it — mammalia is being regenerated and the rebuild picks up
   the right config for free.** See `~/odb/CLAUDE.md`.
3. **odb-mammalia re-ingest — NOT THIS SESSION'S WORK (Rayan, 2026-09-18).** Costed and schedulable
   (`~/odb/docs/REINGEST.md`); **owned by the agent/session running the odb rebuilds**, as is the
   fungi re-ingest. Do not start, resize or reschedule either from here — report and hand over.
4. ✅ **rdrp: `rdrp-flaviviridae-xs` is REPUBLISHED and FIXED (2026-09-18). The other two were
   deliberately NOT republished.** Flavi went **99.85 % → 0.00 %** off-frame on `forwards-train-000`
   (85.72 % → 0.00 % pooled) with composition preserved exactly — 4,956 trajectories / 123,897
   records, identical trajectory-name sets, unchanged train/test split. Verified **on the live S3
   object after upload**: 0 off-frame, every width ≡ 0 mod 3, 14/14 objects md5-matched.
   Built from `integrate/trunc-codon` at `ab2c745` with `codon_trim: true` and **no truncation** —
   `codon_trim` alone clears defect A; truncation contributes nothing to frame.
   ⚠⚠ **`rdrp-{paramyxoviridae,picornaviridae}-xs` were left alone on purpose.** Their alignments are
   effectively gapless (2 gap characters across 8,023 sequences; zero), so `trim_path_gaps` was always
   a no-op — their forwards objects are **byte-identical** to the regeneration. Republishing would
   have resampled their pairwise train *and* test pairs for zero frame benefit. Both still date
   2026-04-27.
   ⚠ **Pairwise pair sampling drifted between April 2026 and `ab2c745`** — 4/10,000 flavi
   `pairwise-train-000` pairs shared, and held-out test pairs only ~45-52 % retained. **Pairwise
   objects are NOT comparable record-for-record across that April/September boundary**, and flavi is
   now on the far side of it while its two siblings are not.
   ⚠ **`node_id` and node names are byte-identical across the flavi republish while the sequences
   changed underneath them** (the tree is unchanged, and `node_id = sha256("{analysis}|{name}")[:20]`).
   Any cache must be invalidated WHOLESALE — there is no lookup miss to warn anyone.
   ⚠ **`len % 3` understates the old damage**: `AJ238799.1` was 1,374 nt (a multiple of 3, so it
   passed the test) yet agreed with the corrected sequence only for its first 63 characters — 66
   interior gap columns had been deleted. The true April defect rate is ≥ 99.85 %.
   Registry and `summary.json` needed **no change** (the registry stores no sequences, and the tree,
   names and split are unchanged; rdrp has never been in `summary.json`). The published Nextstrain
   auspice needed no republish — it was the regeneration's *input*.
   ⚠ The flavi prefix holds **14 objects including `auspice.json`**; its two siblings hold 13.
   **KEPT ON PURPOSE (Rayan, 2026-09-18) — do not "fix" it by deleting.** It arrived by accident (a
   failed `sed` left it in the upload list) but was ratified: it is the labeled tree from the same
   run, md5-verified, and matches the 14-object shape bac120 prefixes already use.
   Pre-publish April-2026 data for **all three** archived to
   `s3://pegasus-rayan/archive/trajectories_backup/rdrp/apr2026_pre_codontrim/` (39 objects + README),
   verified byte-for-byte against both the local copy and live production. ⚠ That archive is what
   makes this reversible: the bucket versions objects but **expires noncurrent versions after 30 days**.
   ⚠ The pipeline's own upload path **deletes the prefix before uploading** (`delete_s3_prefix`) —
   the same destructive shape as `upload_granular`. This publish used object-by-object `aws s3 cp`
   instead. Detail: `phylogenetic/docs/DEFECTS_ABC.md`.
5. ✅ **`summary.json` — bac120's 650 entries are now LIVE (2026-09-18).** ⚠ **The old note here
   said they were "stale"; they were ABSENT — the live file held 0 bac120 keys.** The Sep-10 publish
   had correctly refused to replace a 12,507-entry shared file with the run's own 650-entry one, so
   bac120 never landed at all. Fixed by **merging, not replacing**: 12,507 + 650 = **13,157 entries**,
   asserted 0 key collisions and 0 pre-existing entries changed, then verified by reading the object
   back from S3 byte-for-byte. Pre-merge copy at
   `s3://pegasus-rayan/archive/registry_backup/summary_json_sep2026/summary_pre_merge_2026-09-18.json`.
   Cross-check that fell out of it: exactly **572 of the 650** bac120 entries have a live S3 prefix,
   matching the published trajectory count precisely.
   ⚠ **Still uncovered: `odb-fungi-nt-full` — 1,099 S3 prefixes with NO summary entry at all**, plus
   the 6 small viral sets (`flu-h3-xs`, `n450-xs`, `rdrp-*` ×3, `spike-lg`). Their run data is not on
   this box; filling them needs the fungi/viral summary files or a recompute from the prefixes.
6. ✅ **`bac120-{nt,aa}-untangled` are RETIRED (2026-09-18)** — deleted from Nextstrain after being
   archived, byte-verified, to `s3://pegasus-rayan/archive/auspice_untangled_retired_sep2026/`
   (6 JSONs + a README with the full provenance). **Those copies are the only ones left.** They were
   a cyano tanglegram pair on the **damaged pre-August topology** (nt exported 2026-04-11, aa
   2026-06-06 — ⚠ not even the same generation, so the "pair" was never a controlled comparison), and
   the aa half was the last place the aa CDS defect lived; it was deliberately excluded from the
   28,280-dataset repair because patching it would have made a stale tree look current.
   ⚠ **Nothing downstream consumed them** — verified before deletion: no trajectory prefixes on S3,
   no registry analyses, no trajectory config blocks.
   ⚠ An earlier note here said their leaf sets were "exactly nt-core ∩ aa-core = 2,367". **That holds
   for TIGR00006 only**; the three markers are 2,386 / 2,367 / 2,374.
7. **`cytb-xs` — NOT OURS (Rayan, 2026-09-18).** It was silently dropped from the registry (10,117
   mappings) — no S3 prefix, in no config — but it is **not this project's to restore or retire**.
   Recorded only so a future session stops re-discovering it as an open defect.
   ⚠ Our notes long said the missing 6th viral set was `spike-lg`; it was cytb.

**Closed — do not re-open.** The <100-tip publish filter, 44 markers dropped (Rayan 2026-09-07);
the 11 datasets deleted for having no corrected aa-core tree (Rayan 2026-09-10); `integrate/trunc-codon`
stays a local branch, no PR (Rayan 2026-09-06); the 23 unrecoverable odb-fungi markers (2026-09-06 —
the archived copies are the July generation, 70.7 % off-frame on a trim-damaged tree, i.e. exactly
what the campaign removed).

---

## The three defects — read before planning any rebuild

They have been conflated as "the frameshift problem". Each needs a different fix and **none fixes
another**. Severity **C > A > B**. Full analysis, with every measurement:
**`phylogenetic/docs/DEFECTS_ABC.md`**.

| | defect | lives in | state |
|---|---|---|---|
| **A** | `trim_path_gaps` drops a non-×3 column set per trajectory | trajectories repo | fixed **in published data only**; `rdrp` never regenerated |
| **B** | TreeTime fills terminal gaps; sparse flank columns survive the occupancy floor | `Snakefile.fullcds` (odb repo) | fixed in code; **bac120 rebuilt + published 2026-09-10**; odb still carries it |
| **C** | marker→CDS matching picks the wrong gene model | odb `collect_compleasm.py` | fixed in code; **fungi re-ingest running**; mammalia not started. odb-only |

⚠ `aa-core` is **exempt** from all three — hmmalign trims to HMM match states. A *different* defect
hit aa-core: the ACGT occupancy predicate (`phylogenetic/docs/AA_TRIM_ACGT_BUG.md`).

### ⚠⚠ The branch trap on A — changed 2026-09-09, and a naive merge makes it worse

- **PR #12 (`codon-trim-mechanism`) MERGED**, as did #13 and #14. `pegasus-research/main` now **has**
  `codon_trim` (in `Snakefile`, `scripts/trajectory.py`, `scripts/pairwise_trajectory.py`).
- **PR #1 (`feat/divergence-truncation`) is still OPEN**, so `main` still has **no divergence
  truncation**. A regeneration from `main` silently emits untruncated trajectories.
- ⇒ **any regeneration must check out `integrate/trunc-codon`.**

⚠⚠ **Merging PR #1 alone would BREAK `main`.** `integrate/trunc-codon` is **8 commits** ahead of
`pegasus-research/main`; only **4** are PR #1's content. The other four exist nowhere else:
`3519139` (arity — `pairwise_trajectory.py` unpacks 3 values from a `parse_branches` that returns 4
once #1 lands, so **every pairwise job dies instantly**), `5c1a524` (`--max-divergence` fails loudly
instead of being silently inert — **that silence is how odb-fungi shipped untruncated**), `4c3375a`
(memory booked from measured RSS), `ab2c745` (config generators + registry verifier). Git bundle
archived at `s3://pegasus-rayan/archive/build_records/code/`.

---

## Invariants and traps

The things that have cost real wall-clock more than once. Each links to where the measurement lives.

### Data semantics
- **Read codons column-wise off the ALIGNED string.** Degapping then translating reintroduces
  frameshifts that are not in the data — `codon_trim` fixed the column *mask*, not individual gap
  runs, and partial-gap codons persist at a mean 44.3 per 1,000.
- **bac120 source CDS cannot contain an internal stop** — it is Prodigal's called ORFs
  (`ingest/scripts/collect_markers.py:170`), and Prodigal only emits called ORFs. A real nonsense
  mutation appears as a short/absent marker. ⇒ **every internal stop in published bac120 data is
  pipeline-introduced.** odb's, by contrast, are mostly inherited from ingest.
- **In-frame stops now render as `*` in `bac120-nt-full`** — 41,886 over 584 of 650 datasets.
  Artifacts, not biology; tell consumers before they read them as selection signal.
- **`node_id = sha256("{analysis}|{name}")[:20]`**, and `analysis` **is** the trajectory config key.
  Renaming an analysis orphans its records.
- ⚠⚠ **Invalidate `node_id` caches WHOLESALE; never merge.** Ids and names can be byte-identical
  across a rebuild while parent, depth, `train_test` and **every sequence** have changed — **same id,
  same name, different data, and no lookup miss to warn you.** And the "identical id set" shape does
  not generalise: corrected trees resolve nodes the damaged ones collapsed (801→1013 on mammalia).
- **Provenance records are NOT homogeneous.** Sample every `node_type` before describing the schema:
  card internal nodes have **no `phylum`**; card tips carry **18 keys** and no `marker_id`. Two
  distinct consumer hazards, neither warning substituting for the other.
  `phylogenetic/docs/PROVENANCE_REGISTRY.md`.
- **bac120 does not dereplicate** — one tip = one genome = one forwards trajectory. That equivalence
  is what makes a tip-count proxy valid here and invalid for card (which dereplicates ~25×).

### Measurement discipline — the most repeated error class on this project
Five times the pipeline ran correctly and **the measurement was wrong**:
1. *Sampling* — the manifest was accession-sorted, so the head of the run is ~11 % optimistic.
2. *Sampling* — a "smoke test" on three first-alphabetical model organisms, ~2× too cheap.
3. *Parsing* — miniprot's `mapped N sequences` is per-batch, read as cumulative ⇒ a rate wrong by
   ~125×, which manufactured a fictitious 120× discrepancy and a memory-pressure hypothesis.
4. *Counter resets* — a per-PID CPU counter differenced across driver restarts ⇒ 9× off.
5. *Wrong instrument* — the Nextstrain size gate was computed three different ways before it was
   right (`gzip.compress(level=1)`, then level 6/`gzip -c`, then the CLI's real `memLevel=9`).
   Level 1 overstated `bacillota/TIGR00580` by **22 %** — 21.4 MB against a true 17.6 MB — enough to
   refuse nine uploadable datasets. ⇒ **When a limit was established with a specific tool, measure
   with that same tool**; "compressed size" is not one quantity.

⇒ **Before quoting a derived rate, confirm what the field means** (cumulative vs per-batch, per-PID
vs global, raw vs gzipped) **and reconcile it against a known denominator.**
⇒ **A new number that disagrees with a well-established one is a bug in the new number** until proven
otherwise.
⇒ **Never quote a rate without its denominator** — the same marker is "24.93 % of sequences" and
"0.041 % of bases", 600× apart. Per-sequence is binary and flatters nt-core; per-codon flatters
nt-full.
⇒ **Historical wall-clock figures on this project overstate compute by ~2×** — they are elapsed-time
bounds that include dead time (measured on fungi: ~54 % compute, ~46 % dead).

### Publishing and uploads
Full operational detail, with what each one cost: **`phylogenetic/docs/PUBLISHING_OPS.md`**, and
path conventions in **`phylogenetic/docs/NEXTSTRAIN_DATASET_PATHS.md`**.
- ⚠⚠ **The Nextstrain ceiling is EXACTLY 20,000,000 B of GZIPPED body** (bisected: 19,998,998 OK /
  20,000,998 → 413). The "~16 MB" figure long recorded here was wrong by 25 %, and a conservative
  16 MB gate once skipped datasets **that were already live above it**. Gate on the compressed size
  with a byte-exact replica of the CLI's own compressor —
  `zlib.compressobj(wbits=16 + zlib.MAX_WBITS, memLevel=9)` — never `stat -c%s`, never `gzip -c`, and
  never any `gzip.compress(level=…)`. ⚠ This has been got wrong three times; level 1 reads **22 %
  high**, enough to refuse a dataset that uploads fine. The replica belongs in a shared script, not
  rewritten per task.
- **bac120 paths are phylum-scoped with a SHORT phylum segment; odb paths are flat.** bac120 marker
  names collide across phyla (`PF00380.20` is in all five), so a flat bac120 path makes each phylum
  overwrite the last — that cost 267 junk datasets. **Copy the shape from a live listing.**
- **`upload_granular` is destructive** — it deletes the prefix and re-uploads only `*.tar.zst` +
  `auspice.json`. Sentinels and sidecars do not survive.
- **`branches.tsv` is deliberately not uploaded** (trvrb closed PR #3 and stripped the commit from
  PR #9 twice). Do not re-add it. ⚠ It does **not** exist at any live `bac120-nt-full` prefix, so the
  anticipated old-vs-new inconsistency never arose.
- **Read counts back from a live listing.** Counts recorded in a document go stale; three separate
  entries in this file have had to be corrected for exactly that — including this one, so check.

### Verification discipline
- **Verify a backup by streaming it back and counting members**, never by an exit code.
- **Order is: back up → verify → reclaim → next stage.** A backup scheduled after its source is
  reclaimed is unrecoverable, not merely wrong — one script here nearly archived a collection after
  its 1.27 TB had been freed.
- **Never size-check the provenance registry.** Compression level dominates: the current file is
  21 % smaller than its predecessor while holding the same 105,455,432 records (level 3 vs `-19`).
  Verify by record count and analysis-set equality.
- **Gate watch loops on a process (`kill -0 $PID`), never on a sentinel file, and never forge one.**
  Sentinels have lied three times; one hand-created `.done` let a draining upload loop re-publish
  7 of 9 prefixes behind their own deletion.
- **Launch long work with `setsid` and chain stages in-script; use monitors to REPORT only.** A stage
  launched from inside a monitor died with it at 82/646, leaving no failure line and no sentinel.
- ⚠ **Claude's recurring `pgrep -f`/`pkill -f` self-match bug**: `-f` matches the watcher's own
  command line, so the loop never returns and `pkill -f` self-kills the launching shell. Kill and
  poll by explicit PID only. Hit again on 2026-09-16 — this is not hypothetical.
- ⚠⚠ **S3 omits `StorageClass` on `head-object` for STANDARD objects** — it returns `None`, not
  `"STANDARD"`. A check written as "is it not STANDARD" passes on a silent fallback to Standard, a
  23× cost surprise. Gate on `[ "$SC" = "DEEP_ARCHIVE" ]`, failing closed.
- ⚠ **Published auspice is NOT uniformly formatted — some datasets are pretty-printed.** 40 of 1,872
  in one pass used `"title": "…"` with a space after the colon. A literal key-match misses exactly
  those, silently. **Patch by locating the encoded VALUE, asserting it occurs once, and splicing
  bytes** — then prove the splice by reversing it and requiring the original file back. That method
  is immune to formatting; a `grep`-based audit over the same files was not, and reported garbage.
- **Back up refine/export intermediates, not only the auspice.** `branch_lengths.json` /
  `traits.json` / `colors.tsv` were never backed up, so the Sept export scaffold had to be
  reconstructed from published auspice — which carried no `confidence`, and that is how branch
  support went missing from a whole collection. It was recoverable only because the previous
  generation's auspice still held the values.

### Resources and scheduling
Rebuild scaling detail: `DIARY.md` (2026-06-08→11) and `~/odb/docs/REINGEST.md`.
- ⚠⚠ **Separate CPU from MEMORY oversubscription — this file used to conflate them and it caused a
  real bad decision.** CPU oversubscription is time-slicing: it degrades gracefully, and a larger
  allocation wins you a *larger* share of a contended box (96 threads against a 32-thread neighbour
  is 75 % of the machine; backing off to 72 gives 69 %). **Backing off "to be a good neighbour"
  donates cores; it does not protect throughput.** Measured tax at 3× workers: **+13.5 %, against a
  2.45× throughput gain.** **Memory oversubscription is the catastrophic one** (swapping) — binding
  for mammalia at 39-65 GB/worker, irrelevant for fungi at ~0.5 GB.
- **Snakemake schedules on the booking, not the usage.** A 4.5× median over-booking held 233 GB of a
  240 GB cap while using 42.8 GB, with the box 93 % idle. Add `benchmark:` directives — **the absence
  of per-job `max_rss` is why this survived three encounters.**
- **Run independent phases concurrently.** aa and nt fullcds run concurrently gave ~15×; they were
  always independent (separate workspaces, shared read-only inputs).
- **`--set-threads tree=1` when reproducibility matters** — multithreaded VeryFastTree is
  nondeterministic (RF **0.462** between replicate runs at `-threads 2`, 0.000 at 1). ⚠ But if the
  rule couples its RAxML fallback to the same `{threads}`, `tree=1` **silently starves the rescue**
  (21 of 23 odb-fungi failures were starved, not defective). bac120 decoupled this in `da8a802`.
- **`tree_builder` defaults to `raxml-ng`**, which books 32 threads + 50 GB/job ⇒ 2 concurrent trees.
  `vft` is the right builder for AA: 30 concurrent, 124 trees in <1 min vs 1 tree in 24 min.
- ⚠ **Memory trap:** AA mode's `ancestral_trim_threshold: 0.001` is justified by a 157→15 GB drop
  **measured with the broken ACGT predicate**. Post-fix almost nothing is trimmed — budget close to
  the untrimmed figure. (In practice the AA rebuild peaked at 39 GB of 369, so the warning is
  over-cautious, but do not budget off the 15 GB.)
- **`augur filter --min-length` counts ACGT only** ⇒ silently drops every AA sequence. AA mode must
  set `min_length: 0`.
- **Always wrap VeryFastTree in `timeout`.** A raw call with no cap clogs the whole job pool. Expect
  2-3 pathological markers per small phylum, up to 18-23 at pseudomonadota scale; `-fastest` rescues
  ~25 %. Signature: internal timer frozen while wall-clock climbs, at 100 % CPU.
- **RAxML `--search` eats ~100 GB RSS per process at 249k taxa** — only 2 concurrent on a 369 GB box;
  `--search1` is the only viable rescue at that scale. ⚠ `raxml_rescue_threads` does **not** take
  effect there (~850 sites over 8 threads is below its sites-per-thread floor); the real remedy is
  **de-duplicating the alignment** up front. ⚠⚠ raxml-ng writes a deduplicated `*.reduced.phy` and
  then searches the **full** taxon set anyway, so dedup is not free.
- **`bestTreeCollapsed` is critical** where RAxML emits tens of thousands of near-zero branches:
  collapsing them into polytomies drops tree depth ~7000 → ~70, which is what lets Bio.Phylo's
  `ladderize`/DFS (O(N²) on caterpillar trees) finish in seconds instead of hanging for hours.
- Set **`AUGUR_RECURSION_LIMIT`** as an env var (augur reads it on import; default 10000).
- `alignment.py` in the trajectory pipeline **decelerates on deep tree nodes** (~75 nodes/s →
  1.5 nodes/s); a 280k-node tree took ~17 h.
- Large phyla need `/mnt/raid` (root disk is 200 GB). GTDB-Tk needs 128 GB+ RAM; merged genomes need
  ~2.2 TB, cleaned with `snakemake clean_merged`. NCBI bulk downloads fail at scale — use
  `dehydrated: true` with `max_workers: 10` and retry. `augur export` segfaults validating 49k-taxa
  JSONs — pass `--skip-validation`. Clean `.snakemake/locks` after killing snakemake, and remember
  killing snakemake does **not** kill its children (VFT, augur).

### Repo etiquette — `~/trajectories` is SENSITIVE
- Production remote is **`pegasus-research/trajectories`**. blab's `main` is a slimmed public repo
  (no bac120 configs, no `scripts/upload-to-s3.py`, no S3-upload or pooled rules). Do **not** plain
  `git pull` main. Sync with `git fetch pegasus-research && git checkout pegasus-research/main`.
- **Never push anything — any branch — without explicit permission.**
- **Do not open PRs freely. Ask first, every time. Never merge a PR**, here or anywhere, not even a
  green and obviously-correct one.
- Local branches and worktrees for experimentation need no permission.

---

## Where things live

| topic | doc |
|---|---|
| The three defects: root causes, measurements, sequencing | `phylogenetic/docs/DEFECTS_ABC.md` |
| Publishing/upload operations and traps | `phylogenetic/docs/PUBLISHING_OPS.md` |
| Nextstrain dataset path conventions | `phylogenetic/docs/NEXTSTRAIN_DATASET_PATHS.md` |
| Provenance registry: schema, `node_id`, rebuild method, gaps | `phylogenetic/docs/PROVENANCE_REGISTRY.md` |
| Dereplication weighting + selection bitvectors | `phylogenetic/docs/DEREP_WEIGHTING.md` (cross-links the 17 tracked scripts in `phylogenetic/scripts/derep/`) |
| What the published auspice files contain and why (aa mutations, `mlm_*`, CDS) | `phylogenetic/docs/AUSPICE_ANNOTATION_NOTES.md` |
| The aa-core ACGT-trim bug | `phylogenetic/docs/AA_TRIM_ACGT_BUG.md` |
| Ancestral reconstruction / frameshift deep-dives | `phylogenetic/docs/ANCESTRAL_ASR_NOTES.md`, `.../NT_FULL_FRAME_NOTES.md`, `.../frameshift_investigation.md`, `.../aa_full.md`, `.../NT_RUNTIME_NOTES.md` |
| Long-branch outlier QC plan | `phylogenetic/qc/LONG_BRANCH_QC.md` |
| Which bac120 markers have published DMS | `phylogenetic/docs/DMS_MARKER_OVERLAP.md` |
| odb: re-ingest, cost model, the shared full-CDS export chain | `~/odb/CLAUDE.md` + `~/odb/docs/REINGEST.md` |
| Derived auspice annotations as pipeline code | `~/odb/phylogenetic/docs/AUSPICE_ANNOTATIONS.md` |
| Cross-project memo with the card project | `~/card/docs/JOINT_MEMO.md` |
| Build history per phylum, and the Aug–Sep 2026 campaign log | `DIARY.md` |
| Where every line of the pre-2026-09-17 `CLAUDE.md` went | `phylogenetic/docs/RESTRUCTURE_AUDIT_2026-09-17.md` |

⚠ **`NEXT_STEPS.md` is RETIRED** (see its header). It was written 2026-08-29 and uses an
**incompatible defect lettering** — its "A" is the ACGT trim bug and its "B" is the codon-blind
trimmer, i.e. today's B and A. Do not read its letters. Superseded by this file and `DEFECTS_ABC.md`.

---

## Project overview

Extracts GTDB bac120 bacterial marker genes from five phyla and builds phylogenetic trees for ML
training-data generation.

```
bac120/
├── ingest/         Genome download + marker extraction (GTDB-Tk / Prodigal)
│                   scripts/{download_genomes,collect_markers}.py
├── phylogenetic/   Tree building (augur workflow); qc/, docs/, scripts/derep/, tree_comparison/
└── CLAUDE.md, DIARY.md, README.md
```

**Corpus**: cyano 2,492 · bacteroidota 22,236 · actinomycetota 49,808 · bacillota 122,669 ·
pseudomonadota 249,229 genomes (446k total). **650 markers built; 572 published as trajectories.**

⚠ The short phylum segment used in dataset paths **differs from the workspace directory name in 3 of
5 cases**: bacteroidota→`bacter`, actinomycetota→`actino`, pseudomonadota→`pseudo`.

**Related repos.** `~/odb` — OrthoDB mammalia + fungi; **owns `Snakefile.fullcds` and
`Snakefile.export`, which produce bac120's aa-full and nt-full collections**, and shares
`trim_alignment.py`, `assign-colors.py` and `treetime_to_node_data.py` with this repo by symlink
(push order matters: bac120's script first, or every odb trim job fails). ⚠ **The symlinks all point
INTO bac120, never out** — this repo is the root of the cross-repo dependency graph, and keeping it
acyclic is what makes "which copy is authoritative" answerable. Card symlinks into both, and points
at bac120 directly rather than chaining through odb. `~/trajectories` — trajectory generation. `~/rdrp` — viral RdRp (paramyxo ~5,000,
flavi ~5,500, pico ~2,600). `~/card`, `~/dms`.

---

## Pipeline notes

### Alignment inflation (historical, fixed 2026-04-11)
The Snakefile converted alignment gaps to `N` (`augur align --fill-gaps` for small phyla,
`sed 's/-/N/g'` after parttree for large) and `augur ancestral` then imputed those Ns to ACGT —
polluting up to ~90 % of each tip. Gaps now stay as `-` so TreeTime treats them as missing data.
Pre-fix artifacts are marked `polluted` on S3. Discovery and scope: `~/dms/CLAUDE.md` §D.

### Two-stage column trimming (large phyla, still current)
- `trim` (`trim_threshold: 0`) → `aligned.fasta`, the tree builder's input (VFT handles N columns).
- `trim_for_ancestral` (`ancestral_trim_threshold: 0.001`, keep columns with bases in ≥0.1 % of
  sequences) → `aligned_ancestral.fasta` for refine/ancestral/export.
- On bacillota (122k seqs): **57k→6k columns, 6.7 GB→0.7 GB, ancestral memory 157→15 GB.**
- **Topology is unaffected** — the tree is built on the full alignment — and ancestral
  reconstructions get *more* accurate (fewer imputed positions).

### Long-branch outlier QC (May 2026)
~0.1-3.6 % of genomes per phylum are long-branch outliers — saturated branches often pegged at
RAxML-NG's `--blmax=6.0` cap, likely contaminated MAGs, misassemblies or misclassified genomes.
`phylogenetic/qc/make_exclude.py` flags tips with terminal branch length > 50× the marker median in
≥50/N markers; lists in `phylogenetic/qc/{phylum}-bad-tips.txt`.

| phylum | bad tips | % dataset | tree-length reduction |
|---|---:|---:|---:|
| cyano | 90 | 3.6 % | **30-45 %** |
| bacter | 15 | 0.07 % | 2.0 % |
| actino | 210 | 0.42 % | **10.2 %** |
| bacillota | 1,214 | 1.0 % | TBD |
| pseudo | 490 | 0.20 % | ~1-2 % (pilot) |

The relation between tips removed and tree length removed is **highly non-linear**: in cyano 3.6 % of
leaves carry ~30 % of the tree's substitutional content. Most striking: 38 actino genomes had
terminal branches at exactly bl=5.994 — the `--blmax` cap, i.e. "the optimizer gave up".

**Mechanism**: bad tips are pruned from the **auspice JSON** by `phylogenetic/qc/prune_bad_tips.py`
*before* trajectory generation, so anchors at flagged tips never exist.
⚠ **There is no `--exclude-tips` flag on `pegasus-research/main`'s `branches.py`** — it was
documented for a long time but **never built** (verified on both remotes; `exclude_tips:` existed
only as a YAML key nothing read, added `9d31900`, stripped `d9fbb23`). It exists only on the local
`feat/tip-weights` branch, still open as PR #8.
⚠ This is also why **the exported tree is a SUPERSET of the labeled/trajectory tree** — a join onto
labeled files must tolerate extra nodes, never missing ones.

### Config
- `phylogenetic/defaults/config.yaml`: `subsample_max: 5000` (0 = none), `min_length: 100` (markers
  are amino acids but augur counts nucleotides), phylum-level traits only, `tree_builder` ∈
  {`raxml-ng`, `vft`}. VeryFastTree for large phyla — ~10× less memory than RAxML-NG and better lnL.
  Dynamic `mem_gb` on refine/ancestral scales with alignment filesize; run with `--resources mem_gb=160`.
- `ingest/config.yaml`: `samples_per_phylum: 0` (unlimited), `genome_type: all`, GTDB-Tk reference
  `/data/gtdbtk/release226`.
- **bac120 uses `pairwise_train_limit: 100000`** — the trajectories Snakefile default, deliberately
  left unset in `defaults/bac120-*.yaml`. Production bac120 pairwise data was generated at 100k
  (10 shards × 10k per marker). ⚠ The `10000000` in `defaults/config.yaml` is scoped to the
  **spike-lg** analysis block only and must not be assumed to apply to bac120.
- Always use `--rerun-triggers mtime`, and `--cores 96` (not 8) so trees run in parallel.

---

## S3 layout

**`s3://pegasus-training-data/trajectories/`** — production data
- `bac120-nt-full-{short-phylum}-{marker}/` — the live bac120 collection (572)
- `odb-mammalia-nt-full-{marker}/` (12,265) · `odb-fungi-nt-full-{marker}/` (1,099) ·
  `card-nt-full-{marker}/` (233, **untruncated by design** — the cost is bimodal there) · 6 viral sets
- `provenance.ndjson.zst` — the per-node registry
- `derep/derep_weights.tsv.gz` (+ `README.md`, `bitvectors/`)
- `summary.json` — shared across collections, guarded by a refuse-to-shrink check

**`s3://pegasus-rayan/archive/`** — backups: `ingest_backup/`, `phylogenetic_backup/`,
`trajectories_backup/`, `registry_backup/`, `derep_backup/`, `compleasm_intermediates/`,
`auspice_*_backup_sep2026/`, `build_records/` (build records **and** the `integrate/trunc-codon` git
bundle). ⚠ Build records live in `pegasus-rayan`, **not** in the production bucket, which holds
trajectory data only.
⚠ Sizes are quoted inconsistently across these docs in MB/GB (decimal) and MiB/GiB (binary). Read the
byte count from S3 rather than trusting a rounded figure.

### Tree-only backups — cheap insurance for the expensive compute
`tree.nwk` files are tiny to store and multi-day to recompute, while everything downstream (align →
floor → treetime ancestral → export) is fast and deterministic.
`phylogenetic_backup/bac120/bac120_aacore_fixed_trees_aug2026.tar.zst` holds the **corrected** 650
(123/124/127/151/125); `bac120_aacore_trees_jul2026.tar.zst` (625) and the other `*_jul2026`
tarballs are the **damaged** predecessors — keep both. `odb/odb_trees_jul2026.tar.zst` holds 2,243
odb trees. The `wf_ntfull` trees are byte-identical **copies** of the aa-core trees (the fullcds
pipeline `cp`s them), so they need no separate backup.

⚠ **Everything bac120 needs for a full-CDS rebuild is on S3 and totals ~5 GB**: the five
`*_markers*.tar.{gz,zst}` (cyano 55 MB, bacter 533 MB, actino_only 692 MB, bacillota 1.75 GB,
pseudo_only 1.74 GB) + the corrected tree tarball (175 MB). **Use the `*_markers_only.*` variants for
actino/pseudo — the full ones are 250 GB and 398 GB.**

⚠ **Local working dirs are mostly gone** (verified 2026-06-29 and again 2026-09-16):
`/mnt/raid/bac120_prune/`, `/mnt/raid/bac120/phylogenetic/` and the per-phylum AA source dirs no
longer exist; `/mnt/raid/odb_regen/` is gone too. What survives: the aa-core tree workspaces
`/mnt/raid/{cyano_aa_phylo,bacter_aa_full,actino_aa_full,bacillota_aa_full,pseudo_aa_full}/results/{marker}/tree.nwk`,
the full-CDS outputs `/mnt/raid/fullcds_rebuild/{phylum}/`, and the Sep-10 trajectory worktree
`/mnt/raid/traj_integrate/`.

---

## Session history

The Aug–Sep 2026 campaign log and all earlier per-phylum build history: **`DIARY.md`**. Only findings
that still bind a decision are kept in this file; the blow-by-blow is not.

## Keeping this file
Record **invariants, traps, measured constants and architectural facts** here; record **what happened
on a given day** in `DIARY.md`. When an entry is superseded, **edit the original claim** — do not
leave both live and rely on the reader finding the correction further down. When something grows past
a paragraph, move it to `phylogenetic/docs/` and leave a one-line pointer. Keep entries in strict
reverse chronology in `DIARY.md`; two September entries spent weeks buried among August ones because
they were appended in the wrong place.
