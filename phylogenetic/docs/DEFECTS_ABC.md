# The three defects — A, B and C

Extracted from `CLAUDE.md` on 2026-09-17; the session entries it draws on (2026-08-29, 09-08,
09-09, 09-10) are in `DIARY.md`, and the odb-side execution is in `~/odb/docs/REINGEST.md`.

**Read this before planning any rebuild.** Three distinct defects have repeatedly been conflated as
"the frameshift problem". Each needs a different fix and **none of them fixes another.**
Severity ranks **C > A > B**.

| | defect | lives in | state as of 2026-09-17 |
|---|---|---|---|
| **A** | `trim_path_gaps` drops a non-×3 column set per trajectory, shifting the reading frame | trajectories repo | fixed **in the published bac120 / odb / card data only** — see the trap below. `rdrp` was never regenerated and still carries it |
| **B** | TreeTime fills terminal gaps, and sparse flank columns survive the occupancy floor, so ~every record gets an imputed foreign flank | `Snakefile.fullcds` (odb repo, drives both projects) | ✅ fixed in code 2026-09-09; **bac120 rebuilt and published 2026-09-10** (nt-full + aa-full). odb still carries it — subsumed by C there |
| **C** | marker→CDS matching picks the wrong gene model | odb `ingest/scripts/collect_compleasm.py` | ✅ fixed in code 2026-09-09; **fungi re-ingest running**, mammalia costed but not started. **odb-only** |

⚠ **`aa-core` is EXEMPT from all of this** — hmmalign trims to HMM match states, which is also why
that collection is stop-free (`frameshift_investigation.md` §5). Do not generalise these defects to
aa-core. A *different* defect hit aa-core: the ACGT occupancy predicate, see
`AA_TRIM_ACGT_BUG.md`.

## ⚠⚠ The trap on A — updated 2026-09-17, and it changed

The old statement of this trap ("`codon_trim` and divergence truncation both live only on
`integrate/trunc-codon`; PRs #1 and #12 are both open") is **half stale**:

- **PR #12 (`codon-trim-mechanism`) MERGED 2026-09-09**, as did #13 and #14. `pegasus-research/main`
  now **has** `codon_trim` — present in `Snakefile`, `scripts/trajectory.py` and
  `scripts/pairwise_trajectory.py`.
- **PR #1 (`feat/divergence-truncation`) is still OPEN**, so `main` still has **no divergence
  truncation** (0 references to `--max-divergence` in `Snakefile` or `scripts/trajectory.py`).
- ⇒ a regeneration from `main` today produces **untruncated** trajectories, silently different from
  every published collection. **Regenerate from `integrate/trunc-codon`.**

⚠⚠ **And merging PR #1 alone would BREAK `main`.** `integrate/trunc-codon` is **8 commits** ahead of
`pegasus-research/main`; only **4** are PR #1's content (`3e81358`, `2c44ad7`, `7a926b5` and the
merge `d83948b`). The other four exist **nowhere else**:

| commit | what it fixes | what happens without it |
|---|---|---|
| `3519139` | arity: `pairwise_trajectory.py` unpacks 3 values from a `parse_branches` that returns 4 once #1 lands | **every pairwise job dies instantly** |
| `5c1a524` | `--max-divergence` fails loudly when `branches.tsv` has no `div` column | it is **silently inert** — every cumulative divergence parses as 0.0, nothing truncates, the run reports success. **That is exactly how odb-fungi shipped untruncated** |
| `4c3375a` | books trajectory memory from measured peak RSS instead of a 10× guess; adds `benchmark:` to both heavy rules | 4.5× median over-booking: 8 jobs hold 233 GB of a 240 GB cap while using 42.8 GB, box 93 % idle |
| `ab2c745` | the config generators + registry verifier used for the Sep-2026 regeneration | no record of how the published configs were produced |

⚠ Decided 2026-09-06 (Rayan): `integrate/trunc-codon` **stays local — do not open a PR.** It is not
abandoned; all four published trajectory collections were generated from it, so it is the code of
record for what is live. A git bundle of it is archived at
`s3://pegasus-rayan/archive/build_records/code/`. Do not "tidy" it away.

## Sequencing — this is two rebuilds, not four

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

---

# Defect A — `trim_path_gaps` drops a non-×3 column set

`trajectory.py::trim_path_gaps` / `pairwise_trajectory.py::trim_pair_gaps` drop gap columns
**individually**, so an arbitrary non-×3 column set per trajectory shifts the reading frame.
nt-full alignments arrive codon-aligned (pal2nal), but **TreeTime's ancestral output introduces
isolated single-base gaps — in TIP sequences as well as ancestral ones** — and the trimmer then
splits codons. Traced on card TEM: `codon_aln` has 0 non-codon-aligned gap runs, the column floor
splits 0 codons, and the length-1 gaps first appear in TreeTime output at positions 86/109/111/113.
This corroborates the 2026-08-06 bac120 finding that the nt-full residual is a **root/TreeTime**
channel, not alignment.

The fix is the opt-in `codon_trim` flag: `np.repeat(mask.reshape(-1,3).any(axis=1), 3)` guarded by
`mask.size % 3`, wired through both scripts and the Snakefile as `--codon-trim` / `codon_trim:` per
analysis. Default off **by design**, since enabling it changes emitted lengths and therefore the
training data. Hamming distances are unchanged either way.

## What the live collections measure today (2026-09-08)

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

### rdrp regenerated 2026-09-18 — defect A cleared LOCALLY, nothing published yet

Run from `/mnt/raid/traj_integrate`, branch `integrate/trunc-codon`, HEAD `ab2c745` (each summary
entry records `"git_commit": "ab2c745"`, which is independent confirmation the right code ran).
Two variants were produced, both with `codon_trim: true`, differing only in truncation. Output:
`/mnt/raid/rdrp_regen/{truncated,untruncated}/`. **Nothing was uploaded to S3 or Nextstrain.**

| analysis | variant | trajectories | records | off-frame | corrupted |
|---|---|---:|---:|---:|---:|
| **flavi** | published (Apr 2026) | 4,956 | 123,897 | **123,708 = 99.85 %** | 50.54 % |
| | truncated (1.0 / 3) | 4,948 | 115,815 | 0 = **0.00 %** | 47.04 % |
| | **untruncated** | **4,956** | **123,897** | 0 = **0.00 %** | 50.49 % |

(`forwards-train-000`; pooled over all 13 objects flavi goes **85.72 % → 0.00 %**. Paramyxo and
picorna were 0.00 % before and after — they are gapless, see above.)

⇒ **`codon_trim` ALONE clears defect A; divergence truncation contributes nothing to frame.** The
flag repairs the trim *mask*; truncation only chooses where a path starts. The untruncated variant
reproduces the published collection **exactly** — same trajectory count, same record count, same
tip/internal split — with the frame defect removed and nothing else changed. Verified independently
by a second scanner reading the tars directly: 4,956 / 123,897 in both, 123,708 off-frame → 0, and
every trajectory width ≡ 0 mod 3.

⚠⚠ **`min_nodes: 3` costs the TEST split, not the train split.** Measured by restoring it:
of the tips truncation dropped, **153 of 154** (paramyxo), **110 of 112** (picorna) and **170 of 178**
(flavi) came from **test**. Train lost 0.03-0.16 %; test lost **31.8-46.6 %** of its tips.
`train_test_split` holds out clades whose tips sit on shallower root-to-tip paths — exactly what a
"≥3 nodes within divergence 1.0" filter removes. **Applying bac120's truncation defaults to a new
collection silently guts its held-out evaluation set.** Check the split, not just the total.
⚠ Dropping `min_nodes` does NOT create degenerate paths: `trajectory.py` emits at ≥2 frames
regardless, and the single depth-2 paramyxo trajectory in the untruncated output is present in the
published April-2026 baseline too.
⚠ **Pairwise pair sampling drifted between April 2026 and `ab2c745`** — only **28 of 10,000**
picorna `pairwise-train-000` pairs are shared with the published run. Tip sets are stable (a strict
subset, 1-2 tips fewer), so this is sampling-order drift from the code changes, not a data problem —
but it means **pairwise objects are not comparable record-for-record across that boundary**, and it
is why picorna's pooled corruption reads up while its forwards records are identical to published.

### ⚠ Corrections to this table, measured 2026-09-18

- ⚠⚠ **Only `flaviviridae` ever had defect A — the other two rdrp sets are GAPLESS.** Measured on the
  aligned strings: paramyxo carries **2 gap characters across 8,023 sequences**, picorna **zero**;
  `summary.json` agrees (`trimmed_length` min == max == `alignment_length` for both). `trim_path_gaps`
  was therefore a complete no-op on them, which is the actual reason they read 0.00 % off-frame —
  not that the trimmer behaved. Flavi has 73,719 gap runs and only 27.8 % of them are ≡ 0 mod 3, so
  its column mask was non-×3 on essentially every path. **"rdrp carries defect A" was true of one of
  three collections, not the set.**
- **All three inputs ARE codon-aware**, established three ways rather than assumed: alignment width
  is exactly `seq_length` and ≡ 0 mod 3 for all three (1653 / 1884 / 1386 — a precondition, since
  `codon_trim`'s `_promote_to_codons` silently no-ops when width % 3 ≠ 0); column 0 is codon
  position 1 by internal-stop count per frame (frame 0 is 44-145× cleaner than frames 1 and 2); and
  each auspice declares a single CDS spanning the whole alignment.
- ⚠ **The `corrupted` column above does NOT reproduce for paramyxo and picorna.** Re-measuring with
  `frame3.py`'s own logic gives **15.87 %** against the recorded 32.0 % (paramyxo) and **33.65 %**
  against 36.3 % (picorna). Flaviviridae reproduces (50.54 % vs 50.3 %), and the **off-frame column
  reproduces exactly on all three rows**. The gap tracks a convention this doc never pinned down:
  whether a stop in the **final** scored codon counts as corruption. Counting it moves paramyxo by
  **14 points** — so that column is convention-sensitive and should not be quoted without stating
  the terminal-stop rule. The off-frame column, which is what defect A is defined by, is sound.

## ✅ The remedy, demonstrated end to end (2026-08-29)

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

## The retired bac120 nt-core collection — why `codon_trim` could not save it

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

## The odb nt-full collections — the same defect, measured on published data (2026-08-29)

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

## ⚠ Truncation is a separate axis, and fungi was untruncated by accident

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

---

# Defect B — TreeTime's imputed terminal flank

**⚠⚠ ROOT-CAUSED 2026-09-08 (supersedes the earlier "the residual 20.6 % is real biology"
reading): the residual is a SPARSE-FLANK IMPUTATION artifact, and ~none of it is biological.**

> ✅ **APPROVED FOR FIX (Rayan, 2026-09-09) — superseded the 2026-09-08 deferral.** The earlier
> ⛔ "not being fixed" decision applied when this looked like a bac120-only cosmetic residual; the
> odb ingest root-cause (defect C) changed the picture. **Both B and C were then fixed.** The
> historical deferral is recorded only so the reversal is legible — it is not current.

## Root cause, traced end to end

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

### The controlled measurement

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

### The original trace on cyano TIGR02012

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

### ⚠⚠ Prevalence: the flank is on ~every record; 20.6 % is the DETECTION rate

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

### Severity assessment (2026-09-08), kept because the deferral was later reversed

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

## ✅ The fix, and what it delivered (published 2026-09-10)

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

---

# Defect C — odb picks the wrong gene model

## The flank defect is present in odb too, but it is NOT odb's main problem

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

## ✅ Full source census — population figures, not samples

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

## ✅ Root cause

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

## The fix as shipped

**Fix C — matching on `Target` == `Best gene`.** miniprot writes `Target=<variant>` on every mRNA;
compleasm's `full_table.tsv` col 11 names the variant it scored best. Same namespace, so match on
those and skip coordinates entirely. On the 3 surviving fungi genomes this resolves **100 % of
markers uniquely — 0 overlap fallback, 0 unmatched, no marker lost**, and cuts internal stops
**7.6/9.4/15.8 % -> 2.0/3.1/4.3 %**. Overlap survives only when `Best gene` is absent from the GFF
and now ranks by miniprot `Identity`, never by span. Per-genome match provenance is now printed,
so a silent fallback cannot hide the way the dead exact-match did.

⇒ Execution, cost and current state of the odb re-ingest: **`~/odb/docs/REINGEST.md`**.

---

# Related reading

| topic | doc |
|---|---|
| The aa-core ACGT occupancy predicate (a *different* defect) | `AA_TRIM_ACGT_BUG.md` |
| MAFFT vs pal2nal frame behaviour, the units trap | `NT_FULL_FRAME_NOTES.md` |
| Ancestral reconstruction accuracy, AA vs NT | `ANCESTRAL_ASR_NOTES.md` |
| The original frameshift audit and its denominator trap | `frameshift_investigation.md` |
| Cross-project joint memo | `~/card/docs/JOINT_MEMO.md` |

