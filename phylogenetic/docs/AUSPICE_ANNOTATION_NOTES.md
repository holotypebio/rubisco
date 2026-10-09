# bac120 auspice annotations — what is in the published files, and why

> Extracted from `~/bac120/CLAUDE.md` on 2026-09-17 (session-log entries dated 2026-09-15,
> 2026-09-16 and 2026-09-17), consolidated into one reference. Every measured number, ⚠ warning
> and file path from those entries is preserved.

This is the bac120-side reference for what the published `bac120-nt-full` auspice JSONs contain,
how it got there, and the traps around it. The pipeline-side write-up is
`~/odb/phylogenetic/docs/AUSPICE_ANNOTATIONS.md`.

---

## 1. What `bac120-nt-full` carries today, and where it came from

**Before 2026-09-16:** Nextstrain showed "no amino-acid mutations" on every nt tree branch. Cause:
nt-full's `genome_annotations` declared only `{"nuc": ..., "type": "source"}` — a **source** feature,
not a CDS — and `branch_attrs.mutations` carried only `nuc`. Auspice **never translates**; it renders
`branch_attrs.mutations[gene]` verbatim, so with no CDS there is nothing to show.

**On 2026-09-16** two additive changes were applied to every `bac120-nt-full` artifact in ONE pass
per dataset: **derived AA mutations** and **`mlm_*` selection labels**. **Nothing pre-existing was
altered** — asserted per dataset, not sampled.

| surface | n | changes |
|---|---:|---|
| labeled auspice `s3://…/bac120-nt-full-{ph}-{mk}/auspice.json` | **572/572** | aa + `mlm_*` |
| live Nextstrain `bac120-nt-full/{ph}/{mk}` | **644** | aa + `mlm_*` on 566, aa-only on 78 |
| S3-only oversize `nt-full_oversize_sep10_2026/` | **4/4** | aa + `mlm_*` |

**0 failures across all three stages.** Verified against FRESH listings, not tallies: all 572 S3
objects grew (raw 1.15-1.36x, none unchanged/smaller/missing); a 100-dataset random live sweep
(seed 2026) returned **100/100 SWEEP-OK**; 18 further S3 objects and all 4 oversize parse-checked.

Additions per dataset: `meta.genome_annotations[<marker>]`, `root_sequence[<marker>]`,
`branch_attrs.mutations[<marker>]`.

**`branch_attrs.labels.aa` deliberately OMITTED collection-wide** (Rayan, 2026-09-16): +10.3 %
gzipped, display-only, unaffordable where it matters.

*History note:* the live count was 646 on 2026-09-16, of which 2 datasets exceeded the upload
ceiling once patched (see §7) and were left live in pre-patch form. Those 2 stale copies were
**deleted 2026-09-17**, so `bac120-nt-full` is now **644 live and uniform** — nothing on a dataset
needs to mark a difference, because there is none.

**Backups (taken and verified BEFORE any overwrite).**
`s3://pegasus-rayan/archive/auspice_aaderive_backup_sep2026/`: `labeled/` **572/572**, name+size set
difference **0** vs a fresh source listing, 10 random objects downloaded and parsed;
`oversize_sep10_2026/` **4/4** (the sole copy — backed up, re-downloaded, **parsed and
sha256-compared** before overwrite).
⚠ `upload_granular` was never used; only targeted `aws s3 cp` of the single `auspice.json` key, so
the trajectory shards and the 13 `derep/bitvectors/` objects are untouched.

**Registry: unaffected, verified rather than assumed.** `build_provenance.py` reads `tree` +
`node_attrs` only, never `branch_attrs`, and `node_id = sha256("{analysis}|{name}")` depends on
neither. **No rebuild needed, no cache invalidation** — unlike the Sept rebuilds, node ids AND
record content are untouched; this is purely additive.

---

## 2. Why AA mutations are DERIVED from each tree's own nucleotides, not imported from `bac120-aa-full`

### `bac120-aa-full` IS node-for-node joinable with `bac120-nt-full`

Measured on all 572 published analyses, not sampled: node counts equal, node NAME SETS identical
(0 nt-only, 0 aa-only), **preorder traversal order identical**,
`len(root_sequence.nuc) == 3 * len(protein)` and `% 3 == 0` on **572/572**. 55,053,519 nodes matched
1:1. Coverage reconciles at 650/650 with the same 78 `<100`-tip markers filtered on both sides.

⚠ **The labeled auspice is a STRICT SUBSET of the exported one** (median 9 nodes smaller, max 155)
because bad-tip QC prunes after export — a join onto labeled files must tolerate **extra** aa nodes,
never missing ones. Compare exported-with-exported or the delta looks like a correspondence failure.

⚠ **Node names and traversal order are GENERATION-STABLE; alignment width is NOT** — cyano
PF00380.20 is 417 nt live vs **423** in the Sept tarballs, because the defect-B flank fix moved it.
The tarball pair is internally consistent (423 = 3x141), so a tarball-based measurement gives the
right answer about the **wrong generation**.

### ⚠⚠ But the two collections' mutations DISAGREE — do not merge aa-full's into nt-full naively

Over 625,941 branches / 753,124 AA mutations (15 markers, all 5 phyla): **18.4 %** of aa-full's AA
mutations are **not implied** by the nuc mutations on the same branch, **20.9 %** of implied AA
changes are absent from aa-full, and only **55.4 %** of branches agree exactly. The **states** agree
at **99.83 %** of residues — what differs is *which branch* a substitution is placed on, the expected
signature of two independent ASR runs over a shared topology. ⇒ Importing would put two mutually
contradictory mutation tracks in one file with nothing marking it. **Deriving AA mutations from the
nt tree's own sequences is the self-consistent option**, and that machinery already existed as a
byproduct of this measurement.

### ⚠⚠ What was actually done: derived, not imported

Reconstruct node nuc = `root_sequence.nuc` + cumulative branch `nuc` mutations, translate frame 0,
diff parent vs child. Guarantees the two mutation tracks in one file agree — **verified: 0 mismatches
over all 3,327 nodes** of cyano PF00380.20 between "reconstruct from derived aa muts" and "translate
that node's nuc directly". Importing would have been self-contradictory (nt and aa are independent
ASR runs over a shared topology): measured agreement with aa-full is only **81.0 % / 76.6 %**
(excluding X/gap), root proteins 99.28 % identical. **That disagreement is expected, not a bug.**

### The translation rule, read off augur's source — not guessed

`safe_translate()`: `---`→`-`, any other untranslatable codon (partial gap, ambiguity)→`X`.
`assign_aa_fasta()`: emit at **every** position where parent≠child, **no** filtering on `X`/`-`.
Auspice's `categoriseMutations` buckets `-` into gaps/undeletions and shows `X` normally (its `N`
suppression is `isNuc`-only), so nothing is hidden.

---

## 3. The CDS coordinate rule, and the aa CDS defect (FIXED 2026-09-17/18)

⚠ **`start`/`end` MUST be in NUCLEOTIDE space (1..3N), not residue space** — always, even on a
dataset that holds no nucleotides. From Auspice source: `cdsFromAnnotation()` computes
`length = end-start+1` and returns `invalidCds` when `length % 3` — it logs a console error and
**silently drops the CDS**; the dataset still loads and renders nothing. `type` is never read (the
parser is positional: `key === 'nuc'` is the genome, everything else is a CDS); `strand` IS required.
**N is `len(root_sequence[cds])`, the alignment width** — odb rows are gap-bearing (fungi median
4,021 columns), so N is not a protein length and cannot be recovered from a reference.
⚠⚠ **`nuc` must be ABSENT**: `proteinOnly` is *defined* as its absence
(`entropyCreateStateFromJsons.ts:181-187`).

**Every aa dataset this project published was affected** — all `*-aa-core` and `*-aa-full`
collections wrote `end = N` (residue space) instead of `3N`.

⚠ **An earlier version of this section said "450 of 650 (69.2 %) are dropped", implying the other
200 were fine. That was WRONG and is retracted.** The `% 3` test only separates the two failure
modes; it does not find correct datasets. A dataset with `N % 3 == 0` is not dropped, it is
**silently truncated to N/3 codons** — a 630-column protein rendered 210 of 630 positions, with the
bars past the domain removed by `clip-path` and the axis still labelled "AA pos". **No aa dataset
was ever correct.**

- **Mode A — `span % 3 != 0` ⇒ CDS DELETED** (`:334-337`). Chromosome range becomes `[Infinity, 0]`,
  the entropy panel shows "No nucleotide mutations", the genotype dropdown is empty but still offered.
- **Mode B — `span % 3 == 0` but 3× too short ⇒ SILENT TRUNCATION to N/3.** Measured: in every
  Mode-B dataset the largest real AA mutation position exceeds the capacity, so data is clipped
  (`maxMutPos > capacity` in 0/393 of the correct datasets).

**Why it survived to publication:** branch hover and the click mutation table read `branch_attrs`
directly and work fine on a fully broken dataset, so the obvious spot-check passes. Check the
**entropy panel** and the **genotype gene dropdown** instead. Nothing upstream catches it — Augur
has no length or modulo check, and Augur's own protein-only fixture
(`dataset-with-only-amino-acids.json`, 101 nt) is itself Auspice-invalid.

⚠ **Landmine for any rewrite:** `cdsFromAnnotation` guards with
`if (annotation.start && annotation.end)` — a truthiness test — so emitting `start: 0` from a
0-based rewrite fails into Mode A rather than producing an off-by-one.

**Root cause:** `treetime_to_node_data.py:84-85` wrote `end = len(root_seq)` with `root_seq` the
protein. It existed TWICE — `~/odb/phylogenetic/scripts/` (symlinked into card) and a separate
near-duplicate at `~/bac120/phylogenetic/scripts/` feeding bac120's aa-core — so the same defect had
to be found and fixed twice (odb `634597f` + 22 tests that fail against the pre-fix script; bac120
`b4ddd5f`).

✅ **The duplication was collapsed 2026-09-18.** There is now exactly one regular file,
`~/bac120/phylogenetic/scripts/treetime_to_node_data.py`; `~/odb` and `~/card` are symlinks to it,
all three resolving to one inode. The canonical content is odb's superset (`--mode aa|nt`, default
`aa`), which both aa-core Snakefiles rely on by omitting the flag. **Equivalence was proven before
the swap**: both copies emitted byte-identical node-data for the same treetime fixture, on both the
mutation and annotation paths; afterwards odb's 22 tests pass through the symlink and the canonical
script reproduces the pre-collapse output byte-for-byte.

⚠ **Direction matters.** Symlinks point INTO bac120 and never out — bac120 is the root of the
cross-repo dependency graph (`trim_alignment.py`, `assign-colors.py` already ran this way), so the
graph stays acyclic and "which copy is authoritative" has an answer. Card points at bac120 directly
rather than chaining through odb's symlink.
⚠ **The tests live in `~/odb/phylogenetic/tests/`** (odb has the pytest setup) and reach the file
through the symlink, so a change made from bac120 is only covered if odb's tests are run.

### 3.1 The repair pass — method and evidence

Tooling at `/mnt/raid/cdsfix_aa` (`work.sh`, `patch.py`, `verify_backup.py`, `vfinal.sh`), reusable
for any future annotation splice.

Per dataset: download → back up to
`s3://pegasus-rayan/archive/phylogenetic_backup/aa_cds_pre_fix_sep2026/<collection>/<path>.json` →
**verify the backup by streaming it back and byte-comparing** → patch → size-gate → upload.
Back up → verify → *then* modify, so nothing was overwritten ahead of its own verified backup.

The patch **splices the encoded `genome_annotations` VALUE by byte span** rather than matching a key
— published auspice is not uniformly formatted, and a literal key-match silently misses the
pretty-printed files. Three proofs per dataset, all assertions, before the file is written:
1. reverse-splicing the original bytes back in must reproduce the original file byte-for-byte;
2. every byte outside the span must be unchanged;
3. the re-parsed file must differ from the original at `meta.genome_annotations` and nowhere else.

Preconditions refuse anything that is not the exact known-bad shape (one annotation key equal to the
sole `root_sequence` key, `start: 1`, `end == N`, `type: CDS`, `strand: +`, no `nuc`), so an
unexpected dataset fails closed instead of being patched wrong. The size gate uses a byte-exact
replica of the Nextstrain CLI's own compressor (`zlib.compressobj(wbits=16+MAX_WBITS, memLevel=9)`)
against the real 20,000,000-byte ceiling — not `stat`, not `gzip -c`, not `gzip.compress(level=…)`.

**Verification was a full re-download of all 27,397 patched datasets**, not upload exit codes:
live bytes must equal the patched bytes, `end == 3N` re-derived from each live file's own
`root_sequence`, and every byte outside the annotation value still equal to the pre-fix original.
**Result: 27,397/27,397 verified, 0 failures**, and 0 in both directions of the set difference
against live Nextstrain listings. 17 transient stage failures (13 download, 4 upload) were retried
and re-verified, not written off.

| collection | datasets | Mode A | Mode B |
|---|---:|---:|---:|
| `bac120-aa-full` (2026-09-17) | 650 | 447 | 203 |
| `card-aa-core` (2026-09-17) | 233 | — | — |
| `bac120-aa-core` | 650 | 440 | 210 |
| `odb-fungi-aa-core` | 1,099 | 723 | 376 |
| `odb-fungi-aa-full` | 1,100 | 742 | 358 |
| `odb-mammalia-aa-core` | 12,274 | 8,195 | 4,079 |
| `odb-mammalia-aa-full` | 12,274 | 8,242 | 4,032 |
| **total** | **28,280** | | |

⚠ **The two odb `*-aa-core` collections were missed by the first scoping pass**, recorded as
"unmeasured", and turned out to be the two largest — 13,373 of the 27,397. **An unmeasured
collection is not a small one by default.**
⚠ `bac120-{nt,aa}-untangled` (3 + 3) were deliberately NOT patched: they stand on the damaged
pre-August topology and are slated for rebuild or retirement. **The aa pair still carries the
defect.**

---

## 4. The `mlm_*` selection labels, and the labeled-vs-Nextstrain tree mask trap

⚠⚠ **THE MASKS DO NOT ALIGN TO THE NEXTSTRAIN TREES — they align to the LABELED trees.** The
bitvector bit order is `sorted(leaf_names)` of the *trajectory-collection* tree; the live Nextstrain
tree for the same marker is a **SUPERSET** (bad-tip QC prunes tips before trajectory generation) —
e.g. pseudo TIGR01391 mask 248,761 vs live 248,832, **71 extra, 0 missing**. Using the Nextstrain
tree's own sorted leaves would have applied a **frame-shifted mask to every pseudo dataset, silently
and undetectably downstream.** Caught only because the code asserted the counts and **failed closed**.

Fix: key on the labeled tree's sorted leaf names (cached during the S3 pass); the **13,179** extra
leaves collection-wide get **no `mlm_*` key at all** — they were never MLM candidates, same reasoning
as internal nodes. ⇒ **"0 unmapped leaves" is true of the labeled trees ONLY.**

✅ Independent confirmation the masks were applied correctly: summed `mlm_kept` over the 572 equals
the published bitvector stats **exactly** — species **5,710,703**, ε=0.1 **1,264,041**,
ε=0.3 **459,642**.

---

## 5. `*` stop mutations are visible pipeline artifacts

⚠ **IN-FRAME STOPS NOW RENDER AS `*` MUTATIONS — a known artifact made publicly legible for the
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

---

## 6. Status: this is now pipeline code, not a patch

The AA mutations and `mlm_*` labels applied 2026-09-16 existed only as a patch over published data,
so the next re-export would have dropped them silently — **the `confidence` failure mode again**
(Sept 2026: an export scaffold reconstructed from published auspice carried no `confidence`, and the
field went missing on publish). ✅ **RESOLVED 2026-09-17**: both annotations are now `rule annotate`
in **`~/odb/phylogenetic/Snakefile.export`**. ⚠ **COMMITTED, NOT PUSHED** (odb `932c5f0`). Full
write-up: `~/odb/phylogenetic/docs/AUSPICE_ANNOTATIONS.md`.

⚠ **The code is in odb even though the collections are bac120's** — `~/bac120/phylogenetic/` has only
the core `Snakefile`; the full-CDS chain (`Snakefile.fullcds` → `Snakefile.export`) lives in odb and
is driven against bac120 inputs. Deliberately **not** symlinked into bac120: `trim_alignment.py` is
shared that way and the coupling already cost one incident (push order, or every odb trim job fails).
⚠ **odb's own collections inherit this on their next regeneration** — intended, and fungi/mammalia
have published masks to point at, but an odb re-export must either point `selection_mask_dir` at
prepared `odb-*-nt-full` masks or leave it unset.

**✅ Byte-identical reproduction of the live data**, which was the acceptance bar: cyano `PF00380.20`
on both the labeled-S3 and the Nextstrain surface, a strip-and-rederive round trip on 3 further live
datasets (cyano TIGR03654, bacter TIGR00460, actino TIGR00006), and the same again through Snakemake
end to end. `rule export` now writes `export/{marker}.json`; `rule annotate` writes the published
`auspice/{marker}/{marker}.json`, so **the final path is unchanged**.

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
Pins the nucleotide-space CDS, augur's `safe_translate` rule, root-emits-nothing, leaves-only
`mlm_*`, the superset case, the stale-mask refusal, and order-independence of the mask.

⚠ **Found, NOT fixed (both noted in the odb doc):** the `"OrthoDB Marker Gene Phylogeny"` title
fallback in this same rule, and `bac120-aa-full`'s residue-space CDS (450/650 datasets silently
dropped by Auspice — see §3).

---

## 7. Appendix: the Nextstrain upload ceiling and the size cost of the annotations

⚠⚠ **THE NEXTSTRAIN UPLOAD CEILING IS EXACTLY 20,000,000 BYTES OF GZIPPED BODY.** Bisected with
padded valid datasets (a 413 is non-destructive): **19,998,998 OK / 20,000,998 → 413**. The
documented "~16 MB" was wrong by 25 %, and "bounded below at 19.75 MB" is now closed.
⚠ **Gate with a byte-exact replica of the CLI's own compressor, NOT `gzip -c`** — `nextstrain remote
upload` gzips the body itself via `GzipCompressingReader` = `zlib.compressobj(wbits=16+MAX_WBITS,
memLevel=9)`, which is ~2 KB smaller than `gzip -c` at this size. `scratchpad/aaderive/wiresize.py`.

**Size cost, measured over all 650:** gzipped median **2.08 → 2.40 MB**, growth **median 1.263x,
p95 1.449x, max 1.529x**. ⚠ The "+42.5 % median" in the task brief was well above the truth, and
growth is too variable (1.18-1.53x) to predict per dataset — **gate at runtime, never estimate**.
**Only 2 datasets breach**: pseudo `TIGR02432` 15.11→**21.96 MB** and pseudo `TIGR01391`
15.25→**20.60 MB**, now at `phylogenetic_backup/bac120/nt-full_oversize_aaderive_sep2026/`. Their
stale pre-patch live copies were deleted 2026-09-17 (see §1).

**The `bac120-nt-full-pilot` collection no longer exists.** The ceiling bisection created 9
`bac120-nt-full-pilot/sizeprobe/*` datasets but only **5 ever existed** — the 4 probes above the
ceiling 413'd and were never created. Those 5 were **deleted 2026-09-16** (verified: the collection
then held only the two worked references, `bac120-nt-full-pilot/{cyano,cyano-aaderive}/PF00380.20`).
✅ **The whole `bac120-nt-full-pilot` collection was DELETED 2026-09-17** once `bac120-nt-full` was
verified to carry the same content (live check: `mlm_*` keep counts 1,144/160/39 on all 2,475 leaves,
CDS 417 = 3x139, 4,503 aa mutations — matching the pilot exactly, plus `confidence` and `genome_id`
which the pilot lacked).
⚠ Any link to a `bac120-nt-full-pilot/...` URL is now dead; the real dataset is
`bac120-nt-full/{short-phylum}/{marker}`.

---

## 8. Appendix: operational traps hit during the 2026-09-16 pass

⚠ **A Monitor timing out KILLED the stage it had launched — this cost a restart.** Stage B was
started with `nohup` from inside a `Monitor` command; when the monitor hit its 1 h timeout the whole
process group died at 82/646, leaving **no failure line and no sentinel** — the logs just stopped.
Relaunched with **`setsid`** (own session) and with stage C chained *inside the script* rather than
from the monitor. ⇒ **Launch long work with `setsid`, chain stages in-script, and use monitors to
REPORT ONLY, never to launch.** Same family as the sentinel-lied lesson.

⚠ Also re-hit the documented `pgrep -f` self-match bug: two waiter loops matched their own command
lines and span forever (exit 144 when killed). Gate on files or explicit PIDs.

**Tooling from the one-off pass** (disposable, scratchpad `aaderive/`): `derive.py` (single-pass
patcher, O(mutations) with undo-on-ascent so memory is O(len+depth)), `verify.py` (additive-only
assertions), `wiresize.py` (exact CLI gzip replica), `aggregate.py`,
`w_labeled.sh`/`w_ns.sh`/`w_oversize.sh`/`finalsweep.sh`. Superseded by the pipeline code in §6.

---

## 9. Appendix: the stale `bac120-{nt,aa}-untangled` pair

⚠ **`bac120-{nt,aa}-untangled`** (3 markers each, cyano) are a **tanglegram pair** — leaf sets
measured as exactly nt-core ∩ aa-core (2,367), identical in both. Built from the **checkM** repo,
dated 2026-04-11 / 2026-06-06 ⇒ **they predate the August aa-core trim fix and stand on the damaged
topology.** Fixed for tip labels, but stale. Rebuild or retire.
