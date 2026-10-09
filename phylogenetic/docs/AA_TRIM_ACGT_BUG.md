# ⚠ aa-core is trimmed with an ACGT occupancy predicate — up to 43% of columns deleted

Found 2026-08-18 while designing the AA representations for the sibling `card`
project. **FIXED in this repo (`--alphabet`, see Fix below) but NOT DEPLOYED:
nothing is pushed, and only odb-mammalia has been rebuilt. Not yet reviewed by
anyone else.**

## The defect

`phylogenetic/scripts/trim_alignment.py` computes column occupancy by counting
**A/C/G/T bytes only**:

```python
is_base = ((mat == ord('A')) | (mat == ord('C')) |
           (mat == ord('G')) | (mat == ord('T')) | ...lowercase...)
occupancy = is_base.sum(axis=0)
```

On a **protein** alignment only Ala/Cys/Gly/Thr count as occupied. A column
strictly conserved to any other residue (Lys, Trp, Leu, ...) scores occupancy
**zero** and is deleted. The columns destroyed are therefore precisely the most
conserved, most constrained positions in the protein.

## Which data is affected

> ⚠ **CORRECTED 2026-08-18 (same day, measured on the real alignments).** The first
> version of this document claimed *"a column dies only if NO sequence anywhere has
> A/C/G/T — rare in a divergent alignment. **Trees are largely unaffected.**"*
> **That is wrong.** The damage happens at `rule trim`, threshold **0.0** — which is
> the alignment the **tree builder** consumes. The reasoning error: a column of
> L/I/V/R/K is fully *variable* and still contains zero A/C/G/T, so it is deleted at
> threshold 0.0. Conservation was never required; excluding Ala/Cys/Gly/Thr is enough.

**Where the columns actually die.** Measured by pulling
`s3://pegasus-rayan/archive/phylogenetic_backup/bac120/bac120_aacore_alignments_jul2026.tar.zst`
(2.3 GB — the alignments **are** recoverable) and comparing `aligned_raw.fasta`
(pre-trim) against `aligned.fasta` (post-trim, the tree input):

| marker | raw = HMM `LENG` | `aligned.fasta` (tree input) | lost |
|---|---:|---:|---:|
| cyano PF00380.20 | 121 | **77** | 36% |
| bacter PF00380.20 | 121 | **97** | 20% |

Those post-trim widths are *exactly* the observed root lengths in the Measurement
table below (cyano 77, bacter 97). So the ancestral loss is **inherited (n=2 markers)
from `aligned.fasta`** — `rule trim_for_ancestral` at 0.001 adds nothing on top.
Across 10 cyano markers the tree input retains **56-90%** of raw columns
(worst PF00410.20, 126 -> 71).

**Phylogenetic signal destroyed before tree building**, counting
parsimony-informative columns (>=2 residues each seen >=2 times):

| marker | deleted cols | of which informative | share of all informative signal lost |
|---|---:|---:|---:|
| cyano PF00380.20 | 44 | 25 | **27.2%** |
| bacter PF00380.20 | 24 | 15 | **13.9%** |

Deleted columns are dominated by Leu, Arg, Lys, Tyr — core hydrophobic and charged
positions.

`rule trim_for_ancestral` -> `aligned_ancestral.fasta` uses
`ancestral_trim_threshold`, which AA mode sets to **0.001** (Snakefile ~line 129).
It feeds **ancestral + export**. It is a second application of the same broken
predicate, but on these markers it removes nothing further — and note that phyla
built before commit `f447eef` (e.g. `cyano_aa_phylo`, 2026-06-06) have
`aligned_ancestral.fasta` as a **symlink to `aligned.fasta`**, so the two stages
are literally the same file there.

**Consequence for scope.** Remediation is not
`trim_for_ancestral -> ancestral -> export`. It is re-trim -> **re-tree** ->
ancestral -> export: the expensive multi-day compute the tree-only backups exist to
avoid repeating. And because aa-core's topology is the shared one, **aa-full and
nt-full inherit it** — including PR #11's nt-full. Their *sequences* remain clean
(`trim_floor.py` is correct); the phylogeny beneath them was inferred from roughly
73-86% of the available informative signal.

**How much is lost, and how much does the topology move? (measured 2026-08-18)**
Two passes: (a) 10 cyano markers at full tip count; (b) **6 markers shared across all
5 phyla**. Trees rebuilt twice under an identical `VeryFastTree -lg`, so the column
set is the only variable — `current` = today's ACGT-trimmed `aligned.fasta`,
`fixed` = `aligned_raw.fasta` trimmed with the correct `!= '-'`. A third `random`
tree drops the same *number* of columns at random (seed 42), controlling for "does
column loss of this size do this anyway?".

**Severity scales inversely with dataset size — cleanly and monotonically.**
Column counts are from the FULL alignments:

| phylum | tips | columns lost | informative signal lost |
|---|---:|---:|---:|
| cyano | 2,475 | **23.5 - 43.7%** | **14.3 - 38.4%** |
| bacter | 22k | 18.1 - 24.7% | 12.6 - 22.4% |
| actino | 53k | 10.3 - 25.4% | 5.2 - 20.2% |
| bacillota | 122k | 9.9 - 19.0% | 9.1 - 18.7% |
| pseudo | 249k | **4.8 - 7.2%** | **3.9 - 6.4%** |

The mechanism: a column dies only if *no* sequence anywhere has A/C/G/T, and with
249k sequences some genome almost always supplies an Ala/Cys/Gly/Thr by chance.
**This is a small-dataset pathology** — ~6x worse in cyano than pseudo. It also means
the original 2-marker measurement was anchored on the small phyla.

**Topology cost** (median over the 6 shared markers; `deep` = bipartitions with >=N
tips on the smaller side):

**Re-measured at `-threads 1`** (deterministic, verified RF 0.000 on replicate runs
of the same bac120 input), 3 markers x 5 phyla at 1,500 tips:

| phylum | median column loss | **RF (threads=1)** | RF as first reported (threads 4/6) |
|---|---:|---:|---:|
| cyano | 34.7% | **0.231** | 0.224 |
| bacter | 18.3% | **0.157** | 0.186 |
| actino | 16.5% | **0.188** | 0.178 |
| bacillota | 13.9% | **0.134** | 0.139 |
| pseudo | 6.6% | **0.063** | 0.142 ⚠ **was ~2x too high** |

The clean numbers are **monotonic in column loss** (0.063 -> 0.134 -> 0.157/0.188 ->
0.231), which the noisy version obscured. Four of five phyla barely moved, confirming
bac120's trees are far better determined than odb's; **pseudomonadota was the one
materially wrong figure** — half its apparent topology change was thread noise, which
fits, since it also loses the fewest columns.

Original threads 4/6 shared-bipartition percentages (lower bounds, not redone):
cyano 63.4% all / 33.6% deep>=100; bacter 68.7/38.8; actino 69.8/41.1;
bacillota 75.6/46.1; pseudo 75.2/48.8. Random-loss control was worse at every depth.

Four readings:

1. **The topology gradient tracks the column gradient** — worst where most columns
   die. Consistent with the mechanism.
2. **But the mild end is not mild.** pseudo loses only ~6% of columns and still moves
   RF 0.142 — ⚠ **superseded**: the clean threads=1 value is **0.063**, so pseudo is in
   fact the phylum that is largely spared, and "no phylum is spared" does NOT hold.
3. **It is mostly about column *quantity*, not which columns.** The random-loss
   control is worse everywhere. The ACGT predicate is not specifically adversarial to
   topology — dropping columns is. (The gap narrows at scale: cyano 0.224 vs 0.377,
   pseudo 0.142 vs 0.190 — both superseded, see the protocol correction.)
4. **Deep agreement is low everywhere (34-49%)** ⚠ (threads 4-6, uncontrolled — treat as lower bounds; see the protocol correction), which says these per-marker
   backbones are weakly determined *in general* — one marker of 121-361 columns
   resolving thousands of taxa. So the honest framing is not "the shipped tree is
   wrong" but "it is one draw from a wide posterior, and the fixed one is a
   better-informed draw." Restoring columns strictly adds information; it does not
   promise a big topology correction.

⚠ **Protocol caveats.** ⚠ These describe the SUPERSEDED threads-4/6 run (6 markers,
3,000-tip subsample), NOT the clean threads=1 table above (3 markers x 5 phyla at 1,500
tips). Phyla above 3,000 tips were rebuilt on a **3,000-tip random
subsample** (seed 42, same tips in all three variants) to stay tractable — those RF
values describe how the column loss perturbs a 3,000-taxon inference from that
phylum's alignment, **not** the shipped 22k-249k-tip tree. Trimming was always done
on the FULL alignment first (as the pipeline does), so the column sets are real.
Cyano is the only phylum measured at full tip count, and it **replicated**: 10
markers full-tip gave RF 0.223 / 63.6% shared, 6 markers gave 0.224 / 63.4%. The
comparison is fixed-vs-current under matched settings and does **not** reproduce the
archived production `tree.nwk` (different builder/params for some phyla).

## ⚠⚠ READ THIS BEFORE QUOTING ANY RF NUMBER (2026-08-20)

**RF is the wrong metric for this bug, and every "different phylogeny" claim in this
document is over-stated.** Full-scale measurement plus the decisive control:

| comparison (odb-mammalia, all at `-threads 1`, noise floor 0.000) | median RF |
|---|---:|
| drop a **RANDOM 5%** of columns from the CORRECT alignment, rebuild | **0.499** (n=298) |
| the bug at **<10%** column loss | **0.435** (n=91) |
| the bug **overall** (~41% median loss) | **0.563** (n=12,205) |
| the bug at **60-100%** loss | 0.671 (n=993) |

A trivial, information-preserving 5% column perturbation moves the topology **more**
than the bug does at comparable magnitude. These per-marker trees — ~813 tips on a few
hundred columns — are so under-determined that **any** input change reshuffles the
heuristic search. RF ~0.5 is the baseline, not the damage.

**What can and cannot be claimed:**

- ❌ NOT "the trim produced a different/corrupted phylogeny". The comparison baseline was
  never ~0, so a large RF proves nothing on its own.
- ❌ NOT "RF 0.563 > odb's nt-core-vs-aa-core 0.587, therefore worse than independent
  trees". That comparison is meaningless when random perturbation alone gives 0.499.
- ✅ The bug's genuine signature is the **slope**: 0.435 -> 0.671 monotonic in column
  loss (correlation 0.379 over 12,205 markers). Real, but marginal over the baseline —
  8x more columns removed buys only +0.064 RF.
- ✅ **The column loss itself is the damage, and it needs no inference**: 42.7% of
  odb-mammalia aa-core columns, 17.4% of fungi, 5-44% of bac120, all exactly counted.
- ✅ **The ancestral sequences are directly missing those columns.** That is where the
  loss actually bites, and RF has nothing to say about it.

**The case for rebuilding is "the trees were built on a fraction of the data", not "the
trees are wrong."** ⚠ The fraction is collection-specific: ~57% for odb-mammalia (42.7%
lost), ~83% for odb-fungi, 93-95% for bac120 pseudomonadota. Do not quote 57% generally. Both justify a rebuild; only the first is supported.

Consistent with bac120, where a same-size random-loss control was worse than the bug at
every depth — the ACGT predicate removes columns that are, if anything, *less*
topologically informative than average.

## ✅ THE DAMAGE THAT IS UNAMBIGUOUS: the ancestral sequences (2026-08-21)

RF cannot settle anything here (see above), but the ancestral output can — a missing
residue is missing, with no baseline to argue about. Measured on **1,200 odb-mammalia
markers** by matching old and new alignment columns position-by-position (order-
preserving two-pointer on column vectors over the common tip set), then comparing the
reconstructed root residue at every matched position:

| | |
|---|---:|
| ancestral protein simply **ABSENT** from the shipped data | **43.7%** (median 180 residues/marker, 41.0% of the protein) |
| surviving residues that **DISAGREE** with the corrected reconstruction | **6.96%** |
| median per-marker agreement on surviving positions | 97.68% (mean 93.34%, min 42.0%) |
| markers at 100% agreement | 28.8% |
| markers below 95% | 38.0% |
| markers below 80% | 10.2% |

**Absent outnumbers disagreeing by 11.2x.** So the damage is overwhelmingly *truncation*
— but the ~7% secondary disagreement is real, and is the mechanism by which the topology
change actually bites: dropping 40% of columns alters the tree and branch lengths, which
shifts the reconstruction even at positions that survived.

**This is the finding to quote.** It is direct, needs no control, and lands where the
data is actually consumed. Sample is 1,200 of 12,276 markers; 0 length-mismatches, so
the column matching is sound.

## ⚠ Measurement-protocol correction (2026-08-18, same day)

**All RF figures first reported for this bug were measured with multithreaded
VeryFastTree, which is NOT deterministic.** Verified by running the same alignment
twice:

| `-threads` | RF between replicate runs, same input |
|---|---:|
| 1 | **0.000** (bac120 and odb alike) |
| 2 | **0.462** (odb-mammalia) |

Multithreaded VFT lands in a different local optimum per run on these
under-determined trees, so there was an uncontrolled noise floor of ~0.46 beneath
the odb numbers. The tell was visible and initially missed: markers with 0-15%
column loss were showing RF 0.549, which the bug cannot explain. A control
rebuilding from the **byte-identical shipped alignment** gave RF 0.474 — pure
irreproducibility.

**Every RF number below has been re-measured at `-threads 1`, where the floor is
provably 0.000 and the column set is the only variable.** The conclusions survived;
one number (bac120 pseudomonadota) did not and is corrected.

⚠ **Still outstanding:** the shared-bipartition / deep-agreement percentages were
measured at threads 4-6 and have NOT been redone. They are biased toward *low*
agreement and should be treated as lower bounds until re-measured.

### Independent finding: the shipped trees are not reproducible

Production builds these trees with `--set-threads tree=2`. Combined with the above,
**neither bac120 nor odb aa-core trees can be reproduced from their own inputs** —
a rerun differs at RF ~0.46. This is unrelated to the trim bug, it defeats any
checksum-style audit of the phylogenies, and it means "did the tree change?" is
currently unanswerable for this pipeline. Building at `-threads 1` costs wall-clock
but restores reproducibility.

## odb is far worse than bac120 (measured 2026-08-18)

`~/odb/phylogenetic/scripts/trim_alignment.py` carries the **identical** ACGT
predicate. Two structural differences make odb worse:

* odb has **no `trim_for_ancestral` rule at all** — a single `rule trim` produces one
  `aligned.fasta` feeding **both the tree and the ancestral**. Nothing is confined.
* mammalia ran that single trim at **threshold 0.001**, not 0.0.

**Complete census, all 12,276 odb-mammalia aa-core markers** (not a sample — read from
`/mnt/raid/odb/mammalia/wf_aa/logs/*/trim.txt`, which records pre -> post widths;
`hmmalign --trim` means the pre-trim width *is* the HMM `LENG`, so these are exact):

| percentile | columns destroyed |
|---|---:|
| p10 | 22.5% |
| p25 | 31.2% |
| **median** | **40.9%** |
| p75 | 50.5% |
| p90 | 58.7% |
| max | 83.5% |

**Aggregate 7,381,106 -> 4,229,397 columns = 42.7% of all odb-mammalia aa-core
columns destroyed.** 99.2% of markers lose >10%, 26.1% lose >50%, **0 markers
unaffected**. Driver: median 813 tips/marker (range 248-1069) — the bad end of the
inverse-size gradient.

**Topology cost** ⚠ (this section's "different phylogeny" conclusion is WITHDRAWN — see top of file):
8 markers spanning the loss distribution, pre-trim alignments regenerated with the
real `hmmalign --trim --amino` + `hmm_align_postprocess.py` against the OrthoDB HMMs
(`~/odb/ingest/mb_downloads/mammalia_odb12/hmms`), then the same matched-VFT protocol:

| | median | protocol |
|---|---:|---|
| **RF_norm(fixed, current)** | **0.576** | **threads=1, n=53 — the trustworthy figure** |
| RF_norm, first estimate | 0.622 | threads=4, n=8 — noise-inflated, superseded |
| RF_norm, pilot vs shipped | 0.579 | threads=2, n=198 — confounded, superseded |
| shared bipartitions, all | 23.4% | threads=4 — lower bound, not redone |
| shared, deep >=25 | 1.9% | threads=4 — lower bound, not redone |

Dose-response at threads=1 (this is what a real effect looks like once the noise is
removed — the noisy version could not show it):

| production column loss | n | median RF |
|---|---:|---:|
| 0-20% | 4 | 0.392 |
| 20-35% | 15 | 0.535 |
| 35-50% | 21 | 0.570 |
| 50-100% | 13 | **0.640** |

Correlation with column loss rises from 0.254 (noisy) to **0.393** (clean).

⚠ **SUPERSEDED — do not use this comparison.** The original text here argued that at
0.622 "the correctly-trimmed tree is further from the shipped tree than an independent
phylogeny is" (against odb's nt-core-vs-aa-core RF of 0.587). **Withdrawn 2026-08-20:**
random 5% column loss on the *correct* alignment gives RF 0.499, so RF ~0.5 is this
dataset's baseline and the comparison to 0.587 is meaningless. See the top of this
document. Deep-agreement figures in this section are likewise not usable.

⚠ Only marker `76627at40674` (34.6% loss) behaves like bac120: RF 0.203, 27.3% deep
agreement. ⚠ "the tree is unrelated" is withdrawn; random 5% column loss gives RF 0.499.

**Unlike bac120, odb HAS shipped trajectories on these trees.** Verified 200/200
sampled `wf_ntfull/results/*/tree.nwk` are **byte-identical** to the aa-core trees, as
the fullcds pipeline `cp`s them. So `odb-mammalia-nt-full` (12,274 markers on S3, in
the provenance registry) and `odb-fungi-nt-full` (1,121 markers, 366 GB) sit on this
topology. Their *sequences* are clean; their *phylogeny* is not. bac120 escaped only
because no AA trajectories were ever generated.

**odb-fungi aa-core — now measured, complete census of all 1,121 markers, and it is
much MILDER than mammalia.** Method: HMM `LENG` from
`~/odb/ingest/mb_downloads/fungi_odb12/hmms` (pre-trim width, since `hmmalign --trim`)
vs the inline root-sequence length from
`odb-fungi-aa-core_auspice_jul2026.tar.zst` (post-trim width). Sanity check passed:
**0 of 1,121** markers have post > pre.

| percentile | columns destroyed |
|---|---:|
| p10 | 5.5% |
| p25 | 10.4% |
| **median** | **16.9%** |
| p75 | 25.0% |
| p90 | 33.3% |
| max | 54.7% |

**Aggregate 436,949 -> 361,009 = 17.4% of all fungi aa-core columns destroyed.**
76.1% of markers lose >10%, 25.0% lose >25%, only 0.9% lose >50% — and again **zero
markers unaffected**.

**This confirms the inverse-size gradient across projects.** fungi markers carry ~22k
tips, and land at 17.4% — squarely with bac120's bacteroidota (22k tips, 18-25%).
mammalia's ~813 tips land at 42.7%. Size, not taxonomy, predicts severity:

| dataset | tips/marker | aggregate columns destroyed |
|---|---:|---:|
| odb-mammalia aa-core | ~813 | **42.7%** |
| bac120 cyano | 2,475 | 23-44% (per-marker) |
| **odb-fungi aa-core** | **~22k** | **17.4%** |
| bac120 bacteroidota | 22k | 18-25% (per-marker) |
| bac120 pseudomonadota | 249k | 5-7% (per-marker) |

⚠ **fungi TOPOLOGY is NOT measured** — its workspaces are gone and the S3 results
tarballs are the Jun-5 NT-era generation, so regenerating the pre-trim protein
alignment is expensive. By the loss-vs-RF relationship established on mammalia
(below ~35% loss the damage is bac120-like) and bac120's bacteroidota at comparable
loss (RF 0.186), fungi would be expected around **RF ~0.15-0.20** — meaningful but
NOT the mammalia catastrophe. **That is an inference, not a measurement.**

⇒ **The catastrophic case is mammalia specifically.** `odb-fungi-nt-full` (1,121
markers, 366 GB) sits on a moderately perturbed topology; `odb-mammalia-nt-full`
(12,274 markers) sits on trees built from ~57% of that collection's columns. ⚠ NOT "an unrelated topology" — withdrawn.

**Nothing shipping is corrupted in the sequence sense.** Verified 2026-08-18: there
are **zero AA trajectories** — no `bac120-aa*` prefix under
`s3://pegasus-training-data/trajectories/`, and no aa analyses in any
`~/trajectories/defaults/*.yaml`. No training data was ever generated from aa-core.

| dataset | alignment | predicate | affected |
|---|---|---|---|
| bac120 aa-core (625 trees) | protein | ACGT-only | **YES** |
| odb aa-core (13,397: 12,276 mammalia + 1,121 fungi) | protein | ACGT-only | **YES — both fully measured** |
| bac120 / odb NT-core | nucleotide | ACGT-only | no — correct by luck |
| aa-full, nt-full | protein / codon | `!= '-'` in `~/odb/…/fullcds/trim_floor.py` | no |
| card (233 trees) | nt AND protein | its own `trim_columns.py` | no — deliberately avoids this script |

`~/odb/phylogenetic/scripts/fullcds/trim_floor.py` (odb repo, not bac120) counts `a != ord("-")` — alphabet-agnostic and
correct. Only `trim_alignment.py` is wrong.

## Measurement

`hmmalign --trim` emits exactly `LENG` match columns and
`hmm_align_postprocess.py` removes only insert columns, so the alignment entering
the trim is exactly `LENG` wide. Root sequence lengths taken from
`s3://pegasus-rayan/archive/phylogenetic_backup/bac120/bac120_aacore_auspice_jul2026.tar.zst`:

| marker | HMM LENG | observed aa-core root length | columns lost |
|---|---:|---|---:|
| PF00380.20 | 121 | pseudo 74, cyano 77, bacillota 79, bacter 97, actino 101 | **17-39%** |
| TIGR00006  | 310 | pseudo 234, cyano 237, bacter 254, actino 278 | **10-25%** |

A correct occupancy predicate would drop almost nothing here: match-state columns
are well-occupied by definition. Sample is 2 markers x 5 phyla, not all 625.

## Fix — SHIPPED (bac120 + odb, local, unpushed)

`trim_alignment.py` takes **`--alphabet {nt,aa}`**, default `nt`:

```python
if args.alphabet == "nt":                 # unchanged: A/C/G/T, N stays ambiguous
    is_base = (mat == ord('A')) | ... | (mat == ord('t'))
else:                                     # protein: invert, don't enumerate
    is_gap   = (mat == ord('-')) | (mat == ord('.')) | (mat == ord('~'))
    is_ambig = (mat == ord('X')) | (mat == ord('x'))
    is_base  = ~(is_gap | is_ambig)
```

⚠ **The `nt` default is load-bearing.** A blind predicate swap would make `N`
count as occupied and silently change NT-core. Verified byte-identical to the
pre-fix script at thresholds 0.0/0.001/0.05/0.5.

Both Snakefiles pass `seq_type` through (bac120 `rule trim` + `rule
trim_for_ancestral`; odb's single `rule trim`). A caller audit found **no
remaining protein-feeding caller that omits the flag**. ⚠ **Push bac120 before
odb** — odb's script is a symlink to this one, so if odb's wiring lands first,
`--alphabet` is unrecognised and every odb trim job fails.

⚠ Known gap: the `aa` branch excludes only `X`, so `*`, `?`, `B`, `Z`, `J` would
count as occupied. Unreachable in this pipeline (`hmm_align_postprocess.py` keeps
only `isupper() or '-'`), but the inversion was meant to be future-proof and stops
one byte short.

## Remediation state (what exists, what doesn't)

| collection | markers | columns destroyed | rebuilt? |
|---|---:|---:|---|
| odb-mammalia aa-core | 12,276 | 42.7% | ✅ `/mnt/raid/odb/mammalia/wf_aa_fixed` — 12,274/12,276, built at `tree=1`, median loss 40.9% -> 0.00%, 3,147,109 columns recovered |
| odb-fungi aa-core | 1,121 | 17.4% | ❌ not rebuilt |
| bac120 aa-core | 625 | 5-44% by phylum | ❌ not rebuilt |

⚠ **`wf_aa_fixed` is wired to nothing.** `wf_aa` is still canonical and still feeds
`wf_full` (aa-full), `wf_ntfull` (nt-full) and the shipped trajectories. The 2 markers
missing from the rebuild (`12234at40674`, `2162at40674`) are 2-tip degenerates absent
from production too — not a regression. See `/mnt/raid/odb/mammalia/READ_ME_FIRST.md`.

## Remediation cost

⚠ **REVISED — the earlier "trees are reusable, not a rebuild" text was wrong** and
is retracted above. It is re-trim -> **re-tree** -> ancestral -> export: the
expensive multi-day tree-building step is included. Tree-only backups exist and are
now only useful as a reference for the OLD topology:
`phylogenetic_backup/bac120/bac120_aacore_trees_jul2026.tar.zst` (625 trees) and
`odb/odb_trees_jul2026.tar.zst`. The aa-core source alignments are NOT on local
disk, but they **are on S3** —
`phylogenetic_backup/bac120/bac120_aacore_alignments_jul2026.tar.zst` (2.3 GB) holds
`aligned_raw.fasta` per marker, so no hmmalign rerun is needed.

⚠ **Memory trap for whoever schedules a rebuild.** AA mode force-sets
`ancestral_trim_threshold: 0.001`, justified in a Snakefile comment by a 157 GB ->
15 GB ancestral-memory drop. That was measured **with the broken predicate**, where
the filter was doing enormous accidental work. With the correct `aa` predicate a
match-state column is well-occupied by definition and almost nothing is dropped, so
**AA ancestral memory after the fix will be far closer to the untrimmed figure**.
Budgeting off that comment will OOM.

Republishing changes `node_id` inputs for affected analyses — coordinate with the
provenance registry rebuild before touching anything downstream.

## Appendix: retained measurements (superseded or secondary — kept for the record)

Preserved here when `CLAUDE.md` was trimmed on 2026-08-29, so nothing survives only in
git history. These are NOT the headline numbers; read the RF warning at the top first.

**Full-scale direct comparison — rebuilt (threads=1) vs SHIPPED (threads=2), all 12,271
odb-mammalia markers.** This is the "how different is the corrected dataset from what is
deployed" figure, and it necessarily contains the ~0.47 irreproducibility floor:

| | RF |
|---|---:|
| p5 / p25 | 0.293 / 0.464 |
| **median** | **0.580** |
| p75 / p95 | 0.663 / 0.754 |

68.8% of markers differ at RF > 0.50; only 7 of 12,271 are near-identical. By production
column loss: 0-10% -> 0.472, 10-20% -> 0.498, 20-30% -> 0.531, 30-40% -> 0.564,
40-50% -> 0.593, 50-60% -> 0.622, 60-100% -> 0.678.

**Thread-noise decomposition.** Clean (both sides threads=1) median 0.563 vs 0.580 with
the shipped tree's threads=2 noise included ⇒ **thread nondeterminism contributes only
0.017**, because RF saturates. This is why the RF withdrawal is NOT attributable to the
threading defect — the baseline was never near zero. The odb random-loss control at
threads 4 read 0.699.

**bac120 per-phylum shared-bipartition table — ⚠ measured at threads 4-6, uncontrolled,
biased toward LOW agreement. Lower bounds only; never re-quoted as findings.**

| phylum | RF (threads 4/6) | shared, all | deep >=25 | deep >=100 | random-loss control |
|---|---:|---:|---:|---:|---:|
| cyano | 0.224 | 63.4% | 38.8% | 33.6% | 0.377 |
| bacter | 0.186 | 68.7% | 45.2% | 38.8% | 0.341 |
| actino | 0.178 | 69.8% | 45.5% | 41.1% | 0.274 |
| bacillota | 0.139 | 75.6% | 56.8% | 46.1% | 0.215 |
| pseudo | 0.142 | 75.2% | 57.3% | 48.8% | 0.190 |

The clean threads=1 replacements are in the table earlier in this document (pseudo falls
to 0.063). Cyano replicated at full tip count: 10 markers gave 0.223 / 63.6% shared.

**Marker sets used.** bac120 clean re-measurement: PF00380.20, TIGR00006, TIGR00019 x 5
phyla at 1,500 tips. Earlier 6-marker set added PF00410.20, TIGR00064, TIGR03625. HMM
directories: `mammalia_odb12/hmms` (12,277 files), `fungi_odb12/hmms` (1,122 files).
