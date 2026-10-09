# NT Frameshift / Nonsense Audit — Full Investigation

*Consolidates the four 2026-06 root-level write-ups into one document, with no loss of
substantive detail: `SANJAY_AUDIT_INVESTIGATION.md` (2026-06-10, initial audit),
`NT_FAULTY_NODES_COUNT.md` (2026-06-11, rigorous recount), `FRAMESHIFT_MULTIMARKER.md`
(2026-06-11, per-marker contamination + truncation-survival), and
`AA_FIXES_NT_FRAMESHIFT.md` (2026-06-11, AA verification). The one-paragraph headline
summary lives in `ANCESTRAL_ASR_NOTES.md`; this file is the detail behind it.*

**Bottom line:** the audit is of the **production NT** trajectories, not the AA build.
The "158 M flagged nodes" headline is a *row* count; the true distinct-faulty-node
population is **453,394**. Node-rate is <1 % of internal nodes, but the root is flagged
in 95 % of trees, so forwards-trajectory contamination is effectively total. Near-leaf
truncation does not clean it. The **AA protein trees have zero such faults by
construction** — the structural fix.

---

## 1. The audit source and what it flags

**Source:** `s3://pegasus-training-data/audit_out/all-20260511-0118/`. Audit run
2026-05-11 (**after** the 2026-04-11 alignment-inflation/N→gap fix, and **before** the
AA build existed — so it audits the production **NT** data). Only one run; no
prior/later runs for comparison.

**S3 layout:**
- `flagged_nodes.NONSENSE_FRAMESHIFT.by_traj.tsv` — 18.6 GB, **158,120,102 rows** (main output)
- `flagged_nodes.smoke.tsv` — 3.3 MB, 28,254 rows (sampling; actinomycetota PF00380.20 only)
- Per-marker subdirs each with a local `summary.json` (has `n_trajectories`, `n_ancestors`, full `label_counts`)

**TSV format** — columns `archive`, `trajectory`, `header`, `label`:
```
archive                                              trajectory                       header             label
bac120-actinomycetota-PF00380.20-sm__forwards-...   actinomycetota_GCF_052098855.1   NODE_0000000|0|0   FRAMESHIFT_DEL
```
- `archive` = `bac120-{phylum}-{marker}-{tier}__{forwards|pairwise}-{train|test}-NNN` (strip shard + tier to get phylum+marker).
- `trajectory` = a tip genome ID (`{phylum}_GCF_*`).
- `header` = `NODE_xxxxxxx|a|b`. `NODE_xxxxxxx` is the internal-node name from the NT phylo tree (augur/treetime numbering; `NODE_0000000` = root; names match `node_attrs` in the production auspice JSONs exactly). **`|a|b` is fully determined by `(archive, NODE_name)`** — 0 mismatches over the full 200k-line probe + a global scan; `a` = local length/offset of the flagged feature, `b` = a cumulative position along the node's sequence (non-decreasing within a root→tip path). Not an independent identity dimension → collapsed.

**Classification methodology** (`sanjay_audit.py`, over forwards/root-to-tip trajectory FASTAs):
1. Find the tip's **longest ORF** (start → stop, genetic code table 11).
2. Map the ORF to aligned columns in the trajectory FASTA.
3. Classify every ancestor node over the same alignment-column slice.

| Class | Definition | Flag status |
|-------|------------|-------------|
| **SAME_FRAME** | tip-frame translation, no internal stops, ≥70 % AA identity to tip protein | CLEAN |
| **DIFFERENT_FRAME** | a different frame (+1/+2) recovers the protein at ≥70 % identity | SUSPICIOUS (real seq, out-of-frame) |
| **NONSENSE (NONSENSE_SAME_FRAME)** | tip-frame has internal stop(s); masking them still gives ≥65 % identity | **BAD** (reconstruction/observed stop) |
| **FRAMESHIFT_DEL** | ungapped ORF-slice length divisible by 3 but no frame matches (in-frame indel OR diverged below the ID threshold) | **BAD** (frame deletion) |
| **UNKNOWN** | ungapped slice length NOT divisible by 3 (→ frameshift indel in ORF region, almost always with gaps present) OR <9 nt slice / unclassifiable | Unclear |

The flagged file contains only **NONSENSE_SAME_FRAME** and **FRAMESHIFT_DEL** — the two "hard" fault classes.

**Label split (full file, 158,120,102 rows):**
- NONSENSE_SAME_FRAME: **84,547,085** (53.5 %)
- FRAMESHIFT_DEL: **73,573,016** (46.5 %)

**Smoke split (28,254 rows, actino PF00380.20 only):** FRAMESHIFT_DEL 17,607 (62.2 %),
NONSENSE_SAME_FRAME 10,646 (37.6 %) — ratio differs from the full file, indicating
phylum/marker variation. The smoke file has **9,316 distinct flagged tip genome IDs**;
average ~3.0 hard flags per flagged trajectory.

> **Correction to the initial audit doc (`SANJAY_AUDIT_INVESTIGATION.md`):** its
> recommendation to *"revert to NT trajectories for the current ML pipeline; defer AA"*
> is **WRONG** — the audit *is* of the NT data. NT is the source of the artifact; AA is
> the fix (§4). Its speculated root causes (residual N-imputation, over-aggressive
> trimming, AA-pipeline pathologies, unfiltered bad tips) are superseded by the finding
> that the defect is in the observed non-codon-aware NT representation itself.

---

## 2. Rigorous recount — row count vs node count

**158 M is a ROW count, not a node count.** Each physical ancestral node is re-emitted
once per trajectory that traverses it. Method: downloaded the 18.6 GB TSV once to
`/mnt/raid/audit_dedup/flagged.tsv`, `sort -u` to distinct `(phylum,marker,NODE,label)`
tuples (559,781 rows), then bac120-only subset. A distinct faulty node is keyed on
`(phylum, marker, NODE_name)` (a single node can carry **both** labels; label split
reported separately).

**Contamination note:** the audit file is not bac120-only. It also holds 5 non-bac120
datasets (`rdrp-{flaviviridae,paramyxoviridae,picornaviridae}-xs`, `cytb-xs`,
`spike-lg` — 275 nodes total), which a naive tokenizer surfaces as phantom "phyla"
(`flaviviridae`, `lg`, `xs`, …). All numbers below are the **bac120-only** subset
(607 marker-trees across 5 phyla: actino 122, bacillota 122, bacter 123, cyano 118,
pseudo 122).

**The real count:**

| metric | value |
|---|---:|
| TSV data rows ("the 158 M") | **158,096,254** (bac120 only; 158,120,101 incl. viral) |
| **Distinct faulty nodes (phylum,marker,NODE)** | **453,394** |
| → carrying NONSENSE_SAME_FRAME | 255,520 |
| → carrying FRAMESHIFT_DEL | 303,975 |
| → carrying **both** labels | 106,101 |
| **Dedup ratio (rows ÷ distinct nodes)** | **348.7×** |

Headline inflated **~349-fold** by per-trajectory repetition. Check: 255,520 + 303,975 − 106,101 = 453,394 ✓.

**Per phylum:**

| phylum | distinct faulty nodes | data rows | dedup ratio | markers w/ ≥1 fault | markers w/ **root** flagged |
|---|---:|---:|---:|---:|---:|
| pseudomonadota | 217,357 | 79,588,046 | 366× | 122/122 | 122 |
| bacillota | 134,638 | 66,455,648 | 494× | 122/122 | 121 |
| actinomycetota | 76,806 | 6,966,818 | 91× | 122/122 | 120 |
| bacteroidota | 19,074 | 4,856,095 | 255× | 123/123 | 115 |
| cyano | 5,519 | 229,647 | 42× | 118/118 | 99 |
| **TOTAL** | **453,394** | **158,096,254** | **349×** | **607/607** | **577 / 607 (95 %)** |

Every one of the 607 bac120 marker-trees has ≥1 faulty node. **577 of 607 (95 %) have
the ROOT node itself flagged** — the driver of the ~100 % blast radius (§3).

**As a fraction of internal nodes: ~0.85 % overall** (cyano 1.9 %, actino 1.2 %,
bacillota 0.9 %, pseudo/bacter 0.7 %; denominator ≈ 53.5 M internal nodes ≈ Σ tips over
607 trees). So <1 % of nodes by raw count.

**Top-15 worst markers (by distinct faulty nodes) — all pseudomonadota** (the 249k-tip phylum):

| rank | marker | distinct faulty nodes | % of tree's internal nodes |
|---:|---|---:|---:|
| 1 | pseudomonadota/TIGR02432 | 5,158 | ~8 % (est.) |
| 2 | pseudomonadota/TIGR00054 | 4,620 | **7.22 %** (4,471 / 61,959, measured) |
| 3 | pseudomonadota/TIGR01128 | 4,613 | ~7 % (est.) |
| 4 | pseudomonadota/TIGR01087 | 4,110 | ~7 % (est.) |
| 5 | pseudomonadota/TIGR00095 | 3,741 | ~6 % (est.) |
| 6 | pseudomonadota/TIGR00138 | 3,640 | ~6 % (est.) |
| 7 | pseudomonadota/TIGR00186 | 3,561 | ~6 % (est.) |
| 8 | pseudomonadota/TIGR03725 | 3,521 | ~6 % (est.) |
| 9 | pseudomonadota/TIGR01391 | 3,505 | ~6 % (est.) |
| 10 | pseudomonadota/TIGR00634 | 3,501 | ~6 % (est.) |
| 11 | pseudomonadota/TIGR00431 | 3,324 | ~5 % (est.) |
| 12 | pseudomonadota/TIGR00643 | 3,284 | ~5 % (est.) |
| 13 | pseudomonadota/TIGR00043 | 3,227 | ~5 % (est.) |
| 14 | pseudomonadota/TIGR00083 | 3,193 | ~5 % (est.) |
| 15 | pseudomonadota/TIGR02273 | 3,168 | ~5 % (est.) |

Pseudo trees all have ~62 k internal nodes → per-tree fault rate ~5–8 % of internal
nodes. Only TIGR00054 was downloaded and measured exactly (61,959 internal nodes); the
other "est." fractions use that as the denominator.

---

## 3. Depth and blast radius — why <1 % of nodes contaminates ~100 % of trajectories

Exhaustive over each marker's faulty set, trees pulled from nextstrain
(`nextstrain remote download …/bac120/{phylum}/{marker}`). 5 trees (one per phylum) +
a tiny control. **All faulty nodes are INTERNAL** (0 tips in every tree) — ancestral
reconstructions, not input genomes, consistent with the AA result that input tips are clean.

| tree | tips | internal | faulty (present/audit) | % internal | median topo depth | median div | median subtree (blast) | root flagged? | % tips corrupted (union) |
|---|---:|---:|---:|---:|---:|---:|---:|:--:|---:|
| cyano / TIGR00006 | 2,367 | 1,765 | 60 / 68 | 3.40 % | 30 | 1.35 | 934 | **yes** | **100 %** |
| bacter / TIGR00006 | 22,953 | 11,808 | 150 / 155 | 1.27 % | 29 | 0.70 | 403 | **yes** | **100 %** |
| actino / TIGR00006 | 53,003 | 31,419 | 850 / 891 | 2.71 % | 39 | 1.04 | 37 | **yes** | **100 %** |
| actino / PF00687.22 | 77 | 75 | 12 / 12 | 16.0 % | 6 | 0.58 | 36 | **yes** | **100 %** |
| pseudo / TIGR00054 | 246,813 | 61,959 | 4,471 / 4,620 | 7.22 % | 112 | 1.75 | 15 | **yes** | **100 %** |

- **Topological depth:** faulty nodes span the whole tree, from the **root (depth 0)** to near-tip cherries. Median depth tracks tree size (cyano 30 of max 64; pseudo 112 of max 162). NOT a tip-band phenomenon.
- **Divergence depth:** medians 0.6–1.8 — tree interior, not deepest backbone nor shallow tips.
- **~5 % of audit NODE names "not found"** in the current auspice (e.g. 149/4620 in pseudo TIGR00054) — most likely the audit ran on the pre-bad-tip-prune tree with different node numbering. Reported honestly; the root and the vast majority are found.

**Blast radius (descendant tip count per faulty node):**

| subtree tip count | cyano TIGR00006 | bacter TIGR00006 | actino TIGR00006 | pseudo TIGR00054 |
|---|---:|---:|---:|---:|
| 1 (none — all ≥2) | 0 % | 0 % | 0 % | 0 % |
| 2–9 | 5.0 % | 24.0 % | 23.9 % | 37.6 % |
| 10–99 | 13.3 % | 18.0 % | 45.6 % | 42.3 % |
| 100–999 | 33.3 % | 22.7 % | 19.9 % | 14.1 % |
| 1,000–9,999 | 48.3 % | 14.0 % | 6.9 % | 4.2 % |
| **≥10,000** | 0 % | **21.3 %** | **3.6 %** | **1.9 %** |

Two populations coexist: many small near-tip faulty nodes **and** a heavy tail of deep
nodes with thousands-to-everything descendants. Bacter TIGR00006 is extreme: **21 % of
its faulty nodes each sit above ≥10,000 tips.**

**The decisive number — union blast radius.** Because `NODE_0000000` (the root) is
flagged in 577/607 (95 %) of trees, every root→tip trajectory passes through a faulty
node at step 0. Measured exhaustively, the union of all faulty-node subtrees covers
**100 % of tips in every one of the 5 trees examined** (2,367 / 22,953 / 53,003 / 77 /
246,813 tips, all 100 % corrupted). The blast radius is not a subset of trajectories —
it is the **entire forwards-trajectory dataset** for 95 % of markers. So:
**node-rate <1 %, trajectory-impact ~total.**

**Honesty ledger:** §2 totals are exhaustive over all 158 M rows (full `sort -u`). §3
depth/blast-radius is exhaustive *within* each of 5 sampled trees (pseudo/bacter chosen
as the worst pseudo available on nextstrain and the bacter analogue of the smoke
marker); not all 607 trees were downloaded. Top-15 fractions: only TIGR00054 measured
exactly. The 95 %-root-flagged figure (577/607) **is** exhaustive (from the deduped node
list, no tree download needed).

---

## 4. Per-marker contamination + truncation survival (10 combos)

2 markers (PF00380.20, TIGR00006) × 5 phyla = 10 (phylum, marker) combos from the
production NT **forwards-train** dataset. Working dir `/mnt/raid/trunc_survival/`.

**Column definitions:**
- **n_train_traj** — Σ `n_trajectories` across forwards-train shards (denominator).
- **%SAME_FRAME** — node-level fraction cleanly translatable (clean ancestors / total ancestors).
- **%hard_fault_nodes** — (NONSENSE_SAME_FRAME + FRAMESHIFT_DEL) / total ancestors.
- **%traj_contaminated** — distinct flagged tips with ≥1 hard-fault node / n_train_traj.
- **%row_survive_trunc** — of *resolved* flagged (node,tip) rows, fraction with div(tip)−div(node) ≤ 1.0.
- **%traj_stay_contam** — of *resolved* flagged tips, fraction retaining ≥1 surviving flagged node after truncation.
- **Truncation rule:** near-leaf forwards truncation `--max-divergence 1.0` keeps node N in tip T's trajectory iff `div(T) − div(N) ≤ 1.0` (cumulative div from root, auspice `node_attrs.div`).

| phylum | marker | n_train_traj | %SAME_FRAME | %hard_fault_nodes | %traj_contaminated | %row_survive_trunc | %traj_stay_contam |
|---|---|---:|---:|---:|---:|---:|---:|
| cyano | PF00380.20 | 2,216 | 75.2 | 0.78 | 1.1 | 54.1 | 66.7 |
| cyano | TIGR00006 | 2,208 | 50.0 | 1.38 | 28.1 | 33.0 | 36.7 |
| bacteroidota | PF00380.20 | 20,202 | 98.8 | 0.15 | 1.1 | 31.6 | 61.7 |
| bacteroidota | TIGR00006 | 20,662 | 48.3 | 1.83 | 56.3 | 79.3 | 95.2 |
| actinomycetota | PF00380.20 | 47,901 | 41.8 | 1.60 | 23.5 | 86.2 | 99.6 |
| actinomycetota | TIGR00006 | 47,743 | 42.6 | 2.06 | 10.2 | 30.0 | 44.7 |
| bacillota | PF00380.20 | 104,477 | 50.9 | 1.70 | 56.4 | 77.6 | 90.6 |
| bacillota | TIGR00006 | 110,287 | 43.8 | 13.74 | 90.9 | 91.5 | 98.3 |
| pseudomonadota | PF00380.20 | 201,937 | 46.1 | 1.51 | 2.0 | 18.5 | 74.3 |
| pseudomonadota | TIGR00006 | 215,236 | 36.4 | 7.91 | 32.5 | 50.5 | 81.3 |

**Missing-data notes.** Flagged rows whose node OR tip name is absent from the (pruned)
auspice are excluded from truncation-survival denominators (the pruned auspice drops
long-branch bad tips; some internal NODE names also don't resolve):

| phylum | marker | missing_rows / total | tip_miss | node_miss | distinct_tips | tips_resolved |
|---|---|---|---:|---:|---:|---:|
| cyano | PF00380.20 | 72/558 (12.9 %) | 72 | 1 | 25 | 18 |
| cyano | TIGR00006 | 459/1,171 (39.2 %) | 69 | 401 | 620 | 398 |
| bacteroidota | PF00380.20 | 115/1,553 (7.4 %) | 0 | 115 | 214 | 214 |
| bacteroidota | TIGR00006 | 225/17,158 (1.3 %) | 109 | 124 | 11,625 | 11,620 |
| actinomycetota | PF00380.20 | 348/34,239 (1.0 %) | 313 | 42 | 11,240 | 11,205 |
| actinomycetota | TIGR00006 | 1,537/41,173 (3.7 %) | 450 | 1,108 | 4,879 | 4,809 |
| bacillota | PF00380.20 | 7,329/76,162 (9.6 %) | 1,959 | 5,642 | 58,970 | 57,611 |
| bacillota | TIGR00006 | 66,063/556,441 (11.9 %) | 7,359 | 59,951 | 100,305 | 99,323 |
| pseudomonadota | PF00380.20 | 9,835/105,778 (9.3 %) | 1,710 | 8,232 | 3,940 | 3,860 |
| pseudomonadota | TIGR00006 | 7,401/861,830 (0.9 %) | 5,222 | 2,303 | 69,879 | 69,582 |

Only **cyano/TIGR00006** has high missingness (39 % of rows, mostly unresolved NODE
names in a small 2.2k-tip tree); its survival figures rest on 398 resolved tips and
should be read with caution. All other combos resolve ≥88 % of rows.

**Findings:**
- **Contamination spans 1.1 %–90.9 %** (median 28 %; trajectory-weighted average
  33.9 % ≈ 1 in 3; simple per-combo avg 30.2 %). The actino/PF00380 "~quarter
  contaminated" reference is mid-range, unrepresentative of the extremes.
- **Marker identity dominates phylum.** TIGR00006 is consistently far dirtier than
  PF00380.20 in the same phylum (bacteroidota 56.3 % vs 1.1 %; cyano 28.1 % vs 1.1 %).
  **bacillota/TIGR00006 is the worst combo overall** — 13.7 % hard-fault nodes, 90.9 %
  trajectories contaminated (~4× the actino rate).
- **Node cleanliness (%SAME_FRAME) ranges 36 % → 99 %** (pseudo/TIGR00006 36 % up to
  bacteroidota/PF00380.20 99 %). "<half translatable" is typical of TIGR00006 across
  phyla and most PF00380.20 cases, but not universal (cyano-PF00380 75 %, bacter-PF00380
  99 % are overwhelmingly clean). In a typical dirty marker only ~42 % of nodes are
  cleanly SAME_FRAME; another ~32 % are DIFFERENT_FRAME (real but frame-shifted,
  excluded from the flagged file) + ~25 % UNKNOWN_HIGH_DIV — the "hard" flagged file is
  just the ~1–2 % floor.
- **Truncation rescues the data NOWHERE.** Where contamination is real the hard-fault
  nodes sit close to the tips (low div(tip)−div(node)) and survive the `--max-divergence
  1.0` cut: row-level survival 77–92 %, trajectory-level stay-contaminated 90–99.6 % for
  the dirty combos (actino-PF00380, bacillota both markers, bacteroidota-TIGR00006,
  pseudo-TIGR00006). The lowest survival rates (pseudo-PF00380 18.5 % rows, cyano-TIGR00006
  33 % rows) occur exactly where there was little contamination to begin with — truncation
  helps only where it is barely needed.
- **Deviants from the actino reference:** bacteroidota/PF00380.20 + cyano/PF00380.20 =
  near-clean optimistic end (99 % / 75 % SAME_FRAME, ~1 % contaminated); bacillota/TIGR00006 =
  pathological end (13.7 % hard-fault, 90.9 % contaminated, 98 % stay after truncation);
  pseudomonadota/PF00380.20 = only 2 % contaminated despite 202k tips, lowest row-survival
  (18.5 %) — its few faults are deep and truncatable, opposite to actino.

**Two robust generalizations:** (1) truncation never cleans it; (2) hard faults are
near-tip. The *level* of contamination is marker-driven and varies hugely. **Verdict:
truncation is not a viable cleanup mechanism for hard frameshift/nonsense contamination
in any phylum/marker tested.**

---

## 5. Do the AA protein trees fix it? — YES, by construction

The AA trees (hmmalign to per-marker HMM → `treetime ancestral --aa`) are built entirely
in protein space — no reading frame — so both hard flag classes are structurally
impossible or vanishingly rare.

**Verdict: fixed.** Across 9 markers / 5 phyla, **0 of 882,117 ancestral nodes** (tips +
internal) contain a stop (`*`), and every marker is uniform-width (no length variation →
FRAMESHIFT_DEL cannot occur). Source: `/mnt/raid/{WORKSPACE}/results/{marker}/treetime_aa/ancestral_sequences.fasta`
(one record per tree node). Verified two ways: a Python pass and a raw `grep '\*'` — both
return 0 for every file.

**Stop-codon (`*`) rate in AA ancestral reconstructions:**

| phylum | marker | total nodes | tips | internal | width (cols) | nodes w/ stop | tips w/ stop | internal w/ stop | % internal |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| actino | PF00380.20 | 62,921 | 53,232 | 9,689 | 101 | 0 | 0 | **0** | 0.0000 % |
| cyano | TIGR00006 | 4,161 | 2,457 | 1,704 | 237 | 0 | 0 | **0** | 0.0000 % |
| bacter | TIGR00006 | 32,249 | 22,968 | 9,281 | 254 | 0 | 0 | **0** | 0.0000 % |
| actino | TIGR00006 | 70,354 | 53,221 | 17,133 | 278 | 0 | 0 | **0** | 0.0000 % |
| bacillota | PF00380.20 | 129,771 | 122,009 | 7,762 | 79 | 0 | 0 | **0** | 0.0000 % |
| pseudo | PF00380.20 | 265,460 | 248,781 | 16,679 | 74 | 0 | 0 | **0** | 0.0000 % |
| cyano | PF00380.20 | 3,311 | 2,475 | 836 | 77 | 0 | 0 | **0** | 0.0000 % |
| bacter | PF00380.20 | 27,742 | 22,574 | 5,168 | 97 | 0 | 0 | **0** | 0.0000 % |
| pseudo | TIGR00006 | 286,148 | 248,879 | 37,269 | 234 | 0 | 0 | **0** | 0.0000 % |
| **TOTAL** | | **882,117** | 776,596 | **105,521** | — | **0** | **0** | **0** | **0.0000 %** |

(bacillota/TIGR00006 was requested but doesn't exist in `bacillota_aa_full` — <100 seqs
in bacillota; the other 9 stand.)

**AA internal-node stop rate = 0 / 105,521 = 0.0000 %.** NT baseline (Sanjay smoke,
actino/PF00380.20): 28,253 flags over 9,316 trajectories = ~3.0 flags per flagged
trajectory (17,607 FRAMESHIFT_DEL + 10,646 NONSENSE_SAME_FRAME) → reduced to zero.

**Why FRAMESHIFT is impossible by construction:** every record in a marker's
`ancestral_sequences.fasta` is the **same length** — the HMM match-state column count
(the "width" above; e.g. actino/PF00380.20 = 101 cols for all 62,921 nodes;
pseudo/TIGR00006 = 234 for all 286,148). Alphabet = 20 amino acids + `-` (gap) + `X`
(ambiguous), no `*`. With zero length variation and no reading frame, FRAMESHIFT_DEL has
no structural way to arise (an in-frame NT deletion becomes a `-` column in AA, treated as
ordinary missing data).

**Where do the stops go? (back-translation → hmmalign).** The NT→AA back-translation
*can* emit a `*` when a CDS has an internal stop. For actino/PF00380.20 the raw tip input
`sequences.fasta`/`filtered.fasta` contained **5 tips with a `*`**:
`actinomycetota_GCF_000195855.1, _001648835.1, _001653495.1, _003253775.1, _003584725.1`.
All 5 remain in the final output (`present_in_ancestral=1` each) but their `*` is **gone**
— hmmalign maps the stop residue to a gap/`X` in the match-state columns
(`aligned_raw.fasta` onward: 0 stars). Stops are removed at the **alignment stage**,
before any ancestral inference, so they cannot propagate to internal ancestors. This is
why even tip rows are stop-free.

**Direct NT-flag tie-back (actino / PF00380.20).** From the smoke file: 9,316 distinct
flagged tip genome IDs.
- **9,316 / 9,316** are present as tips in the AA tree.
- **0 / 9,316** have any `*` in their AA ancestral sequence.
- **0** of the 9,689 internal `NODE_*` nodes in that marker have any `*`.

Every genome the NT pipeline flagged is clean in the AA tree, both at its own tip and at
nearby internal ancestors. This is a clean result, not a partial improvement:
882,117 nodes / 9 markers / 5 phyla, AA stop count exactly zero vs NT ~3 flags per
flagged trajectory. **The AA rebuild is the structural fix for the NT problem, not just
an alternative representation.**

> **Dataset-wide refinement (see `ANCESTRAL_ASR_NOTES.md`, 2026-06-17):** at full scale
> (559 markers / 3.17 M internal nodes / 44.7 M leaf tips) AA is stop-free at **0 of
> 44.7 M tips** every phylum; AA *internal* stops total just **988 / 3.17 M (0.03 %)**,
> all in **3 markers** (bacter TIGR00029 = 133, one actino = 17, pseudo TIGR00082 = 838)
> — the 9-marker "0 AA stops" claim is ~99.97 % true at scale, with 3 nameable exceptions.

---

## 6. Caveats and corrections

- **"Revert to NT" is wrong** — the audit *is* of the NT data; NT is the source, AA is
  the fix (see §1 correction box, §5).
- **158 M is a row count**, not a node count; distinct faulty nodes = 453,394 (dedup 349×).
  §2 corrects the initial doc's "158M flagged nodes" framing.
- **FRAMESHIFT_DEL / UNKNOWN over-attribute to genome biology.** The UNKNOWN "ungapped
  len NOT divisible by 3 → real frameshift indel" reading is too strong: genome-level
  tracing (`ANCESTRAL_ASR_NOTES.md`, 2026-06-18) of 6 stop-bearing cyano TIGR00006 (RsmH)
  leaves found **5 of 6 came from genomes whose CDS is a perfectly clean ORF** — the frame
  break was injected by non-codon-aware MAFFT align → ungap (frame-shifting 5′/3′ flanks
  + internal deletions in repeat/homopolymer DNA; re-inserting dropped bases → 0 stops).
  Only 1 of 6 (`GCF_053470305.1`) was a genuine genome-level frameshift (NCBI-annotated
  `frameshifted pseudogene`, low-coverage PacBio/MetaFLYE). Small single-marker sample —
  indicative, not a precise rate. The defect is upstream of TreeTime, and the AA
  conserved-profile tree absorbs both.
- **The artifact is in the DATA, not the reconstruction** (`ANCESTRAL_ASR_NOTES.md`,
  2026-06-17): NT stop-rates are ~equal at observed leaves and ancestral nodes
  (leaf-vs-internal r = 0.90) — TreeTime's ancestral step adds ~nothing. It is a property
  of the non-codon-aware NT representation.
- **~5 % of audit NODE names don't resolve** against the current pruned auspice (audit
  likely ran on the pre-bad-tip-prune tree); doesn't change conclusions (root + vast
  majority found).
- **Sampling scope:** §3 depth/blast-radius exhaustive only within 5 sampled trees; §4
  covers 2 markers × 5 phyla; §5 covers 9 markers × 5 phyla. §2 dedup totals and the
  577/607 root-flag figure are exhaustive over the full 158 M rows.
