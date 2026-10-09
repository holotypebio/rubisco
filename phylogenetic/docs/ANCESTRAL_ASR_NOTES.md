# bac120 — Frameshift & Ancestral-Reconstruction Notes

Deep-dive analysis split out of `CLAUDE.md` (too niche for the main dev log).
Covers the NT nonsense/frameshift artifact, TreeTime ancestral-reconstruction
accuracy, and the dataset-wide AA-vs-NT comparison. The full frameshift-audit
detail (recount, ORF tables, truncation survival, AA verification) lives in
`frameshift_investigation.md`; runtime metrics in `NT_RUNTIME_NOTES.md`.

> Note: compute-artifact dirs cited below under `/mnt/raid/` (`trunc_survival`, `audit_dedup`, `asr_sweep`, and the per-task scratch in
> `ancestral_test/nt_phylo`) were cleaned up 2026-06-17 after the analysis concluded; result TSVs + scripts remain in `/mnt/raid/ancestral_test/`.

## Sanjay NONSENSE_FRAMESHIFT audit + AA-fixes analysis (the key result)

Sanjay's audit (`s3://pegasus-training-data/audit_out/all-20260511-0118/flagged_nodes.NONSENSE_FRAMESHIFT.by_traj.tsv`,
18.6 GB) flags ancestral nodes in the **production NT trajectories** (run
2026-05-11, before AA existed — NOT the AA build) whose reconstructed NT
sequence, translated table-11, has an internal stop (`NONSENSE_SAME_FRAME`)
or an in-frame deletion (`FRAMESHIFT_DEL`). Full detail — the initial
investigation (whose "revert to NT" rec was WRONG — the audit IS the NT data),
the rigorous recount, and the AA verification — is consolidated in
`frameshift_investigation.md`.

- **The 158 M figure is a ROW count, not a node count.** Rows are
  (trajectory, node) pairs — a node is re-emitted once per trajectory
  traversing it. **Distinct faulty nodes = 453,394** (keyed phylum+marker+
  NODE_name; the `|a|b` header suffix is fully node-determined, 0 mismatches).
  **Dedup ratio = 349×.** By phylum: pseudo 217k, bacillota 135k, actino 77k,
  bacter 19k, cyano 5.5k.
- **As a fraction of internal nodes: ~0.85 % overall** (cyano 1.9 %, actino
  1.2 %, bacillota 0.9 %, pseudo/bacter 0.7 %) — denominator ≈53.5 M internal
  nodes (Σ tips over ~607 trees). So <1 % of nodes by count.
- **BUT the count understates the damage — faults are deep, not at the tips.**
  All faulty nodes are internal/ancestral. **NODE_0000000 (the root) is itself
  flagged in 577/607 trees (95 %).** Since every forwards (root→tip)
  trajectory starts at the root, the trajectory-level contamination is ~100 %,
  not 0.85 %. Heavy deep tail too (e.g. 21 % of bacter TIGR00006 faulty nodes
  sit above ≥10,000 tips). So: node-rate <1 %, trajectory-impact ~total.
- **AA trees have ZERO such faults — by construction.** Verified across 9
  markers / all 5 phyla / 882,117 ancestral nodes incl. 105,521 internal:
  **0 stop codons** in any AA ancestral reconstruction. Frameshift is
  structurally impossible (every node in a marker's
  `treetime_aa/ancestral_sequences.fasta` is the SAME aligned width — no
  frame, no length variation). Mechanism: a handful of input tips had `*`
  from back-translation, but **hmmalign absorbs stops into gap columns** at
  the alignment step, so they never reach ancestral inference. Direct
  tie-back: all 9,316 NT-flagged actino-PF00380.20 genomes exist as AA tips,
  0 carry an AA stop. **The AA rebuild is the structural fix for the NT
  problem, not just an alternative representation.**
- **Trajectory near-leaf truncation does NOT fix the NT problem** (quantified
  on actino PF00380.20, real by_traj, `/mnt/raid/trunc_survival/`). Re-applying
  the `--max-divergence 1.0` forwards-trajectory truncation removes only
  **14 %** of flagged traversals; **99.6 % of flagged trajectories stay
  contaminated**. The root (div 0) is correctly dropped (survives 4 % of its
  trajectories) but is 1 of 572 faulty nodes — the rest sit at div 0.85–1.65
  (deep ancestral, within 1.0 of nearby tips) inside the kept window.
  Tell-tale: root has 53,014 descendant tips but only 26 audit rows, so the
  audited trajectories were already short/truncated yet still fully
  contaminated. Faults live in the near-leaf region truncation keeps; only AA
  (0 faults at any depth) actually fixes it.
- **Multi-marker reproduction (10 combos = PF00380.20 + TIGR00006 × 5 phyla;
  full table in `frameshift_investigation.md`, compute artifacts `/mnt/raid/trunc_survival/`).**
  Used the per-shard `summary.json` (has `n_trajectories`, `n_ancestors`,
  full `label_counts`) + one streaming grep of the 18.6 GB flagged file +
  NT auspice `div`. Findings:
  - **% forwards trajectories with a hard nonsense/frameshift node ranges
    1.1 %–90.9 %** (median 28 %; **trajectory-weighted average 33.9 % ≈ 1 in 3**;
    simple per-combo avg 30.2 %). **Marker identity dominates** — TIGR00006 is
    consistently far dirtier than PF00380.20 in the same phylum (e.g.
    bacteroidota 56.3 % vs 1.1 %). Worst: bacillota/TIGR00006 = 90.9 %
    contaminated, 13.7 % hard-fault nodes.
  - **Node cleanliness (SAME_FRAME) ranges 36 %–99 %.** Only ~42 % of NT
    ancestral nodes are cleanly translatable in the typical (dirty) marker;
    another ~32 % are DIFFERENT_FRAME (real but frame-shifted, excluded from
    the flagged file) + ~25 % UNKNOWN_HIGH_DIV. The "hard" flagged file is just
    the ~1-2 % floor.
  - **Truncation rescues the data NOWHERE.** Where contamination is real, the
    faults are near-tip and survive div≤1.0 (90–99.6 % of dirty trajectories
    stay contaminated). Low survival rates only appear where there was little
    to clean. Truncation is not a viable cleanup mechanism.
  - The two robust generalizations: (1) truncation never cleans it, (2) hard
    faults are near-tip. The *level* of contamination is marker-driven and
    varies hugely. **AA trees = 0 faults regardless.** (Caveat: cyano/TIGR00006
    truncation figures rest on 398 resolved tips — 39 % rows unresolved vs the
    pruned tree.)

### 2026-06-11: Ancestral reconstruction accuracy + Gascuel majority-rule test
Triggered by Olivier Gascuel's remark that "caractère majoritaire" (majority
rule) is often the best ancestral reconstruction, and by reconciling that with
Sanjay's audit (root flagged in ~95% of NT trees). All code in
`/mnt/raid/ancestral_test/`: `gist.py` (minimal JC paste-able demo),
`gist_alisim.py` (real-simulator demo), `real_sim.py` (AliSim full run),
`asr_compare*.py`, `asr_realtree.py`, `asr_loo.py`, `loo_tt.py`, `conf_depth.py`.

**TreeTime NT ancestral reconstruction is accurate — validated 4 ways:**
- **Synthetic sim, known truth (only way to measure internal-node accuracy):**
  simulate down a REAL topology, reconstruct with the real bac120 method
  (`augur ancestral --inference joint`), score vs truth. **20 markers × all 5
  phyla, 2.4k–249k tips: mean per-column 99.6%, root 99.95%** (17/19 roots
  exactly 1.000). Even ≥256-desc deep nodes ≥0.98. Idealized (subst-only sim).
- **REAL simulator + REAL gene (IQ-TREE AliSim = `iqtree`, v2.3.6):** evolve a
  real 942-nt cyano CDS down the real cyano TIGR00006 tree (2457 tips) under
  GTR+G(γ=0.5), `--write-all` for true ancestors. **97.7% internal, root
  100%**; with indels (`--indel`) **97.6%, root 100%**. Lower than synthetic
  JC (99.4%) — the honest "real is harder" effect of gamma rate heterogeneity.
  **Why not 100% (it's the ceiling, not a flaw):** (1) saturation overwrites the
  ancestral signal — far-from-tip states are unrecoverable from ANY method, the
  ceiling is set by tree+rates, not the algorithm; (2) γ=0.5 fast sites saturate
  → the JC→realistic 99.4%→97.7% drop is rate heterogeneity, expected; (3)
  TreeTime ≈ Bayes-optimal marginal-ML (0.9859 vs 0.9864), so the residual ~2.3%
  is missing information, not underperformance — a better method buys ~nothing.
  Loss lives in long internal branches (≥256-desc ~0.91); cherries ~0.99; root
  100% (all tips + conserved sites pin it). This residual is the frameshift
  engine: unavoidable per-site error compounds over ~300 codons → near-certain
  stops, so the fix is the representation (AA), not a higher NT accuracy physics
  won't allow.
- **Real data, NO simulation (leave-one-out):** mask a tip to N, keep in tree,
  TreeTime reconstructs its PARENT (internal node — TreeTime does NOT predict
  tips), compare to the held-out observed tip. cyano **~98%** (majority ~70%).
  Only certifies SHALLOW nodes; deep-node accuracy is UNMEASURABLE on real data
  (no observed ground truth at internal nodes, ever).
- **Confidence-by-depth (real data, TreeTime marginal posterior):** well
  calibrated — mean max-posterior falls with clade size (≥256-desc 0.96–0.98,
  5–10% sites <0.9) — BUT **root is confidently reconstructed (0.998–0.999)**,
  so root frameshift is confident commitment, not confusion.

**Gascuel majority rule — good in the star/shallow regime (his theorem's turf:
many ~equidistant independent lineages — `asr_compare3.py`), where it ≈ ML even
at the root and under misspecification. On real unbalanced/saturated topologies
ML ≫ majority** (`asr_realtree.py`: all internal ML 0.986 vs majority 0.934;
**ROOT ML 1.000 vs majority 0.525** — global tip-majority is biased by uneven
clade sampling). TreeTime ≈ own marginal-ML impl (0.9859 vs 0.9864).

**Reconciliation with Sanjay: 99%-correct AND ~95%-root-frameshift is NOT a
contradiction.** Flag fires on ONE bad codon in a ~300-codon ORF → `1 −
0.99^300 ≈ 0.95` ≈ observed root-flag rate. NT reconstruction (estimate AND
confidence) has no codon/frame term, so it can't avoid or detect a reconstructed
stop; ~half of flags are indels the NT model can't constrain. Switching estimator
(ML→majority) makes it WORSE. It's a REPRESENTATION problem, not an estimator
problem — AA fixes it by construction (0 faults / 882k nodes). See
[[sanjay-nonsense-frameshift-audit]], [[bac120-aa-rebuild]].

### 2026-06-17: AA-vs-NT ancestral node + leaf comparison — all 5 phyla
Direct node-by-node test of "are the AA and NT ancestral reconstructions the
same?" across the **entire** dataset: **559 markers, 3.17 M shared internal
nodes, 44.7 M leaf tips**. Code + data in `/mnt/raid/ancestral_test/`:
`nodecmp_worker.py` (auspice-based, small/mid phyla), `nodecmp_results.py`
(results-layout `nt_muts.json` + `tree.nwk`, for pseudo scale), `leaves_worker.py`,
drivers `run_phylum.sh`/`run_leaves.sh`, outputs `results_allphyla.tsv` +
`results_pseudo.tsv` + `leaves_allphyla.tsv`.

**Method:** match internal nodes between the production NT tree and the AA tree
by descendant-tip set — postorder XOR clade-hash restricted to the COMMON tip
set (O(N) memory, scales to 249k tips, robust to AA bad-tip pruning). At each
shared node compare AA reconstruction vs best-frame `translate(NT reconstruction)`:
local-aligned residue identity over the conserved core + internal-stop counts.
Leaves matched trivially by genome-ID name. NT data pulled from S3
`phylogenetic_backup` tarballs (per-marker `auspice/{m}.json` for cyano/bacter/
actino/bacillota; pseudo tarball has a different `results/`-flat layout, so used
`results/{m}/nt_muts.json` which stores each node's full `sequence`).

**Result — three findings, established dataset-wide:**
- **Same protein everywhere.** Where the two trees agree on a clade, the ancestral
  protein is **97–99% identical** at internal nodes (mean core identity by phylum
  0.974–0.994) AND at leaves (0.978–0.997). The AA rebuild recovers the SAME
  biology, not a different reconstruction.
- **The frameshift artifact is in the DATA, not the reconstruction.** NT
  stop-rates are essentially equal at the observed leaves and at the ancestral
  nodes (pseudo 96% leaf vs 94% internal; bacter 39% vs 38%; cyano 63%/63%) —
  TreeTime's ancestral step adds ~nothing. For the 4 small/mid phyla, per-marker
  leaf-vs-internal stop-rate **r = 0.90**. It's a property of the non-codon-aware
  NT representation: ungapping individual marker sequences breaks frame even for
  real, OBSERVED genes. Stop-rate is strongly marker-/phylum-driven (leaf NT-tip
  stop fraction: actino 15% → bacillota 12% → bacter 39% → cyano 63% → pseudo
  96%; longer genes → higher any-defect rate via `1−(1−p)^L`).
- **AA is stop-free from ingest — 0 of 44.7 M tips, every phylum.** hmmalign
  absorbs the stop-bearing flanks at the ALIGNMENT step, before any tree/ancestral
  inference. AA *internal* stops total just **988 / 3.17 M nodes (0.03%)**, all in
  **3 markers** (bacter TIGR00029=133, one actino=17, pseudo TIGR00082=838) —
  pinpointable cases where a few input tips carried `*` hmmalign didn't fully
  clear. (Updates the earlier 9-marker "0 AA stops" claim: ~99.97% true at scale,
  with 3 nameable exceptions.)

This is the node-level confirmation of the representation-vs-estimator argument
(see [[ancestral-reconstruction-accuracy]], [[sanjay-nonsense-frameshift-audit]]):
the NT ancestor is "the same protein + frame garbage in the flanks," the AA
ancestor is "the same protein, clean," and the garbage is inherited from the
tips, not produced by TreeTime — so AA is the structural fix at the ingest layer.

**Coverage:** 559 of 607 production markers; the 48 missing are pathological
markers that used the AA ete3-fallback path and have no `treetime_aa` ancestral
file (genuinely no AA data — not failures). Per-phylum markers compared: cyano
123, bacter 124, actino 119, bacillota 89, pseudo 104.

> **Retrospective addendum (2026-06-18, found while reviewing this file) —
> leaves are MAFFT products, and most leaf stops trace to the alignment, not the
> genome.** Spawned agents to trace 6 stop-bearing cyano TIGR00006 leaves back to
> their source NCBI genomes (`datasets` CLI; TIGR00006 = RsmH). The "leaf" is NOT
> the genome's raw CDS — it's the per-marker sequence after MAFFT align →
> (N→gap) → ungap, and that step is where the frame breaks. **5 of 6 stop-bearing
> leaves came from genomes whose RsmH CDS is a perfectly clean ORF** (0 internal
> stops); the stop was manufactured by frame-shifting 5′/3′ flanks (lengths not
> multiples of 3) and/or internal deletions in repeat/homopolymer DNA that MAFFT
> mis-gapped and ungapping then dropped — re-inserting the missing bases gives 0
> stops. Only **1 of 6** (`GCF_053470305.1`) was a genuine genome-level frameshift
> (NCBI-annotated `frameshifted pseudogene`, low-coverage PacBio/MetaFLYE
> assembly). Caveat: small, single-marker sample — indicative, not a precise rate.
> This **refines the per-trajectory ORF audit labels (below)**: "ungapped len NOT divisible by 3 →
> real frameshift indel" (UNKNOWN) over-attributes to genome biology — most
> mod-3 ≠ 0 leaves are *alignment-introduced* indels, not real frameshifts. Either
> way the defect is upstream of TreeTime, and the AA conserved-profile tree
> absorbs both.

---

## Alignment-coordinate frameshifts, per-trajectory ORF audit & reversion/saturation

*(Moved here 2026-07 from the old root `PLAN.md`. The per-encounter and
per-unique-node ORF tables and the reversion-is-saturation analysis are the
detail behind the summary above.)*

## Side observation: alignment-coordinate frameshifts

In cyano post-QC alignments (and almost certainly the other phyla), 97 %
of tip × marker instances and 97 % of internal-node × marker instances
have at least one **internal gap stretch whose length is not a multiple
of 3** ("frameshift gap"). Total: ~5.7 M frameshift events at tips, ~4.3 M
at internals across the dataset.

Cause: `augur align` uses MAFFT in plain nucleotide mode (no
`--reference`), which optimizes nucleotide-level alignment without
preserving codon boundaries.

**Update 2026-05-07** (superseded — see 2026-05-11 below):
prior measurement said cyano was ~0 % frameshift, but that was based on a
stale local trajectory file (the polluted pre-N→gap-fix version with
poly-A imputed terminal regions). The S3-deployed cyano version has
~65 % of records with a frameshift gap, same order as the other phyla.
All 5 phyla have non-trivial frameshift content in deployed trajectories.

Tips ARE real-genome aligned sequences. So a significant fraction of bac120
genomes appears to have a frame-shifting indel in their ribosomal-protein
genes. **This is biologically impossible** — a frameshift in an essential
gene means a dead bacterium. The gaps must be MAFFT alignment artifacts:
MAFFT (run as `augur align` without codon awareness) placed 1-nt or 2-nt
gaps to maximize local nucleotide similarity, even when a 3-nt indel or
substitutions would have been the codon-correct interpretation.

**Update 2026-05-11** — Sanjay-style audit (per-trajectory ORF
preservation). For each forwards trajectory: find longest ATG-to-STOP ORF
in the tip, record its alignment-column range, then for each ancestor node
extract the same alignment columns and classify into:
- **SAME_FRAME**: tip frame translation, no internal stops, ≥70 % AA identity to tip protein
- **DIFFERENT_FRAME**: a different frame recovers the protein with ≥70 % identity
- **NONSENSE**: tip frame has internal stop(s), but masking them still gives ≥65 % identity
- **FRAMESHIFT_DEL**: ungapped ORF-slice len is divisible by 3 but no frame matches (in-frame indel OR just diverged from tip below ID threshold)
- **UNKNOWN**: ungapped slice len NOT divisible by 3 → real frameshift indel in ORF region (almost always with gaps present)

> **Retrospective correction (2026-06-18, genome-level check).** The UNKNOWN
> label's "→ real frameshift indel" reading is too strong. Tracing 6 stop-bearing
> cyano TIGR00006 (RsmH) leaves back to their source NCBI genomes (via `datasets`),
> **5 of 6 came from genomes whose CDS is a perfectly clean ORF** — the frame break
> (including the mod-3 ≠ 0, "UNKNOWN" length mismatches) was injected by the
> non-codon-aware MAFFT align → ungap step: frame-shifting 5′/3′ flanks and
> internal deletions in repeat/homopolymer DNA (re-inserting the dropped bases →
> 0 stops). Only **1 of 6** (`GCF_053470305.1`) was a genuine genome-level
> frameshift (NCBI-annotated `frameshifted pseudogene`, low-coverage PacBio/
> MetaFLYE assembly). So "ungapped len NOT divisible by 3" usually means an
> **alignment-introduced indel, not a real frameshift** — FRAMESHIFT_DEL and
> UNKNOWN over-attribute to genome biology. (Small single-marker sample —
> indicative, not a precise rate.) See `ANCESTRAL_ASR_NOTES.md`.

3 markers × 5 phyla, 500 trajectories each, from S3-deployed data:

```
phylum     marker        SAME   DIFF  NONS  FSDEL    UNK
------------------------------------------------------
cyano      PF00380.20   36.8%   2.8%  0.3%  42.4%  17.7%
cyano      PF00410.20   74.1%   0.0%  0.0%  24.7%   1.2%
cyano      PF01025.20   11.7%   0.0%  0.1%  48.6%  39.6%
bacter     PF00380.20   54.0%   0.0%  0.2%  45.4%   0.3%
bacter     PF00410.20   50.6%   0.0%  0.0%  40.8%   8.6%
bacter     PF01025.20   19.9%   0.1%  0.1%  27.1%  52.9%
actino     PF00380.20   11.8%   2.8%  0.1%  20.4%  65.0%
actino     PF00410.20   77.4%   0.1%  0.1%   9.1%  13.4%
actino     PF01025.20    6.0%   0.0%  0.1%  30.4%  63.5%
bacillota  PF00380.20   25.0%   0.0%  0.4%  51.8%  22.7%
bacillota  PF00410.20   60.3%   0.0%  0.2%   8.0%  31.5%
bacillota  PF01025.20   13.4%   0.1%  0.0%  28.8%  57.6%
pseudo     PF00380.20   44.2%   0.1%  0.0%  30.7%  24.9%
pseudo     PF00410.20   35.7%   0.0%  0.1%  27.3%  36.9%
pseudo     PF01025.20   24.0%   0.2%  0.0%  27.1%  48.7%
```

Key observations:
- **Per-encounter rates are inflated by deep-node redundancy** (each deep ancestor is counted once per trajectory that traverses it). Per-unique-internal-node rates are 3-7× lower (see Sanjay dedup section below). Use unique-node rates for diagnostic purposes; encounter rates only for training-data composition.
- **Marker matters enormously** — PF00410.20 is consistently cleanest, PF01025.20 (RecA) consistently dirtiest. Variance is per-gene, not per-phylum.
- **DIFFERENT_FRAME is consistently <3 %** — vanishingly few ancestors recover the protein in a different frame. Frameshifts here are gene-breaking, not gene-shifting.
- **NONSENSE is consistently <0.5 %** — premature stop codons from substitutions are rare; the dominant pathology is indels not substitutions.
- **Scripts**: `phylogenetic/qc/sanjay_audit.py` (per-unique-internal-node classifier), `phylogenetic/qc/sanjay_summary.py` (cross-phylum table). Read trajectory tarballs from `$TARBALL_DIR` (default `/tmp/sanjay_audit_dl/`).

### Sanjay's dedup correction (2026-05-11)

Sanjay independently ran this audit using per-unique-internal-node counts and got 0.01-1% problematic-node rates — order of magnitude lower than my per-encounter numbers. Confirmed: my numbers were inflated by counting shared deep ancestors hundreds of times. Per-unique-node:

```
phylum     marker      |  SAME  DIFF  NONS FSDEL   UNK
cyano      PF00380.20  | 87.3%  0.6%  0.0%  7.0%  5.1%
cyano      PF00410.20  | 98.0%  0.0%  0.0%  0.5%  1.5%
cyano      PF01025.20  | 53.1%  0.1%  0.8% 22.2% 23.8%
bacter     PF00380.20  | 97.7%  0.0%  0.2%  1.9%  0.2%
bacter     PF00410.20  | 91.6%  0.0%  0.2%  4.2%  4.0%
bacter     PF01025.20  | 57.9%  0.3%  0.6% 16.5% 24.7%
actino     PF00380.20  | 45.4%  0.2%  1.6% 20.3% 32.5%
actino     PF00410.20  | 72.8%  0.2%  0.9%  8.8% 17.2%
actino     PF01025.20  | 45.8%  0.1%  1.0% 18.7% 34.3%
bacillota  PF00380.20  | 65.8%  0.0%  1.0% 10.5% 22.8%
bacillota  PF00410.20  | 77.9%  0.1%  1.3%  6.9% 13.8%
bacillota  PF01025.20  | 46.5%  0.5%  0.3% 18.1% 34.5%
pseudo     PF00380.20  | 62.0%  0.1%  0.0% 11.4% 26.5%
pseudo     PF00410.20  | 68.4%  0.0%  0.4% 11.5% 19.6%
pseudo     PF01025.20  | 52.3%  0.3%  0.3% 16.0% 31.1%
```

Best markers (bacter PF00380, cyano PF00410) are in Sanjay's 0.5-2% combined range. Worst markers (actino, bacillota PF01025) still show 30-35% per-unique-node. So the rate is **lower than I first reported but still substantial** at the messy end.

### Reversion analysis (Trevor's compare_trees.py concept, 2026-05-11; reinterpreted 2026-05-13)

Adapted Trevor's spike-lg compare_trees.py to bac120: count mutations on internal branches where the derived base equals the root sequence at that position (= "reversion to root").

```
                     reversions / total mutations
bac120 cyano           23.63%  (2.43M / 10.29M)
bac120 bacter          25.02%  (16.75M / 66.93M)
---
spike-lg UShER         ~11%   (dirty — flagged for replacement)
spike-lg Viridian      ~2%    (clean — current production)
```

**Initial framing was alarmist and wrong.** I read this as "bac120 is 2× dirtier than the dirty spike-lg version and ~12× dirtier than the clean one." That comparison turns out to be invalid (see below).

### Pilot experiments — what they actually showed (2026-05-12)

Three ASR methods tested on cyano (PF00380.20, PF00410.20, PF01025.20):

```
                              PF00380   PF00410   PF01025
TreeTime joint (baseline)     27.33%    24.39%    19.93%
TreeTime + --reference align  27.44%    24.40%    22.31%
TreeTime + --inference marginal  27.44%    24.19%    20.01%
RAxML-NG --ancestral          26.78%    23.80%    20.34%
```

Three independent ASR methods converge on the same ~20-27% rate. This convergence is the signature of a real biological signal that all three are correctly measuring — not a tool-specific artifact.

### Saturation hypothesis — CONFIRMED (2026-05-13)

The reversion rate at full saturation for a substitution process with equilibrium base frequencies π is approximately:

```
expected reversion rate ≈ Σ π²
```

For cyano PF00380.20 (RAxML-NG ML fit: A=0.282, C=0.231, G=0.214, T=0.273):
```
0.282² + 0.231² + 0.214² + 0.273² ≈ 0.253
```

→ ~25% expected. Empirical: 26.78%. Match.

To verify, computed reversion rate as a function of branch depth (= number of edges from root). If saturation is the cause, deep branches should show higher reversion rate; if reconstruction artifacts, rate should be roughly flat with depth.

Cyano PF00380.20:
```
depth bin   muts   rev%
0-5         168    5.36%   <- shallow: sites haven't accumulated enough subs to revert
6-11        563   12.97%
12-17       604   20.20%
18-23      2610   23.75%
24-29      4939   28.39%
30-35      6628   29.45%
...
60-64        15   40.00%   <- deepest: sites saturated, derived ~ equilibrium
```

Textbook saturation curve. Same pattern in PF00410.20 and PF01025.20.

### Simulation control (2026-05-13)

To bulletproof the saturation argument, simulated GTR+Gamma evolution down the actual cyano PF00380.20 tree using inferred parameters (alpha=0.505, freqs and rates from RAxML-NG fit). Then ran augur ancestral on the simulated tips + same tree, computed reversion rate.

```
PF00380.20         empirical    simulated GTR+G
overall reversion    27.33%        19.93%
depth 0-5             5.4%          0.0%
depth 12-17          20.2%         10.5%
depth 30-35          29.5%         21.0%
depth 60-64          40.0%         44.0%
```

Pure GTR+G saturation accounts for **~73% (19.93 / 27.33) of the empirical reversion rate**. The shape (monotonic depth dependence, plateau ~20-23%, convergence at deepest bin) is fully reproduced by neutral evolution. The remaining ~7 percentage points at most depths is unexplained by pure GTR+G — plausibly some mix of:

- Site-specific selection driving real homoplasy (positions under purifying selection snap back to specific bases)
- Modest reconstruction-residual noise (TreeTime overconfident at deep nodes)
- Model misspecification (real evolution isn't perfectly GTR+G — compositional heterogeneity, lineage-specific rate variation)

Can't distinguish these from simulation alone. But the dominant signal (3/4 of reversions) is biology.

Scripts: `phylogenetic/qc/reversion_audit.py` (per-marker rates), `phylogenetic/qc/reversion_by_depth.py` (rate vs depth), `phylogenetic/qc/raxml_reversion.py` (rate from RAxML-NG ancestral output), `phylogenetic/qc/simulate_gtr.py` (GTR+Gamma simulator).

### Why the spike-lg comparison was misleading

- SARS-CoV-2 spike: ~years of evolution, ~99% identity to Wuhan-Hu-1. Almost no site has been hit more than once. Reversion rate is low because there's barely any "away from root" yet.
- UShER spike-lg's 11%: extra reversions from sequencing/consensus errors on top of that very-low biological baseline.
- bac120 markers: ~3.5 billion years of evolution across all bacterial phyla. Many sites long since saturated, accumulated multiple hits per position. Reversion rate at the saturation floor of Σπ² ≈ 25% is the expected biological behavior.

The 2% / 11% / 24% gradient is an evolutionary-depth gradient, not a data-quality gradient.

### Updated fix path

**The high reversion rate is biology, not artifact.** The data is fine for substitution-rate and site-specific selection learning. Several previously-recommended fixes are no longer justified:

- ✗ Swapping `augur ancestral` for RAxML-NG/PRANK/BAli-Phy — won't reduce reversion rate (it's already at the biological floor); only useful if you need explicit indel modeling
- ✗ `--reference` alignment — won't reduce reversions (per pilot); still cosmetically cleaner but not for this purpose
- ✗ HMM-back-translate alignment — same; doesn't help with reversions
- ✗ Filtering branches by reversion density — would filter biology, not artifacts

**What's still valid:**

1. **Train the diffusion model on the data as-is.** The data quality for substitution / site-specific selection learning is acceptable. The "noise" the model sees at deep branches is the saturation behavior of real evolution — exactly what a site-specific selection model should learn (constrained sites stay constrained, unconstrained sites randomize).

2. **`--no-frameshifts` filter** on `branches.py` — still cheap and worth doing for indel-modeling cleanup. Drops branches with non-mod-3 indels (mostly MAFFT artifacts). Doesn't touch substitution data.

3. **Tip-exclusion QC** for long-branch outliers — still independently valuable. These are contaminated MAGs / misassemblies whose terminal branches are full of real artifacts (not saturation biology).

4. **Codon-aware alignment (HMM-back-translate or --reference)** — still defensible for FUTURE phyla if indel-aware training is the goal. Removes MAFFT's mid-codon 1/2-nt gaps so any indels in the data are real, codon-coherent, biologically meaningful events. Doesn't help reversions but does help indel quality.

5. **For indel-aware ancestral reconstruction** (if pursued later): IndelMaP is the right tool per the 2026 ASR-tool survey. Would need subsampling for largest phyla. Independent of the reversion-rate (non-)issue.

Differences from current production state ("what spike-xs gets right
that bac120 doesn't"):
1. Massive divergence in bac120 (vs near-clonal SARS-CoV-2)
2. No reference-anchored alignment in bac120 (vs --reference Wuhan-Hu-1
   in spike-xs)
3. ~half of bac120 genomes are MAGs with sequencing/assembly artifacts
   (vs clinical isolates with rigorous QC for SARS-CoV-2)
