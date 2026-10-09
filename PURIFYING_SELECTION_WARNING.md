# ⚠️ WARNING: bac120 & odb are (mostly) PURIFYING selection — the wrong regime for predicting *adaptive* evolution

_Written 2026-07-31. TL;DR: bac120 and the odb (mammal/fungi) ortholog corpora are
dominated by **purifying selection** — ~2/3 of what fixes is **synonymous drift**. That makes
them a poor proxy for **adaptive** evolution (flu/SARS-style antigenic drift, immune escape,
drug resistance). This doc records the evidence, why it matters, what to mine instead, and how
to **rescue** the data you already collected._

---

## The finding (measured, not hand-waved)

On the bac120 mutation benchmark, of the mutations that **actually occur on the tree branches**
(the ground-truth substitutions the eval scores against):

| | synonymous among **candidates** (the 3L menu) | synonymous among **observed fixations** |
|---|---|---|
| ungapped | 25.1% | **67.7%** |
| gapped | 24.5% | **70.4%** |

Two different denominators — this distinction is the whole point:

- **Candidate substitution** = one of the `3L` enumerated possible point mutations (each
  position × each of the 3 other bases) that the model must assign probability to. It's the
  hypothesis menu, mostly hypothetical. ~25% of that menu is synonymous — a fact of the
  genetic code's degeneracy, nothing to do with the trees.
- **Observed / "fixed" mutation** = a substitution that actually happened on a branch of the
  bac120 tree (the eval target). **~68% of those are synonymous.**

The gap (25% → 68%) **is purifying selection**:

```
possible point mutations (candidate menu):   ~25% synonymous,  ~75% nonsynonymous
                                                    │  selection purges most
                                                    │  nonsynonymous (deleterious)
                                                    ▼
mutations that actually occur on the trees:   ~68% synonymous,  ~32% nonsynonymous
```

Three-quarters of *possible* mutations are nonsynonymous, but they're disproportionately
harmful, so they rarely survive into the observed record — leaving the real substitutions ~68%
synonymous. That enrichment is the signature of strong purifying selection on conserved genes.

**The smoking gun:** a **zero-parameter codon-class prior** (weight candidates
syn:nonsyn:nonsense ≈ 6:1:0.02, no training, no sequence context) scores **+0.462**, which
**ties the 111M-param protein MSA Pairformer (+0.46)** on the gapped set. A large protein model
adds ~nothing over the genetic code — because most of the signal is neutral synonymous drift.

_(Measurement validated: codon-class counter checked against an explicit dist+sort replica, 0
mismatches / 2000 keyframes; reading frame confirmed by minimum-internal-stops, ~0.1% ambiguous.
Source scripts: `scratchpad/bac120_checks/codonlib.py`, `run_checks12.py`.)_

---

## Why it matters: the MSA-Pairformer "synonymous blind spot"

A **protein / amino-acid model** defines its likelihood over AA sequences. Every synonymous
nucleotide substitution maps to the *same* AA sequence, so the model assigns them identical
probability — it **cannot rank synonymous mutations, and has no representation that they're the
majority of what fixes.** The information is destroyed at translation, before the forward pass.

- **Affects:** every pure protein/AA-space model (MSA Pairformer, ESM-family, protein
  MSA-Transformers, structure/fitness models). Sophistication doesn't help — the info is gone.
- **Unaffected:** nucleotide-native models (the winners here — nt+MSA transformer +1.174,
  Caduceus +1.08, CNN +0.99). They see synonymous-site variation, 3rd-codon-position
  conservation, GC/mutational bias directly.
- **No pure protein model escapes it** — the only fix is to model at the **nucleotide/codon**
  level (nt-native, or a codon-aware hybrid that keeps codon identity).

**The irony:** the more conserved the protein family, the *worse* the blind spot — selection
has already purged the nonsynonymous changes, so the observable dynamics are the synonymous
drift a protein model can't see. bac120 (core marker genes) is exactly that regime.

---

## Why bac120/odb ≠ good for predicting flu-like evolution

Flu antigenic drift — the part anyone wants to forecast — is **positive/diversifying
selection**, immune escape, driven by **nonsynonymous** mutations in HA/NA epitopes. It's the
near-**opposite** regime:

| | bac120 / odb core | flu HA antigenic drift |
|---|---|---|
| selection | purifying (conservation) | positive / diversifying (escape) |
| what fixes | ~68% synonymous, neutral | nonsynonymous, epitope, functional |
| the "interesting" events | purged before you see them | *are* the signal |
| timescale | deep phylogeny | seasonal, within-serotype |
| forecast target | next substitution on a branch | which clade/variant rises next |

The functionally-consequential changes you need to predict for flu are precisely the
nonsynonymous minority bac120 barely contains (and that purifying selection has removed from
those genes). A benchmark whose achievable score is ~half a genetic-code prior is telling you
"most of this is neutral bookkeeping."

**"Better dataset" splits along two axes** — often the bigger upgrade is the *task*, not the data:
1. **Right selection regime** — positive/adaptive, nonsynonymous, escape-driven.
2. **Right task shape** — flu forecasting is *frequency dynamics* ("which variant rises"),
   not "next substitution on a branch."

---

## What to mine instead (massive natural sequences, adaptive regime)

Unifying target: **large-N natural sequences under positive/diversifying selection, with
temporal or genealogical structure.** Two flavors — immune arms races, and directional
(drug/host) pressure. Assuming flu/SARS are already done:

| dataset | regime | scale | availability | notes |
|---|---|---|---|---|
| **HIV — Los Alamos HIV DB** | immune escape + drug resistance | large, dated | public (not GISAID-gated) | closest analog to flu/SARS; fits the existing phylodynamic framing |
| **Antibody/BCR repertoires — OAS** | affinity maturation (Darwinian) | **~2B+ seqs** | public | the actual "massive + adaptive" answer; somatic, but that's the antibody side of the arms race; clonal-lineage trees |
| **AMR / pathogen surveillance — NCBI Pathogen Detection, CRyPTIC (TB)** | directional drug pressure | millions of isolates | public, dated | "which resistance mutation emerges next"; high real-world value |
| bacterial vaccine antigens (meningo/pneumo) | antigenic diversifying | large surveillance | public | flu-like antigenic drift in bacteria |
| MHC/HLA + immune loci | balancing selection | deep pop-seq | public | canonical balancing-selection case |
| cancer somatic evolution (TCGA/GENIE/PCAWG) | therapy/directional | massive | partly controlled | "predict next driver / resistance mutation" |

**Avoid (the bac120 trap repeated):** conserved cross-species orthologs — **Zoonomia (240
mammals), OrthoDB core, UniProt/BFD bulk.** Enormous but purifying-dominated → teach
*constraint*, not adaptive dynamics. Wrong regime at any scale unless you subset to the
positively-selected tail.

---

## How to RESCUE the bac120 + odb data you already collected

It's less "rescue" than "right data, wrong slot." Three real uses:

### 1. Background / pretraining model — highest value, nothing wasted
To *detect/predict* adaptive evolution you need an accurate **neutral + purifying** model — the
denominator in every selection test (dN/dS, MEME, FUBAR, branch-site). Your massive ortholog
corpus is ideal for learning it: site-specific constraint, the context-dependent mutational
spectrum, MSA covariation — the exact machinery (nt+MSA, per-site tolerance) that transfers to flu.
- **Pretrain on bac120/odb → fine-tune/evaluate on the small adaptive sets (flu/HIV/antibodies).**
  Adaptive corpora are too small to pretrain on alone; your volume is what pretraining wants.
  This *justifies* the whole collection (volume-pretrain / adaptive-finetune split).
- bac120's 68%-synonymous data doubles as an **empirical neutral mutational-spectrum model** —
  the per-lineage substitution-bias null you calibrate flu against to *call* which changes are selected.

### 2. Mine the positively-selected minority you already have — esp. odb-mammals
Even conserved-ortholog corpora carry a few-percent tail under real positive selection, and in
**mammals that tail is the flu-relevant biology**: antiviral restriction factors (APOBEC3,
TRIM5α, MX1, PKR), MHC, PRDM9, immune & reproductive genes — the arms-race set is *in your data*.
Fungi: pathogen effectors, mating-type loci.
- **Run a branch-site / dN-dS scan across the odb trees, rank genes+sites+branches by adaptive
  signal, pull the top tail** → a curated positive-selection benchmark *for free* from sequences
  you've already mined. Convert a purifying corpus into an adaptive one by subsetting, not re-collecting.

### 3. Reframe the task to what deep phylogeny natively supports
Constraint prediction, **convergent-substitution** prediction, ancestral-sequence
reconstruction, contact/coevolution. All legitimate "predicting evolution" tasks the data is
genuinely strong for — just not the adaptive one. Also usable as the **neutral control arm** of
a paired adaptive-vs-neutral benchmark (which is exactly how dN/dS works).

**What does NOT rescue:** trying to make the conserved core forecast antigenic drift. The
68%-synonymous core is neutral drift; no amount of it becomes immune-escape signal. Value is in
(1) background/pretraining and (2) extracting the selected tail.

---

> ⚠ **Script availability (checked 2026-09-06): the `scratchpad/bac120_checks/` scripts cited
> below and above — `codonlib.py`, `run_checks12.py` — NO LONGER EXIST.** They lived in a
> session scratchpad that has since been wiped, and were not committed anywhere. The
> measurements they produced are recorded in this document and in `bac120/docs/RESULTS.md` on
> `pegasus-research/evo-prediction-baselines` (mirrored at
> `s3://pegasus-rayan/archive/bac120_cnn/RESULTS.md`), so the *findings* are preserved; the
> *tooling* is not. Re-running the screen means reimplementing the codon-class counter, which is
> a small job (translate in the frame with fewest internal stops; classify each of the `3L`
> candidate point mutations as synonymous / nonsynonymous / nonsense; count both over the menu
> and over the substitutions actually observed on branches).

## Concrete next step — the reusable "is this corpus in the right regime?" screen

Point the codon-class counter (`scratchpad/bac120_checks/codonlib.py`) at any candidate corpus
as a **per-gene / per-branch dN-dS-style screen**: rank orthologs by nonsynonymous enrichment,
surface the low-synonymous / high-dN/dS tail (the arms-race genes). CPU-only, no GPU.

- Run on **odb-mammals** → tells you how big a positive-selection subset you can carve out of
  the mammalian data (i.e. how much is directly rescuable for the flu goal).
- Run on **flu-h3** (already in `trajectories-private`) → confirm it's nonsynonymous-heavy
  (≪68% synonymous) before investing, validating the regime shift.
- This single check — synonymous fraction of *observed fixations* — is what would have flagged
  bac120 up front. Make it the standard gate before mining any new corpus.

---

## Provenance / cross-refs
- Full model ladder + verification: `bac120/docs/RESULTS.md` in
  `github.com/pegasus-research/evo-prediction-baselines` (also S3
  `s3://pegasus-rayan/archive/bac120_cnn/RESULTS.md`).
- The 68%/25% measurement + codon-prior tie were established 2026-07-30 via CPU checks
  (`scratchpad/bac120_checks/`), alongside the Caduceus real-Pinocchio validation (+1.088) and
  the size-matched breadth-vs-volume control.
