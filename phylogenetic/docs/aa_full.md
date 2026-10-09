# bac120 AA (protein) trees — rebuild design + full-CDS ancestral

*Consolidates the aa-core rebuild design (formerly root `PLAN_AA.md`) and the
full-CDS (aa-full) ancestral method. Part 1's rebuild is **done** — all 625 AA
trees built; the scripts it specifies now live in `phylogenetic/scripts/`.*

## The AA + hmmalign rebuild (design — now executed)

**Why AA.** bac120 markers span the whole bacterial domain (~3 Gy divergence). At
that depth third-codon NT sites are saturated and first/second are heavily mutated
— the phylogenetic signal is the protein. Going to AA directly removes
synonymous-site saturation noise, gives ~3× shorter alignments (less memory/time on
align → tree → refine → ancestral → trajectory), lets protein models (LG/WAG) fit
better than GTR-on-NT at this depth, and matches what bac120 *is* (HMM-defined
protein domains).

**Why hmmalign.** Markers are defined by HMMs; aligning each sequence to the profile
yields canonical match-state columns homologous by construction — O(n), embarrassingly
parallel, no `--parttree` approximation. (MAFFT `--parttree` at 249k pseudo was the
worst bottleneck at hours/marker; hmmalign drops it to minutes.) GTDB uses this
internally for its concatenated tree.

**Pipeline changes vs the NT+MAFFT path:**

| Stage | NT pipeline | AA pipeline |
|---|---|---|
| Filter | `augur filter`, `min_length: 100` | `min_length: 33` (≈ nt/3) |
| Align | MAFFT (`--parttree` at scale) | `hmmalign` vs marker HMM → trim to match columns |
| Tree | VFT/RAxML `GTR+G` (`-gtr -nt`) | VFT/RAxML `LG+G` (`-lg`) |
| Ancestral | `augur ancestral --inference joint` | `treetime ancestral --aa --method-anc ml` + converter |
| Export | `nt_muts.json` | `aa_muts.json` (same schema) |
| Trajectories | `branch_attrs.mutations.nuc` | `branch_attrs.mutations.<marker>` (alphabet-agnostic) |

Collect, trim, refine, traits, and QC bad-tips are unchanged. Behind a
`seq_type: aa` config flag (nt path kept working).

**Scripts written for this** (now in `phylogenetic/scripts/`):
`hmm_align_postprocess.py` (strip hmmalign insertion/lowercase columns → match
states only), `treetime_to_node_data.py` (treetime nexus + ancestral fasta → augur
node-data JSON with `mutations.<marker>` + root), `translate_markers.py`
(back-translate per-marker NT `sequences.fasta` → `.faa`, table 11 — needed because
GTDB-Tk `.faa` were cleaned off disk; only the small `{phylum}_markers.tar.gz` NT
CDS survive).

**Tools:** hmmalign (HMMER 3.x), VeryFastTree 4.0.5 (`-lg`/`-wag`), raxml-ng
v2.0-beta3, treetime (`--aa`), augur 32.1.0. HMMs at
`/mnt/raid/gtdbtk/release226/markers/{tigrfam,pfam}/individual_hmms/` (case-sensitive
`.HMM` vs `.hmm`).

**Result:** all 5 phyla rebuilt, **625 AA trees**, on nextstrain `bac120-aa-core`.
Part 2 extends the ancestral from conserved match columns to the full CDS.

---

## Full-CDS ancestral reconstruction (aa-full) on the conserved-AA topology

**Goal.** The production AA trees reconstruct ancestral sequences only over the
HMM **conserved match columns** (~the conserved core, ≈55–85% of the protein).
This rebuild keeps the **trustworthy conserved-AA tree topology fixed** but
re-aligns the **entire CDS** (the full translated proteins) and re-runs ancestral
reconstruction over it → **full-length ancestral proteins** on the same tree.

## Method
1. **Topology** — fixed: the existing conserved-AA `tree.nwk` (hmmalign + LG+Γ).
2. **Full-CDS alignment** — MAFFT over `sequences.fasta` (the full GTDB-Tk/Prodigal
   proteins, which are clean: 0 internal stops). `--auto` for <10k tips,
   `--parttree --retree 1 --partsize 1000` for larger.
3. **Column floor** — keep alignment columns with residues in **≥15 genomes**
   (an absolute floor, not a percentage). This drops one-off / singleton
   insertions (which carry no ancestral signal and bloat the alignment) while
   keeping insertions shared by a meaningful number of genomes. Scale-robust:
   "≥15 genomes" means the same thing whether the tree has 2.5k or 249k tips,
   unlike a flat gap-% which keeps near-singletons in small phyla and is
   over-aggressive in large ones.
4. **Ancestral** — **TreeTime** gap-aware (`treetime ancestral --aa`) on the
   floored alignment + fixed tree. TreeTime reconstructs gap states, so
   insert columns collapse to gaps at deep nodes. (IQ-TREE is the **wrong** tool
   here — it treats gaps as missing data and fills every column, producing a
   bloated ~983-aa "ancestor" of core + garbage.)

## Subset validation — 3 markers × 5 phyla (14 of 15; bacillota lacks an AA TIGR00006)

Root-node ancestral length by method, vs the leaf protein length. `conserved` =
the old conserved-only AA ancestral; `>99%` = full-CDS with a >99%-gap column
trim; `≥15` = full-CDS with the ≥15-genome floor (the chosen method). `core id`
= identity of the ≥15 ancestor's conserved core vs the old conserved-only
reconstruction.

| phylum | marker | tips | ≥15 cols | conserved | >99% | **≥15** | leaf | stops | core id |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| cyano | PF00380.20 | 2,475 | 145 | 77 | 139 | **139** | 137 | 0 | 0.924 |
| cyano | TIGR00006 | 2,457 | 470 | 217 | 344 | **318** | 299 | 0 | 0.942 |
| cyano | TIGR03625 | 2,460 | 288 | 144 | 235 | **237** | 212 | 0 | 0.887 |
| bacter | PF00380.20 | 22,574 | 146 | 97 | 128 | **128** | 128 | 0 | 0.989 |
| bacter | TIGR00006 | 22,968 | 704 | 243 | 303 | **304** | 304 | 0 | 0.926 |
| bacter | TIGR03625 | 21,311 | 302 | 159 | 208 | **206** | 205 | 0 | 0.937 |
| actino | PF00380.20 | 53,232 | 945 | 101 | 170 | **172** | 168 | 0 | 0.980 |
| actino | TIGR00006 | 53,221 | 1,893 | 277 | 330 | **334** | 331 | 0 | 0.978 |
| actino | TIGR03625 | 53,039 | 387 | 180 | 215 | **214** | 217 | 0 | 0.983 |
| bacillota | PF00380.20 | 122,009 | 165 | 79 | 132 | **134** | 130 | 0 | 0.956 |
| bacillota | TIGR03625 | 121,793 | 467 | 147 | 208 | **208** | 209 | 0 | 0.943 |
| pseudo | PF00380.20 | 248,781 | 652 | 74 | 160 | **161** | 130 | 0 | 0.891 |
| pseudo | TIGR00006 | 248,879 | 2,098 | 229 | 316 | **336** | 313 | 0 | 0.932 |
| pseudo | TIGR03625 | 246,635 | 1,019 | 138 | 211 | **209** | 209 | 0 | 0.862 |

## Spot-check during the full rebuild — 9 more markers (new, outside the subset)

Same columns, sampled from trees built during the full run (cyano + bacter done,
actino in progress). Confirms the subset pattern on markers never hand-picked.

| phylum | marker | tips | ≥15 cols | conserved | **≥15** | leaf | stops | core id |
|---|---|--:|--:|--:|--:|--:|--:|--:|
| cyano | TIGR00487 | 2,464 | 2,203 | 382 | **1,061** | 1,041 | 0 | 0.839 |
| cyano | TIGR00472 | 2,459 | 1,100 | 623 | **820** | 814 | 0 | 0.929 |
| cyano | TIGR00061 | 2,466 | 282 | 68 | **160** | 130 | 0 | 0.917 |
| bacter | TIGR00580 | 22,681 | 2,531 | 690 | **1,128** | 1,121 | 0 | 0.922 |
| bacter | TIGR00539 | 22,602 | 1,222 | 317 | **371** | 376 | 0 | 0.930 |
| bacter | TIGR00061 | 22,566 | 643 | 88 | **223** | 105 | 0* | 0.977 |
| actino | PF00466.21 | 53,156 | 709 | 88 | **187** | 176 | 0 | 1.000 |
| actino | TIGR00020 | 53,124 | 949 | 311 | **379** | 370 | 0 | 0.945 |
| actino | TIGR00168 | 53,176 | 2,800 | 133 | **214** | 197 | 0 | 0.939 |

Same three behaviors: ≥15 ancestor ≈ leaf length (vs conserved capturing far less —
e.g. cyano TIGR00487 382→**1,061** ≈ the 1,041-aa protein), 0 stops, core 0.84–1.00.
\*bacter TIGR00061 root carries 1 `X` (an ambiguity, not a `*` stop — the worker maps
`*`→`X` pre-TreeTime) and inflates root 223 vs leaf-median 105: a long-form subclade
(≥15 tips) keeps insertion columns the deep node fills — the core is faithful (0.977),
the flank is the unverifiable part flagged in the caveat.

## Findings
- **Recovers the whole protein.** The ≥15 full-CDS ancestor lands at ≈ the true
  leaf protein length, vs the conserved-only ancestor which captured only
  ~55–85% (e.g. pseudo PF00380: 74 → **161** ≈ the 130-aa protein).
- **Clean.** 0 internal stops in all 14, including all three 249k-tip pseudo trees.
- **Conserved core preserved.** 0.86–0.99 identical to the old conserved-only
  reconstruction (not 1.00 because the full MSA places core columns slightly
  differently and branch lengths are re-fit; both are valid).
- **≥15 vs >99% changes little at the root.** The ≥15 floor keeps 3–4× more
  columns (actino TIGR00006: 655 → 1,893; pseudo TIGR00006: 537 → 2,098), but
  those extra columns are lineage-specific insertions that are **gaps at deep
  nodes**, so the root barely changes. The ≥15 floor's benefit is **more
  complete shallow ancestors** (a subclade's base carries that subclade's
  insertion) and being scale-robust.
- **Scales.** Ran end-to-end at 249k tips; the column floor keeps TreeTime to
  ~140–2,100 columns and memory to a few GB.

## Caveat
The **conserved core is trustworthy**; the **variable/flank residues** are
reconstructed but have no ground truth to check at depth, and a few markers
inflate (pseudo PF00380: +31 aa, lineage insertions). Treat the core as solid
and the variable regions as plausible-but-unverified.

### Terminal `*` in root sequences ≠ the NT nonsense artifact
Some full-CDS root reconstructions carry `*` characters — but **only in the
N/C-terminal overhang** (runs of `*` bordered by gaps, e.g. `*****M…` before the
start methionine, or a trailing `…[*]` at the alignment end). These are
**TreeTime root-state fill at uninformative overhang columns** (gappy terminal
positions with no phylogenetic constraint, since we don't pass
`--keep-overhangs`), *not* biological stops — the input alignments contain zero
`*` (the worker maps stops→gap before TreeTime). Verified: **0 internal stops**
in the protein body across all 5 relaxed markers and a 30-marker full-floor
sample (e.g. pseudo TIGR02397 has 20 `*`, all terminal; bacter TIGR00059's 3 are
all in the N/C overhang, the real protein `MRHGKK…` is clean). Downstream
consumers should **strip leading/trailing `*` and gaps** from node sequences.
This is unrelated to the NT nonsense/frameshift artifact (which puts stops
*inside* the protein body); see [[ancestral-reconstruction-accuracy]].

## Scope
Full rebuild = **625 AA trees** (cyano 123, bacter 124, actino 121, bacillota 134,
pseudo 123). Working code: `/mnt/raid/ancestral_test/run_floor15.sh`,
`reanalyze_floor15.py`; subset TSVs in `/mnt/raid/ancestral_test/subset/`.

## Full rebuild — COMPLETE (2026-06-22)

**625 / 625 trees** rebuilt, 0 failures. Full parity in every phylum
(cyano 123, bacter 124, actino 121, bacillota 134, pseudo 123). Output at
`/mnt/raid/fullcds_rebuild/{phylum}/{marker}/tt15/ancestral_sequences.fasta`
(173 GB). Each marker dir holds the fresh full-CDS MSA (`floor15_aln.fasta`),
the fixed conserved-AA `tree.nwk`, and the TreeTime ancestral output.

Floor provenance:
- **619 markers** at the full **≥15-genome floor** (the chosen method).
- **6 markers** at a **relaxed ≥250 floor**: 5 pseudo
  (`TIGR00064, TIGR00487, TIGR01391, TIGR02397, TIGR02432`) +
  `actino/TIGR02397`. The 5 pseudo were relaxed because probabilistic TreeTime
  OOM'd / ran for hours at ≥15 (6.8k–11.3k cols × 247k tips). `actino/TIGR02397`
  was relaxed later for a different reason: at ≥15 it had **17,073 columns** →
  a **90 MB auspice JSON** that exceeded nextstrain's upload cap (~85 MB); ≥250
  drops it to 5,420 cols / 79 MB. Same family, same fix. These are insertion-heavy: at ≥15 they retained
  6.8k–11.3k columns, and probabilistic TreeTime on 247k tips × that many
  columns either OOMs (>180 GB) or runs single-threaded for hours. ≥250 brings
  them to **2,962–4,324 columns** — the same range as the 118 other pseudo
  markers that finished cleanly — feasible in both memory and time, still the
  **probabilistic** estimator (not the fitch fallback). The dropped columns are
  insertions present in <0.1 % of genomes (gaps at every deep node), so the
  root/backbone reconstruction is unaffected; only sub-0.1 % shallow insertions
  are lost. Flagged per-marker with a `RELAXED_FLOOR250` sentinel; the relaxed
  alignment is `floor250_aln.fasta`.

### On nextstrain (2026-06-22)
All 625 full-CDS trees uploaded as **`bac120-aa-full`**
(`nextstrain.org/groups/trajectories-private/bac120-aa-full/{phylum}/{marker}`).
At the same time the conserved-AA set `bac120-aa` was renamed
**`bac120-aa-core`** (re-upload + delete-old, 625 each). So nextstrain now
carries three parallel views: `bac120` (NT codon), `bac120-aa-core` (conserved
match columns), `bac120-aa-full` (full-CDS). `-core` and `-full` share the same
topology; only the ancestral sequence at each node differs (core vs whole
protein). Auspice-build path: `treetime_to_node_data.py` (reuses the conserved
workspace's `branch_lengths.json`/`metadata`/`traits`/`colors`, swaps in the
full-CDS muts + root) → `augur export v2 --include-root-sequence-inline` →
`prune_bad_tips.py`. Local JSONs at `/mnt/raid/fullcds_auspice/{phylum}/` (14 GB).
Update deck: `/mnt/raid/ancestral_test/talk2/` (single-file, Direct Perception).

Implementation notes (the rebuild was harder than the science):
- **Tiny markers** (<30 genomes, e.g. `*/PF00827.18` with 3–11 seqs): the ≥15
  floor erases every column → empty alignment → crash. Worker falls back to a
  **≥2 floor for <30-genome markers**.
- **TreeTime `--aa` crashes on `X`** (`seq2array` ValueError). The worker maps
  stop codons `*`→`X` pre-MAFFT, so any stop-bearing marker died. Fix: `sed`
  `X`→`-` (gap = missing) on the floored alignment before TreeTime.
- **Memory is the scaling wall, not size.** Pseudo TreeTime is ~37 GB/marker at
  247k × 2k cols; the OOMs were from running 4–10 concurrently, not single-marker
  size. Large phyla must run at low concurrency (`-P 4` safe; pseudo serial for
  the big-column ones).
- Worker `/mnt/raid/ancestral_test/worker_fullcds.sh`; relaxed-floor salvage
  `do_relax.sh` + `trim_floor.py`. Per-marker `flock` guard added to prevent
  double-processing when a stale driver lingers.
