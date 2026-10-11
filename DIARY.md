# rubisco diary

What happened, newest first. Invariants and traps distilled from these entries live in
`CLAUDE.md`. bac120's diary is in `~/Documents/src/bac120/DIARY.md`.

---

## 2026-10-10: dataset file renamed to the substitutions naming pattern

- `auspice/rubisco-nt-full-rbcL.json` → `auspice/rubisco-nt-full_rbcL.json`, with new config
  key `dataset`; the file was renamed in place, with no rebuild.
- This mirrors `../substitutions/defaults`:
  - dataset paths look like `card-nt-full/AAC-2p` and `bac120-nt-full/cyano/PF00380.20`, and
    Nextstrain maps `_` in a file name to `/`;
  - analysis keys are all hyphens (`card-nt-full-AAC-2p`).
- So the downstream analysis key stays `rubisco-nt-full-rbcL`. Nothing downstream had used it
  yet, so no node ids are affected.

## 2026-10-09: repo cleanup, tip exclusions, rubisco environment

- Removed the bac120 history. It is preserved in `~/Documents/src/bac120` and baseline commit
  `9ab8e23`:
  - `DIARY.md`, `NEXT_STEPS.md`, `PURIFYING_SELECTION_WARNING.md`;
  - `phylogenetic/docs/` and `phylogenetic/qc/`.
- Rewrote `README.md` and `CLAUDE.md` for rubisco.
- New conda env `rubisco` (`environment.yml`), pinned to the versions that built the outputs.
  All tests pass in it.
- `pytest` at the root runs both suites. ingest's GenBank helpers moved out of `conftest.py`,
  because `from conftest import` resolves to whichever conftest loaded first.
- The protein and unfloored codon alignments are now `temp()`: 1.9 GB + 5.7 GB at 62k tips.
  VeryFastTree's `-log` was dropped (116 MB).
- `scripts/flag_tips.py` proposed, and review accepted, 17 exclusions:
  - the 4 tips misplaced across the Chlorophyta/Streptophyta root, including *Chaetomorpha
    antennina* with a terminal branch of 3.34;
  - 13 land-plant tips with terminal branches > 0.5. Most have ~0.80 identity to spinach,
    against ~0.9+ typical for angiosperms; 3 are Amaryllidaceae `AF1169xx` from one study.
  - 8 algae with terminal branches > 1.0 were kept as biology (fast-evolving
    Trebouxiophyceae and similar).
- **Rebuild in the `rubisco` env:** 16 min; validation ok.
  - 62,318 tips, 0 misplaced.
  - 54 / 36,478 internal nodes unscoreable (0.15%, against 0.12% before: the topology shifted).
  - `results/` fell from 8.5 GB to 523 MB.
- **Second flag pass:** 2 land plants just over 0.5 (*Pogonatum japonicum* 0.517,
  *Selaginella chuweimingii* 0.501), not misplaced. Kept: re-applying the rule after every
  rebuild only creeps the threshold.
- Ingest pilot in the new env: 27/27.
- Trap: twice, a background launch of the form `cd <dir> && snakemake …` ran from the repo
  root ("No Snakefile found"). Background launches now use absolute `--snakefile`/`--directory`.

## 2026-10-09: phylogenetic nt-full build

Replaced bac120's multi-marker workflow with a single-gene codon-aware build. It follows the
odb `Snakefile.fullcds` recipe: translate → FAMSA → back-translate → floor → TreeTime.

**Departures from bac120, by user decision:**
- the tree comes from the codon alignment (VeryFastTree GTR+Γ), not from proteins: 47% of tips
  share an exact protein, 40,046 distinct proteins vs 49,643 distinct nt sequences;
- the root sits between Chlorophyta and Streptophyta.

**Pilots** (200 and 2,000 clade-stratified tips):
- The 200-tip root had partly-gapped codons (`GG-`, `TT-`) next to the gene ends: TreeTime's
  gap is a fifth state, resolved per column. Fix: internal-node codons that are part gap
  become `---`, and mutations are computed from parent/child sequences. That also removed a
  silent-skip risk in nexus parsing (TreeTime omits some comments).
- **`--keep-overhangs` on vs off at 2,000 tips:**
  - interior substitutions were identical: 23,258 vs 23,404 on internal branches;
  - turning overhangs off gave 2.8× more terminal-region substitutions on internal branches
    (632 → 1,774);
  - terminal codons scoreable at internal nodes went from 23–61% to ~100%.
- VeryFastTree at `-threads 4` was deterministic: RF 0 between two runs, 16 s vs 29 s
  single-threaded.

**Full build 1** (overhangs off, floor 0.1% = 63 tips):
- 17 min, and every format and round-trip check passed.
- But 4,008 / 36,483 internal nodes (11.0%) had internal stops, against 0.5% in the pilot.
- The stops clustered in alignment codons 484–498 and 3–11, outside spinach's span:
  C-terminal tails (natural length variation) and upstream-start extensions.
- "Missing" there was really "absent": complete CDS end before those columns. Codon-blind ASR
  imputed the tails into ancestors and stitched chimeric codons.
- The pilot's floor of 15 sequences (0.75% at 2,000 tips) had dropped those columns. Scale
  effect.

**Fix** (`mask_overhangs`): N only at ends ingest marks partial, a real gap at complete ends.
TreeTime runs with `--keep-overhangs`. ingest's marker export gained `five_prime_complete` and
`three_prime_complete`.

**Full build 2:**
- validation ok, 0.12% unscoreable (45 nodes; bac120 shipped 0.46%), no partly-gapped codons;
- across spinach residues 1–30, 31–445 and 446–475, ≥99.4% of codons scoreable at internal
  nodes in every clade (most clades ~100%);
- 79 MB raw / 5.7 MB gzipped;
- 4 misplaced tips, 18,469 near-zero branches collapsed.

**FAMSA sprawl:**
- The protein alignment was 32,970 columns wide; the 0.1% floor kept 500 codon columns and
  lost 35,344 of 28.96 M codons (0.12%).
- 551 tips lost more than 20 codons, the worst ~110 of ~450, as whole misplaced blocks.
- Kept residues are aligned correctly: identity to spinach in the alignment vs pairwise has a
  median difference of 0.000, p99 0.004.
- Fixing it needs a reference-guided alignment (follow-up).

**Scale:** median root-to-tip `div` 3.13 nt subs/site. bac120's downstream thresholds
(`max_divergence: 1.0`) are in amino-acid units and must be recalibrated.

## 2026-10-08: ingest

Replaced bac120's genome download and GTDB-Tk extraction with an NCBI nuccore rbcL ingest.

**Snapshot `2026-10-09` (UTC):**
- 332,600 records; 332,560 archived in 1,105 validated batches (5.8 GB gzipped, read-only);
- 40 records over 2 Mb skipped, mostly nuclear chromosomes carrying plastid insertions.

**Bugs the full run exposed after the pilot passed** (each fixed and tested):
- a comments-only local `config.yaml` (null);
- Snakemake `:q` dropping empty arguments;
- ESummary returning 9,999 per 10,000 page;
- WGS master records with `rc` LOCUS lines.

**Resume:** proven twice, once in the pilot (kill after 3 batches) and once in production
(47 batches reused after a deliberate stop).

**Pilot:** 27 hand-picked accessions, 27/27 expected outcomes. Every extracted CDS matched
NCBI's `fasta_cds_na` (3 differ only by the `codon_start` offset the raw FASTA keeps).

**Tiers:** 72,443 core, 39,449 near-complete, 198,310 partial, 16,281 excluded.
- 14,553 RefSeq technical duplicates.
- 206 taxids are deleted in NCBI Taxonomy yet still referenced by records (288 candidates,
  134 tree tips unlabelled).

**Tree input** (user choice: core + near-complete, one per distinct sequence × species,
longer contained sequences preferred):
- 62,335 tips from 46,543 species;
- 4,367 near-complete tips were folded into longer same-species tips.
