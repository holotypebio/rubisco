# rubisco development notes

Internal notes for Claude Code sessions. User docs: `README.md`, `ingest/README.md`,
`phylogenetic/README.md`. Episodic history goes in `DIARY.md`, newest first. Keep this file
under ~150 lines: invariants, traps and measured constants only.

## START HERE

| layer | state (2026-11-22) |
|---|---|
| snapshot | `2026-10-09` (UTC): 332,600 records, 332,560 archived in `ingest/data/records/` (read-only); record list committed in `ingest/snapshots/2026-10-09/`, replayable with `defaults/replay.yaml` |
| ingest outputs | `ingest/results/`; tree input `results/markers/rbcL/` = 61,415 tips |
| pathway | `ingest/defaults/pathway/` rule tables → `results/traits/pathway.tsv`: 56,750 C3 / 1,832 C4 / 1,071 CAM / 35 C3-C4 / 1,727 blank (31 suspect) of 61,415 tips |
| phylogeny | full tree `phylogenetic/results/rbcL/auspice_full.json`, 61,193 tips (222 excluded), IQ-TREE `-g` 36 splits, 492 codons (codon 1 = spinach Met1), `validate.ok`; `pathway` on every node, 65 C4 origins vs 51 sampled Sage lineages, 7 C4→C3 one-tip reversals (`qc/pathway_summary.json`). Tree from 2026-10-13; re-exported 2026-11-20 with new metadata only (tree, root sequence and pathway summary identical) |
| final tree | `phylogenetic/auspice/rubisco-nt-full_rbcL.json` (rule `tip_cap`, 2026-11-22): at most 4 leaf children per node, 53,934 tips, 91,638 nodes, sha256 `f0ed154e…`. pinion pins it as `tree_rbcL` and builds its corpus from it unchanged |
| environment | conda env `rubisco` (`environment.yml`); run every workflow and test in it |
| remote | `origin` = github.com/holotypebio/rubisco (private; the pinion manuscript links to it). Never push without asking |
| published | `nextstrain.org/groups/holotypebio/rubisco-nt-full/rbcL`: the full tree was uploaded 2026-11-20; the final tree replaces it at the same path. Republish from `phylogenetic/`: `nextstrain remote upload nextstrain.org/groups/holotypebio/ auspice/rubisco-nt-full_rbcL.json` |

Origin: a copy of bac120 (baseline `9ab8e23`); its history and nt-full notes live in
`~/Documents/src/bac120`. Its operational notes (S3, Nextstrain groups, odb) aren't rubisco state.

## Running

- `conda activate rubisco`, or prefix `PATH=/opt/homebrew/Caskroom/miniconda/base/envs/rubisco/bin:$PATH`.
- `cd ingest && snakemake --cores 10 --rerun-triggers mtime`, and the same in `phylogenetic/`.
- Pilots: `snakemake --cores 10 --directory pilot --configfile defaults/pilot.yaml`.
  ⚠ `--configfile` takes several values, so put any explicit target **before** it.
- Tests: `pytest` from the repo root runs both suites.
- Display settings (title, maintainers, `build_url`, colorings, filters) live only in
  `defaults/auspice_config.json` and `description.md`; editing them reruns export → pathway_qc (~1 min).
- ⚠ **Launch as `env -u BASH_ENV snakemake --snakefile /abs/Snakefile --directory /abs/dir`.**
  Sessions export `BASH_ENV=~/.bashrc`, putting Homebrew first in rule shells (Biopython 1.87, a
  broken iqtree3 3.0.1); a background `cd <dir> && snakemake` twice ran from the repo root.
- Watch long runs with Monitor on the log; poll by PID, never `pgrep -f`/`pkill -f` (they match
  the watcher). No GNU `timeout` on macOS: the Snakefiles use `perl -e 'alarm shift; exec @ARGV'`.

## Invariants

- **The snapshot is frozen.**
  - `search` outputs are `protected()`, and `ncbi_search.py` refuses to overwrite `search.json`.
  - Batch files in `ingest/data/records/` are read-only, sha256-checked on every resume, and
    deliberately **not** declared Snakemake outputs: Snakemake deletes declared outputs before
    a rerun.
  - A new snapshot means a new working directory. Never delete `ingest/data/`. Copy its
    `record-accessions.txt`, `search.json` and `unresolved.tsv` into `ingest/snapshots/<id>/`.
  - Accession.version pins the sequence but not the annotation (NCBI edits records without
    bumping the version), so the archived bytes are the authority. NCBI still serves
    superseded versions: a 307-record replay matched every sequence and 306/307 records byte for byte.
- **Candidate IDs** are `{accession.version}_cds{feature_index}`, Newick-safe. Never `:`.
- **Names follow the substitutions repo.** File `rubisco-nt-full_rbcL.json` = Nextstrain
  `groups/holotypebio/rubisco-nt-full/rbcL`; analysis key **`rubisco-nt-full-rbcL`** namespaces
  `node_id = sha256(analysis|name)` in pinion's corpus, S3 keys and figure data. Rename neither.
  Node names recur across rebuilds while sequences change, so invalidate any cache wholesale.
- **`div` is in nucleotide substitutions/site** (median root-to-tip ≈ 3.1), unlike bac120's
  amino-acid trees. Recalibrate downstream divergence thresholds before reusing bac120 configs.
- **Annotations ride a sidecar, never the core.** ingest `export` writes core marker metadata
  to `results/processed/marker-metadata.tsv`; `marker_metadata` appends `results/traits/pathway.tsv`.
  phylogenetic `select` reads ingest metadata as `ancient()`, and `tip_metadata` refreshes the
  annotation columns and fails on any core drift. So curation reruns only the trait rules (~10 min),
  never the tree; a core change still rebuilds because `export` rewrites `sequences.fasta`.
  Ingest has no pathway config key: any new config section changes `search`'s `config_json` param.
- **The phylogenetic validator is the gate.** Nothing downstream should read a JSON without
  `results/rbcL/validate.ok`. It rebuilds every node from the root plus mutations, compares
  internal nodes with the reconstruction and tips with their aligned rows, and scores parents
  the way the substitutions pipeline does.

## Traps found in this repo

**NCBI**
- **EFetch returns HTTP 200 with incomplete data.** It silently drops IDs it can't serve,
  returns a duplicated ID twice, and reports errors as letter-spaced text
  (`F a i l e d  t o  u n d e r s t a n d`). Completeness only comes from parsing the records
  and reconciling VERSIONs against the request.
- **ESummary returns 9,999 records when asked for 10,000** (XML v2; JSON caps at 500): page at
  5,000; a short page is a failure.
- **WGS master records** have LOCUS lines like `14 rc` and no sequence; they yield no candidate.
- **NCBI asks for large jobs off-peak:** weekends, or 9 pm–5 am ET.

**Snakemake and YAML**
- `{x:q}` renders an empty string as **nothing**, leaving the flag without a value. Use
  `--opt={x:q}` for possibly-empty params.
- A comments-only `config.yaml` loads as null and Snakemake rejects it; keep `{}` in it.

**Annotations**
- Plastome annotators often start rbcL at an upstream ATG (`MSCREGL…`); untrimmed it toggled
  across the tree (10% of ancestors, residue numbers +7). Extraction trims to the Met aligned
  with spinach Met1 (`n_term_trimmed`: 14,679 of 14,709; no Met in the other 30).
- The C-terminal length varies naturally: 475–486+ aa, so tails are never masked.
- Frameshifting read errors pass every gate (no stop, ×3) and fake substitution bursts that pull
  tips together. Reviewed spans in `defaults/sequence-masks.tsv` (from `flag_read_errors.py`)
  become N. One submission can own a genus's consensus (KC16/KF16 grasses), so confirmed spans
  are copied to base-identical reads.

**Tools**
- Biopython `root_with_outgroup` mis-sets edge lengths (outgroup a child of the old root);
  `root_tree.py` reroots itself. TreeTime omits `[&mutations]` on some unchanged nodes, so
  mutations come from parent/child sequence diffs, not nexus parsing.
- VeryFastTree: single precision floors branch lengths at ~5.6e-4 (pass `-double-precision`), and
  4.0.5 **silently ignores `-constraints`** (same lnL either way). FastTree only penalises them.
- IQ-TREE `-g` (~4 h, ~12 GB at 61k tips) needs a bifurcating start that satisfies the constraints
  (its parsimony start stalled; `constrain_tree.py` makes one). It writes unresolved branches at
  its 1e-6 floor, as are 14 of 38 constraint edges (< 3e-6: no rbcL signal), so `root` collapses
  at the floor but keeps constraint edges. NCBI tribes lag the literature (*Jansenella* is still
  Arundinelleae): constraint rows move such genera out with `-Genus`.

**Pathway labels**
- augur traits treats only `?` as missing; a blank or `unknown` becomes a state, and export drops
  `unknown`. `tip_metadata` writes `?`.
- Mugration with frequencies fitted to the tips (C3 0.94, C4 0.01) made C4 losses ~90x cheaper than
  gains: C4 at the crown of grasses and the BOP clade as a 586-tip reversal. Weights are fixed equal.
- NCBI synonyms above species widen rules ("Kali" is all of *Salsola*); only `curated.tsv` may
  resolve them. Spelling variants look like absences (*Guilleminia*/*Guilleminea*): fuzzy-check NCBI
  before acknowledging a source row as `absent`.
- δ13C cannot separate C2 from C3: isotope tables give C3-like; Lundgren & Christin C3-C4 overrides.
- Single-tip transitions are often bad data (misidentified, contaminated, swapped plastome labels,
  bad read ends): after a build run `flag_pathway_tips.py`; reviewed `blank` rows become `suspect`
  accessions in `curated.tsv`. Read a source's evidence, not just its pathway column.

## Phylogenetic semantics (each measured; detail in DIARY.md)

- **Tree from codons, not proteins:** 47% of tips share an exact protein with another tip.
- **The dataset is the final tree; QC reads the full tree.** `tip_cap` caps each node at 4 leaf
  children (`prune_tree.py --max-per-parent 4`, chosen by name; internal children always kept).
  `validate`, `pathway_qc` and the tip reviews (`flag_tips.py`, `flag_pathway_tips.py`) read
  `results/rbcL/auspice_full.json`. Never change the cap: pinion's corpus is byte-pinned to it.
- **Rooting:** on the edge that best separates the NCBI phyla Chlorophyta and Streptophyta.
  Prasinodermophyta and unassigned tips are neutral. The rule fails above
  `max_misplaced_frac`; there is no silent midpoint fallback.
- **Terminal gaps** (`ancestral.overhangs: completeness`): N only at ends ingest marks
  partial; a real gap past an annotated start or stop. Tips are diffed against that ASR
  input, so their unobserved ends take the parent's bases (full-length CDS for models).
  - All-gap lost 39–77% of terminal codons at internal nodes; all-missing imputed tails and
    stitched stops into 11% of internal nodes. Now 0.06% unscoreable.
- **Codon harmonisation:** any internal-node codon that is part gap becomes `---`. Data is
  lost, never invented.
- **Floor:** 0.1% occupancy (2% would delete insertions private to clades under 1,247 tips).
- **FAMSA sprawl:** FAMSA spreads blocks of a few sequences over ~33,000 sparse columns.
  - The floor drops them (551 tips lose > 20 codons; they show as internal gaps at tips).
    Kept columns align correctly: identity to spinach matches pairwise, median diff 0.000.
  - The protein and codon alignments are `temp()` because they reach ~8 GB.
- **Exclusions:** `scripts/flag_tips.py` proposes `defaults/exclude.txt`: tips misplaced across
  the root, and land-plant tips with a terminal branch > 0.5 (long-branch algae are biology).
  Apply once per snapshot: rebuilds nudge borderline tips over 0.5 (2026-10-09: 2 at 0.50–0.52,
  reviewed and kept, to avoid threshold creep).

## Measurement discipline (carried over from bac120, still binding)

- Quote every rate with its denominator, and say which unit is being counted (tips, records,
  codons, nodes).
- A new number that disagrees with an established one is a bug in the new number until shown
  otherwise.
- Confirm what a field means (per-batch vs cumulative, raw vs gzipped) before deriving a rate.
- Verify a result by reading it back, not by an exit code. Pilots can hide scale effects: the
  overhang defect appeared only at 62k tips.

## Repo etiquette

- Commit per logical step, ending with the `Co-Authored-By` line. Never push or open PRs
  without asking.
- Keep `README.md`, the workflow READMEs and this file in sync when behaviour changes. When an
  entry here is superseded, edit it in place.
