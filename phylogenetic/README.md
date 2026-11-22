# Phylogenetic: rbcL nt-full build

Builds one codon-aware Auspice dataset of green-plant rbcL from the ingest output
(`../ingest/results/markers/rbcL/`). It is the rubisco equivalent of the bac120 **nt-full**
datasets: a codon alignment built through proteins, a tree, and an ancestral nucleotide
reconstruction whose branch mutations stay in frame.

## Run

Everything runs in the `rubisco` conda environment (`../environment.yml`), which provides famsa,
VeryFastTree, IQ-TREE, augur, treetime and snakemake:

```bash
conda activate rubisco
cd phylogenetic

# Pilot: a clade-stratified subsample, in its own working directory
snakemake --cores 10 --directory pilot --configfile defaults/pilot.yaml

# Full build (~4.5 h and ~12 GB RAM for ~61k tips on 10 cores, mostly IQ-TREE)
snakemake --cores 10 --rerun-triggers mtime

# Unit tests for both workflows, from the repo root
cd .. && pytest
```

## Workflow

| rule | what it does |
|---|---|
| `select` | `augur filter`: the ingest marker set minus `defaults/exclude.txt` (the pilot adds a stratified subsample) |
| `translate` | `scripts/translate_markers.py`: table 11; every non-standard residue becomes X |
| `align` | FAMSA protein alignment |
| `backtranslate` | `scripts/fullcds/pal2nal.py`, strict: IDs, lengths and translations must all agree; gaps are whole codons |
| `floor` | `scripts/fullcds/trim_floor.py`: keeps columns occupied by ≥ max(15, ⌈0.1%·n⌉) sequences, whole codons at a time, and reports losses per clade |
| `column_map` | `scripts/column_map.py`: maps each final codon column to spinach `NP_054944.1` residue numbers |
| `constraints` | `scripts/build_constraints.py`: literature backbone splits (`defaults/constraints.tsv`) from each tip's NCBI lineage, as an IQ-TREE constraint tree (`constraints.nwk`) and a per-tip 1/0/- table for review |
| `unconstrained_tree` | VeryFastTree `-nt -gtr -gamma -double-precision` on the codon alignment: the search's starting point |
| `start_tree` | `scripts/constrain_tree.py`: contracts edges that conflict with a constraint split, inserts the splits, resolves polytomies at random (seeded) |
| `tree` | IQ-TREE 3 `-m GTR+F+G4 -fast -g constraints.nwk -t tree_start.nwk` on the codon alignment (~4 h, ~12 GB at 61k tips) |
| `check_constraints` | `scripts/constrain_tree.py --check`: fails unless the tree contains every constraint split |
| `root` | `scripts/root_tree.py`: collapses internal branches ≤ 1e-6 (IQ-TREE's floor) except constraint splits, then roots on the edge that best separates Chlorophyta from Streptophyta |
| `refine` | `augur refine --keep-root`: names internal nodes (`NODE_%07d`) and records branch lengths |
| `mask_overhangs` | `scripts/mask_overhangs.py`: a tip's terminal gaps become missing data (N) only at ends where its CDS is partial; at complete ends they stay real gaps |
| `ancestral` | `treetime ancestral --keep-overhangs` (joint ML, GTR inferred) on that alignment |
| `node_data` | `scripts/sequences_to_node_data.py`: makes internal-node codons whole gaps or whole bases, and computes mutations by diffing parent/child sequences |
| `traits` | clade reconstruction for colouring internal branches. The clade and pathway colors are fixed scales in `defaults/auspice_config.json` that match the pinion manuscript's figures |
| `tip_metadata` | `scripts/tip_metadata.py`: the tree's tips with the current ingest metadata. It refreshes the annotation columns (`annotations.columns`), turns blank traits into `?`, and fails if any core column has drifted from ingest (a stale `select`) |
| `traits_pathway` | `augur traits --confidence --weights defaults/pathway_weights.tsv` on `pathway`: ancestral photosynthetic pathway (C3 / C4 / C3-C4 / CAM), equilibrium frequencies fixed equal |
| `export` | `augur export v2 --include-root-sequence-inline --skip-validation --minify-json` |
| `annotate` | `scripts/annotate_auspice.py` (copied from odb): derives amino-acid mutations from the nucleotide reconstruction and adds the CDS `rbcL` in nucleotide coordinates: the full tree, `results/rbcL/auspice_full.json` |
| `validate` | `scripts/validate_auspice.py`: end-to-end checks (below) |
| `pathway_qc` | `scripts/pathway_transitions.py`: every branch where the reconstructed pathway changes, and C4 origins against the labelled lineages (`qc/pathway_transitions.tsv`, `qc/pathway_summary.json`) |
| `tip_cap` | `scripts/prune_tree.py --max-per-parent 4` on the validated full tree: each node keeps at most 4 leaf children, chosen by name (internal children are always kept), so large polytomies don't dominate the substitutions drawn from the tree. Writes the dataset, then `augur validate export-v2`. 61,193 → 53,934 tips (`qc/tip_cap.txt`) |

## Photosynthetic pathway

Ingest labels each tip C3, C4, C3-C4 or CAM, or leaves it blank, from literature rule tables
(`../ingest/defaults/pathway/README.md`). Here `traits_pathway` reconstructs the trait at every
node with TreeTime's mugration model.

**Equal equilibrium frequencies.** The mugration model runs with `--weights` fixing all four
states at 0.25.
- **Fitted to the tips** (C3 0.94, C4 0.01), it made losses of C4 about 90× cheaper than gains.
  The result was 47 C4 origins and 60 C4→C3 reversals: C4 sat at the base of crown grasses,
  and the whole BOP clade (586 tips) appeared as a "reversal".
- **With equal weights** the same tree gives 68 origins and 25 reversals, the largest 16 tips.
  This matches the literature's many independent origins with rare reversals.
- **Blank tips** become `?` (missing) and receive an imputed state. Their `pathway_basis` is
  `unresolved`.
- **Observed tips** keep their label; `validate` checks this.
- **Auspice output:** `pathway` is a coloring and a filter, and `pathway_basis` and
  `pathway_lineage` appear in the tip panel. All six `pathway*` columns stay in ingest's
  metadata.tsv.

**Curating without rebuilding the tree.** `select` reads ingest's metadata.tsv as
`ancient()`, so a change to annotation columns alone reruns `tip_metadata` through
`pathway_qc` (a few minutes) and never the alignment, tree or ancestral reconstruction.
- A core ingest change still rebuilds, because ingest's `export` always rewrites
  `sequences.fasta`.
- `tip_metadata` fails if the tree's metadata ever drifts from the current ingest metadata.
- This ancient-input trick relies on that coupling. Rerun `select` explicitly
  (`snakemake -R select`) if the core metadata changes some other way.

`qc/pathway_summary.json` counts transitions and C4 origins against the sampled Sage (2016)
lineages. Ideally each lineage gives one origin. Origins are also split by how their tips were
labelled, because labels at lineage and default level follow NCBI clades and partly build in
that agreement.

**The Andropogonodae state is fragile, and is left as reconstructed.** On the constrained tree
the core panicoids and Paniceae are C3, and MPC, Anthephorinae and Neurachninae are separate C4
origins. The state of Andropogonodae (Paspaleae + Andropogoneae + Arundinelleae) has flipped
between constrained builds:
- **First build** (20 splits): C4 (1.00), one origin covering the whole clade, with C3
  reversals in Paspaleae of 19 tips (Otachyriinae with the C3 Arthropogoninae genera) and 10
  tips (the *Ichnanthus* group).
- **After moving *Jansenella* and collapsing the floor branches:** C3 (0.97).
- **Current build** (36 splits; *Reynaudia* placed as sister to the rest of Paspaleae): C3
  (0.96). Andropogoneae + Arundinelleae, the *Paspalum* clade, the *Mesosetum* clade,
  *Axonopus*, *Anthaenantia* and *Reynaudia* are separate origins, and Paspaleae has no C4→C3
  reversal.

The literature is divided on this node too:
- **Morrone et al. 2012** (*Cladistics* 28:333): the clade optimises to C4 with *Reynaudia*
  included and to C3 without it.
- **Sage 2016** counts *Paspalum*, *Axonopus*, *Anthaenantia* and three Arthropogoninae clades as
  separate origins, as the current build does.
- **Huang et al. 2022** (*Mol Plant* 15:755, nuclear genes) reportedly infer a C4 ancestor for
  Paspaleae, with a C3 reversion in *Ichnanthus*.

Analyses of C3→C4 transitions should treat the Andropogonodae and Paspaleae origins as
uncertain: small changes to the tree or the tip set flip them.

**Three origins still merge Sage lineages** (2026-10-13 build). Each involves free tips, or a
pair of clades that no split separates:
- free *Panicum* s.s. (MPC) sits beside Anthephorinae (70 tips);
- free *Ofaiston* (Caroxyloneae) joins *Noaea* and *Salsola rosacea* (3 tips);
- *Oncorachis* sits inside the *Coleataenia* clade (5 tips).

**Seven C4→C3 reversals remain, each a single tip:**
- *Euploca nigricans*: Frohlich et al. 2022 call it "a clear candidate for reversion" (its sister
  group and the next outgroup are C4);
- the C3 *Alloteropsis semialata* population;
- *Kelleronia*, *Nematopoa*, *Porophyllum*, *Acritochaete* and *Urochloa comorense* (C3 in
  Osborne 2014 as *Panicum comorense*). These are C3 tips that rbcL places inside or beside C4
  relatives.

## Departures from the bac120 nt-full recipe

- **The tree comes from codons, not proteins.** rbcL is far less divergent than the bac120
  genes: 47% of tips share an exact protein with another tip. As a result, `div` is in
  nucleotide substitutions per site.
- **The tree is rooted deliberately.** bac120 kept whatever root the tree builder produced.
  Here, misplaced tips go to `qc/misplaced_tips.tsv`, and the rule fails if they exceed
  `root.max_misplaced_frac`.
- **A constrained maximum-likelihood tree.** rbcL alone resolves the Panicoideae backbone
  against every published plastid phylogeny (C3 Paniceae nested inside the C4 MPC clade), and
  the pathway reconstruction then needed a C4 backbone with C4->C3 reversals of 170 and 47 tips.
  `defaults/constraints.tsv` lists backbone splits from published phylogenies, plastid where
  possible, and IQ-TREE searches within them:
  - **26 in Panicoideae:** Saarela et al. 2018, Washburn et al. 2015, Besnard et al. 2013,
    Welker et al. 2020, Bianconi et al. 2020, Teisher et al. 2017. Within Paspaleae: Scataglini
    et al. 2014, Acosta et al. 2014, and the GPWG III 2024 plastome tree. NCBI's Paspalinae
    *Anthenantia* is in Otachyriinae, and its *Baptorhachis* is in Anthephorinae (free);
  - **7 in Chenopodiaceae:** Kadereit et al. 2012, Schüssler et al. 2017, Wen et al. 2010.
    The rbcL tree nested Camphorosmoideae inside Salsoloideae, merging four C4 lineages into one
    origin followed by C3 reversals;
  - **3 in Cyperaceae tribe Abildgaardieae:** Christin et al. 2008, Larridon et al. 2021. C3
    genera separate C4 *Bulbostylis* from C4 *Fimbristylis* + *Abildgaardia*.
  - VeryFastTree 4.0.5 accepts `-constraints` but ignores them (identical likelihood with and
    without), and FastTree enforces them only as a penalty.
  - On 2026-10-12 the constrained IQ-TREE tree scored higher under the same fixed GTR+F+G4 model
    than the unconstrained VeryFastTree tree with its branch lengths re-fitted.
  - Tips whose NCBI classification can't place them in every split's scope (a Paniceae genus
    with no subtribe) are left free, as are genera that straddle the constrained groups:
    *Panicum*, NCBI's broad *Salsola* (*Kali*, Salsoleae s.s. and Caroxyloneae species).
  - A genus named in a row is placed even when NCBI gives it no tribe or subtribe. Examples:
    *Reynaudia*, sister to the rest of Paspaleae; *Chandrasekharania*, with *Jansenella*; and
    *Alloeochaete* + *Dichaetaria*, at the base of Panicoideae.
  - Constraints force misidentified tips into their labelled clade, so suspect reads are
    excluded or freed first. The 2026-10-13 review found 13 behind merged C4 origins.
  - NCBI still files *Jansenella* in Arundinelleae. Welker et al. 2020 and Soreng et al. 2022
    place it with *Chandrasekharania* in Jansenelleae, outside Andropogoneae + Arundinelleae, so
    those two splits list it as `-Jansenella`.
  - rbcL carries almost no signal for many splits. The first build gave 13 of its 20 constraint
    edges lengths under 3e-6; the 36-split build gave 14 of the 38 edges that carry a split.
    IQ-TREE writes unresolved branches at its 1e-6 floor; `root` collapses those into
    polytomies (23,488 in the 2026-10-13 build) but keeps the constraint edges (3).
- **Double precision.** Single-precision VeryFastTree floors branch lengths at about 5.6e-4,
  so near-zero branches can't be told apart from one-substitution branches.
- **A 0.1% floor instead of 2%.** At 62k tips, 2% would delete every insertion private to a
  clade smaller than 1,247 sequences.
- **Strict back-translation.** A mismatch between protein and CDS is fatal; odb padded with N
  and skipped missing IDs.
- **Terminal gaps by end completeness.** bac120 ran `--keep-overhangs`, making every
  terminal gap a gap state. Here the choice only affects internal nodes; tips are handled
  separately (below):
  - **all gaps (bac120):** only 23–61% of terminal codons were scoreable at internal nodes
    in the 2,000-tip pilot;
  - **all missing:** imputed C-terminal tails and upstream-start extensions into ancestors.
    Codon-blind reconstruction then stitched chimeric codons there, and 11% of internal
    nodes in the full build had an internal stop.

  The default (`ancestral.overhangs: completeness`) writes N only at ends that ingest marks
  partial. At ends where the CDS starts or stops, the gap is real (the protein is absent).
- **Tips' unobserved ends are imputed.** Tip mutations are computed against each tip's row of
  that ASR input (`aligned_for_asr.fasta`), so N produces no token. Where a tip was not
  sequenced, it carries its parent's reconstructed bases: the maximum-likelihood state, and a
  full-length CDS for protein models rather than an apparently truncated one.
  - Real gaps past an annotated start or stop still rebuild exactly.
  - Before this, unobserved ends were written as gaps: 849,799 codon-level "changes to gap"
    on tip branches, which `build_substitutions` dropped as indels but Auspice displayed.
  - The validator checks tips against the same ASR input.
- **Codon-harmonised node data.** TreeTime treats a gap as a fifth state independently in
  each column. In the pilot, the root came out with codons such as `GG-` next to the gene
  ends. Any internal-node codon that is part gap becomes `---` (data is lost, never invented),
  and mutations are recomputed from sequences rather than parsed from nexus comments.

## Validation (`results/rbcL/qc/validate.json`; failure means no `validate.ok`)

**Format**
- `root_sequence.nuc` is a multiple of 3; the CDS spans 1..L on the + strand.
- Node names are unique; `div` is on every node; tokens match `[ACGT-]\d+[ACGT-]`.

**Round-trip**
- Every node is rebuilt from the root plus mutations, and each token's ref base must equal
  the parent's base.
- Internal nodes must equal the harmonised reconstruction.
- Tips must equal their aligned rows wherever the row is unambiguous.

**Downstream usability**
- Scoreability is computed exactly as the substitutions pipeline does it: all-ACGT codons
  only, one terminal stop stripped, and an internal stop makes the node unscoreable.
- The root must have no partly-gapped codon.

**Also reported:** terminal-codon scoreability per clade, and the raw and gzipped JSON size
(using the Nextstrain CLI's compressor settings).

## Outputs

| path | contents |
|---|---|
| `auspice/rubisco-nt-full_rbcL.json` | the dataset: the final tree, with at most 4 leaf children per node (`tip_cap`). The file name is Nextstrain-style: `_` maps to `/`, giving `…/rubisco-nt-full/rbcL`. Its analysis key downstream (pinion) is `rubisco-nt-full-rbcL`. That key namespaces node ids, so never rename it |
| `results/rbcL/auspice_full.json` | the full tree, every tip: what `validate`, `pathway_qc` and the tip reviews read |
| `results/rbcL/aligned.fasta` | the floored codon alignment (tips) |
| `results/rbcL/column_map.tsv` | codon column → spinach residue number and occupancy |
| `results/rbcL/tree.nwk`, `branch_lengths.json` | named, rooted tree |
| `results/rbcL/ancestral_harmonised.fasta` | the reconstructed internal-node sequences |
| `results/rbcL/qc/` | `floor_by_clade.tsv`, `rooting.json`, `misplaced_tips.tsv`, `mask_overhangs.json`, `node_data.json`, `annotate.json`, `validate.json` |

## Excluding tips between builds

`defaults/exclude.txt` is reviewed, not automatic. After a build, run:

```bash
python3 scripts/flag_tips.py --auspice results/rbcL/auspice_full.json \
    --misplaced results/rbcL/qc/misplaced_tips.tsv --metadata results/rbcL/input/metadata.tsv \
    --output results/rbcL/qc/flagged_tips.tsv --write-exclude defaults/exclude.txt
```

It flags for exclusion:
- tips placed on the wrong side of the Chlorophyta/Streptophyta root, which suggests
  misidentification, contamination or extreme long-branch attraction;
- land-plant tips with a terminal branch over 0.5 substitutions per site. rbcL evolves slowly
  in land plants, so a branch that long suggests sequencing error, a pseudogene or a
  misidentified sample.

Long-branch algae are reported but kept: they come from fast-evolving, sparsely sampled
lineages. Review the diff to `exclude.txt` and rebuild once.

For the 2026-10-09 snapshot the review excluded 17 tips: 4 misplaced and 13 land plants. The
rebuild had no misplaced tips. A second pass flagged two land plants just over the threshold,
*Pogonatum japonicum* at 0.517 and *Selaginella chuweimingii* at 0.501. Both were kept:
re-applying the rule after every rebuild only nudges more borderline tips across it.

A 2026-10-12 review appended three more sections, each entry carrying its evidence:
- **13 chimeric reads:** the 5′ and 3′ halves each match different families almost exactly,
  while nothing comes within 1% of the whole read. For example, *Sporobolus aculeatus*
  MF114360 is *Sporobolus* for its first ~580 nt and identical to *Avena* after that.
- **149 misidentified or contaminated specimens:** the whole read is within 0.4% of another
  family, while the specimen's own genus sits elsewhere, ≥ 1.2% and ≥ 3× farther.
- **30 more by the same rule, one rank down:** within 0–3 nt of another subfamily of their own
  family, 16–68 nt from their own genus. Examples: *Ctenium* (Chloridoideae) OR161887 is
  identical to *Mesosetum* (Panicoideae); *Isachne globosa* KF163802 is identical to
  *Panicum bisulcatum*. Two pairs look like swapped labels: *Suaeda* and
  *Halogeton*, *Zantedeschia* and *Epipremnum*.

The review flagged tips whose local clade (≥ 6 other tips) holds nothing from their family or
genus, then compared each tip's whole read and halves with every tip. `--write-exclude`
rewrites the whole file, so carry these sections over.

## Reviewing pathway labels between curation rounds

Some single-tip pathway "transitions" are data artifacts, not biology: a sequence from another
genus, or a bad read end that misplaces the tip. After a build, run:

```bash
python3 scripts/flag_pathway_tips.py --auspice results/rbcL/auspice_full.json \
    --transitions results/rbcL/qc/pathway_transitions.tsv \
    --tip-metadata results/rbcL/tip_metadata.tsv --alignment results/rbcL/aligned.fasta \
    --taxdump ../ingest/data/taxonomy/new_taxdump.tar.gz \
    --output results/rbcL/qc/pathway_flags.tsv --write-curated results/rbcL/qc/pathway_suspects.tsv
```

It examines every tip in a transition of up to 5 tips. Each is compared with its nearby tips
of the conflicting state and with its own genus everywhere, by p-distance on the codon
alignment and by NCBI lineage.

**Action `blank`** is proposed when:
- the sequence sits with another genus: within 0.3% of a conflicting relative, yet at least
  1% and 3× farther from each of at least 3 congeners;
- it is within 0.3% of a different subfamily, family or order;
- it is within 0.6% of a conflicting relative, yet at least 1% and 3× farther from every other
  tip of its own species (two specimens that far apart cannot both be right);
- it is at least 5% from each of at least 3 congeners;
- 6 or more of its differences from its closest relative fall in one 30-nt window, holding at
  least half of all its differences.

**Action `review`** marks near-identical sequences with different labels. rbcL often cannot
separate close C3 and C4, or C3 and CAM, relatives (*Tillandsia*, *Cyperus*, Salsoleae).
Those labels stay as sourced.

Paste reviewed `blank` rows into `../ingest/defaults/pathway/rules/curated.tsv` and rerun both
workflows; the tree is not rebuilt. The 2026-10-12 review examined 256 tips: 24 blank,
105 review, 127 keep. On the 2026-10-13 tree it examined 214: 3 blank (all by the species test),
88 review, 123 keep. Six more labels were withheld by hand, and *Volkiella* (*Cyperus distichus*)
became `variable` (its source's own records conflict); after that, 209 tips, 0 blank.

The bac120 investigation history behind this recipe (`DEFECTS_ABC.md`,
`NT_FULL_FRAME_NOTES.md`, `AUSPICE_ANNOTATION_NOTES.md`) is in the bac120 repo, under
`phylogenetic/docs/`.
