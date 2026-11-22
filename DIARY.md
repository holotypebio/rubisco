# rubisco diary

What happened, newest first. Invariants and traps distilled from these entries live in
`CLAUDE.md`. bac120's diary is in `~/Documents/src/bac120/DIARY.md`.

---

## 2026-11-22: the dataset becomes the final tree

**Why.** The pinion manuscript's Methods put the cap of 4 leaf children per node in the rbcL phylogeny
section, before `## Substitutions`. That step ran in pinion's substitutions stage. It now runs here, so
pinion's stage starts from a finished tree.

**What changed.**
- `annotate` writes the full tree to `results/rbcL/auspice_full.json`.
- `validate` and `pathway_qc` read the full tree, so their numbers are unchanged.
- A new rule, `tip_cap` (`scripts/prune_tree.py`, copied from pinion with its tests; config `tip_cap.max_per_parent`
  4), writes the dataset `auspice/rubisco-nt-full_rbcL.json`, schema-validated.
- No rebuild: the 2026-11-20 export was moved to `results/rbcL/auspice_full.json` and only `tip_cap` ran.

**Measured.**
- 61,193 → 53,934 tips; 7,259 leaves capped, none cut otherwise; 91,638 nodes.
- sha256 `f0ed154e…`, 55,599,148 bytes.
- It equals pinion's 2026-10-13 capped intermediate (`bb130c2e…`) in version, tree and root sequence. Only display
  `meta` differs, from the 2026-11-20 re-export.
- **In pinion:**
  - its stage, now without pruning, gives the byte-identical corpus (`ab0cbc39…`), branch tables and split from
    this tree;
  - the labeled tree differs only in `meta` and was re-pinned;
  - the narrow MLM corpus and the uncapped scoring corpus are unchanged.

**Next.** The user uploads the final tree to Nextstrain at the same path, replacing the full tree.

## 2026-10-13: label pass on the final tree

**Question.** With the topology accepted as final, the remaining one-tip transitions were
reviewed. The user flagged *Cyperus lecontei*, *C. surinamensis* and *C. distichus* (C3 inside
C4 *Cyperus*), and *Euploca nigricans* and *Heliotropium longiflorum* (C3 inside C4 *Euploca*).

**A new check: specimens far from their own species.** `flag_pathway_tips.py` gained
`misidentified_species`. A tip in a transition is blanked when it is within 0.6% of a relative
of the other state, yet at least 1% and 3× farther from every other tip of its species. On 214
tips it flagged 3, the same 3 found by hand, and nothing else:
- *Cyperus papyrus* MZ895088 (plastome): 3 nt from C3 *C. tenuispica*, 29–30 nt from both other
  *C. papyrus*.
- *Cyperus surinamensis* PV608506 (plastome): 1 nt from C4 *C. exaltatus*, 16 nt from KJ773434.
  KJ773434 sits with C3 *Cyperus*, as Bruhl & Wilson (anatomy and δ13C −28.3‰) say it should.
  Both misplaced *Cyperus* plastomes come from one lab (Niu, Yulin).
- *Euploca strigosa* OQ799910 (plastome): 7 nt from C3 *Heliotropium europaeum*, 48 nt from
  Frohlich's own *E. strigosa*.

**Withheld by hand** (`suspect` rows, "reviewed by hand"):
- *Heliotropium longiflorum* OQ756159 (plastome) is 4 nt from C4 *E. strigosa* and 36 nt or more
  from *Heliotropium* outside *Euploca*. It has the same submitter as OQ799910 (Alawfi, 6 days
  apart), and each sits where the other's name belongs: the labels are probably swapped. Just
  over the 0.3% genus test (4/1323 nt), and it has no conspecific.
- *Cyperus lecontei* KJ773428: identical to 8 C4 *Cyperus* (*C. rotundus*, *C. esculentus*) and
  13 nt from the nearest C3 *Cyperus*. Its C3 label rests on one anatomy record (Curtiss 5714),
  and its FLAS barcode batch also held the misidentified *Tridens* KJ773957.
- *Xylosalsola arbuscula* ON149843: identical to C3 *Oreosalsola abrotanoides* MW123092, and
  10–11 nt from both other *X. arbuscula*, which match *X. richteri*. It was not in a transition
  itself, but it made *Oreosalsola* and *Caroxylon genistoides* one-tip reversals. Withholding it
  also split the 57-tip Caroxyloneae + Salsoleae origin (confidence 0.54) into separate origins.

***Volkiella* is `variable`.** NCBI's *Cyperus distichus* is *Volkiella disticha*, the name under
which AM999881 was submitted. Bruhl & Wilson 2007 call it C3 from anatomy (Lerman & Raynal 1972;
Mueller 493), but the same row lists a δ13C of −13.6‰ (Volk 1815), a C4 value. Bauters et al.
2014 nest *Volkiella* inside core *Lipocarpha* in C4 *Cyperus*, and both rbcL reads (AM999881 is
from Mueller & Giess 493, apparently the collection Bruhl examined) are 1–2 nt from C4 relatives. The importer reads only the pathway
column, so a source's evidence columns can contradict a label it emits.

***Euploca nigricans* is kept.** Frohlich et al. 2022 (its δ13C −29.1‰, n = 4, is theirs) find
its sister group and the next outgroup C4, reject the alternatives by AU test, and call it
"a clear candidate for reversion".

***Tribulus* labelled.** *T. terrestris* (4 tips) and *T. macropterus* were blank because Sage
marks *Tribulus* mixed. Rudov 2020 (δ13C −13.9‰; −12.5 to −14.8‰) and Wang 2007 (−11.71‰) make
them C4. NCBI's *Tribulopis pentandra* R.Br. is not Rudov's *Tribulus pentandrus* Forssk., so it
stays blank. The 6-tip Zygophyllaceae reversal shrank to *Kelleronia* alone.

**Result** (ingest 30 s, phylogenetic 3 min 40 s; no tree steps):
- labels: C3 56,750 / C4 1,832 / CAM 1,071 / C3-C4 35 / blank 1,727 of 61,415 tips (31
  suspect, 17 variable);
- 65 C4 origins; C4→C3 reversals 13 → 7, all single tips; origins merging lineages 4 → 3;
- `flag_pathway_tips.py` afterwards: 209 tips, 0 blank, 84 review.
- Left as sourced: *Urochloa comorense* LT593962 (C3 in Osborne 2014 as *Panicum comorense*), 6 nt
  from both C3 *Acroceras* and C4 *Brachiaria*; and the four lone C4 *Atriplex* among C3
  congeners, where rbcL barely varies.

## 2026-10-13: constrained IQ-TREE backbones replace VeryFastTree; three builds

**Question.** After the outlier exclusions (next entry), the VeryFastTree rebuild still nested C3
Paniceae inside the C4 MPC clade. The equal-weight reconstruction then needed a C4 panicoid
backbone, with C4→C3 reversals of 170 tips (the *Lecomtella* clade) and 47 tips (*Apochloa*).
Every published plastid phylogeny puts C3 Paniceae outside MPC. The user rejected editing the
topology after the fact and tilting `--weights`, and asked for a builder that honours constraints.

**VeryFastTree ignores constraints.** 4.0.5 accepts `-constraints` and returns the same
log-likelihood with or without them. FastTree only adds a penalty per violated split.

**Constraints** (`defaults/constraints.tsv`, `scripts/build_constraints.py`):
- The first build used 20 Panicoideae splits from Saarela et al. 2018 (250 plastomes), Washburn
  et al. 2015 and Besnard et al. 2013. Each split is defined by NCBI taxa and checked against
  the tip's NCBI lineage.
- Tips that the classification can't place in every split's scope are left free:
  - Paniceae genera with no subtribe;
  - *Panicum*, which NCBI files in Panicinae although the genus is polyphyletic;
  - tips placed outside their NCBI tribe whose identity is in doubt.
- The `-g` tree held 1,002 tips.

**IQ-TREE** (`-g constraints.nwk -t tree_start.nwk -m GTR+F+G4 -fast`):
- `-g` needs a bifurcating start tree that already contains every split. IQ-TREE's own
  constrained parsimony start had not finished stepwise addition after 30 min.
- `constrain_tree.py` therefore edits the VeryFastTree tree as little as possible. In the first
  build it contracted 115 conflicting edges, inserted 18 missing clades and resolved 7,584
  polytomies at random (seed 1).
- Cost: 3 h 38 min to 4 h 08 min wall-clock per build, and 11.8 GB of RAM in the first. CPU
  time was about 1.2× wall-clock, so on average about 1.2 of the 10 threads were busy.
- **Likelihood.** Both trees were scored under one fixed GTR+F+G4 model:
  - VeryFastTree topology: −2,023,531.9;
  - constrained tree (scratch run): −2,020,309.5, which is 3,222 log-units better.

  So the poor backbone came from VeryFastTree's approximate search, not from the data. This was
  not compared with an unconstrained IQ-TREE search. The pipeline lnL values below come from
  different tip sets and are not comparable with each other.

**rbcL has almost no signal on the backbone.** IQ-TREE gives 13 of the 20 constraint edges
lengths under 3e-6 (one substitution is ~7e-4), including the core panicoids, MPC and
Boivinellinae edges.
- IQ-TREE also writes 23,441 unresolved branches at its 1e-6 floor. `root` collapsed only
  branches *below* 1e-6, so the first build kept all 61,235 internal nodes as arbitrary binary
  resolutions.
- `root` now collapses at or below the floor, but keeps constraint edges via `--keep-splits`.

**A misfiled genus.** NCBI still files *Jansenella* in Arundinelleae. The constraints therefore
held it inside Andropogoneae + Arundinelleae, where it formed a 3-tip C3 reversal with free
*Chandrasekharania*. Welker et al. 2020 (plastomes) and Soreng et al. 2022 place both in
Jansenelleae, outside that clade, so two rows now list `-Jansenella`.

**First build** (61,236 tips, before the two fixes above):
- lnL −2,020,300.5; all 20 splits held.
- Pathway: 52 C4 origins against 51 sampled Sage lineages. The VeryFastTree build had 64.
- Reversals: 21 C4→C3; the largest in Panicoideae has 19 tips.
- Panicoideae backbone:
  - core panicoids C3 (1.00), Paniceae C3, Boivinellinae C3;
  - MPC is a C4 origin; Anthephorinae and Neurachninae are separate origins;
  - Andropogonodae is C4, with C3 reversals in Paspaleae: Otachyriinae plus the C3
    Arthropogoninae genera (19 tips), and the *Ichnanthus* group (10 tips).

**Second build** (61,236 tips, with the *Jansenella* and floor fixes):
- lnL −2,020,333.2; 23,436 floor branches collapsed, leaving 37,799 internal nodes.
- **Andropogonodae flipped to C3 (0.97)**, and Andropogoneae + Arundinelleae became its own C4
  origin.
- 59 C4 origins, 18 C4→C3 reversals. The three largest reversals (16, 12 and 10 tips) were all
  Amaranthaceae, and 12 origins merged Sage lineages.
- **Chenopods.** One origin merged Camphorosmeae, Caroxyloneae, Salsoleae s.s. and *Suaeda*
  sect. *Salsina*, followed by C3 reversals. Three causes:
  - 22 *Salsola* tips (mostly C4 *Kali*) and 10 *Bassia* tips were unlabelled (mixed genera);
  - AY270135 *Suaeda altissima* is a partial chimera (3′ half nearer Salsoloideae);
  - rbcL nested Camphorosmoideae inside Salsoloideae.
- **Other merges** came from misidentified reads pulling tips together (e.g. *Tridens* KJ773957,
  Chloridoideae, 1 nt from *Panicum miliaceum*), and from *Thelepogon*, which Sage lists under
  Chloridoideae.

**Folded into the third build** (the user chose to hold the rebuild and fold everything in):
- **13 more exclusions** (222 in all), screened by the same rule as the next entry:
  - behind merged origins: *Tridens* KJ773957, *Coelachyrum* MT447083, *Echinochloa* KC164307,
    *Urochloa* sp. EF125140, *Govenia* AF074175, *Salsola* MZ230595 and ON149855, *S. affinis*
    ON964523;
  - chimeras: *Climacoptera* HM131759 and *Suaeda altissima* AY270135;
  - *Haloxylon* ON929840, *Anabasis* OP712667 and *Suaeda linifolia* HM630106.
- **Curation:**
  - 69 species rules for *Salsola*, *Bassia*, *Suaeda* and *Atriplex*, from 7 new sources
    (Rudov 2020, Kapralov 2012, Wang 2007, Rosnow 2015, Koteyeva 2011, Brignone 2019, Böhnert
    2018). 14 American *Atriplex* are C4 via Brignone 2019.
  - *Thelepogon* got a genus row with lineage Andropogoneae.
  - Ingest rerun (30 s): C3 56,755 / C4 1,830 / CAM 1,071 / C3-C4 35 / blank 1,724 of 61,415
    tips.
- **Constraints: 36 splits, 2,074 constrained tips:**
  - Panicoideae (26): Jansenelleae; *Reynaudia* sister to the rest of Paspaleae; *Alloeochaete*
    + *Dichaetaria*. In Paspaleae, *Anthenantia* moves to Otachyriinae (NCBI has it in
    Paspalinae), and there are three plastome clades: the *Paspalum* clade, *Axonopus* +
    *Streptostachys*, and *Mesosetum* + *Homolepis* (Scataglini 2014, Acosta 2014, GPWG III 2024).
  - Chenopodiaceae (7): Salicornioideae + Suaedoideae, Salsoloideae + Camphorosmoideae,
    Salsoloideae, Camphorosmoideae, Salsoleae s.s., core Caroxyloneae, *Bassia* + *Camphorosma*
    (Kadereit 2012, Schüssler 2017, Wen 2010).
  - Cyperaceae Abildgaardieae (3): the tribe, *Bulbostylis*, and the *Fimbristylis* clade
    (Christin 2008, Larridon 2021).
- **Placed genera.** A genus named in any row is never left free for lacking a tribe or
  subtribe. This is how *Reynaudia*, *Chandrasekharania*, *Alloeochaete* and *Dichaetaria* are
  held.
- **Free list.** It now takes genera as well as IDs, and warns on entries that match nothing:
  `OZ205788.1_cds2` had silently freed nothing after its CDS was renumbered, so *Baptorhachis*
  is now freed by genus. NCBI's broad *Salsola*, *Akhania*, *Ofaiston* and *Arthrostylis* are
  free.

**Third build** (61,193 tips; finished 13:55 MDT):
- Start tree: 112 contracted edges, 23 inserted clades, 7,567 polytomy resolutions.
- IQ-TREE: 4 h 08 min wall-clock, 4 h 48 min CPU; lnL −2,020,139.6; all 36 splits held.
  - The laptop slept for ~8 min with the lid closed ("Thermal Emergency Sleep"). macOS suspended
    IQ-TREE and it resumed.
- 23,488 floor branches collapsed and 3 constraint edges kept, leaving 37,704 internal nodes.
  14 of the 38 edges that carry a split are under 3e-6.
- 23 internal nodes are unscoreable (0.061%).
- **Pathway:** 65 C4 origins against 51 sampled lineages, and 13 C4→C3 reversals:
  - the largest has 6 tips (Zygophyllaceae, confidence 0.52) and the next 2; the other 11 are
    single tips;
  - origins merging lineages fell from 12 to 4 (see `phylogenetic/README.md`);
  - lineages split most often: *Atriplex* 5 (one 55-tip origin plus four lone C4 tips among C3
    congeners), Salsoleae s.s. 5, *Euploca* 4.
- **Backbone states:**
  - Panicoideae: core panicoids C3 (1.00), Paniceae C3, MPC C4. Andropogonodae C3 (0.96), with
    Andropogoneae + Arundinelleae C4 (1.00) and Paspaleae C3 (0.95). The *Paspalum* and
    *Mesosetum* clades are separate origins, and Paspaleae has no reversal.
  - Chenopods: Salsoloideae C3 (0.77), core Caroxyloneae C4, *Bassia* + *Camphorosma* C4 (0.99).
  - Abildgaardieae C3 (0.61), with *Bulbostylis* a separate C4 origin.
- `flag_pathway_tips.py`: of 214 tips in transitions of ≤ 5 tips, 0 blank, 90 review, 124 keep.
- One C4 origin has no lineage label: *Eleocharis baldwinii* AM999821. This is a gap in the
  rules, not in the tree.

**Andropogonodae is left as reconstructed** (the user's decision), and the disagreement is
documented in `phylogenetic/README.md`. It reconstructed as C4 in the first build and C3 in the
next two. The literature itself is divided:
- **Morrone et al. 2012** (*Cladistics* 28:333): with *Reynaudia* included, the ancestor of
  Paspaleae + Andropogoneae + Arundinelleae optimises to C4; without it, to C3. Here *Reynaudia*
  is placed and the node is still C3 (0.96).
- **Sage 2016** counts the Paspaleae C4 groups as separate origins (*Paspalum*, *Axonopus*,
  *Anthaenantia*, three Arthropogoninae clades). The first build merged them into one 600-tip
  origin; the third separates them.
- **Huang et al. 2022** (*Mol Plant* 15:755, nuclear) is reported to infer a C4 ancestor for
  Paspaleae with a C3 reversion in *Ichnanthus pallens*. Not verified: no open-access full
  text.

**Environment trap.** Claude Code exports `BASH_ENV=~/.bashrc`. That file puts Homebrew ahead of
the conda env in every Snakemake rule shell, so:
- earlier builds ran Homebrew's python 3.12 with Biopython 1.87;
- the first pilot ran a broken Homebrew iqtree3 3.0.1 (libomp missing).

Launch with `env -u BASH_ENV`.

## 2026-10-12/13: outlier review; 192 specimens excluded

**Screen.** The screen flagged 1,234 tips with no tip of their family (361) or of their genus
(873) near them in the tree. A distance test then compared each with every tree tip and
classified it:

| class | tips |
|---|---:|
| misidentified, other family | 157 |
| misidentified, other genus | 184 |
| taxonomy or placement | 805 |
| chimera across families | 30 |
| no close relative | 58 |

**Excluded** (`defaults/exclude.txt`, reasons in `results/rbcL/qc/outlier_review.tsv`):
- **149 misidentified or contaminated specimens.** Each is within 0.4% of tips of another family,
  while its own genus sits at least 1.2%, and 3× farther, away. Examples: lycophytes
  *Palhinhaea* and *Lycopodiella* identical to ferns; the *Acicarpha* plastome NC_084373 equal to
  *Feroniella* (Rutaceae). 32 come from one PV00xxxx batch.
- **13 chimeras:**
  - *Sporobolus aculeatus* MF114360: *S. aculeatus* for ~580 nt, then identical to *Avena*.
  - 12 more reads whose 5′ and 3′ halves match different families (0–3 nt per ~650), with no
    tip within 1% of the whole read.
- **30 more by the same rule, one rank down** (excluded 2026-10-13). Each is 0–3 nt from a tip of
  another subfamily in its own family, and 16–68 nt from its own genus. Examples: *Ctenium*
  OR161887 identical to *Mesosetum*; *Isachne* KF163802 identical to *Panicum bisulcatum*. Two
  pairs look like swapped labels: *Suaeda*/*Halogeton* and *Zantedeschia*/*Epipremnum*.
- **Held for review:** 15 cases where a whole genus sits elsewhere (likely NCBI taxonomy).

**A withheld label.** *Panicum rudgei* MF998253 is C4 in Osborne 2014. Its rbcL, however, is
identical to C3 *Rugoloa pilosa*, and it is 17 nt from the nearest C4 *Panicum*. A suspect
accession rule in `curated.tsv` withholds the label.

Tree tips: 61,398 → 61,236 (the first two constrained builds) → 61,193 (the third, with the 30
above and 13 more from the entry above; 222 excluded in all).

## 2026-10-12: frameshifting read errors masked

**Question.** *Panicum bisulcatum* ×2 and *Isachne globosa* formed a C3 cherry inside C4
*Echinochloa*. The cause is one submission's grass reads (KC16xxxx/KF16xxxx): their last ~20 nt
carry two single-base deletions in TT runs, so the read ends out of frame (`…EISKQLQ` for
`…EIIKAAC`).
- **Scale:** 116 records carry it, 72 of them tree tips.
- **Why nothing caught it:** frameshifted codons pass every extraction gate (no stop, length
  ×3), and the shared error pulled those tips together.
- **Why the spinach-based detector found none:** the error is short, sits at the read's end,
  and spinach is too divergent.

**Detector** (`ingest/scripts/flag_read_errors.py`, a review tool). Each tree-tier read is
compared with its genus consensus, or its family's if the genus has fewer than 5 reads:
- **Signature:** a 6-codon window agreeing at ≤ 2 residues while a +1/+2 nt shifted frame
  agrees at ≥ 4.
- **Confirmation:** a whole-read alignment against the consensus codons, scored per aligned
  block. A block is in frame when its target and query starts differ by a multiple of 3.
- **Shared spans:** a confirmed span is copied to reads with identical bases at the same
  residue. Without this step, 9 KC16/KF16 reads were missed: one submission can own a small
  genus's consensus (*Eriochloa villosa*).

**Calibration:**
- The first draft scored indels inside a flagged window only. It masked only the first of
  two error regions in *Ungernia*.
- Shift accounting without per-block frames turned 5′ read-start errors (*Adiantum*
  `SWCQ` for `AGVK`, codons 1–4) into spans running to the read's end.
- **The tail rule:** spans past spinach 460 in a CDS with an annotated stop are not proposed.
  *Persea americana* has the same tail in two independent records; read-end shifts are still
  masked.
- `observed` must come from extraction's `.faa`. The detector's own translation read an
  alternative start as L, and the extraction guard failed on *Gentiana* MN199161.
  - That failure made Snakemake delete the extract outputs, so they were regenerated in scratch.

**Masks.** `defaults/sequence-masks.tsv` holds 248 spans, 1,902 codons, in 239 candidates (182
tree tips after dedup). They fall into:
- 157 read-end shifts;
- 39 at a read's first codons;
- 52 internal pairs, e.g. the AF1169xx Amaryllidaceae, *Conanthera* `RQCMQ` at the
  conserved `RAMHA`, and *Quercus*;
- U742xx legumes (7 genera) and *Albuca*, ending at a stop read out of frame (`ELANGVLN*`).
  Masking made those 3′ ends partial.

**Result** (61,398 tips, 36,287 internal nodes):
- **Tiers:** 4 core reads became near-complete (72,439 / 39,454).
- **Tip set:** 5 KC16/KF16 C4 tips merged with a same-species read once both were masked
  (`ISKQLX` vs `ISKQLQ`). 4 tips came back unfolded, because a read containing N is never
  "contained".
- **The three tips:** they now sit with clean *P. bisulcatum* LT608209 among *Sacciolepis* and
  *Trichanthecium*. They read `EIIKAACKWSPEL` and their terminal branches carry no amino-acid
  changes. *Robinia* U74220 went from 29 terminal amino-acid changes to 1.
- **Grass C4 origins** consolidated: *Paspalum* 3 → 1, MPC 9 → 7, and *Andropogoneae*,
  *Echinochloa*, *Tristachyideae* and *Anthephorinae* 2 → 1 each.
- ***Salsoleae* s.s. went from 3 origins to 7.** No masks fall in Amaranthaceae. This is tree
  re-inference in a shallow region where C4 clades of 1–18 tips sit 10–34 nt from C3 or
  C3-C4 relatives.
- **Overall:** 64 C4 origins (was 61), 14 reversals (was 18), 210 transitions; unscoreable
  0.13%.

**Tail codon 481 (6th column past spinach 475), checked on request.**
- **Tips:** of 61,398, 5,826 have a residue there, 31,816 a real gap, and 23,756 are missing.
- **Protein ends** of the 37,572 3′-complete tips fall on discrete alignment codons: 476
  (22,882), 478 (4,619), 481 (3,273), 480 (2,546), 486 (1,236).
- **Within families:** Asteraceae 1,140 of 1,838, Lamiaceae 563 of 1,144, Poaceae 150 of 2,075.
- **Events:** 319 internal gains, 70 losses and 98 substitutions. 278 of the gains and 52 of
  the losses have every observed descendant agreeing (median clade 5 tips). The pattern is
  heritable and phylogenetic, not imputation.
- **Mechanism:** where the parent ended at codon 480, 48% of new codons are one point mutation
  from a stop, against 32% background. Stop loss is one route, not the only one.
- **Counting:** one length change shows as a gain in every column it adds, so per-column
  toggles overcount the events.

## 2026-10-12: N-terminal extensions trimmed; tips' unobserved ends imputed

**Question.** Codon 4 toggled between R and `-` across the angiosperms. Was missing data being
scored as gaps? In the previous build (62,318 tips, 36,478 internal nodes):
- **Alignment codons 1–7** were the `MSCREGL` extension that plastome annotators add by
  starting at an upstream ATG. 5,332 tips carried it (97% plastome records) and 3,806
  ancestors inherited it, so 10,923 branches had a parent with the extension. It also shifted
  residue numbers by +7.
- **Tips' unobserved ends** were diffed against their aligned rows, gaps included. That gave
  849,799 amino-acid gap tokens on terminal branches (30,471 tips; ~2.6 M nucleotide
  tokens). The substitutions pipeline drops indel tokens, so substitution counts were not
  inflated, but each partial tip read as a truncated protein.
- **The C-terminal tail** (alignment codons past spinach 475) is real biology: present in 39%
  of ancestors, with 2,805 substitutions. Kept.

**Changes.**
- ingest `extract` trims an extension back to the Met aligned with spinach Met1
  (`n_term_trimmed`): 14,679 of 14,709 candidates with an extension, 7 codons for 14,063. The
  other 30 have no Met there and stay as annotated.
- phylogenetic `node_data` and `validate` diff tips against `aligned_for_asr.fasta`, the
  `mask_overhangs` output (no longer `temp()`). N at a partial end produces no token, so the
  tip carries its parent's reconstructed bases. Real gaps past an annotated start or stop stay
  gaps.

**Result** (61,399 tips, 36,293 internal nodes):
- **Tiers:** 72,443 core / 39,450 near-complete / 198,310 partial / 16,280 excluded.
  - One candidate moved out of `excluded`: *Melanophylla modestei* MT385074, whose extension
    starts at an ambiguous `ATR`. Trimmed, it starts at ATG and is now a tip.
  - Tree input fell from 62,335 to 61,416 tips. Of 920 lost tips, 916 became identical to,
    or contained in, a same-species sequence once one side was trimmed; the other 4 are
    technical duplicates. One tip was added (*M. modestei*).
- **Alignment:** 500 → 492 codons (1,476 nt), and codon 1 is now spinach Met1.
  - The 7 extension columns are gone.
  - One far-tail column fell under the floor, leaving 16 tail columns instead of 17.
  - Residue 309 is nt 925–927, and residue 328 is nt 982–984.
- **Tip gap tokens:** 849,799 → 26,303, on 1,663 tips. 24,392 of them sit inside spinach
  31–445: FAMSA-sprawl blocks that the floor drops, now visible as internal gaps.
- **Internal gap events:** gains fell from 6,731 to 2,606 and losses from 5,044 to 3,709.
  Amino-acid substitutions held steady: 48,128 → 48,035 internal and 46,757 → 46,934 terminal.
- **Mutation tokens:** nucleotide 2,954,517 → 439,264, and amino acid 968,851 → 130,495.
- **Scoreability:**
  - unscoreable internal nodes 0.15% (54) → 0.13% (46);
  - scoreable terminal codons (30 at each end), angiosperms 0.63 → 0.75. The remainder is the
    real C-terminal tail.
- **JSON size:** 88.3 MB raw / 6.07 MB gzipped → 60.8 / 5.08 MB.
- **Pathway:** 61 C4 origins (was 62), 18 reversals, 211 transitions (was 214).
- **Pilot:** the rice pilot tip `AP006728.1_cds92` folded into `AY522329.1_cds80`, so the pilot
  list now uses the latter.
- **Downstream:** substitutions' `defaults/rubisco.yaml` `seq_length: 1500` should become 1476.

**Still open:**
- **The KC16/KF16 grass batch:** fixed in the entry above.
- **Swapped plastome labels:** OQ799910 "*Euploca strigosa*" sits 0.5% from *Heliotropium
  europaeum*. OQ756159 "*H. longiflorum*" sits 0.3% from Frohlich's *E. strigosa*. Not blanked.

## 2026-10-12: withholding pathway labels the sequences contradict

**Question.** Several single-tip "reversions" looked odd: *Nematopoa longipes*, *Phragmites* sp.
TH-203, *Oplismenus undulatifolius* KC164322. 21 terminal branches left C4. On review:
- ***Phragmites* sp. TH-203:** 2/1,428 nt from *Neyraudia reynaudiana* and 39-42 nt from every
  real *Phragmites*. A misidentified GenBank specimen.
- ***Oplismenus* KC164322:** 14 of its 17 differences from other *Oplismenus* fall in one 16-bp
  stretch at its 3' end (a bad read). It is otherwise closest to its own genus.
- ***Nematopoa*:** a plastome 0.7% from *Triraphis*/*Neyraudia*, consistent with Peterson et
  al. 2022 placing it in Triraphideae. It is C3 only through Osborne/Renvoize (1986) anatomy,
  and its sister *Habrochloa* is "almost certainly C3". Kept: a candidate real reversal, or a
  C3 lineage before C4 arose in the tribe.

**Changes.**
- New curated-only state `suspect`, for accession rules: it withholds the label and vetoes the
  whole tip.
- New review script `phylogenetic/scripts/flag_pathway_tips.py`. It examines every tip in a
  transition of up to 5 tips, by p-distance on the codon alignment and NCBI lineage:
  - another genus: within 0.3% of a conflicting relative, ≥1% and ≥3x farther from ≥3
    congeners;
  - another subfamily or higher within 0.3%;
  - ≥5% from ≥3 congeners;
  - a corrupted read: ≥6 differences in a 30-nt window holding at least half of all
    differences.
- **Rule calibration.** The first draft over-flagged:
  - divergent lineages compared with distant relatives (*Welwitschia*, *Vallisneria*,
    *Tetragonia*), until the window test required clustering;
  - shared-subfamily relatives (*Hesperaloe* vs *Hesperoyucca*);
  - single-congener genera.

**Result.**
- 256 tips examined: 24 blank, 105 review, 127 keep. The review cases are mostly rbcL-identical
  relatives with different well-sourced labels (*Tillandsia* CAM/C3, *Vanda* vs *Holcoglossum*,
  C3 *Cyperus*, Salsoleae); they stay.
- 24 suspect accessions: 23 from the flagger (*Jovibarba* moved to a genus rule) plus *Panicum
  monticola* by hand (identical to C4 *Megathyrsus*/*Urochloa*). They include:
  - an MT304xxx batch with cactus and Nyctaginaceae labels crossed;
  - *Crassula helmsii* 0.08% from *Melilotus*;
  - *Dudleya* near *Eriogonum*/*Castilleja*;
  - *Gynura* identical to *Basella*;
  - *Allolepis* near *Premna*;
  - *Cleistogenes* identical to *Poa*;
  - *Triodia bynoei* 8% from every *Triodia*;
  - two bad read ends (*Oplismenus*, *Sacciolepis*, KC/KF163-164xxx).
- **Label gaps, as genus rules:**
  - *Akhania* → C4: split from Sage's wholly C4 *Caroxylon* (Sukhorukov et al. 2022).
  - *Weingartia*, *Jovibarba*, × *Astroworthia*, *Nothodoritis* → blank: CAM-lineage genera
    missing from Gilman's table under NCBI names.
  - A scan of default-C3 tips in C4-containing tribes found no other gaps.
- **After rerun** (no tree rebuild):
  - 1,858 blank tips (24 suspect).
  - Transitions 242 → 214; C4 origins 68 → 62; C4→C3 reversals 25 → 18; single-tip exits
    from C4 21 → 14.
  - *Phragmites* and *Oplismenus* now impute C4 (0.997, 0.973).
  - A second flagging pass: 0 blank.

## 2026-10-12: photosynthetic pathway per tip and on the tree

**Goal.** Label every tip C3, C4, C3-C4 or CAM and reconstruct the trait on the tree, so that
substitutions on C3→C4 transitions can be studied.

**User decisions:**
- four states plus blank;
- C3 by default outside every listed lineage;
- the published ingest metadata.tsv gains the columns, but through a sidecar, so curation never
  rebuilds the tree;
- Gilman's partial-CAM bins stay blank;
- equal mugration weights.

**Sources** (no species-level C4 database exists): Sage 2016 (418 C4 genera, 61 lineages;
transcription checked against the paper's totals), Osborne 2014 (all grass genera, *Panicum*
species), Lundgren & Christin 2017 (C3-C4), Schüssler 2017 (Salsoleae), Gilman 2023 (CAM
genera), Crayn 2015 (bromeliads). The user fetched by browser: Bruhl & Wilson 2007 (sedges),
Frohlich 2022 (*Euploca*), Horn 2014 (*Euphorbia*), Schütze 2003 (*Suaeda*) and Kadereit 2010
(*Atriplex*). Kadereit has no species table, so only 7 explicitly named species were used.

**Ingest labels, 62,335 tips:**

| pathway | tips |
|---|---:|
| C3 | 57,589 |
| C4 | 1,777 |
| CAM | 1,103 |
| C3-C4 | 36 |
| blank | 1,830 (2.9%) |

- **By basis:** default 55,032; genus 4,160; species 1,084; lineage 229.
- **Blank tips:** 1,682 are in mixed genera, mostly Gilman partial-CAM genera, *Euphorbia*
  outside sect. *Anisophyllum* (240), *Atriplex* (70) and *Salsola* (24). The other 131 are
  deleted taxids and 15 are variable species.
- **Grasses:** 1,392 of 3,337 Poaceae tips are C4 (41.7%), against Osborne's 42% of species.

**Cross-checks** (species level, against independent sources):
- **TRY categorical look-up** (2012): 8,894 of 8,943 shared species agree (99.5%).
  - Labels from direct evidence: 969/1,012 (95.8%).
  - The C3 default: 7,925/7,931.
  - The 26 C4 disagreements all look like TRY errors on review (C4 grasses and *Amaranthus*
    called C3; *Elodea*, *Zostera* and *Artemisia* called C4) or known intermediates.
- **Parto & Lartillot 2018** (Amaranthaceae): 97/99.
  - *Guilleminea densa* exposed a bug: I had acknowledged Sage's "*Guilleminia*" as absent from
    NCBI, but NCBI spells it *Guilleminea*. *Blutoparon*/*Blutaparon* was the same case. Both
    are now curated.
  - *Rhaphidophyton regelii* is C3-C4 by Schüssler 2017's CO2 compensation point, newer evidence
    than the table's C3.

**Snakemake mechanics.**
- Migration without a rebuild: the core file was seeded with `cp -p`.
- Dry runs showed exactly `pathway`, `marker_metadata`, `validate_markers` in ingest, and
  `tip_metadata` → `pathway_qc` in phylogenetic, with no `select`.
- Core columns were confirmed byte-identical, and the tree is unchanged (54/36,478
  unscoreable, as before).
- A steady-state curated edit gave the same rule sets.
- Ingest `pathway` takes 25 s; `traits_pathway` 2 min 18 s; the whole trait chain about 10 min.

**Mugration weights.**
- **Fitted to the tips** (pi C3 0.94, C3-C4 0.04, C4 0.01, CAM 0.005), C4→C3 came out ~90x
  faster than the reverse. The result was 47 C4 origins and 60 reversals, including C4 at the
  crown of grasses with the BOP clade (586 tips) as a "reversal", and a 1,207-tip reversal
  inside PACMAD.
- **Equal weights:** 68 origins, 25 reversals, the largest 16 tips (Salsoleae, where Schüssler
  discusses reversals). The crown-grass node is C3 (0.73).

**QC** (equal weights):
- 242 transitions.
- 36 of the 51 sampled Sage lineages give exactly one origin.
- 15 lineages are split (MPC ×10, Chloridoideae ×8, Salsoleae ×5, *Euploca* ×4), and 7
  origins merge lineages, mostly C4 grass lineages grouped together.
- Possible cause, untested: an rbcL-only tree may group C4 grasses through their convergent
  rbcL substitutions (Christin et al. 2008).

**JSON size:** 88.3 MB raw / 6.06 MB gzipped, up from 79.4 / 5.72.

**Ingest pilot:** 9 tips; spinach C3 (default), maize C4 (*Zea*, Andropogoneae).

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
