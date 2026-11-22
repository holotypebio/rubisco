# rubisco: a codon-aware rbcL phylogeny of green plants

Builds one large, codon-aware phylogeny of **rbcL**, the plastid-encoded large subunit of Rubisco,
across Viridiplantae (land plants and green algae). Ancestral nucleotide sequences are reconstructed
on the tree, so every branch carries in-frame substitutions for empirical models of protein
evolution.

The final tree, with each node capped at four leaf children, is on Nextstrain at
[nextstrain.org/groups/holotypebio/rubisco-nt-full/rbcL](https://nextstrain.org/groups/holotypebio/rubisco-nt-full/rbcL).
It is the tree the pinion analyses use.

rbcL combines strong background conservation with lineage-specific adaptation. Most notably, C4
photosynthesis evolved independently many times, and published candidate sites such as residues
309 and 328 change repeatedly in those lineages. That makes rbcL a test case for adaptive rather
than purely purifying evolution. The original requirements are in
[`notes/2026-10-08-rubisco-rbcl-dataset-plan.md`](notes/2026-10-08-rubisco-rbcl-dataset-plan.md).

## Data flow

```
NCBI Nucleotide: rbcL[Gene Name] AND txid33090[Organism:exp]
    ↓  ingest/        frozen snapshot → rbcL CDS extraction → QC tiers → duplicate mapping
    ↓                 + photosynthetic pathway per tip (literature rule tables, sidecar)
ingest/results/markers/rbcL/{sequences.fasta, metadata.tsv}
    ↓  phylogenetic/  protein-guided codon alignment → constrained IQ-TREE → root → TreeTime → export
    ↓                 + ancestral pathway (augur traits) and C3→C4 transition report
phylogenetic/results/rbcL/auspice_full.json   (the full tree: every tip, validated)
    ↓  phylogenetic/  at most 4 leaf children per node (tip_cap)
phylogenetic/auspice/rubisco-nt-full_rbcL.json   (the final tree)
    ↓  nextstrain remote upload
nextstrain.org/groups/holotypebio/rubisco-nt-full/rbcL
```

Each workflow has its own README with the full method, decisions and outputs:
[`ingest/README.md`](ingest/README.md) and [`phylogenetic/README.md`](phylogenetic/README.md).

## Current build (snapshot `2026-10-09`)

| stage | count |
|---|---:|
| NCBI records matching the query | 332,600 |
| records archived (40 records over 2 Mb skipped: nuclear chromosomes and scaffolds) | 332,560 |
| rbcL CDS candidates | 326,483 |
| complete (`core`) / `near_complete` / `partial` / `excluded` | 72,439 / 39,454 / 198,310 / 16,280 |
| codons masked as reviewed read errors (frameshifts) | 1,902 in 239 candidates |
| tree tips: core + near-complete, one per distinct sequence per species, 222 excluded after review | 61,193 |
| final tree tips: at most 4 leaf children per node (91,638 nodes) | 53,934 |
| codon alignment | 492 codons (1,476 nt) |
| internal nodes the substitutions pipeline cannot score | 0.06% (23 of 37,704) |
| tips labelled C3 / C4 / CAM / C3-C4 / blank (of 61,415) | 56,750 / 1,832 / 1,071 / 35 / 1,727 |
| C4 origins on the tree (51 Sage lineages sampled) | 65, with 7 C4→C3 reversals |

## Quick start

```bash
conda env create -f environment.yml
conda activate rubisco

# 1. Snapshot NCBI and build the tree input (needs network; ~2 h, mostly downloading)
cd ingest
export NCBI_EMAIL=...       # recommended; NCBI_API_KEY optional
snakemake --cores 10 --rerun-triggers mtime

# 2. Build the phylogeny (~4.5 h and ~12 GB RAM on 10 cores, mostly IQ-TREE)
cd ../phylogenetic
snakemake --cores 10 --rerun-triggers mtime

# 3. Publish to Nextstrain (needs editor access to the holotypebio group)
nextstrain remote upload nextstrain.org/groups/holotypebio/ auspice/rubisco-nt-full_rbcL.json

# Tests for both workflows, from the repo root
cd .. && pytest
```

Both workflows have a pilot that runs in its own working directory:

```bash
snakemake --cores 10 --directory pilot --configfile defaults/pilot.yaml
```

## Repository layout

```
ingest/           NCBI search, resumable download, rbcL CDS extraction, taxonomy, tiers, export
phylogenetic/     codon alignment, tree, rooting, ancestral reconstruction, export, validation
notes/            original dataset plan
environment.yml   the rubisco conda environment for both workflows and the tests
pytest.ini        runs ingest/tests and phylogenetic/tests together
```

`ingest/data/` holds the frozen snapshot archive (about 6 GB of read-only GenBank batches). Never
delete it to "refresh" the data: a new snapshot belongs in a new working directory. The archive
is not shared, but its record list is committed: `ingest/snapshots/2026-10-09/record-accessions.txt`
names every accession.version, and `ingest/defaults/replay.yaml` refetches exactly those
versions ([ingest/README.md](ingest/README.md#replaying-a-snapshot)).

## Using the output

- **Coordinates.** Positions are in the 1,476-nt codon alignment, whose codon 1 is spinach Met1. `phylogenetic/results/rbcL/column_map.tsv`
  maps each codon to spinach rbcL (`NP_054944.1`) residue numbers: residue 309 is nt 925–927 and
  residue 328 is nt 982–984.
- **Divergence units.** `div` is in **nucleotide** substitutions per site; the median root-to-tip
  is about 3.1. The bac120 datasets used amino-acid units, so divergence thresholds tuned on them
  (e.g. `max_divergence: 1.0` in the substitutions pipeline) need recalibrating.
- **Photosynthetic pathway.** Every node carries `pathway` (C3, C4, C3-C4 or CAM), with its
  confidence. Tips also carry `pathway_basis` and `pathway_lineage`.
  - Tips with `pathway_basis = unresolved` have an imputed state.
  - Branches where the state changes, C3→C4 origins included, are listed in
    `phylogenetic/results/rbcL/qc/pathway_transitions.tsv`.
  - Labels come from literature rule tables in `ingest/defaults/pathway/`, whose README cites
    every source.
- **Names.** The file is `rubisco-nt-full_rbcL.json`. Underscores map to `/` in Nextstrain dataset
  paths (`groups/holotypebio/rubisco-nt-full/rbcL`), mirroring `bac120-nt-full/{phylum}/{marker}`. Its analysis key
  in the substitutions repo is `rubisco-nt-full-rbcL`, all hyphens, like
  `bac120-nt-full-cyano-PF00380.20`. That key namespaces node ids, so never rename it.

## Data sources and citation

Every external dataset the build uses is listed here. The DOIs were checked against Crossref
on 2026-10-12. Cite the sources that feed the outputs you use.

### Sequences, taxonomy and reference

| source | what the build uses | snapshot / version | cite |
|---|---|---|---|
| NCBI Nucleotide (GenBank + RefSeq) | rbcL records for `rbcL[Gene Name] AND txid33090[Organism:exp]` | snapshot `2026-10-09`, query run 2026-10-09T03:05:43Z, 332,600 records | Sayers EW et al. (2025) GenBank 2025 update. *Nucleic Acids Res* 53:D56–D61. [doi:10.1093/nar/gkae1114](https://doi.org/10.1093/nar/gkae1114) |
| NCBI Taxonomy | `new_taxdump.tar.gz`: ranks, lineages and synonyms for taxonomy and pathway name resolution | retrieved 2026-10-09T03:03:45Z, md5 `2cd3d4b09e760972c5d198e185bb8cb3` | Schoch CL et al. (2020) NCBI Taxonomy: a comprehensive update on curation, resources and tools. *Database* 2020:baaa062. [doi:10.1093/database/baaa062](https://doi.org/10.1093/database/baaa062) |
| Spinach rbcL reference | `NC_002202.1:53825-55252` and `NP_054944.1`: QC alignment and residue numbering | fetched 2026-10-08 | the NCBI accessions |

### Photosynthetic pathway labels

These sources supply the `pathway` columns, through the rule tables in
`ingest/defaults/pathway/`.
- `ingest/defaults/pathway/sources.tsv` is the machine-readable version of this table.
- `ingest/defaults/pathway/README.md` records how each table was derived and the checksums of
  the raw files.

| key | citation | DOI | used for | licence |
|---|---|---|---|---|
| `sage2016` | Sage RF (2016) A portrait of the C4 photosynthetic family on the 50th anniversary of its discovery: species number, evolutionary lineages, and Hall of Fame. *J Exp Bot* 67:4039–4056. Tables S1, S2 | [10.1093/jxb/erw156](https://doi.org/10.1093/jxb/erw156) | all 418 C4 genera and the 61 C4 lineages; the basis of the C3 default | © all rights reserved; facts transcribed |
| `osborne2014` | Osborne CP, Salomaa A, Kluyver TA, Visser V, Kellogg EA, Morrone O, Vorontsova MS, Clayton WD, Simpson DA (2014) A global database of C4 photosynthesis in grasses. *New Phytol* 204:441–446. Tables S3, S4 | [10.1111/nph.12942](https://doi.org/10.1111/nph.12942) | every grass genus; *Panicum* s.l. species | Wiley supplement; facts derived |
| `lundgren2017` | Lundgren MR, Christin PA (2017) Despite phylogenetic effects, C3–C4 lineages bridge the ecological gap to C4 photosynthesis. *J Exp Bot* 68:241–254. Table S2 | [10.1093/jxb/erw451](https://doi.org/10.1093/jxb/erw451) | C3–C4 intermediates and their C3 and C4 sister species | CC BY 4.0 |
| `schussler2017` | Schüssler C, Freitag H, Koteyeva N, Schmidt D, Edwards G, Voznesenskaya E, Kadereit G (2017) Molecular phylogeny and forms of photosynthesis in tribe Salsoleae (Chenopodiaceae). *J Exp Bot* 68:207–223. Tables 1, 2 | [10.1093/jxb/erw432](https://doi.org/10.1093/jxb/erw432) | Salsoleae species (C3, C3–C4, C4) | CC BY 4.0 |
| `gilman2023` | Gilman IS, Smith JAC, Holtum JAM, Sage RF, Silvera K, Winter K, Edwards EJ (2023) The CAM lineages of planet Earth. *Ann Bot* 132:627–654. Table S3 ([github.com/isgilman/CAM-diversity](https://github.com/isgilman/CAM-diversity)) | [10.1093/aob/mcad135](https://doi.org/10.1093/aob/mcad135) | CAM genera, by Gilman's bins | MIT (data repository) |
| `crayn2015` | Crayn DM, Winter K, Schulte K, Smith JAC (2015) Photosynthetic pathways in Bromeliaceae: phylogenetic and ecological significance of CAM and C3 based on carbon isotope ratios for 1893 species. *Bot J Linn Soc* 178:169–221. Data: [doi:10.5061/dryad.t2m46](https://doi.org/10.5061/dryad.t2m46) | [10.1111/boj.12275](https://doi.org/10.1111/boj.12275) | bromeliad species, C3 or CAM | CC0 (data) |
| `bruhl2007` | Bruhl JJ, Wilson KL (2007) Towards a comprehensive survey of C3 and C4 photosynthetic pathways in Cyperaceae. *Aliso* 23:99–148. Appendix 1 | [10.5642/aliso.20072301.11](https://doi.org/10.5642/aliso.20072301.11) | sedge species | open access |
| `frohlich2022` | Frohlich MW, Sage RF, Craven LA, Schuster S, Gigot G, Hilger HH, Akhani H, Mahdavi P, Luebert F, Weigend M, Thulin M, Doyle JJ, Doyle JL, Vogan P, Forrest A, Fulcher TK, Devey DS, Chase MW (2022) Molecular phylogenetics of *Euploca* (Boraginaceae): homoplasy in many characters, including the C4 photosynthetic pathway. *Bot J Linn Soc* 199:497–537. Table S1 | [10.1093/botlinnean/boab082](https://doi.org/10.1093/botlinnean/boab082) | *Euploca* and *Heliotropium* species, from δ13C | CC BY |
| `horn2014` | Horn JW, Xi Z, Riina R, Peirson JA, Yang Y, Dorsey BL, Berry PE, Davis CC, Wurdack KJ (2014) Evolutionary bursts in *Euphorbia* (Euphorbiaceae) are linked with photosynthetic pathway. *Evolution* 68:3485–3504. Table S3 | [10.1111/evo.12534](https://doi.org/10.1111/evo.12534) | *Euphorbia* species (C3-like or CAM), from δ13C | Wiley supplement; facts derived |
| `schutze2003` | Schütze P, Freitag H, Weising K (2003) An integrated molecular and morphological study of the subfamily Suaedoideae Ulbr. (Chenopodiaceae). *Plant Syst Evol* 239:257–286. Table 1 and text | [10.1007/s00606-003-0013-2](https://doi.org/10.1007/s00606-003-0013-2) | *Suaeda* species, by section | Springer; facts transcribed |
| `kadereit2010` | Kadereit G, Mavrodiev EV, Zacharias EH, Sukhorukov AP (2010) Molecular phylogeny of Atripliceae (Chenopodioideae, Chenopodiaceae): implications for systematics, biogeography, flower and fruit evolution, and the origin of C4 photosynthesis. *Am J Bot* 97:1664–1687 | [10.3732/ajb.1000169](https://doi.org/10.3732/ajb.1000169) | the 7 *Atriplex* species the text names as C3 or C4 | facts transcribed |
| `mckown2005` | McKown AD, Moncalvo JM, Dengler NG (2005) Phylogeny of *Flaveria* (Asteraceae) and inference of C4 photosynthesis evolution. *Am J Bot* 92:1911–1928 | [10.3732/ajb.92.11.1911](https://doi.org/10.3732/ajb.92.11.1911) | the C4-like *Flaveria* species (labelled C3–C4) | cited in `curated.tsv` |
| `sukhorukov2022` | Sukhorukov AP, Fedorova AV, Kushunina M, Mavrodiev EV (2022) *Akhania*, a new genus for *Salsola daghestanica*, *Caroxylon canescens* and *C. carpathum* (Salsoloideae, Chenopodiaceae, Amaranthaceae). *PhytoKeys* 211:45–61 | [10.3897/phytokeys.211.89408](https://doi.org/10.3897/phytokeys.211.89408) | *Akhania* as a segregate of C4 *Caroxylon* | CC BY 4.0 |
| `rudov2020` | Rudov A, Mashkour M, Djamali M, Akhani H (2020) A review of C4 plants in Southwest Asia: an ecological, geographical and taxonomical analysis of a region with high diversity of C4 eudicots. *Front Plant Sci* 11:546518. Appendix Table 1 | [10.3389/fpls.2020.546518](https://doi.org/10.3389/fpls.2020.546518) | δ13C for *Salsola*, *Bassia* and *Atriplex* species (after Akhani et al. 1997 and Winter 1981) | CC BY 4.0 |
| `kapralov2012` | Kapralov MV, Smith JAC, Filatov DA (2012) Rubisco evolution in C4 eudicots: an analysis of Amaranthaceae sensu lato. *PLoS ONE* 7:e52974. Table S1 | [10.1371/journal.pone.0052974](https://doi.org/10.1371/journal.pone.0052974) | compiled species types for chenopods | CC BY 4.0 |
| `wang2007` | Wang RZ (2007) δ13C values, photosynthetic pathways, and plant functional types for some plants from saline meadows, Northeastern China. *Photosynthetica* 45:18–22 | [10.1007/s11099-007-0003-7](https://doi.org/10.1007/s11099-007-0003-7) | δ13C for *Salsola*, *Bassia* and *Suaeda* species | facts transcribed |
| `rosnow2015` | Rosnow JJ, Evans MA, Kapralov MV, Cousins AB, Edwards GE, Roalson EH (2015) Kranz and single-cell forms of C4 plants in the subfamily Suaedoideae show kinetic C4 convergence for PEPC and Rubisco with divergent amino acid substitutions. *J Exp Bot* 66:7347–7358 | [10.1093/jxb/erv431](https://doi.org/10.1093/jxb/erv431) | C3 *Suaeda linearis* | facts transcribed |
| `koteyeva2011` | Koteyeva NK, Voznesenskaya EV, Berry JO, Chuong SDX, Franceschi VR, Edwards GE (2011) Development of structural and biochemical characteristics of C4 photosynthesis in two types of Kranz anatomy in genus *Suaeda* (family Chenopodiaceae). *J Exp Bot* 62:3197–3212 | [10.1093/jxb/err021](https://doi.org/10.1093/jxb/err021) | C4 *Suaeda taxifolia* | facts transcribed |
| `brignone2019` | Brignone NF, Pozner RE, Denham SS (2019) Origin and evolution of *Atriplex* (Amaranthaceae s.l.) in the Americas: unexpected insights from South American species. *Taxon* 68:1021–1036 | [10.1002/tax.12133](https://doi.org/10.1002/tax.12133) | American *Atriplex*: one C4 lineage, C3 only *A. chilensis* | facts transcribed |
| `bohnert2018` | Böhnert T, Luebert F, Weigend M (2018) *Atriplex retusa*, the correct name for *A. deserticola* (Chenopodiaceae; Amaranthaceae sensu APG). *Phytotaxa* 373(1) | [10.11646/phytotaxa.373.1.6](https://doi.org/10.11646/phytotaxa.373.1.6) | a name | facts transcribed |
| `bauters2014` | Bauters K, Larridon I, Reynders M, Asselman P, Vrijdaghs A, Muasya AM, Simpson DA, Goetghebeur P (2014) A new classification for *Lipocarpha* and *Volkiella* as infrageneric taxa of *Cyperus* s.l. (Cypereae, Cyperoideae, Cyperaceae). *Phytotaxa* 166:1–32 | [10.11646/phytotaxa.166.1.1](https://doi.org/10.11646/phytotaxa.166.1.1) | placement of *Volkiella* (*Cyperus distichus*) in C4 *Cyperus* | facts transcribed |
| `flagpathway` | this repository: `phylogenetic/scripts/flag_pathway_tips.py`, a review of the 2026-10-12 and 2026-10-13 builds | — | labels withheld where the sequence evidence contradicts them (`suspect` accessions), and CAM-lineage genera missing from Gilman 2023 | — |

**Validation only.** These were used to cross-check the labels; neither feeds any output.
- Kattge J, Bönisch G, Günther A, Wright I, Zanne A, Wirth C, Reich PB & TRY Consortium (2012).
  TRY Categorical Traits Look-up Table, [doi:10.17871/TRY.3](https://doi.org/10.17871/TRY.3).
  Licence CC BY 3.0.
- Parto S, Lartillot N (2018). Molecular adaptation in Rubisco: discriminating between
  convergent evolution and positive selection using mechanistic and classical codon models.
  *PLOS ONE* 13:e0192697, table S3,
  [doi:10.1371/journal.pone.0192697](https://doi.org/10.1371/journal.pone.0192697).

### Software

Versions are pinned in `environment.yml`:

| tool (version) | citation |
|---|---|
| augur (34.1.4) | Huddleston J et al. (2021) *J Open Source Softw* 6:2906, [doi:10.21105/joss.02906](https://doi.org/10.21105/joss.02906) |
| TreeTime (0.12.1) | Sagulenko P, Puller V, Neher RA (2018) *Virus Evol* 4:vex042, [doi:10.1093/ve/vex042](https://doi.org/10.1093/ve/vex042) |
| FAMSA (2.4.1) | Deorowicz S, Debudaj-Grabysz A, Gudyś A (2016) *Sci Rep* 6:33964, [doi:10.1038/srep33964](https://doi.org/10.1038/srep33964) |
| VeryFastTree (4.0.5) | Piñeiro C, Abuín JM, Pichel JC (2020) *Bioinformatics* 36:4658–4659, [doi:10.1093/bioinformatics/btaa582](https://doi.org/10.1093/bioinformatics/btaa582) |
| IQ-TREE (3.1.4) | Wong TKF et al. (2026) *Mol Biol Evol* 43:msag117, [doi:10.1093/molbev/msag117](https://doi.org/10.1093/molbev/msag117) |
| Snakemake (9.27.0) | Mölder F et al. (2021) *F1000Research* 10:33, [doi:10.12688/f1000research.29032.2](https://doi.org/10.12688/f1000research.29032.2) |
| Biopython (1.88) | Cock PJA et al. (2009) *Bioinformatics* 25:1422–1423, [doi:10.1093/bioinformatics/btp163](https://doi.org/10.1093/bioinformatics/btp163) |
