# Photosynthetic pathway rule tables

`scripts/assign_pathway.py` labels every tree tip **C3**, **C4**, **C3-C4** (C2 and C4-like
intermediates) or **CAM**, or leaves it blank, using these tables and the snapshot's NCBI
taxdump. No machine-readable species-level C4 database exists, so each source contributes rules
at the rank it speaks to: a C4 tribe, a mixed genus, a measured species, an accession.

## Files

- `sources.tsv`: one row per citation key, with a `table` column when the source has its own
  rule table. The workflow takes its input list from this file.
- `rules/<key>.tsv`: rules derived from one source.
- `rules/curated.tsv`: hand-written rules. It holds the root default and the wide `mixed`
  guards, settles conflicts between tables, records NCBI spellings, and acknowledges
  `absent` source rows.

Every table has the columns `taxon rank family pathway lineage source detail`:

- **`pathway`**: one of `C3`, `C4`, `C3-C4`, `CAM`, `mixed` or `variable`. Only `curated.tsv`
  may also use `absent` and `suspect`.
  - `mixed`: the taxon holds several states and its unlisted members are left blank.
  - `variable`: the taxon itself varies (e.g. *Alloteropsis semialata* populations).
  - `absent`: acknowledges that a source row has no NCBI taxon.
  - `suspect`: accession rules only. It withholds the label because the sequence contradicts
    it (misidentified, contaminated or corrupted). It vetoes the whole tip, since identical
    members share the doubt.
- **`rank`**: must equal the resolved NCBI rank. In `curated.tsv`, `accession` keys a rule to
  an accession.version.
- **`family`**: guards against homonyms. It must resolve, synonyms allowed, to an NCBI family
  that is an ancestor of the taxon. It is required at genus and below.
- **`lineage`**: names the independent origin (Sage's lineage names, or the Lundgren &
  Christin comparison group for C3-C4). Tips report it only when they are C4 or C3-C4.
- **`source`**: one or more `;`-separated keys from `sources.tsv`.

Values may not contain tabs, newlines or `"`, because augur reads metadata with pandas.

## How a tip gets its label

1. **Name resolution.** Names resolve inside Viridiplantae by scientific name, then equivalent
   name, then synonym. `includes` and `in-part` names are never used.
   - Synonyms above species rank resolve only in `curated.tsv`: in this taxdump "Kali" is the
     whole of *Salsola*, and "Chamaesyce" a subgenus wider than the C4 section.
   - Species-rank synonyms resolve automatically (*Panicum maximum* → *Megathyrsus maximus*).
2. **Labelling members.** Each member of a tip (its `representative_id` group) is labelled:
   - An accession rule applies first.
   - Otherwise its NCBI lineage is walked upward, own taxon first, and the first taxon with a
     rule wins.
   - `mixed` or `variable` stops the walk with a blank label.
   - So does a member whose own taxon contains non-C3 rules (too coarse to place).
   - Deleted taxids fall back to the organism name, then its binomial, never a bare genus.
3. **Consensus.** The tip takes the consensus of its labelled members. Members that disagree
   leave it blank.
4. **The run fails, listing every problem, on:**
   - a conflict between tables at one taxon that `curated.tsv` does not settle;
   - an unresolvable `curated.tsv` row;
   - an unresolved non-C3 rule at genus rank or wider that sits under no `mixed` rule and has
     no `absent` acknowledgement, since its tips would otherwise fall silently to C3;
   - a non-C3 rule below genus whose genus reaches only the root default.

**`pathway_basis` values:**
- `accession`: an accession rule.
- `species`: a rule at or below species.
- `genus`: a rule from species up to the genus, including subgenus and section.
- `lineage`: a rule above genus.
- `default`: the Viridiplantae rule (C3, because Sage 2016 enumerates every C4 lineage).
- `unresolved`: blank.

## Policies

**Default and mixed groups:**
- Outside every listed lineage the tip is **C3** by default (basis `default`).
- Algae and hornworts fall here too, although many concentrate CO2 with pyrenoids.
- Poaceae, the PACMAD clade and Bromeliaceae are `mixed`, so every genus in them needs an
  explicit rule. The BOP clade is C3.

**Gilman 2023 CAM bins:**
- `All` → CAM.
- `Few` → C3.
- `Most`, `Half` and `Some` → `mixed`, leaving those tips blank rather than guessing (user
  decision, 2026-10-12).

**Which state wins:**
- C4-like → `C3-C4` (detail `C4-like`).
- C4 with facultative CAM (*Portulaca*) → `C4`.
- C3 with facultative CAM → `CAM`, following Gilman.

**δ13C sources**, which cannot separate C2 from C3:
- **Frohlich 2022:** C4 at -16 permil and above; C3-like at -22 and below. Values in between
  are left out.
- **Crayn 2015:** CAM above -20.
- **Horn 2014:** a CO2-concentrating mechanism (CCM) at -19 and above, read as CAM; C3-like at
  -21 and below. CCM species inside the C4 sect. *Anisophyllum* are curated back to C4.
- Known C3-C4 species from Lundgren & Christin 2017 override C3-like isotope rows in
  `curated.tsv`.

## Provenance

The raw files are not committed (`ingest/data/` is ignored). Only facts derived from them, with a
citation on every row, are vendored here. Retrieved 2026-10-12; files the user fetched by
browser are under `misc/`:

| key | raw file (under `ingest/data/pathway-sources/`) | sha256 | derivation |
|---|---|---|---|
| sage2016 | `sage2016/erw156_Supplementary_Data.zip` | `fb157875170b4855d8b4201f30ac7bb9bbbc3360f823a94e126b09f5ab6ae172` | S1 transcribed by hand and S2 parsed from the PDF text (Tables S1, S2); per-lineage genus counts checked against the paper |
| osborne2014 | `osborne2014/nph12942-sup-0005-tables3.xls` | `5e7363fae998a649c8c0f3f0158c03cf8a6ae5ec64b7363e017f9b433aeb2958` | importer |
|  | `osborne2014/nph12942-sup-0006-tables4.xls` | `8f2beabb958ea4e5ef973cd5e3fbf1317dbc747a0ad2a9f41d157c7cecd1cf08` |  |
| lundgren2017 | `lundgren2017/erw451_suppl_supplementary_table_s2.xlsx` | `138722e045eade1dc9aa39591263b42a2e1b9e6bf65b84aba26cb471f2b96d59` | importer |
| schussler2017 | `schussler2017/PMC5853613.xml` | `7f3aa0fd3ad8abd394e15bc348e1636dc8e1ea68f152d790e51d69f247aa7414` | importer (Europe PMC JATS); Table 2 overrides Table 1 |
| gilman2023 | `gilman2023/Supplementary-Table-S3.csv` | `009c0f09f69651ab4efde54646d85afe34cee1fd2dccd43d79c78725d480dde0` | importer (github isgilman/CAM-diversity @ a55712e) |
| crayn2015 | `crayn2015/Table_1_emended_xls_for_DRYAD.xlsx` | `9df0252af96bfc00cd957584b40a86c41bc0ee3f1e45e015e6d2dd52f17b321f` | importer (Dryad md5 c0962724f10f93cf75fa3be30bb49853 matches) |
| frohlich2022 | `misc/boab082_suppl_supplementary_table.xlsx` | `48518cf4e65a3cad433c99340c370472bb090a9f01e1fcb491c981cad4f494d9` | importer |
| bruhl2007 | `misc/Photosynthetic Pathways in Cyperaceae.pdf` | `8f524a4b9e12a096472aff789ccd9efe10daf85a958108c4d35aa84e7be418af` | importer (parses Appendix 1: 1,323 taxa of about 1,474 records) |
| horn2014 | `misc/evo12534-sup-0001-SuppMAT.pdf` | `1c23a6e8a5c322549b076fd54fcaa88d1ecc39cafe72da05a968ef8a2e978d7a` | importer (Table S3) |
| schutze2003 | `misc/Schutz Plant Syst Evol.pdf` | `49c8ca96dc4ae1386871cfd8f1969a2a9021f440b577599fe21dc3bf39bdb7af` | transcribed by hand from Table 1 and the section notes |
| kadereit2010 | `misc/American J of Botany - 2010 - Kadereit - Molecular phylogeny of Atripliceae  Chenopodioideae  Chenopodiaceae   Implications.pdf` | `54a4512d0a59611fc789e7ca15289405e1999336b1b1cb40e96db2d6e9c37db4` | transcribed by hand: species the text names as C3 or C4 |

To rebuild the derived tables, run `scripts/import_pathway_sources.py`. Its docstring gives
the commands; it needs xlrd, openpyxl and pypdf, installed into a throwaway `--target`.
Review the diff, then rerun the workflow.

**Licences:**
- **Fully open:** Lundgren & Christin 2017 and Schüssler 2017 (CC BY), Gilman 2023 (MIT),
  Crayn 2015 (CC0) and Bruhl & Wilson 2007 (open access).
- **Restricted:** Sage 2016 (© all rights reserved) and the Osborne 2014 supplement. Only
  derived facts are kept from these. Revisit before publishing the repo.

## Curating

`results/reports/pathway-unresolved.tsv` lists the blank tips by genus and cause. Add species
rules for the sampled species from a citable source, add the source to `sources.tsv`, and rerun.
Curation never touches the tree: `phylogenetic/` reads these columns only after alignment and
tree building.

**Labels the sequence contradicts.** After a build, `phylogenetic/scripts/flag_pathway_tips.py`
reviews every small pathway transition and proposes `suspect` accession rules (see
`phylogenetic/README.md`).
- The 2026-10-12 review withheld 24 labels. Examples: a *Phragmites* that is really
  *Neyraudia*, cactus and Nyctaginaceae labels crossed within one submission, a *Crassula*
  nearly identical to *Melilotus*, and bad read ends.
- It also withheld the default C3 for four CAM-lineage genera that are missing from Gilman's
  table: *Weingartia*, *Jovibarba*, × *Astroworthia* and *Nothodoritis*.
- The 2026-10-13 review, on the constrained tree, withheld 9 more:
  - plastomes far from every other specimen of their species: *Cyperus papyrus* MZ895088,
    *C. surinamensis* PV608506;
  - two plastomes from one submitter that each sit where the other's name belongs (*Euploca
    strigosa* OQ799910, *Heliotropium longiflorum* OQ756159);
  - *Cyperus lecontei* KJ773428 (C3 from one anatomy record, rbcL identical to C4 *C. rotundus*);
  - *Xylosalsola arbuscula* ON149843 (identical to C3 *Oreosalsola*, 10 nt from its conspecifics);
  - *Cyperus distichus* (*Volkiella*, 2 tips) is `variable`: Bruhl & Wilson give C3 from anatomy
    but list a C4 δ13C (−13.6‰), and it is nested in C4 *Lipocarpha* (Bauters 2014).
- Labels that rbcL merely cannot separate from close relatives of another state stay as
  sourced.
