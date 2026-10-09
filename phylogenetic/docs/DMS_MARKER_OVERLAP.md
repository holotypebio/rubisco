# Which bac120 markers have published DMS

> Extracted from `~/bac120/CLAUDE.md` on 2026-09-17 (session-log entry dated 2026-09-08:
> "which bac120 markers have published DMS (lit search) — and a false negative corrected").
> Nothing below is summarised; the numbers, citations and ⚠ warnings are carried over verbatim.

## Method

**Do it this way, not by gene name.** The 123 marker HMMs from
`/mnt/raid/db/gtdbtk/release226/markers/{pfam,tigrfam}/individual_hmms/` hmmsearched against every
target in **ProteinGym** (217 assays, `reference_files/DMS_substitutions.csv`) and **MaveDB**
(2,796 target genes via `api.mavedb.org/api/v1/target-genes`, protein + translated-DNA), plus a
literature sweep for genes neither catalog carries.

## Full-length functional scans — 2 markers

| marker | gene | study | scale |
|---|---|---|---|
| **TIGR02191** | `rnc` / RNase III | Weeks & Ostermeier 2023, MBE `msad047` | 4,277 singles, whole 226-aa gene, activity **and** fitness readouts |
| **TIGR02013** | `rpoB` | Choudhury 2023, Nat Commun `s41467-023-41882-7` | ~6,000 variants but **residues 500-600 only** (~7 % of the protein); ENA `PRJEB59215` + Dryad, in neither catalog |

## Folding-stability on isolated 40-72 aa domains (Tsuboyama 2023) — 4 markers

`rplT`/bL20 (TIGR01032, Aquifex), `nusG` (TIGR00922, Mtb), `nusA` (TIGR01953, E. coli),
`rplI`/bL9 (TIGR00158, Geobacillus, **MaveDB only**).

⚠ ΔG of a fragment in isolation is not organismal fitness — a different quantity.
⚠ `nusA`'s 69-aa construct scores **below threshold against its own marker HMM**; it was matched by
identity, so an HMM-only sweep under-reports this tier.

## Confirmed absent

`gyrA`/`gyrB`, `dnaA`, `ftsZ`, `secA`/`secY`, `dnaK`, `atpD`, the pol-III subunits, the other ~20
ribosomal proteins, and all 11 aaRS except via human FARS2.

⚠ The "DMS of essential bacterial proteins" paper (Nat Commun 2023 `s41467-023-35940-3`) scanned
FabZ, LpxC and **MurA** — a different enzyme from bac120's `murC`/`murD`. Eukaryotic orthologs of
markers do have DMS (`purB`↔ADSL E=9e-130, `pheS`/`pheT`↔FARS2 E=1.4e-47, `recA`↔RAD51D weakly);
hits from EngA/Obg/LepA/IF-2 to KRAS are the P-loop fold only and are noise.

## ⚠⚠ Correction to `~/dms/CLAUDE.md` (fixed there 2026-09-08)

It claimed *no* DMS protein is a bac120 marker, citing "one weak hit: RNC vs a cyanobacteria
sequence, e=3.8e-4, not meaningful". `rnc` **is** TIGR02191. The search had been run as
`mmseqs easy-search --search-type 3` = **nucleotide vs nucleotide**; across ~1 Gyr of bacterial
divergence synonymous sites are saturated and nt-level search cannot see orthology. At protein
level: E. coli RNase III vs the TIGR02191 model **8.6e-77**, vs our translated cyano marker
sequences **4.2e-38**.

⇒ **Never test deep orthology at the nucleotide level.**

The same file's Section A2 had already found RNC homologs abundantly with `--search-type 1`; the
document contradicted itself and the nt result was the wrong one. Rescanning all 19 in-house WT
sequences against all 123 marker HMMs returns exactly one hit, so 18-of-19 out-of-distribution is
now *verified* rather than assumed.

⇒ The panel is **not** a uniform out-of-distribution set — do not average the 19 into one number.

⇒ `rnc` is the best available zero-shot eval: published in all five phyla
(`bac120-nt-full-{cyano,bacter,actino,bacillota,pseudo}-TIGR02191`), so a low score cannot be
explained away by distribution shift.
