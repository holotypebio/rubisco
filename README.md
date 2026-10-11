# rubisco: a codon-aware rbcL phylogeny of green plants

Builds one large, codon-aware phylogeny of **rbcL**, the plastid-encoded large subunit of Rubisco,
across Viridiplantae (land plants and green algae). Ancestral nucleotide sequences are reconstructed
on the tree, so every branch carries in-frame substitutions for empirical models of protein
evolution.

rbcL combines strong background conservation with lineage-specific adaptation. Most notably, C4
photosynthesis evolved independently many times, and published candidate sites such as residues
309 and 328 change repeatedly in those lineages. That makes rbcL a test case for adaptive rather
than purely purifying evolution. The original requirements are in
[`notes/2026-10-08-rubisco-rbcl-dataset-plan.md`](notes/2026-10-08-rubisco-rbcl-dataset-plan.md).

## Data flow

```
NCBI Nucleotide: rbcL[Gene Name] AND txid33090[Organism:exp]
    ↓  ingest/        frozen snapshot → rbcL CDS extraction → QC tiers → duplicate mapping
ingest/results/markers/rbcL/{sequences.fasta, metadata.tsv}
    ↓  phylogenetic/  protein-guided codon alignment → VeryFastTree → root → TreeTime → export
phylogenetic/auspice/rubisco-nt-full_rbcL.json
```

Each workflow has its own README with the full method, decisions and outputs:
[`ingest/README.md`](ingest/README.md) and [`phylogenetic/README.md`](phylogenetic/README.md).

## Current build (snapshot `2026-10-09`)

| stage | count |
|---|---:|
| NCBI records matching the query | 332,600 |
| records archived (40 records over 2 Mb skipped: nuclear chromosomes and scaffolds) | 332,560 |
| rbcL CDS candidates | 326,483 |
| complete (`core`) / `near_complete` / `partial` / `excluded` | 72,443 / 39,449 / 198,310 / 16,281 |
| tree tips: core + near-complete, one per distinct sequence per species, 17 excluded after review | 62,318 |
| codon alignment | 500 codons (1,500 nt) |
| internal nodes the substitutions pipeline cannot score | 0.15% (54 of 36,478) |

## Quick start

```bash
conda env create -f environment.yml
conda activate rubisco

# 1. Snapshot NCBI and build the tree input (needs network; ~2 h, mostly downloading)
cd ingest
export NCBI_EMAIL=...       # recommended; NCBI_API_KEY optional
snakemake --cores 10 --rerun-triggers mtime

# 2. Build the phylogeny (~20 min on 10 cores)
cd ../phylogenetic
snakemake --cores 10 --rerun-triggers mtime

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
delete it to "refresh" the data: a new snapshot belongs in a new working directory.

## Using the output

- **Coordinates.** Positions are in the 1,500-nt codon alignment. `phylogenetic/results/rbcL/column_map.tsv`
  maps each codon to spinach rbcL (`NP_054944.1`) residue numbers: residue 309 is nt 946–948 and
  residue 328 is nt 1003–1005.
- **Divergence units.** `div` is in **nucleotide** substitutions per site; the median root-to-tip
  is about 3.1. The bac120 datasets used amino-acid units, so divergence thresholds tuned on them
  (e.g. `max_divergence: 1.0` in the substitutions pipeline) need recalibrating.
- **Names.** The file is `rubisco-nt-full_rbcL.json`. Underscores map to `/` in Nextstrain dataset
  paths (`…/rubisco-nt-full/rbcL`), mirroring `bac120-nt-full/{phylum}/{marker}`. Its analysis key
  in the substitutions repo is `rubisco-nt-full-rbcL`, all hyphens, like
  `bac120-nt-full-cyano-PF00380.20`. That key namespaces node ids, so never rename it.

## Related repositories

- **[bac120](https://github.com/pegasus-research/bac120)**: this repo began as a copy of bac120
  (baseline commit `9ab8e23`). Its `CLAUDE.md`, `DIARY.md` and `phylogenetic/docs/` hold the
  investigation history behind the nt-full recipe used here.
- **[odb](https://github.com/pegasus-research/odb)**: the full-CDS chain whose back-translation,
  column floor and annotation scripts were adapted here.
- **[substitutions](https://github.com/pegasus-research/substitutions)**: turns nt-full datasets
  into substitution and trajectory training data.
- **[next-step-prediction](https://github.com/pegasus-research/next-step-prediction)**: the
  next-substitution modeling work these datasets feed.
