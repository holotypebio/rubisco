# bac120 - Bacterial Marker Gene Phylogenetics

Machine learning project for predicting sequence evolution using phylogenetic trajectories. This repository extracts GTDB bac120 bacterial marker genes from diverse phyla, builds per-gene phylogenetic trees, and generates training data for ML models.

## Overview

The bac120 marker set comprises [**120 single-copy marker genes**](https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/bac120_msa_marker_info.tsv) from PFAM v33.1 and TIGRFAMs v15.0, used by GTDB for bacterial taxonomy. These genes are:
- Single-copy in ~85-91% of bacteria
- Ubiquitous across ~85-95% of bacteria
- Examples: Ribosomal proteins (S8, S9, L10), GrpE, PNPase

## Data Status

| Component | Count | Notes |
|-----------|-------|-------|
| Genomes downloaded | 446,430 | Compressed .fna.zst files (~600GB) |
| Markers extracted | 125 | From GTDB-Tk identify |
| Target phyla | 5 | See below |

### Target Phyla

| Phylum | Genomes | Trees | Tips | Status |
|--------|---------|-------|------|--------|
| Cyanobacteriota | 2,492 | 123 | - | Done |
| Bacteroidota | 22,236 | 124 | 2.58M | Done |
| Actinomycetota | 49,808 | 116 | 5.48M | Done |
| Bacillota | 122,669 | 122 | - | Trees done, trajectories pending |
| Pseudomonadota | 249,229 | - | - | Not started |

S3: `s3://pegasus-training-data/trajectories/` (prefix: `bac120-{phylum}-{marker}/`)
Auspice: `nextstrain.org/groups/trajectories-private/bac120/{phylum}/{marker}`

## Data Flow

```
NCBI RefSeq genomes (by phylum)
    ↓ download_genomes.py
Compressed bacterial genomes (.fna.zst)
    ↓ GTDB-Tk identify
bac120 marker gene extraction
    ↓ collect_markers.py
Per-marker sequences + metadata
    ↓ phylogenetic/Snakefile
Per-marker phylogenetic trees (Auspice JSON)
    ↓ ~/trajectory
Evolutionary trajectories for ML training
```

## Quick Start

### Prerequisites

```bash
# Install GTDB-Tk and download reference data (~85GB)
conda install -c bioconda gtdbtk
gtdbtk download_data --out /data/gtdbtk/release226

# Set environment variable (add to ~/.bashrc)
export GTDBTK_DATA_PATH=/data/gtdbtk/release226
```

### Run Pipeline

```bash
# 1. Download bacterial genomes
cd ingest
snakemake download_all --cores 16

# 2. Run GTDB-Tk marker extraction (requires 128GB+ RAM)
snakemake results/gtdbtk/.done --cores 128

# 3. Collect markers into per-marker directories
snakemake collect_all --cores 1

# 4. Build phylogenetic trees
cd ../phylogenetic
snakemake all --cores 8
```

### Build a Single Marker

```bash
cd phylogenetic
snakemake auspice/PF00380.20/PF00380.20.json --cores 8
```

## Directory Structure

```
bac120/
├── ingest/                     # Genome download + marker extraction
│   ├── Snakefile
│   ├── scripts/
│   │   ├── download_genomes.py
│   │   └── collect_markers.py
│   ├── data/ -> /data/bac120/ingest
│   └── results/ -> /data/bac120/ingest_results
│
├── phylogenetic/               # Tree building
│   ├── Snakefile
│   ├── scripts/
│   ├── results/                # Intermediate files
│   └── auspice/                # Output trees (JSON)
│
├── README.md                   # This file
└── CLAUDE.md                   # Development notes
```

## Configuration

Edit `ingest/config.yaml` to customize:
- Target phyla
- Samples per phylum (default: 500)
- Genome type (complete, representative, all)
- GTDB-Tk data path

Edit `phylogenetic/defaults/config.yaml` to customize:
- Subsample size per marker (default: 5000)
- Minimum sequence length
- Traits to infer

## Dependencies

### System Requirements
- 128GB+ RAM (for GTDB-Tk)
- ~3TB disk space total:
  - 600GB for compressed genomes
  - 2.2TB for decompressed genomes (temporary)
  - 85GB for GTDB-Tk reference data

### Software
- **GTDB-Tk**: `conda install -c bioconda gtdbtk`
- **GTDB-Tk reference data**: `gtdbtk download_data --out /data/gtdbtk`
- **NCBI Datasets CLI**: For genome downloads
- **Nextstrain/augur stack**: For phylogenetic analysis
- **Snakemake 8.0+**: Workflow management

## Related Repositories

- [**rdrp**](https://github.com/pegasus-research/rdrp): Viral RdRp phylogenetics (Paramyxoviridae, Flaviviridae, Picornaviridae)
- [**odb**](https://github.com/pegasus-research/odb): Eukaryotic OrthoDB marker gene phylogenetics
- [**trajectories**](https://github.com/blab/trajectories): Converts phylogenetic trees to ML training data
