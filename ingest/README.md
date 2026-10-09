# Ingest - Genome Download and Marker Extraction

Downloads bacterial genomes from NCBI and extracts bac120 marker genes using GTDB-Tk.

## Workflow

1. **download_genomes**: Download complete genomes from NCBI by phylum
2. **merge_genomes**: Decompress and merge genomes for GTDB-Tk
3. **gtdbtk_identify**: Extract bac120 marker genes
4. **collect_markers**: Organize per-marker sequences with metadata

## Usage

```bash
# Download genomes for all configured phyla
snakemake download_all --cores 16

# Run GTDB-Tk marker extraction (requires 128GB+ RAM)
snakemake results/gtdbtk/.done --cores 128

# Collect markers into per-marker directories
snakemake collect_all --cores 1

# Full pipeline
snakemake all --cores 128

# Clean up merged genomes after GTDB-Tk (saves ~2TB)
snakemake clean_merged
```

## Configuration

Edit `config.yaml` (or `defaults/config.yaml`):

```yaml
phyla:
  - pseudomonadota
  - bacillota
  - actinomycetota
  - bacteroidota
  - cyanobacteriota

samples_per_phylum: 500       # Max genomes per phylum (0 = unlimited)
genome_type: complete         # complete, representative, or all
dehydrated: true              # Use NCBI two-step download
max_workers: 10               # Parallel workers for rehydration
gtdbtk_data_path: /data/gtdbtk/release226
```

## Data Locations

| Path | Description |
|------|-------------|
| `data/{phylum}/genomes/` | Downloaded genomes (.fna.zst) |
| `data/{phylum}/download_stats.txt` | Download statistics |
| `data/merged_genomes/` | Decompressed genomes (temporary) |
| `results/gtdbtk/` | GTDB-Tk identify output |
| `results/markers/{marker}/` | Per-marker sequences + metadata |

Note: `data/` and `results/` are symlinks to `/data/checkM/ingest` and `/data/checkM/ingest_results` respectively.

## Output Format

Each marker directory contains:
- `sequences.fasta`: Aligned marker sequences
- `metadata.tsv`: Genome metadata (genome_id, phylum, species, etc.)

## Disk Space Requirements

- Compressed genomes (.fna.zst): ~600GB for 446K genomes
- Merged/decompressed genomes: ~2.2TB (temporary, for GTDB-Tk)
- GTDB-Tk output: ~50-100GB
- Per-marker sequences: ~10GB

## Dependencies

- GTDB-Tk with reference data (~85GB)
- NCBI Datasets CLI (`datasets` command)
- zstd for compression
- Python 3.8+
