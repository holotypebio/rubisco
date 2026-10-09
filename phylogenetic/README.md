# Phylogenetic - Tree Building

Builds phylogenetic trees for each bac120 marker gene using the Nextstrain/augur stack.

## Workflow

For each marker gene:
1. **filter**: Subsample sequences (max 5000) and filter by length
2. **align**: Multiple sequence alignment with MAFFT
3. **tree**: Build tree with IQ-TREE
4. **refine**: Optimize branch lengths, midpoint root
5. **ancestral**: Reconstruct ancestral sequences
6. **traits**: Infer ancestral phylum assignments
7. **colors**: Generate color scheme
8. **export**: Create Auspice JSON

## Usage

```bash
# Build trees for all markers
snakemake all --cores 8

# Build tree for a specific marker
snakemake auspice/PF00380.20/PF00380.20.json --cores 8

# Build trees for specific markers
snakemake --config markers='["PF00380.20", "TIGR00006"]' --cores 8

# Clean all outputs
snakemake clean

# Clean specific marker
snakemake clean_marker --config marker=PF00380.20
```

## Configuration

Edit `defaults/config.yaml`:

```yaml
strain_id_field: "genome_id"

default_marker_config:
  min_length: 100           # Minimum sequence length
  subsample_max: 5000       # Max sequences per marker
  traits:
    - phylum                # Traits to infer
```

## Output

Each marker produces an Auspice JSON file:

```
auspice/{marker}/{marker}.json
```

These can be viewed with [auspice.us](https://auspice.us) by drag-and-drop.

### Output Contents

The Auspice JSON includes:
- Phylogenetic tree with branch lengths
- Ancestral sequence reconstruction (nucleotide mutations)
- Phylum trait inference with confidence values
- Color scheme for phyla
- Root sequence

## Data Locations

| Path | Description |
|------|-------------|
| `results/{marker}/sequences.fasta` | Copied from ingest |
| `results/{marker}/metadata.tsv` | Copied from ingest |
| `results/{marker}/filtered.fasta` | Subsampled sequences |
| `results/{marker}/aligned.fasta` | MAFFT alignment |
| `results/{marker}/tree.nwk` | Refined tree (Newick) |
| `results/{marker}/nt_muts.json` | Ancestral mutations |
| `results/{marker}/traits.json` | Phylum inference |
| `auspice/{marker}/{marker}.json` | Final output |

## Dependencies

- augur (Nextstrain)
- MAFFT (via augur align)
- IQ-TREE (via augur tree)
- Python 3.8+
- Snakemake 8.0+
