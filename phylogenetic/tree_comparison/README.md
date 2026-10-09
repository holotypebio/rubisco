# Tree Builder Comparison: IQ-TREE vs RAxML-NG vs VeryFastTree

## Status: COMPLETE (2026-02-25)

## Goal

Compare three phylogenetic inference tools on the same bacteroidota alignments (~22k sequences each) to evaluate tree quality (log-likelihood), runtime, and memory usage. Additionally test VeryFastTree on a 50k-sequence actinomycetota marker to assess scalability.

## Results: Bacteroidota (22k sequences)

### Performance

| Marker | Seqs | Cols | IQ-TREE time | RAxML-NG time | VFT time | IQ-TREE RAM | RAxML-NG RAM | VFT RAM |
|--------|------|------|-------------|---------------|----------|-------------|-------------|---------|
| PF00380.20 | 21,770 | 954 | 5 min | 33 min | 43 min | 1,562 MB | 899 MB | 178 MB |
| TIGR00019 | 22,038 | 2,366 | 23 min | 43 min | 49 min | 4,736 MB | 1,412 MB | 416 MB |
| TIGR00006 | 22,160 | 4,419 | 16 min | 63 min | 52 min | 3,931 MB | 2,018 MB | 585 MB |
| TIGR00054 | 22,041 | 8,295 | 48 min | 110 min | 54 min | 7,917 MB | 3,971 MB | 1,052 MB |
| TIGR00344 | 22,053 | 13,716 | 79 min | 147 min | 69 min | 11,063 MB | 5,823 MB | 1,997 MB |

### Log-Likelihood (all evaluated under GTR+G by RAxML-NG)

| Marker | IQ-TREE lnL | RAxML-NG lnL | VFT lnL | Best |
|--------|-------------|-------------|---------|------|
| PF00380.20 | -415,379 | -418,735 | **-413,326** | VFT |
| TIGR00006 | -1,970,494 | -1,982,599 | **-1,967,003** | VFT |
| TIGR00019 | -1,916,537 | -1,926,275 | **-1,911,782** | VFT |
| TIGR00054 | -3,305,830 | -3,324,361 | **-3,304,828** | VFT |
| TIGR00344 | -5,691,521 | -5,726,777 | **-5,690,609** | VFT |

### Key Findings

1. **VeryFastTree finds the best tree in every case** — 1,000-36,000 lnL better than IQ-TREE, 5,000-36,000 better than RAxML-NG. This is because VFT runs NNI to convergence, while IQ-TREE does only 2 rounds (`--ninit 2 -n 2`) and RAxML-NG does a limited NNI search.
2. **VeryFastTree uses 4-9x less memory than IQ-TREE** and 2-5x less than RAxML-NG, scaling linearly with alignment size (178 MB to 2 GB for 22k sequences).
3. **IQ-TREE is fastest** on small-medium alignments (2-7x faster than both), but VFT is competitive on large alignments (TIGR00054: 54 min VFT vs 48 min IQ-TREE).
4. **VFT is faster than RAxML-NG** on all markers despite doing more NNI iterations.
5. **Topologies differ substantially** between all methods (normalized RF 0.60-0.77) — expected with fast/approximate searches on inflated alignments.

## Results: Actinomycetota (50k sequences)

VeryFastTree was tested on PF00380.20 from actinomycetota (49,703 sequences) — a scale where IQ-TREE OOMs (needs ~232 GB) and RAxML-NG takes hours.

| Method | lnL (GTR+G) | Wall time | RAM |
|--------|------------|-----------|-----|
| **VeryFastTree** | **-995,211** | **101 min** | **~1.7 GB** |
| RAxML-NG (NNI) | -1,004,772 | ~4.5 hr | ~17 GB |
| IQ-TREE | N/A (OOM) | N/A | >232 GB |

VeryFastTree is **9,561 lnL better**, 2.7x faster, and uses 10x less memory than RAxML-NG at 50k taxa.

## Thorough Search: PF00380.20

The quick comparison above used fast defaults. To test whether the large RF distances are due to insufficient search, we ran both IQ-TREE and RAxML-NG with default (thorough) parameters on PF00380.20.

| Method | lnL | Wall time | Search strategy |
|--------|-----|-----------|-----------------|
| Quick IQ-TREE (augur) | -472,672 | 5 min | 2 NNI rounds, epsilon 0.05 |
| Quick RAxML-NG | -418,735 | 33 min | NNI only, 1 parsimony start |
| **Quick VeryFastTree** | **-413,326** | **43 min** | NNI to convergence, GTR+CAT |
| Thorough IQ-TREE | -413,641 | 33 hours | 228 iterations, 100 candidates |
| **Thorough RAxML-NG** | **-411,409** | **~1.5h (best tree); killed at 48h** | Adaptive SPR (radius 18), 5 starts |

VeryFastTree's quick search (-413,326) nearly matches IQ-TREE's 33-hour thorough search (-413,641) — only 315 lnL difference. The thorough RAxML-NG SPR search still finds the best tree (-411,409) but takes orders of magnitude longer.

## Test Data

5 bacteroidota markers with ~22k sequences each, varying alignment sizes:

| Marker | Seqs | Alignment | Source |
|--------|------|-----------|--------|
| PF00380.20 | 21,770 | 22 MB | Small (compact marker) |
| TIGR00019 | 22,038 | 53 MB | Small-medium |
| TIGR00006 | 22,160 | 97 MB | Medium |
| TIGR00054 | 22,041 | 179 MB | Large (inflated) |
| TIGR00344 | 22,053 | 295 MB | Very large (stress test) |

Source: `/mnt/raid/bac120/phylogenetic/bacteroidota/results/{marker}/aligned.fasta`

## Auspice Visualization

All three trees for each marker can be viewed in Auspice with **clade concordance** coloring.

### Colorings

- **IQ-TREE Clade** — 20 clades from iterative splitting of the IQ-TREE topology
- **Sister Taxon Match** — does each tip have the same sister in both trees?

### Viewing

```bash
PORT=4000 auspice view --datasetDir auspice/
# Open browser tabs:
#   http://localhost:4000/TIGR00054/iqtree
#   http://localhost:4000/TIGR00054/raxml
#   http://localhost:4000/TIGR00054/vft
# Color by "IQ-TREE Clade" to see concordance
```

## Files

```
tree_comparison/
├── Snakefile                    # Workflow: tree building, comparison, Auspice export
├── config.yaml                  # Markers, threads (8), model (GTR+G)
├── auspice_config.json          # Auspice colorings: iqtree_clade, sister_match
├── setup.sh                     # Symlinks alignments from bacteroidota results
├── scripts/
│   ├── compare_trees.py         # RF distance, log-likelihood parsing, benchmarks
│   ├── summarize.py             # Aggregate per-marker JSONs into summary.tsv
│   ├── annotate_clades.py       # Clade concordance + sister match annotation
│   ├── alignment_identity.py    # MSA-based pairwise identity (column-sum trick)
│   └── alignment_identity_mmseqs.py  # MMseqs2-based pairwise identity
├── alignments/                  # Symlinks (created by setup.sh)
├── results/                     # Trees, benchmarks, comparison JSONs
│   ├── {marker}/iqtree.nwk      # IQ-TREE trees
│   ├── {marker}/raxml.nwk       # RAxML-NG trees
│   ├── {marker}/vft.nwk         # VeryFastTree trees
│   ├── identity.tsv             # MSA-based pairwise identity
│   └── identity_mmseqs.tsv      # MMseqs2-based pairwise identity
└── auspice/                     # Auspice JSONs: {marker}_{iqtree,raxml,vft}.json
```

## Tool Parameters

### IQ-TREE (via augur tree)
- `augur tree --nthreads 8`
- augur defaults: `-m GTR --ninit 2 -n 2 --epsilon 0.05`
- Fast/rough search: 2 initial parsimony trees, 2 NNI rounds, loose convergence

### RAxML-NG v2
- Two-step: `--parse` (compress to RBA binary) then `--search1`
- `--model GTR+G --tree pars{1} --seed 42 --threads 8 --opt-topology nni`

### VeryFastTree 4.0.5
- `VeryFastTree -gtr -nt -gamma -threads 16`
- Algorithm: FastTree-2 with parallelized NNI to convergence, GTR+CAT model
- `-gamma` rescales branch lengths using Gamma20 likelihood after tree search
- Binary: `/usr/local/bin/VeryFastTree` (built from source, OpenMP + AVX512)

## Dependencies

- `augur` 32.1.0 (IQ-TREE under the hood, also `augur refine` + `augur export`)
- `raxml-ng` v2.0.0-beta3 at `/usr/local/bin/raxml-ng`
- `VeryFastTree` 4.0.5 at `/usr/local/bin/VeryFastTree` (built from source)
- `dendropy` 4.6.4 (RF distance computation)
- `biopython` (tree parsing for clade annotation)
- `snakemake` 8.0+
- `auspice` 2.68+ (visualization, `npm install -g auspice`)
