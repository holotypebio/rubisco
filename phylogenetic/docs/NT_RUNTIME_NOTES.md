# bac120 Nucleotide Phylogenetic Runs: Runtime Notes

**Purpose**: Document performance metrics from the original NT tree-building runs (Feb–Apr 2026) to compare with the AA rebuild currently in progress.

**Scope**: 5 phyla, ~120 markers each, ~446k total genomes.

---

## Executive Summary

All 5 phyla completed NT phylo builds using VeryFastTree (VFT) for trees. Total wall-clock per phylum spanned 2–3 weeks (ingest+phylo+trajectory), with peak per-marker tree-building times of **8–18 hours** at 249k taxa. Tree building dominated the cost; ancestral reconstruction and export scaled with alignment file size and tree depth.

**Key bottlenecks**:
- **Pseudomonadota**: 249k taxa, largest alignments (40 GB), longest per-marker times (VFT SPR 8–18h). Ancestral memory 134 GB. 8 markers needed OOM retry.
- **Bacillota**: 122k taxa, successful two-stage trimming (57k→6k columns), reduced ancestral memory 157→15 GB via aggressive trim.
- **Smaller phyla** (Cyano 2.5k, Bacter/Actino 22k–50k): faster, RAxML-NG or VFT both viable.

---

## Per-Phylum NT Run Summary

### Cyanobacteriota (2,492 genomes, ~124 markers)
**Status**: COMPLETE (early 2026, date not recorded in CLAUDE.md)
- **Tool**: RAxML-NG (switched from IQ-TREE 2026-02-10 session)
- **Markers completed**: 123–124 trees
- **Trajectory output**: S3 `bac120-cyano-{marker}-xs/` (size tier: extra-small)
- **Notes**: Smallest phylum, fast marker processing. No OOM episodes documented.

### Bacteroidota (22,236 genomes, ~124 markers)
**Status**: COMPLETE (early 2026, date not recorded)
- **Tool**: RAxML-NG (v2.0-beta3 from 2026-02-14 onward)
- **Markers completed**: 124 trees
- **Trajectory output**: S3 `bac120-bacteroidota-{marker}-sm/` (size tier: small, 22 GB reported)
- **Notes**: Benchmark from 2026-02-22 VFT integration session:
  - 5 bacteroidota markers (22k seqs) compared: **VFT 2–5x less memory than RAxML-NG**.
  - VFT: 4–9x less memory than IQ-TREE (which OOM'd on 50k taxa).

### Actinomycetota (49,808 genomes, ~134 markers)
**Status**: COMPLETE (2026-03-06)
- **Tool**: RAxML-NG (`--search --opt-topology nni --tree pars{2}`)
- **Markers completed**: 118 auspice JSONs (16 failed: 9 alignment, 7 RAxML-NG OOM/segfault)
  - Final: 116/118 trajectories generated (2 markers had no auspice)
- **Trajectory output**: S3 `bac120-actinomycetota-{marker}-sm/` (19.8 GB)
- **Peak benchmark** (2026-02-22):
  - **1 actinomycetota marker (50k taxa)**: VFT **101 min / 1.7 GB** vs RAxML-NG **4.5h / 17 GB** vs IQ-TREE OOM
  - VFT wins on likelihood (lnL) and memory
- **Notes**: RAxML-NG v2 beta bugs (OOM at 30–50 GB, segfaults during parsimony) triggered 7 marker failures.
  - TIGR02386 (49k taxa, 10k patterns): RAxML-NG `--opt-topology nni` = **4h38m wall / 17 GB RAM** (vs IQ-TREE 4h33m / 47 GB).

### Bacillota (122,669 genomes, 122 markers)
**Status**: COMPLETE (2026-03-13 start, full completion ~end of March)
- **Tool**: VeryFastTree (`-gtr -nt -gamma -threads 16`)
- **Markers completed**: 122 trees, 122 auspice JSONs
- **Trajectory output**: S3 `bac120-bacillota-{marker}-md/` (51 GB)
- **Resource profile**:
  - VeryFastTree: **4–36 GB RAM each** (per 122k-taxa alignment)
  - Two-stage trimming: Stage 1 (minimal, for tree) → `aligned.fasta` (57k columns), Stage 2 (aggressive trim for ancestral) → `aligned_ancestral.fasta` (6k columns)
  - Trimming **reduced ancestral memory**: 157 GB → 15 GB (via `ancestral_trim_threshold: 0.001`)
  - Tree topology unaffected (built on full 57k-column alignment); ancestral accuracy improved (fewer imputed positions)
- **Pipeline issues resolved**:
  - Standard MAFFT OOM'd on O(n²) distance matrix for 122k seqs → switched to `--parttree`
  - GTDB-Tk batched processing: 7 batches, ~10.5 hours
  - Dynamic `mem_gb` scaling: trim (5× alignment filesize), tree (4× alignment filesize), refine (15×), ancestral (33×)
  - Multiple OOM episodes → resolved by increasing `mem_gb` and serial execution for largest markers
- **Notes**: Snakemake parallelization: `--cores 96` (3 concurrent tree builds × 32 threads each).

### Pseudomonadota (249,229 genomes, 122 markers)
**Status**: COMPLETE (2026-04-05 to 2026-04-27, ~22 days total)
- **Tool**: VeryFastTree (`-gtr -nt -gamma -threads 16`)
- **Markers completed**: 122 trees, 122 auspice JSONs
- **Trajectory output**: S3 `bac120-pseudomonadota-{marker}-lg/` (85 GB)
- **Timeline**:
  - GTDB-Tk ingest: 13 batches, **~21 hours** (ARG_MAX bug fix: switched `mv` glob to `find -exec mv -t`)
  - Markers extraction: per-batch via `collect_markers`
- **Tree building**:
  - **Per-marker wall times**: VFT SPR **8–18 hours** at 249k taxa
  - Largest markers: 40 GB alignments → need **60+ GB RSS** for VFT
  - 8 markers needed **serial retry** (OOM from concurrent memory pressure with `--cores 96`)
- **Memory profile**:
  - Dynamic resources: trim (5×), tree (4×), refine (15×), ancestral (33× alignment filesize)
  - **Ancestral reconstruction**: ~30× aligned_ancestral.fasta size
    - Largest markers: **134 GB RSS** for ancestral step
- **Post-processing**:
  - N→gap conversion: `sed -i '/^>/!s/N/-/g'` applied after trees (kept gaps as `-` instead of imputed N), then reran ancestral+export
  - Caution: `--rerun-triggers mtime` triggers rebuilds; use `--allowed-rules` or `touch` tree files to avoid
- **Trajectory pipeline**:
  - alignment.py deceleration on deep trees (~75 nodes/s → 1.5 nodes/s); 280k-node tree took **~17 hours**

---

## Per-Stage Timings

### Alignment (`augur align` or MAFFT)
- **Small phyla (2.5k seqs)**: Standard MAFFT, seconds
- **Bacillota (122k seqs)**: MAFFT `--parttree` (avoids O(n²) distance matrix OOM)
- **Pseudomonadota (249k seqs)**: MAFFT `--parttree --retree 1 --thread 8`
- **Benchmark**: Not explicitly timed in logs, but aligner parallelizes well with `--nthreads 8`

### Tree Building
| Scale | Tool | Time | Memory |
|-------|------|------|--------|
| 50k taxa | VFT (NT: -gtr -nt -gamma) | 101 min | 1.7 GB |
| 50k taxa | RAxML-NG (NT: GTR+G, NNI) | 4.5 h | 17 GB |
| 22k taxa | IQ-TREE (augur default) | fast | OOM on 50k+ |
| 122k taxa | VFT | 4–36 GB (per marker) | varies |
| 249k taxa | VFT SPR | 8–18 h | 40–60 GB |

**Note**: VFT `-gamma` produced `-nan` LogLk on very large trees (50k+) due to numerical precision, but tree/branch lengths unaffected. Dropped `-gamma` in AA mode (commit `c03d282`) due to hang on certain AA markers (TIGR00435, 00634, 01128 in cyano; TIGR00396, 00580, 01953 in actino).

### Refine & Ancestral
| Phylum | Seqs | Alignment (tree) | Alignment (ancestral) | Tree-building | Refine+Ancestral | Notes |
|--------|------|-----|-----|----------|--------|-------|
| Cyano | 2.5k | small | small | seconds | <1 min | Not timed |
| Bacter | 22k | ~2 GB | ~2 GB | minutes | <1 min | Not timed |
| Actino | 49k | ~8 GB | ~8 GB | hours | 1–5 min | RAxML-NG OOM on 7 markers |
| Bacillota | 122k | full 57k col | trimmed 6k col | varies | 7–20 sec | Two-stage trim critical |
| Pseudo | 249k | ~40 GB | ~40 GB | 8–18 h | 1–3 h | ancestral 134 GB RSS, 30× align size |

**Key observations**:
- **Refine** (`augur refine`): **O(N²) Bio.Phylo.ladderize()** bottleneck on unbalanced trees from RAxML-NG `--search1` (36k near-zero branches on 53k actino TIGR00006 caused 70+ min hang). Workaround: skip refine for pathological trees, use ete3 to name internal nodes + treetime with faster method.
- **Ancestral** (`augur ancestral` NT, or `treetime ancestral --aa` for AA): scales linearly with alignment file size and tree depth. Largest markers hit 134 GB RSS; trajectory alignment.py decelerates on deep trees (280k-node tree ~17h).

### Export
- Snakemake 90+ concurrent exports caused OOM on 184 GB machine (1.6 GB per `nt_muts.json` at 49k taxa). Fixed with `resources: mem_gb` capping + serial execution.
- `augur export` segfault on validation at 49k+ taxa → fixed with `--skip-validation`.

---

## Tools & Parameters Reference Table

### Alignment
```
augur align (small phyla <50k):
  --nthreads 8
  --sequences input.fasta
  --output output.fasta

MAFFT --parttree (large phyla >50k):
  --reorder --anysymbol --nomemsave --parttree
  --retree 1 --thread 8
  input.fasta > output.fasta
```

### Tree Building
```
VeryFastTree (NT mode, production default):
  VeryFastTree -gtr -nt -gamma -threads 16
    -out tree.nwk alignment.fasta
  
  (AA mode, without -gamma due to numerical issues):
  VeryFastTree -lg -threads 16
    -out tree.nwk alignment.fasta

RAxML-NG (fallback for VFT timeout/NaNs):
  raxml-ng --search1 --msa alignment.fasta
    --model GTR+G (NT) or LG+G (AA)
    --opt-topology nni
    --threads 32
    --seed 42
    --prefix results/marker/raxml
    --extra pythia-off
    --force perf_threads
  cp results/marker/raxml.raxml.bestTreeCollapsed tree.nwk
```

### Refinement & Ancestral
```
augur refine (NT):
  --tree tree.nwk
  --alignment aligned_ancestral.fasta
  --metadata metadata.tsv
  --metadata-id-columns genome_id
  --branch-length-inference auto
  --output-tree tree.nwk
  --output-node-data branch_lengths.json
  export AUGUR_RECURSION_LIMIT=100000

augur ancestral (NT):
  --tree tree.nwk
  --alignment aligned_ancestral.fasta
  --output-node-data nt_muts.json
  --inference joint

treetime ancestral (AA):
  --aln aligned_ancestral.fasta
  --tree tree.nwk
  --aa
  --method-anc ml  (or parsimony/fitch for unbalanced trees)
  --outdir treetime_aa/
```

### Export
```
augur export v2:
  --tree tree.nwk
  --metadata metadata.tsv
  --node-data branch_lengths.json nt_muts.json traits.json
  --colors colors.tsv
  --auspice-config auspice_config.json
  --include-root-sequence-inline
  --skip-validation
  --output auspice/marker/marker.json
  export AUGUR_RECURSION_LIMIT=100000
```

### Traits
```
augur traits:
  --tree tree.nwk
  --metadata metadata.tsv
  --columns phylum
  --sampling-bias-correction 3
  --confidence
  --output-node-data traits.json
  export AUGUR_RECURSION_LIMIT=100000
```

---

## Known Issues & Resolutions

### VFT Numerical Issues
- `-gamma` parameter causes hang / "PairLogLk numerical problem" on certain large AA markers → **dropped `-gamma` in AA mode** (commit `c03d282`).
- Some markers still spin without `-gamma` at large scale (e.g., 53k actino TIGR00006) → **RAxML-NG `--search1` fallback** with 5-minute timeout in Snakefile.

### RAxML-NG v2 Beta Bugs
- **OOM**: 30–50 GB on large markers; concurrent runs on 184 GB machine failed.
- **Segfaults**: parsimony tree generation crashes (TIGR03725, others).
- **NNI numerical error**: "BL opt converged to a worse likelihood score" (TIGR00460).
- **Workaround**: Switch to VFT, or use RAxML-NG `--search1` (single-round NNI) for faster bailout.

### Bio.Phylo O(N²) Bottleneck
- `augur refine` hangs in `Bio.Phylo.ladderize()` on unbalanced trees (many near-zero branches from RAxML `--search1`).
- Example: actino TIGR00006 from RAxML-NG `--search1` had 36k near-zero branches → 70+ min refine hang.
- **Workaround**: Skip refine, use ete3 to name nodes, run treetime with `--method-anc parsimony` or `fitch`.

### MAFFT O(n²) Distance Matrix OOM
- Standard MAFFT OOM'd on 122k+ seqs → **use `--parttree` flag** (builds neighbor-joining guide tree on subsets).

### Alignment Inflation & N Imputation (Fixed)
- **Historical issue** (pre-2026-04-11): augur filled gaps with `N`, then TreeTime imputed `N` → `ACGT`, polluting ~90% of sequences.
- **Fix applied 2026-04-11**: gaps now stay as `-` (missing data). All production NT runs used the fixed pipeline.
- **Post-build cleanup**: N→gap conversion `sed -i '/^>/!s/N/-/g'` applied to old alignments, then reran ancestral+export.

### Snakemake Memory Flood
- `augur export` loading 1.6 GB `nt_muts.json` per marker × 90+ concurrent jobs → OOM.
- **Fix**: Add `resources: mem_gb = 30` to export rule; run with `snakemake --resources mem_gb=160`.

### Killing Snakemake Leaves Child Processes
- VFT, augur, RAxML-NG children continue running after snakemake kill → **must kill children separately** (`pkill -f VeryFastTree`, etc.).

---

## Comparison Points for AA Rebuild

### Expected Scalability
1. **Smaller alignments**: AA alignments typically 3–4× shorter (codon translation vs nucleotides), so memory for alignment, refine, and ancestral should scale down proportionally.
2. **Longer per-marker times**: AA markers with pathological alignments (low sequence identity, high gap content) may require RAxML-NG fallback more often than NT.
3. **VFT without -gamma**: AA markers use `-lg` (Le-Gascuel) without `-gamma` to avoid numerical hang → branch lengths less comparable across markers but tree topology stable.
4. **Ancestral depth**: AA trajectories using `treetime ancestral --aa` on deep trees (249k tips) will hit the alignment.py deceleration (~1.5 nodes/s at 280k nodes = ~17h).

### Benchmarks from AA Pilot (2026-06-06 to 06-07)
Three markers (cyano, bacter, actino × PF00380.20, TIGR00006, TIGR03625):
- AA vs NT trees share **67–80% of bipartitions**, with shared splits holding **~75–91% of total tree length**.
- RF distance alone (which read ~30% agreement) was misleading; backbone agreement is strong, disagreement at tip-level low-signal terminals.

### Estimated AA Workload
- **Cyano**: 124 markers, 2.5k seqs → fast (VFT <5 min/marker)
- **Bacter**: 124 markers, 22k seqs → moderate (VFT 5–30 min/marker)
- **Actino**: 134 markers, 49k seqs → 1–2 hours/marker with RAxML-NG fallback on pathological ones
- **Bacillota**: 122 markers, 122k seqs → VFT SPR ~2–4 hours/marker (shorter alignments, balanced trees expected)
- **Pseudo**: 122 markers, 249k seqs → **largest bottleneck**, expect VFT SPR 4–10 hours/marker (shorter alignments than NT, but scale still dominates)

---

## References

- CLAUDE.md: Session history 2026-02-22 (VFT integration), 2026-03-13 (Bacillota), 2026-04-05–04-27 (Pseudomonadota), 2026-06-06–06-07 (AA pilot)
- Memory files: `bac120-divergence-regen.md`, `bacillota-tigr00580-broken.md`, `trajectory_pairwise_train_limit.md`
- Configuration: `phylogenetic/Snakefile` (tree rule, dynamic mem_gb), `phylogenetic/defaults/config.yaml` (markers, subsample, tree_builder)
- Tree comparison: `/home/ec2-user/bac120/phylogenetic/tree_comparison/README.md` (VFT vs RAxML-NG vs IQ-TREE benchmarks)
