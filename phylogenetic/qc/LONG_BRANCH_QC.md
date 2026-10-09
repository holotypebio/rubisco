# bac120 QC Cleanup Plan

Plan to clean the bac120 training data by removing long-branch outlier tips
("bad genomes" that contribute disproportionate fake substitutions to the
trees). For ML diffusion-model training quality.

## QC findings — what we learned

Tip-exclusion lists are in `phylogenetic/qc/{phylum}-bad-tips.txt`, generated
by `phylogenetic/qc/make_exclude.py` (threshold: tip flagged in ≥50 markers
with terminal bl > 50× marker median).

| phylum   | tips flagged | % dataset | tree-length reduction (post-QC vs pre-QC) |
|----------|------------:|---------:|----:|
| cyano    |        90 |   3.6 % | **30-45 %** |
| bacter   |        15 |   0.07 % | 2.0 % |
| actino   |       210 |   0.42 % | **10.2 %** |
| bacillota |     1214 |   1.0 %  | TBD (~5-15 % expected by interpolation) |
| pseudo   |       490 |   0.20 % | ~1-2 % (per pilot) |

### Key observation
The relationship between tip-fraction-removed and tree-length-reduced is
**highly non-linear** — bad tips contribute hugely disproportionate amounts of
the tree's evolutionary content:

- Cyano: removing **3.6 %** of tips drops **30-45 %** of tree length → bad tips
  carried ~10× their fair share.
- Actino: removing **0.42 %** drops **10 %** → ~24× their fair share.

For actino specifically: 38 of those 210 outlier genomes had **terminal
branches pegged at exactly bl=5.994** (RAxML-NG's `--blmax` cap), which is
the optimizer's way of saying "this sequence is so different that I gave up
optimizing." Those branches aren't measuring real evolution — they're
artifacts of contaminated MAGs, misassemblies, or misclassified genomes
that landed in the wrong phylum.

### Cost-benefit
- **Worth full ancestral rerun + tip exclusion**: cyano, actino. Big
  branch-length reductions justify the compute.
- **Tip exclusion only (no ancestral rerun)**: bacter, pseudo. ≤2 %
  improvement isn't worth re-running ancestral on 22-249k-tip alignments.
- **TBD**: bacillota. Needs the same regen-and-compare to know.

## Plan

### Per-phylum action

| phylum   | ancestral rerun | tip-exclusion at trajectory regen | source of post-QC auspice |
|----------|---|---|---|
| cyano    | ✅ done   | ☐ todo | S3: `pegasus-rayan/archive/auspice/bac120/cyanobacteriota_post_qc_apr2026.tar.zst` |
| bacter   | ✗ skip (already done as proof, won't deploy)   | ☐ todo | use existing nextstrain auspice |
| actino   | ✅ done   | ☐ todo | S3: `pegasus-rayan/archive/auspice/bac120/` (not yet uploaded; in `/tmp/auspice_dl/actinomycetota_postqc/` until then) |
| bacillota | ☐ measure first  | ☐ todo | TBD |
| pseudo   | ✗ skip            | ☐ todo | use existing nextstrain auspice |

### Trajectory regen layout
- Local output dir: `~/trajectories/results/bac120-{phylum}-{marker}-{size}-postqc/`
  (parallel to the existing `bac120-…` prod-dir naming)
- S3 destination: `s3://pegasus-training-data/trajectories/bac120-{phylum}-{marker}-{size}-postqc/`
  (parallel namespace; doesn't clobber existing prod prefix)
- yaml analysis names: same `-postqc` suffix
- Mechanism: `--exclude-tips ../bac120/phylogenetic/qc/{phylum}-bad-tips.txt`
  via the qc/tip-filter branch (already in `regen-bac120` local branch
  combining qc/tip-filter + dynamic-mem-gb + fix/trajectory-gap-trim)

### What still needs deciding
1. **bacillota measurement** — run the same compare to know if ancestral
   rerun is worth it for the 1214 tips.
2. **deployment** — once post-QC trajectories exist, swap from prod prefix
   or keep parallel. Probably parallel for a release/comparison phase, then
   swap.
3. **upload to nextstrain** — only worthwhile if we're committing to the
   post-QC dataset as the canonical version. Otherwise leave as locally
   reproducible from the regen pipeline.
4. **gaps vs no-gaps in trajectories** — current prod is gap-stripped
   (substitution-only training). `fix/trajectory-gap-trim` on the
   trajectories repo *preserves* gaps. If we run regen with that branch,
   the new trajectories will include frameshift gaps from MAFFT's non-
   codon-aware alignment (~97 % of cyano alignment tips contain a
   frameshift-style gap). Decide: keep parity with prod (drop the
   gap-trim alignment.py change from regen) OR commit to indel-aware
   training (need codon-aware re-alignment first, otherwise model learns
   alignment artifacts).


## Related analyses (moved out 2026-07)

The alignment-coordinate frameshift measurement, the per-trajectory ORF
audit (SAME/DIFF/NONSENSE/FSDEL/UNKNOWN tables), and the reversion/saturation
analysis that used to live in this file now live in
`phylogenetic/docs/ANCESTRAL_ASR_NOTES.md` (they're ancestral/alignment-quality
findings, not long-branch QC).

## Backups (so this is safe to do)
All current "clean" cyano/bacter/actino/bacillota/pseudo state is backed up
on `s3://pegasus-rayan/archive/`:
- Phylogenetics (alignments + trees + intermediate JSONs):
  `phylogenetic_backup/bac120/{phylum}.tar.zst` (and `_apr2026.tar.zst` for
  the post-N→gap-conversion versions)
- Auspice JSONs: `auspice/bac120/{phylum}_auspice_apr2026.tar.zst` (live
  state at time of backup)
- Trajectories: `trajectories_backup/bac120/{phylum}_apr2026.tar.zst`

Post-QC artifacts will be backed up under suffix `_postqc_may2026` or similar.
