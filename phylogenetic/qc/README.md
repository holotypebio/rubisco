# bac120 phylogenetic QC

Quality-control scripts and findings for the bac120 trajectory training data.
See `../../PLAN.md` for the full narrative; this is the script index.

## Two investigations live here

1. **Long-branch outlier QC** (May 2026) — identifying contaminated MAGs /
   misassemblies whose terminal branches contribute artifact substitutions.
2. **Frameshift / reversion audit** (May 2026) — checking whether the
   ancestral reconstruction produces sane protein-coding sequences, and
   whether the high reversion-to-root rate is an artifact (it isn't — it's
   saturation; see below).

## Headline findings

- **Reversion-to-root rate ~24%** on bac120 markers is **biology, not
  artifact**. It's the saturation floor (≈ Σπ², the equilibrium base
  frequencies) for orthologs diverged over ~3.5 Gyr. Confirmed three ways:
  (a) four ASR methods all converge to ~24%, (b) reversion rate climbs
  monotonically with branch depth, (c) a GTR+Gamma simulation reproduces
  ~73% of the empirical rate. Swapping ancestral tools / aligners does not
  help and is not needed.
- **Long-branch outliers** (~3-4% of tips per phylum) carry 10-45% of total
  tree length as genuine artifact. These ARE worth filtering — see the
  `*-bad-tips.txt` lists.

## Scripts

### Long-branch QC
| script | purpose |
|--------|---------|
| `qc_long_branches.py`   | flag tips with terminal branch length >> marker median |
| `qc_recurring.py`       | find tips that recur as outliers across many markers |
| `qc_clade.py`           | clade-level outlier inspection |
| `qc_alignment_check.py` | alignment sanity checks |
| `make_exclude.py`       | generate per-phylum `{phylum}-bad-tips.txt` exclusion lists (one-shot; superseded conceptually by odb `flag_div.py`) |
| `prune_bad_tips.py`     | **apply** a `{phylum}-bad-tips.txt` list to an auspice JSON — strips those tips from the tree. Run manually at export time before trajectory generation (see note below). |

### Frameshift / ancestral-quality audit
| script | purpose |
|--------|---------|
| `sanjay_audit.py`      | Sanjay-style ORF classifier (SAME_FRAME / DIFFERENT_FRAME / NONSENSE / FRAMESHIFT_DEL / UNKNOWN), per-unique-internal-node. Accepts one or many trajectory tarballs via `--tars`. |
| `sanjay_summary.py`    | cross-phylum × marker table driving `sanjay_audit.py` |
| `frameshift_audit.py`  | count internal frameshift gap runs (non-mod-3) in aligned sequences |
| `sub_counter.py`       | substitutions per trajectory edge, grouped by ancestor classification |

### Reversion / saturation analysis
| script | purpose |
|--------|---------|
| `reversion_audit.py`    | per-marker reversion-to-root rate from augur `nt_muts.json` |
| `reversion_by_depth.py` | reversion rate binned by branch depth (the saturation test) |
| `raxml_reversion.py`    | reversion rate from RAxML-NG `--ancestral` output |
| `simulate_gtr.py`       | simulate GTR+Gamma evolution down a tree (saturation control) |

## Data files

- `{phylum}-bad-tips.txt` — long-branch outlier genome IDs, one per line.
  Counts: cyano 94, bacteroidota 19, actinomycetota 214, bacillota 1218,
  pseudomonadota 494.
  **How they're used:** NOT auto-wired into any pipeline. They're applied by
  hand via `prune_bad_tips.py` to the auspice JSONs at export time, *before*
  trajectory generation. This has been done at every bac120 build — May 2026
  (NT-core regen) and July 2026 (nt-full / aa-full / aa-core) — so all current
  deployed trees + production trajectories already have these tips removed.
  `make_exclude.py` generated the lists once (May 2026); the lists +
  `prune_bad_tips.py` are the live artifacts, not the generator.
- `*_scale.txt`, `cyano_branch_summary.txt`, `cyano_recurring_outliers.txt`
  — intermediate QC reports.

## Typical invocations

```bash
# Reversion rate for all markers of a phylum (needs augur results dir)
python3 reversion_audit.py --results-dir <phylo-results> --phylum-label cyano

# Reversion rate vs branch depth (saturation test) for one marker
python3 reversion_by_depth.py --results-dir <phylo-results> --marker PF00380.20

# Sanjay-style audit; one tarball samples a tree slice, many shards aggregate
python3 sanjay_audit.py --tars forwards-train-000.tar.zst forwards-train-001.tar.zst

# GTR+Gamma simulation control
python3 simulate_gtr.py --tree tree.nwk --n-sites 519 \
    --freqs 0.282,0.231,0.214,0.273 \
    --rates 1.21,4.11,0.88,1.74,5.61,1.00 --alpha 0.50 --output sim.fasta
```

`sanjay_audit.py` / `sanjay_summary.py` read trajectory tarballs from
`$TARBALL_DIR` (default `/tmp/sanjay_audit_dl/`).
