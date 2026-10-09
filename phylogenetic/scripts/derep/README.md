# Dereplication weights + leaf-selection bitvectors

Tooling behind `s3://pegasus-training-data/trajectories/derep/`. Kept in the repo because it is
**not** a twenty-minute rebuild — the thinning needs a subtree-diameter collapse plus a refinement
loop to a fixed point, and the taxonomy path needs accession → tax_id → species-rank resolution
through the NCBI tree. The one-shot campaign scripts are deliberately *not* here (see
`../../docs/PUBLISHING_OPS.md`); these are.

All stdlib-only. Inputs are S3 + a local NCBI taxdump.

## Pipeline

    # 1. weights: give every bac120 genome a real species key
    build_weights_v2.py        GTDB where covered, NCBI otherwise, namespaces reconciled on the
                               normalised binomial. Recomputes species_count/keep/w_hard/w_soft/w_sqrt.
    taxlib.py                  accession -> tax_id -> species-rank ancestor (NCBI taxdump)
    make_lineage.py            materialise the lineage table taxlib needs
    mktaxpkl.py                accession -> (genus, family) pickle, from the published v2 weights
    parse_gsum.py              parse NCBI assembly summaries

    # 2. per-tree leaf sets
    extract_leaves.py          stream one auspice.json from S3 -> sorted leaf names

    # 3. selection masks
    build_bac120_v2.py         CANONICAL. Reads species/keep OUT OF the published weights file so
                               the two artifacts cannot drift. Per-tree fallback when a species'
                               global representative is absent from that tree.
    build_odb.py               same for odb-{mammalia,fungi}, species via NCBI
    split_keep.py              split a selection TSV into per-analysis keep sets

    # 4. distance thinning
    thin.py                    THE ALGORITHM. Two O(n) passes per tree: subtree-diameter collapse,
                               then a refinement DP to a fixed point. ⚠ The collapse alone does NOT
                               give a pairwise guarantee — measured, 420 of 532 kept leaves on one
                               fungal tree still had a neighbour closer than epsilon. Audited over
                               1,671 trees x 8 epsilon: 0 separation violations. 21 s at 249k leaves.
    emit_thin.py               selection TSV + packed bitvector + index from thin.py output
    agg_thin.py                aggregate the epsilon sweep

    # 5. measurement
    residual.py                residual non-independence after selection
    share.py                   share of retained leaves co-occurring at each rank
    floor.py                   ⚠ the PIGEONHOLE FLOOR — minimum possible genus-sharing at a given
                               corpus size. Use this before treating a sharing % as a target.
    verify_bitvector.py        reference reader. Shipped alongside the artifacts.

## Two things that will bite

⚠ **Bit ordering is `sorted(set(leaf_names))`, never auspice traversal order** — traversal order is
not stable across tree rebuilds, so a mask built one way and applied the other is silently wrong
with no error.

⚠ **"% sharing a genus" is pigeonhole-bounded**: with R retained leaves over G genera, at least R−G
must share one. bac120's species cut is 97.2 % against a floor of 92.8 %. Treating it as an
optimisation target is chasing arithmetic — run `floor.py` first.

## Not here, on purpose

`build_bac120.py` (GTDB-only) and `build_bac120_aug.py` (prefixed namespaces) are superseded by
`build_bac120_v2.py`. They produce selections inconsistent with the published weights file — 12.88 %
retention against 11.60 % — and their outputs were quarantined rather than shipped.
