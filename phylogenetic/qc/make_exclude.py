#!/usr/bin/env python3
"""
Build a tip-exclude list for bac120 trajectory generation.

Scans phylogenetic/results/<marker>/tree.nwk for a phylum, flags any tip
whose terminal branch length exceeds 50x the marker's median branch length,
and emits the tips that are flagged in >= THRESHOLD markers — these are
the recurring outliers (likely contaminated, misclassified, or saturated
genomes).

Output is plain text, one genome ID per line, ready to be passed via
trajectories/defaults config key 'exclude_tips' to scripts/branches.py.

Usage:
    make_exclude.py <results_dir> <output.txt> <threshold>

Example:
    make_exclude.py /home/ec2-user/bac120/phylogenetic/results \\
                    cyanobacteriota-bad-tips.txt 50
"""
import os
import sys
from collections import defaultdict
from Bio import Phylo

if len(sys.argv) != 4:
    print(__doc__, file=sys.stderr)
    sys.exit(1)

RESULTS, OUTPUT, THRESHOLD = sys.argv[1], sys.argv[2], int(sys.argv[3])

genome_outlier_count = defaultdict(int)
genome_max_bl = defaultdict(float)
total_markers = 0

for m in sorted(os.listdir(RESULTS)):
    nwk = os.path.join(RESULTS, m, "tree.nwk")
    if not os.path.exists(nwk):
        continue
    try:
        tree = Phylo.read(nwk, "newick")
    except Exception:
        continue
    terms = tree.get_terminals()
    if len(terms) < 100:
        continue
    bls = [(t.name, t.branch_length or 0.0) for t in terms]
    nonzero = sorted([bl for _, bl in bls if bl > 0])
    if not nonzero:
        continue
    median = nonzero[len(nonzero) // 2]
    if median <= 0:
        median = max(nonzero[int(len(nonzero) * 0.01)], 1e-5)
    total_markers += 1
    for name, bl in bls:
        if bl > median * 50:
            genome_outlier_count[name] += 1
            genome_max_bl[name] = max(genome_max_bl[name], bl)

flagged = [(n, c, genome_max_bl[n]) for n, c in genome_outlier_count.items() if c >= THRESHOLD]
flagged.sort(key=lambda x: -x[1])

with open(OUTPUT, "w") as f:
    f.write(f"# Tips flagged as long-branch outliers in >={THRESHOLD}/{total_markers} markers\n")
    f.write(f"# (terminal branch length > 50x marker median).\n")
    f.write(f"# {len(flagged)} tips total. Format: one genome ID per line; # comments ok.\n")
    f.write("#\n")
    for name, c, mx in flagged:
        f.write(f"{name}  # flagged in {c} markers, max bl {mx:.3f}\n")

print(f"Wrote {len(flagged)} tips to {OUTPUT} (threshold={THRESHOLD}/{total_markers} markers)")
