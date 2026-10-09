#!/usr/bin/env python3
"""Check if long-branch outliers form a clade or are scattered, and look at parent depth."""
from Bio import Phylo
import os
from collections import defaultdict

# Use TIGR00054 (max bl 1.05) as one example
nwk = "/home/ec2-user/bac120/phylogenetic/results/TIGR00054/tree.nwk"
tree = Phylo.read(nwk, "newick")
terminals = tree.get_terminals()

# Top-N longest terminal branches
ranked = sorted(terminals, key=lambda t: -(t.branch_length or 0))[:30]
print(f"=== TIGR00054: top 30 longest terminal branches ===")
print(f"{'genome':<40} {'bl':>9} {'depth':>8}")
for t in ranked:
    depth = tree.distance(tree.root, t)
    print(f"{t.name:<40} {t.branch_length:>9.4f} {depth:>8.4f}")

# Are they sisters? Build leaf -> set of nearest neighbors
print("\n=== Cluster check: do the top-30 long-branch leaves share parents? ===")
parents = {}
for clade in tree.find_clades():
    for child in clade.clades:
        parents[child] = clade

top_set = set(t.name for t in ranked)
parent_groups = defaultdict(list)
for t in ranked:
    p = parents.get(t)
    if p is not None:
        parent_groups[id(p)].append(t.name)

shared = [v for v in parent_groups.values() if len(v) > 1]
print(f"Out of top 30, {sum(len(v) for v in shared)} share a parent with another top-30 (in {len(shared)} groups)")
for grp in shared[:5]:
    print(f"  {grp}")

# Distribution of branch lengths
import statistics
all_bl = [t.branch_length or 0 for t in terminals if (t.branch_length or 0) > 0]
all_bl.sort()
n = len(all_bl)
print(f"\nBranch length distribution (n={n} non-zero):")
for pct in [50, 75, 90, 95, 99, 99.5, 99.9, 100]:
    idx = min(int(n * pct / 100), n - 1)
    print(f"  p{pct}: {all_bl[idx]:.5f}")
