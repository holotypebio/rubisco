#!/usr/bin/env python3
"""Find genomes that recur as long-branch outliers across many markers."""
import os
from collections import defaultdict
from Bio import Phylo

RESULTS = "/home/ec2-user/bac120/phylogenetic/results"

# Threshold: terminal branch > 100x marker median => outlier
genome_outlier_count = defaultdict(int)
genome_total_long = defaultdict(float)
genome_max_bl = defaultdict(float)
markers_with_long = defaultdict(list)

for m in sorted(os.listdir(RESULTS)):
    nwk = os.path.join(RESULTS, m, "tree.nwk")
    if not os.path.exists(nwk):
        continue
    try:
        tree = Phylo.read(nwk, "newick")
    except Exception:
        continue
    terminals = tree.get_terminals()
    bls = sorted([(t.name, t.branch_length or 0.0) for t in terminals], key=lambda x: -x[1])
    nonzero = [bl for _, bl in bls if bl > 0]
    if len(nonzero) < 100:
        continue
    median = sorted(nonzero)[len(nonzero) // 2]
    if median <= 0:
        # use 1st percentile of nonzero as floor
        median = max(nonzero[int(len(nonzero) * 0.01)], 1e-5)
    threshold = max(median * 50, 0.05)
    for name, bl in bls:
        if bl > threshold:
            genome_outlier_count[name] += 1
            genome_total_long[name] += bl
            genome_max_bl[name] = max(genome_max_bl[name], bl)
            markers_with_long[name].append((m, bl))

# Top recurring outliers
ranked = sorted(genome_outlier_count.items(), key=lambda x: -x[1])
print(f"{'genome':<40} {'#markers':>8} {'mean_bl':>9} {'max_bl':>9}")
print("-" * 70)
for g, n in ranked[:30]:
    mean_bl = genome_total_long[g] / n
    print(f"{g:<40} {n:>8} {mean_bl:>9.4f} {genome_max_bl[g]:>9.4f}")

print(f"\nTotal genomes flagged as long-branch in any marker: {len(ranked)}")
print(f"Genomes flagged in >=10 markers: {sum(1 for _, n in ranked if n >= 10)}")
print(f"Genomes flagged in >=50 markers: {sum(1 for _, n in ranked if n >= 50)}")

# Pick the worst recurring offender for detailed view
if ranked:
    worst = ranked[0][0]
    print(f"\n=== Worst offender: {worst} (in {ranked[0][1]} markers) ===")
    for marker, bl in sorted(markers_with_long[worst], key=lambda x: -x[1])[:10]:
        print(f"  {marker:<15} bl={bl:.4f}")
