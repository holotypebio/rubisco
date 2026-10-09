#!/usr/bin/env python3
"""Find leaves with anomalously long terminal branches across cyano marker trees."""
import os
import sys
import glob
import statistics
from Bio import Phylo

RESULTS = "/home/ec2-user/bac120/phylogenetic/results"

def analyze_tree(nwk_path):
    """Return list of (terminal_name, branch_length) and tree stats."""
    tree = Phylo.read(nwk_path, "newick")
    terminals = tree.get_terminals()
    lengths = [(t.name, t.branch_length or 0.0) for t in terminals]
    bls = [bl for _, bl in lengths if bl > 0]
    if not bls:
        return None
    median = statistics.median(bls)
    p99 = sorted(bls)[int(len(bls) * 0.99)] if len(bls) > 100 else max(bls)
    mx = max(bls)
    return {
        "n": len(terminals),
        "median": median,
        "p99": p99,
        "max": mx,
        "ratio_max_med": mx / median if median > 0 else float("inf"),
        "lengths": lengths,
    }

def main():
    markers = sorted(os.listdir(RESULTS))
    print(f"{'marker':<15} {'n_tips':>7} {'median':>10} {'p99':>10} {'max':>10} {'max/med':>10}")
    print("-" * 70)
    bad = []
    for m in markers:
        nwk = os.path.join(RESULTS, m, "tree.nwk")
        if not os.path.exists(nwk):
            continue
        try:
            r = analyze_tree(nwk)
        except Exception as e:
            print(f"{m:<15} ERROR {e}")
            continue
        if r is None:
            continue
        print(f"{m:<15} {r['n']:>7} {r['median']:>10.5f} {r['p99']:>10.5f} {r['max']:>10.5f} {r['ratio_max_med']:>10.1f}")
        if r["ratio_max_med"] > 100:
            bad.append((m, r))

    print("\n=== Top markers with extreme max/median ratios ===")
    bad.sort(key=lambda x: -x[1]["ratio_max_med"])
    for m, r in bad[:15]:
        # find the offending leaves
        sorted_leaves = sorted(r["lengths"], key=lambda x: -x[1])[:5]
        print(f"\n{m}: n={r['n']}, median={r['median']:.5f}, max={r['max']:.5f} (ratio {r['ratio_max_med']:.1f})")
        for name, bl in sorted_leaves:
            print(f"  {name:<40} {bl:.5f}  ({bl/r['median']:.0f}x median)")

if __name__ == "__main__":
    main()
