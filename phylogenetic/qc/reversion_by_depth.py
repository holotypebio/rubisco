#!/usr/bin/env python3
"""Reversion rate as a function of branch depth.

If saturation drives the high reversion rate, deeper branches (more substitutions
accumulated along the lineage) should show higher reversion rate. If reversions
are pure ancestral-reconstruction noise, the rate should be roughly flat.

Uses augur ancestral output (nt_muts.json). For each branch, the "depth" is the
number of edges from the root to this branch's parent node. The reversion check
is: derived base == root sequence's base at this position.
"""
import argparse, json, sys
from collections import defaultdict
from Bio import Phylo

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", required=True)
    ap.add_argument("--marker", default="PF00380.20")
    ap.add_argument("--bins", type=int, default=10)
    args = ap.parse_args()

    src = f"{args.results_dir}/{args.marker}"
    tree = Phylo.read(f"{src}/tree.nwk", "newick")
    nt_muts = json.load(open(f"{src}/nt_muts.json"))
    nodes = nt_muts.get("nodes", {})

    # Find root and assign depths via BFS
    root = tree.root
    root.depth = 0
    for clade in tree.find_clades(order="level"):
        for child in clade.clades:
            child.depth = clade.depth + 1
    max_depth = max(c.depth for c in tree.find_clades())
    print(f"marker: {args.marker}  tips: {sum(1 for c in tree.get_terminals())}  max depth: {max_depth}")

    # Root sequence
    root_seq = nodes.get(root.name, {}).get("sequence", "")
    if not root_seq:
        print("no root sequence in nt_muts.json", file=sys.stderr)
        return
    print(f"root sequence length: {len(root_seq)}")

    # Walk tree, for each node compute reversion rate at that node's branch
    # branch from parent→this_node has muts in nodes[this_node.name]["muts"]
    # depth of branch = this_node.depth
    depth_muts = defaultdict(int)
    depth_revs = defaultdict(int)
    for clade in tree.find_clades():
        if clade is root:
            continue
        info = nodes.get(clade.name, {})
        muts = info.get("muts", [])
        d = clade.depth
        for mut in muts:
            if len(mut) < 3: continue
            try:
                anc = mut[0]; der = mut[-1]; pos = int(mut[1:-1]) - 1
            except: continue
            if anc in ("N","-") or der in ("N","-"): continue
            depth_muts[d] += 1
            if pos < len(root_seq) and der == root_seq[pos]:
                depth_revs[d] += 1

    # Bin by depth into N bins
    bins = args.bins
    bin_size = max(1, max_depth // bins + 1)
    bin_muts = defaultdict(int); bin_revs = defaultdict(int)
    for d in range(max_depth + 1):
        b = d // bin_size
        bin_muts[b] += depth_muts.get(d, 0)
        bin_revs[b] += depth_revs.get(d, 0)

    print()
    print(f"{'depth bin':<14} {'muts':>8} {'rev':>7} {'rev%':>7}")
    print("-"*40)
    total_m = total_r = 0
    for b in sorted(bin_muts.keys()):
        m = bin_muts[b]; r = bin_revs[b]
        if m == 0: continue
        pct = 100*r/m
        d_lo = b*bin_size; d_hi = min(max_depth, (b+1)*bin_size - 1)
        print(f"{d_lo:>4}-{d_hi:>4}      {m:>8} {r:>7} {pct:>6.2f}%")
        total_m += m; total_r += r
    print("-"*40)
    if total_m:
        print(f"{'TOTAL':<14} {total_m:>8} {total_r:>7} {100*total_r/total_m:>6.2f}%")

if __name__ == "__main__":
    main()
