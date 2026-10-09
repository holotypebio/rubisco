#!/usr/bin/env python3
"""Reversion analysis for bac120: fraction of mutations that revert to the root.

For each marker, walk the tree, and for each mutation on each branch ask:
does the derived base equal the root sequence at that position? If so it's
a reversion-to-root (the position mutated away and back).

This mirrors Trevor's compare_trees.py logic for SARS-CoV-2 (UShER vs
Viridian) but uses the augur ancestral output instead of UShER's MAT.
Root sequence is taken from augur's joint reconstruction.
"""
import argparse, json, os, sys, glob
from collections import defaultdict
from Bio import Phylo

def analyze_marker(marker_dir, marker_name):
    """Return (n_mutations, n_reversions, n_branches, n_branches_with_revs)."""
    tree_path = f"{marker_dir}/tree.nwk"
    muts_path = f"{marker_dir}/nt_muts.json"
    if not os.path.exists(tree_path) or not os.path.exists(muts_path):
        return None

    data = json.load(open(muts_path))
    nodes = data.get("nodes", {})

    # Get root sequence: walk tree to find root node, then use its inline seq
    tree = Phylo.read(tree_path, "newick")
    root_name = tree.root.name
    if not root_name:
        # Newick might not name the root; find it as the node that's not a child
        # Try the first NODE that appears in any tip's path from root
        for clade in tree.find_clades(order="level"):
            if clade.name:
                root_name = clade.name
                break
    root_seq = nodes.get(root_name, {}).get("sequence", "")
    if not root_seq:
        # Try any node with sequence; reconstruct backwards isn't worth it here.
        for n, info in nodes.items():
            if "sequence" in info:
                # Use this one as root proxy (it's an ancestor inferred by augur)
                # but only if it's THE root - check tree structure
                pass
        # If still no root, give up
        if not root_seq:
            return None

    n_muts = 0
    n_rev = 0
    n_branches = 0
    n_branches_with_revs = 0
    n_indels = 0
    for node_name, info in nodes.items():
        muts = info.get("muts", [])
        if not muts:
            continue
        n_branches += 1
        branch_revs = 0
        for mut in muts:
            if len(mut) < 3: continue
            try:
                anc = mut[0]; der = mut[-1]
                pos = int(mut[1:-1]) - 1  # 1-indexed -> 0-indexed
            except:
                continue
            if anc == "N" or der == "N" or anc == "-" or der == "-":
                n_indels += 1
                continue
            n_muts += 1
            if pos < len(root_seq) and der == root_seq[pos]:
                n_rev += 1
                branch_revs += 1
        if branch_revs > 0:
            n_branches_with_revs += 1
    return n_muts, n_rev, n_indels, n_branches, n_branches_with_revs

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", required=True,
                    help="dir containing per-marker subdirs (e.g. .../phylogenetic/results)")
    ap.add_argument("--phylum-label", default="cyano")
    args = ap.parse_args()

    markers = sorted(os.listdir(args.results_dir))
    print(f"=== {args.phylum_label} ===")
    print(f"{'marker':<14} {'muts':>9} {'rev':>7} {'rev%':>6} {'indel':>6} {'br':>6} {'br_rev':>7} {'br_rev%':>8}")
    print("-"*72)
    tot_m=tot_r=tot_i=tot_b=tot_br=0
    n_markers = 0
    for m in markers:
        md = f"{args.results_dir}/{m}"
        if not os.path.isdir(md): continue
        res = analyze_marker(md, m)
        if res is None: continue
        n_muts, n_rev, n_indels, n_branches, n_branches_with_revs = res
        if n_muts == 0: continue
        rev_pct = 100*n_rev/n_muts if n_muts else 0
        br_rev_pct = 100*n_branches_with_revs/n_branches if n_branches else 0
        print(f"{m:<14} {n_muts:>9} {n_rev:>7} {rev_pct:>5.2f}% {n_indels:>6} {n_branches:>6} {n_branches_with_revs:>7} {br_rev_pct:>7.2f}%")
        tot_m += n_muts; tot_r += n_rev; tot_i += n_indels
        tot_b += n_branches; tot_br += n_branches_with_revs
        n_markers += 1
    print("-"*72)
    if tot_m:
        rev_pct = 100*tot_r/tot_m
        br_rev_pct = 100*tot_br/tot_b if tot_b else 0
        print(f"{'TOTAL ('+str(n_markers)+' markers)':<14} {tot_m:>9} {tot_r:>7} {rev_pct:>5.2f}% {tot_i:>6} {tot_b:>6} {tot_br:>7} {br_rev_pct:>7.2f}%")

if __name__ == "__main__":
    main()
