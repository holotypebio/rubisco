#!/usr/bin/env python3
"""Annotate tips with clade concordance labels for Auspice visualization.

Assigns clade labels based on deep splits in a reference tree (IQ-TREE),
then checks whether each tip's sister taxon is conserved in a comparison tree
(RAxML-NG). Outputs enriched metadata for coloring both trees in Auspice.

Uses Bio.Phylo for memory efficiency on large (22k+ tip) trees.
"""

import argparse
import csv
import sys
from collections import Counter

from Bio import Phylo


def count_tips(clade):
    """Count terminal nodes under a clade without building a list."""
    return sum(1 for _ in clade.get_terminals())


def assign_clades(tree, n_clades=20):
    """Assign clade labels by iteratively splitting the largest subtrees.

    Repeatedly picks the largest group and replaces it with its children.
    Handles caterpillar-like trees (common with unrooted Newick) by allowing
    more splits than n_clades, then merging the smallest groups back.
    """
    total_tips = count_tips(tree.root)
    # Minimum group size to be considered a "real" clade (1% of total)
    min_size = max(total_tips // 100, 2)

    # Cache tip counts
    tip_cache = {}

    def cached_tip_count(node):
        nid = id(node)
        if nid not in tip_cache:
            tip_cache[nid] = count_tips(node)
        return tip_cache[nid]

    groups = [tree.root]
    # Allow many more splits to get past caterpillar stems, then prune
    max_iter = n_clades * 20
    for _ in range(max_iter):
        # Count how many groups are above min_size
        big_groups = sum(1 for g in groups if cached_tip_count(g) >= min_size)
        if big_groups >= n_clades:
            break
        # Find the group with the most leaves
        best_idx = max(range(len(groups)), key=lambda i: cached_tip_count(groups[i]))
        node = groups[best_idx]
        children = node.clades
        if len(children) < 2:
            break
        if cached_tip_count(node) <= 1:
            break
        # Replace parent with its children
        groups.pop(best_idx)
        groups.extend(children)

    # Sort by size descending
    groups.sort(key=cached_tip_count, reverse=True)

    # Keep the top n_clades-1 groups; merge everything else into "Other"
    clade_map = {}
    for i, node in enumerate(groups[:n_clades - 1]):
        label = f"Clade_{i + 1:02d}"
        for tip in node.get_terminals():
            clade_map[tip.name] = label
    # Everything else
    for node in groups[n_clades - 1:]:
        for tip in node.get_terminals():
            clade_map[tip.name] = "Other"

    return clade_map


def get_sister_map(tree):
    """For each tip with a leaf sibling, record that sibling's name."""
    sisters = {}
    for node in tree.get_nonterminals():
        children = node.clades
        if len(children) != 2:
            continue
        left, right = children
        if left.is_terminal() and right.is_terminal():
            sisters[left.name] = right.name
            sisters[right.name] = left.name
    return sisters


def compute_sister_match(ref_tree, cmp_tree):
    """Check if each tip has the same sister taxon in both trees."""
    ref_sisters = get_sister_map(ref_tree)
    cmp_sisters = get_sister_map(cmp_tree)

    result = {}
    for tip in ref_tree.get_terminals():
        name = tip.name
        if name not in ref_sisters:
            result[name] = "na"
        elif name not in cmp_sisters:
            result[name] = "no"
        elif ref_sisters[name] == cmp_sisters[name]:
            result[name] = "yes"
        else:
            result[name] = "no"
    return result


def main():
    parser = argparse.ArgumentParser(description="Annotate tips with clade concordance labels")
    parser.add_argument("--ref-tree", required=True, help="Reference tree (IQ-TREE) in Newick format")
    parser.add_argument("--cmp-tree", required=True, help="Comparison tree (RAxML-NG) in Newick format")
    parser.add_argument("--metadata", required=True, help="Input metadata TSV")
    parser.add_argument("--n-clades", type=int, default=20, help="Number of clades to assign (default: 20)")
    parser.add_argument("--output", required=True, help="Output metadata TSV with clade annotations")
    args = parser.parse_args()

    sys.setrecursionlimit(100000)

    print("Loading reference tree...", flush=True)
    ref_tree = Phylo.read(args.ref_tree, "newick")
    print(f"  {count_tips(ref_tree)} tips loaded", flush=True)

    print("Loading comparison tree...", flush=True)
    cmp_tree = Phylo.read(args.cmp_tree, "newick")
    print(f"  {count_tips(cmp_tree)} tips loaded", flush=True)

    print("Assigning clades...", flush=True)
    clade_map = assign_clades(ref_tree, n_clades=args.n_clades)

    print("Computing sister match...", flush=True)
    sister_map = compute_sister_match(ref_tree, cmp_tree)

    # Read input metadata and write enriched output
    with open(args.metadata) as fin, open(args.output, "w", newline="") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        fieldnames = list(reader.fieldnames) + ["iqtree_clade", "sister_match"]
        writer = csv.DictWriter(fout, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()

        matched = 0
        for row in reader:
            strain = row.get("strain") or row.get("genome_id", "")
            row["iqtree_clade"] = clade_map.get(strain, "unassigned")
            row["sister_match"] = sister_map.get(strain, "na")
            writer.writerow(row)
            matched += 1

    # Summary
    clade_counts = Counter(clade_map.values())
    sister_counts = Counter(sister_map.values())
    print(f"Annotated {matched} tips into {len(clade_counts)} clades")
    print(f"Clade sizes: {', '.join(f'{k}={v}' for k, v in sorted(clade_counts.items()))}")
    print(f"Sister match: {dict(sister_counts)}")


if __name__ == "__main__":
    main()
