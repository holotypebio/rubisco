#!/usr/bin/env python3
"""Make a constraint-compatible bifurcating start tree for IQ-TREE -g, or check a tree's splits.

IQ-TREE's constrained search (-g) needs a bifurcating start tree (-t) that already contains every
split of the constraint tree. Its own constrained parsimony start had not finished stepwise
addition after 30 min at 61k tips, so the start is the unconstrained VeryFastTree tree, edited as
little as possible:

1. root at a tip of the constraint tree, so that each split's side away from that tip (its
   clade) must be a clade, and compatibility means nested or disjoint;
2. contract every edge that conflicts with a clade (its children join the parent, keeping their
   path length);
3. group each clade's members under their MRCA, largest clade first, on a short edge;
4. resolve the remaining polytomies at random (--seed), on short edges.

These edits only set where the search starts: IQ-TREE re-estimates every branch length and moves
by NNI within the constraint. Tips absent from the constraint tree are free throughout.

With --check, the tree (IQ-TREE's result) is only tested: every constraint split must be present.
The script exits non-zero if any is missing, in either mode.

Usage:
    python3 scripts/constrain_tree.py --tree results/rbcL/tree_start_raw.nwk \
        --constraint-tree results/rbcL/constraints.nwk --seed 1 \
        --output results/rbcL/tree_start.nwk --report results/rbcL/qc/start_tree.json
    python3 scripts/constrain_tree.py --check --tree results/rbcL/tree_raw.nwk \
        --constraint-tree results/rbcL/constraints.nwk --report results/rbcL/qc/constraint_check.json
"""

import argparse
import json
import os
import random
import sys

from Bio import Phylo

from root_tree import from_biopython, reroot_on_edge, to_newick

SHORT = 1e-6     # IQ-TREE's minimum branch length for DNA


def constraint_clades(path):
    """Constraint tree -> (tip names, anchor tip, clades as sets of names on the side away from
    the anchor). The anchor is a tip directly under the constraint tree's root when there is one.
    An empty file (no usable split, e.g. a pilot) constrains nothing."""
    if os.path.getsize(path) == 0:
        return [], None, []
    tree = Phylo.read(path, "newick")
    tips = [t.name for t in tree.get_terminals()]
    direct = [c.name for c in tree.root.clades if c.is_terminal()]
    anchor = direct[0] if direct else tips[0]
    everything = set(tips)
    clades = []
    for clade in tree.get_nonterminals():
        if clade is tree.root:
            continue
        side = {t.name for t in clade.get_terminals()}
        if anchor in side:
            side = everything - side
        if 2 <= len(side) <= len(everything) - 2:
            clades.append(side)
    return tips, anchor, clades


def masks(tree, bit):
    """Bitmask of constraint tips under every node (bit: node index -> bit for constraint tips)."""
    mask = [0] * len(tree.parent)
    for v in reversed(tree.preorder()):
        mask[v] = bit.get(v, 0) if tree.is_tip(v) else 0
        for c in tree.children[v]:
            mask[v] |= mask[c]
    return mask


def present(tree, mask, clade, every):
    """A split is present if some edge separates the clade from the rest of the constraint tips."""
    return any(m == clade or m == every ^ clade
               for v, m in enumerate(mask) if v != tree.root and tree.parent[v] is not None)


def conflicts(m, clade, every):
    inside = m & clade
    return bool(inside) and inside != clade and bool(m & (every ^ clade))


def make_start(tree, bit, clades, every, anchor, rng):
    """Steps 1-4 above, in place. Returns counts of edits."""
    if anchor is not None:
        reroot_on_edge(tree, anchor)
    mask = masks(tree, bit)
    marked = [v != tree.root and not tree.is_tip(v) and any(conflicts(mask[v], c, every)
                                                             for c in clades)
              for v in range(len(tree.parent))]
    for u in reversed(tree.preorder()):     # postorder: a marked child's children are final
        if tree.is_tip(u):
            continue
        kept = []
        for c in tree.children[u]:
            if marked[c]:
                for g in tree.children[c]:
                    tree.parent[g], tree.bl[g] = u, tree.bl[g] + tree.bl[c]
                    kept.append(g)
                tree.children[c], tree.parent[c] = [], None
            else:
                kept.append(c)
        tree.children[u] = kept
    inserted = 0
    for clade in sorted(clades, key=lambda c: -bin(c).count("1")):
        node = tree.root
        while True:
            down = [c for c in tree.children[node] if mask[c] & clade == clade]
            if not down:
                break
            node = down[0]
        group = [c for c in tree.children[node] if mask[c] & clade]
        assert not any(mask[c] & (every ^ clade) for c in group), "clade still conflicts"
        if 1 < len(group) < len(tree.children[node]):
            new = tree.add(None, SHORT, None, None)
            tree.parent[new] = node
            tree.children[new] = group
            for c in group:
                tree.parent[c] = new
            tree.children[node] = [c for c in tree.children[node] if c not in group] + [new]
            mask.append(0)
            for c in group:
                mask[new] |= mask[c]
            inserted += 1
    resolved = 0
    for u in list(tree.preorder()):
        if tree.is_tip(u):
            continue
        kids = tree.children[u]
        while len(kids) > 2:
            a, b = rng.sample(range(len(kids)), 2)
            pair = [kids[a], kids[b]]
            new = tree.add(None, SHORT, None, None)
            tree.parent[new] = u
            tree.children[new] = pair
            for c in pair:
                tree.parent[c] = new
            kids = [k for i, k in enumerate(kids) if i not in (a, b)] + [new]
            resolved += 1
        tree.children[u] = kids
    return {"contracted_edges": sum(marked), "inserted_clades": inserted,
            "polytomy_resolutions": resolved}


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--tree", required=True)
    parser.add_argument("--constraint-tree", required=True, help="multifurcating Newick (-g)")
    parser.add_argument("--check", action="store_true", help="only test that every split is present")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output", help="start tree (required unless --check)")
    parser.add_argument("--report", required=True)
    args = parser.parse_args()
    if not args.check and not args.output:
        parser.error("--output is required unless --check")

    names, anchor_name, clade_names = constraint_clades(args.constraint_tree)
    tree = from_biopython(Phylo.read(args.tree, "newick"))
    index = {tree.name[v]: v for v in range(len(tree.parent)) if tree.is_tip(v)}
    missing = [n for n in names if n not in index]
    if missing:
        sys.exit(f"{len(missing)} constraint tips are not in {args.tree}, e.g. {missing[:3]}")
    bit = {index[n]: 1 << i for i, n in enumerate(names)}
    every = (1 << len(names)) - 1
    position = {n: i for i, n in enumerate(names)}
    clades = [sum(1 << position[n] for n in c) for c in clade_names]

    report = {"constraint_tips": len(names), "splits": len(clades)}
    if args.check:
        report["mode"] = "check"
    else:
        report.update({"mode": "start", "anchor": anchor_name, "seed": args.seed})
        report.update(make_start(tree, bit, clades, every, index.get(anchor_name),
                                 random.Random(args.seed)))
        bad = [v for v in range(len(tree.parent))
               if tree.parent[v] is not None and not tree.is_tip(v) and len(tree.children[v]) != 2]
        assert not bad and len(tree.children[tree.root]) == 2, "start tree is not bifurcating"
    mask = masks(tree, bit)
    violated = [i for i, c in enumerate(clades) if not present(tree, mask, c, every)]
    report["splits_missing"] = len(violated)
    report["missing_examples"] = [sorted(clade_names[i])[:5] for i in violated[:10]]
    with open(args.report, "w") as handle:
        json.dump(report, handle, indent=2)
    if not args.check:
        with open(args.output, "w") as handle:
            handle.write(to_newick(tree))
    print(json.dumps({k: v for k, v in report.items() if k != "missing_examples"}), file=sys.stderr)
    if violated:
        sys.exit(f"{len(violated)} of {len(clades)} constraint splits are missing from the tree")


if __name__ == "__main__":
    main()
