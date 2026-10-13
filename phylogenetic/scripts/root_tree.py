#!/usr/bin/env python3
"""Root the rbcL tree between Chlorophyta and Streptophyta, the deepest split in green plants.

The tree builder emits an arbitrarily rooted tree. This script:

1. collapses internal branches at or below --collapse-max-bl into polytomies. Near-identical
   sequences get arbitrary binary resolutions on branches at the builder's floor (IQ-TREE writes
   1e-6), and the resulting caterpillars make later ladderize/traversal steps scale as tips x
   depth. A branch carrying a split of the --keep-splits constraint tree is kept whatever its
   length: rbcL gives several backbone splits no substitutions, but they are still the topology;
2. counts outgroup (Chlorophyta) and ingroup (Streptophyta) tips under every node, using a
   metadata column (NCBI phylum by default). Tips in neither set (Prasinodermophyta, an
   empty phylum) are neutral: they never affect the choice, and their placement is reported;
3. scores every edge by how many labelled tips it would misplace,
   min(S_v + C - C_v, C_v + S - S_v), and picks the lowest (ties: longer edge, then
   earlier in preorder, so the root never lands on a zero-length edge);
4. re-roots at the midpoint of that edge with its own code. Bio.Phylo's root_with_outgroup
   mis-sets the edge length when the outgroup is a direct child of the old root, which is
   the usual case for a trifurcating VeryFastTree root;
5. writes every misplaced tip, and fails (no output tree) if misplaced tips exceed
   --max-misplaced-frac of the outgroup. There is deliberately no midpoint fallback.

All traversals are iterative, so a deep tree cannot hit Python's recursion limit.

Usage:
    python root_tree.py --tree tree_raw.nwk --metadata metadata.tsv --keep-splits constraints.nwk \
        --output tree_rooted.nwk --report rooting.json --misplaced misplaced_tips.tsv
"""

import argparse
import csv
import json
import sys

from Bio import Phylo


class Tree:
    """Index-based rooted tree: parent, children, branch length (edge to parent), label."""

    def __init__(self):
        self.parent, self.children, self.bl, self.name, self.conf = [], [], [], [], []
        self.root = None

    def add(self, name, bl, conf, parent):
        i = len(self.parent)
        self.parent.append(parent)
        self.children.append([])
        self.bl.append(bl)
        self.name.append(name)
        self.conf.append(conf)
        if parent is not None:
            self.children[parent].append(i)
        return i

    def is_tip(self, i):
        return not self.children[i]

    def preorder(self):
        order, stack = [], [self.root]
        while stack:
            v = stack.pop()
            order.append(v)
            stack.extend(reversed(self.children[v]))
        return order


def from_biopython(phylo_tree):
    tree = Tree()
    stack = [(phylo_tree.root, None)]
    while stack:
        clade, parent = stack.pop()
        i = tree.add(clade.name, clade.branch_length or 0.0, clade.confidence, parent)
        if parent is None:
            tree.root = i
        for child in reversed(clade.clades):
            stack.append((child, i))
    return tree


def constraint_edges(tree, path):
    """Nodes whose edge separates a split of a constraint tree (IQ-TREE -g Newick)."""
    from constrain_tree import constraint_clades, masks
    names, _, clades = constraint_clades(path)
    position = {n: i for i, n in enumerate(names)}
    bit = {v: 1 << position[tree.name[v]] for v in tree.preorder()
           if tree.is_tip(v) and tree.name[v] in position}
    every = (1 << len(names)) - 1
    wanted = {sum(1 << position[n] for n in c) for c in clades}
    wanted |= {every ^ m for m in wanted}
    mask = masks(tree, bit)
    return {v for v in tree.preorder() if v != tree.root and mask[v] in wanted}


def collapse_short_branches(tree, max_bl, keep=frozenset()):
    """Fold internal non-root nodes with bl <= max_bl, except those in keep, into their parent.
    Returns the count."""
    order = tree.preorder()
    collapsed = [False] * len(tree.parent)
    for v in order[1:]:
        if tree.children[v] and tree.bl[v] <= max_bl and v not in keep:
            collapsed[v] = True
    expanded = {}
    for v in reversed(order):
        out = []
        for c in tree.children[v]:
            if collapsed[c]:
                out.extend((gc, add + tree.bl[c]) for gc, add in expanded[c])
            else:
                out.append((c, 0.0))
        expanded[v] = out
    for v in order:
        if collapsed[v]:
            continue
        tree.children[v] = []
        for c, add in expanded[v]:
            tree.children[v].append(c)
            tree.parent[c] = v
            tree.bl[c] += add
    return sum(collapsed)


def label_counts(tree, group_of, outgroup, ingroup):
    """Postorder counts of outgroup and ingroup tips under each node."""
    n = len(tree.parent)
    out_count, in_count = [0] * n, [0] * n
    for v in reversed(tree.preorder()):
        if tree.is_tip(v):
            group = group_of.get(tree.name[v], "")
            out_count[v] = int(group in outgroup)
            in_count[v] = int(group in ingroup)
        else:
            out_count[v] = sum(out_count[c] for c in tree.children[v])
            in_count[v] = sum(in_count[c] for c in tree.children[v])
    return out_count, in_count


def best_edge(tree, out_count, in_count):
    """Return (node, outgroup_is_below, misplaced) for the edge above `node`."""
    total_out, total_in = out_count[tree.root], in_count[tree.root]
    best = None
    for rank, v in enumerate(tree.preorder()):
        if v == tree.root:
            continue
        below_out = in_count[v] + (total_out - out_count[v])     # v's side is the outgroup
        below_in = out_count[v] + (total_in - in_count[v])       # v's side is the ingroup
        misplaced, outgroup_below = (below_out, True) if below_out <= below_in else (below_in, False)
        key = (misplaced, -tree.bl[v], rank)
        if best is None or key < best[0]:
            best = (key, v, outgroup_below, misplaced)
    _, v, outgroup_below, misplaced = best
    return v, outgroup_below, misplaced


def reroot_on_edge(tree, v):
    """Root at the midpoint of the edge between v and its parent."""
    p, length = tree.parent[v], tree.bl[v]
    old_root = tree.root
    old_bl = list(tree.bl)
    path = [p]
    while path[-1] != old_root:
        path.append(tree.parent[path[-1]])
    tree.children[p].remove(v)
    r = tree.add(None, 0.0, None, None)
    tree.children[r] = [v, p]
    tree.parent[v], tree.bl[v] = r, length / 2
    tree.parent[p], tree.bl[p] = r, length / 2
    for i in range(1, len(path)):
        x, y = path[i], path[i - 1]          # x was y's parent; now y is x's parent
        tree.children[x].remove(y)
        tree.children[y].append(x)
        tree.parent[x], tree.bl[x] = y, old_bl[y]
    tree.root = r
    if len(tree.children[old_root]) == 1:     # a bifurcating old root becomes a pass-through
        (c,) = tree.children[old_root]
        up = tree.parent[old_root]
        tree.children[up][tree.children[up].index(old_root)] = c
        tree.parent[c], tree.bl[c] = up, tree.bl[c] + tree.bl[old_root]
        tree.children[old_root] = []
        tree.parent[old_root] = None


def max_depth(tree):
    depth = {tree.root: 0}
    deepest = 0
    for v in tree.preorder()[1:]:
        depth[v] = depth[tree.parent[v]] + 1
        deepest = max(deepest, depth[v])
    return deepest


def to_newick(tree):
    parts = {}
    for v in reversed(tree.preorder()):
        if tree.is_tip(v):
            label = tree.name[v]
        else:
            inner = ",".join(parts.pop(c) for c in tree.children[v])
            name = tree.name[v] if tree.name[v] else (
                f"{tree.conf[v]:g}" if tree.conf[v] is not None else "")
            label = f"({inner}){name}"
        parts[v] = label if v == tree.root else f"{label}:{tree.bl[v]:.10g}"
    return parts[tree.root] + ";\n"


def subtree_tips(tree, v):
    tips, stack = [], [v]
    while stack:
        u = stack.pop()
        if tree.is_tip(u):
            tips.append(u)
        else:
            stack.extend(tree.children[u])
    return tips


def main():
    p = argparse.ArgumentParser(description="Root between Chlorophyta and Streptophyta")
    p.add_argument("--tree", required=True)
    p.add_argument("--metadata", required=True)
    p.add_argument("--id-column", default="candidate_id")
    p.add_argument("--column", default="phylum", help="metadata column holding the groups")
    p.add_argument("--outgroup", nargs="+", default=["Chlorophyta"])
    p.add_argument("--ingroup", nargs="+", default=["Streptophyta"])
    p.add_argument("--collapse-max-bl", type=float, default=1e-6)
    p.add_argument("--keep-splits", help="constraint tree whose split edges are never collapsed")
    p.add_argument("--max-misplaced-frac", type=float, default=0.05,
                   help="fail if misplaced tips exceed this fraction of the outgroup")
    p.add_argument("--output", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--misplaced", required=True)
    args = p.parse_args()

    rows = {}
    with open(args.metadata, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rows[row[args.id_column]] = row
    group_of = {k: (r.get(args.column) or "") for k, r in rows.items()}
    outgroup, ingroup = set(args.outgroup), set(args.ingroup)

    tree = from_biopython(Phylo.read(args.tree, "newick"))
    n_tips = sum(tree.is_tip(i) for i in tree.preorder())
    depth_before = max_depth(tree)
    keep = constraint_edges(tree, args.keep_splits) if args.keep_splits else set()
    n_kept = sum(1 for v in keep if tree.bl[v] <= args.collapse_max_bl)
    n_collapsed = collapse_short_branches(tree, args.collapse_max_bl, keep)
    out_count, in_count = label_counts(tree, group_of, outgroup, ingroup)
    total_out, total_in = out_count[tree.root], in_count[tree.root]
    if total_out == 0 or total_in == 0:
        sys.exit(f"Error: need tips from both sides (outgroup {total_out}, ingroup {total_in})")

    v, outgroup_below, misplaced = best_edge(tree, out_count, in_count)
    below = set(subtree_tips(tree, v))
    edge_length = tree.bl[v]
    reroot_on_edge(tree, v)

    misplaced_rows, neutral_rows = [], []
    for tip in subtree_tips(tree, tree.root):
        name = tree.name[tip]
        group = group_of.get(name, "")
        side = "outgroup" if (tip in below) == outgroup_below else "ingroup"
        if (group in outgroup and side == "ingroup") or (group in ingroup and side == "outgroup"):
            misplaced_rows.append((name, group, side))
        elif group not in outgroup and group not in ingroup:
            neutral_rows.append((name, group, side))
    assert len(misplaced_rows) == misplaced, (len(misplaced_rows), misplaced)

    columns = ["candidate_id", args.column, "placed_on", "clade", "family", "organism"]
    with open(args.misplaced, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for name, group, side in misplaced_rows:
            r = rows.get(name, {})
            handle.write("\t".join([name, group, side, r.get("clade", ""), r.get("family", ""),
                                    r.get("organism", "")]) + "\n")

    neutral_summary = {}
    for name, group, side in neutral_rows:
        key = group or "(empty)"
        neutral_summary.setdefault(key, {"outgroup": 0, "ingroup": 0})[side] += 1
    misplaced_frac = misplaced / total_out
    report = {
        "tips": n_tips,
        "outgroup": sorted(outgroup), "ingroup": sorted(ingroup), "column": args.column,
        "outgroup_tips": total_out, "ingroup_tips": total_in,
        "misplaced_tips": misplaced, "misplaced_frac_of_outgroup": round(misplaced_frac, 6),
        "misplaced_outgroup_tips": sum(1 for _, g, _ in misplaced_rows if g in outgroup),
        "misplaced_ingroup_tips": sum(1 for _, g, _ in misplaced_rows if g in ingroup),
        "root_edge_length": edge_length,
        "neutral_tip_placement": neutral_summary,
        "collapsed_internal_branches": n_collapsed,
        "collapse_max_bl": args.collapse_max_bl,
        "short_constraint_branches_kept": n_kept,
        "max_depth_before": depth_before, "max_depth_after": max_depth(tree),
    }
    with open(args.report, "w") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    print(json.dumps(report), file=sys.stderr)
    if report["max_depth_after"] > 5000:
        print(f"Warning: tree depth {report['max_depth_after']} after collapsing", file=sys.stderr)
    if misplaced_frac > args.max_misplaced_frac:
        sys.exit(f"Error: {misplaced} misplaced tips ({misplaced_frac:.2%} of the outgroup) exceeds "
                 f"--max-misplaced-frac {args.max_misplaced_frac:.2%}; see {args.misplaced}")
    with open(args.output, "w") as handle:
        handle.write(to_newick(tree))


if __name__ == "__main__":
    main()
