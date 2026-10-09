#!/usr/bin/env python3
"""Compute reversion-to-root rate from RAxML-NG ancestral output.

Inputs:
  --states     asr.raxml.ancestralStates  (tab-sep: NODE_NAME \\t SEQUENCE)
  --tree       asr.raxml.ancestralTree    (newick with internal node names)
  --alignment  aligned.fasta              (tip sequences, same column ids as states)

For each non-root node (= each branch), compare its sequence to its parent's;
count substitutions where both bases are ACGT. A "reversion" is a substitution
where the derived base equals the root sequence's base at that position.
Skips positions with IUPAC ambiguity codes or gaps.
"""
import argparse
from collections import defaultdict
from Bio import Phylo, SeqIO

ACGT = set("ACGT")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--states", required=True)
    ap.add_argument("--tree", required=True)
    ap.add_argument("--alignment", required=True)
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    # Load tip sequences
    seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.alignment, "fasta")}
    n_tips = len(seqs)

    # Load internal node sequences
    with open(args.states) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            name, seq = line.split("\t", 1)
            seqs[name] = seq.upper()
    n_total = len(seqs)
    n_internals = n_total - n_tips

    # Load tree (with internal labels from raxml)
    tree = Phylo.read(args.tree, "newick")
    root = tree.root
    root_name = root.name
    if not root_name:
        # raxml's root may be unnamed; pick the first labeled internal
        # actually root in raxml ancestralTree has no name; we need to infer it
        # If unnamed, the root's sequence is the one for an unlabeled internal
        # Try the "rooted" pattern: raxml usually outputs unrooted. Pick any
        # internal as proxy root.
        pass

    # Annotate parents
    root.parent = None
    for clade in tree.find_clades(order="level"):
        for child in clade.clades:
            child.parent = clade

    # Determine root sequence
    if root_name and root_name in seqs:
        root_seq = seqs[root_name]
    else:
        # Fallback: pick the unlabeled root's deepest labeled child as proxy
        # Better: raxml's ancestralStates includes a row for the root, find it
        # by elimination
        labeled_internals = set()
        for c in tree.find_clades():
            if c.name and not c.is_terminal():
                labeled_internals.add(c.name)
        all_internal_seq_names = set(seqs.keys()) - set(r.id for r in SeqIO.parse(args.alignment, "fasta"))
        unaccounted = all_internal_seq_names - labeled_internals
        if len(unaccounted) == 1:
            root_name = unaccounted.pop()
            root_seq = seqs[root_name]
            root.name = root_name
        else:
            # Use any internal node sequence as root proxy
            print(f"WARNING: root has no label and {len(unaccounted)} unaccounted internal seqs; picking first as root")
            root_name = sorted(all_internal_seq_names)[0] if all_internal_seq_names else None
            root_seq = seqs.get(root_name, "")

    if not root_seq:
        print("ERROR: no root sequence found")
        return
    print(f"root: {root_name}  seq_len: {len(root_seq)}")
    print(f"tips: {n_tips}  internals: {n_internals}")

    # Walk: for each non-root node, compare to parent
    total_muts = 0
    total_rev = 0
    total_indels = 0  # mut involving gap
    n_branches = 0
    n_branches_rev = 0

    for clade in tree.find_clades():
        if clade.parent is None:
            continue
        if not clade.name or clade.name not in seqs:
            # unlabeled internal or tip not in alignment
            continue
        if not clade.parent.name or clade.parent.name not in seqs:
            continue
        child_seq = seqs[clade.name]
        parent_seq = seqs[clade.parent.name]
        if len(child_seq) != len(parent_seq) or len(child_seq) != len(root_seq):
            continue
        n_branches += 1
        branch_muts = 0
        branch_revs = 0
        for i, (a, b) in enumerate(zip(parent_seq, child_seq)):
            if a == b: continue
            if a == "-" or b == "-" or a == "N" or b == "N":
                total_indels += 1
                continue
            if a not in ACGT or b not in ACGT:
                continue  # IUPAC ambiguity, skip
            branch_muts += 1
            if i < len(root_seq) and b == root_seq[i]:
                branch_revs += 1
        total_muts += branch_muts
        total_rev += branch_revs
        if branch_revs > 0:
            n_branches_rev += 1

    print()
    label = args.label or "raxml-ng ancestral"
    print(f"=== {label} ===")
    print(f"branches with mutations: {n_branches}")
    print(f"total mutations (ACGT-only):     {total_muts}")
    print(f"total indels (involves gap/N):   {total_indels}")
    print(f"total reversions to root:        {total_rev}")
    if total_muts:
        print(f"reversion rate: {100*total_rev/total_muts:.2f}%")
    if n_branches:
        print(f"branches with at least one reversion: {n_branches_rev}/{n_branches} = {100*n_branches_rev/n_branches:.2f}%")

if __name__ == "__main__":
    main()
