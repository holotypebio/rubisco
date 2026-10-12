#!/usr/bin/env python3
"""Build augur nucleotide node data from reconstructed sequences, codon-harmonised.

Replaces parsing TreeTime's nexus comments (treetime_to_node_data.py --mode nt) with a
direct parent/child sequence diff, for two reasons found in the pilot:

1. TreeTime models a gap as a fifth state, independently per column, so the three
   positions of a codon can be resolved differently at an internal node: the pilot root
   carried codons such as GG- and TT- next to the gene ends. A codon that is part gap is
   not a codon; downstream drops it, but it is still a frame defect in the dataset. Here
   every internal-node codon containing a gap becomes a whole-codon gap ("gap wins").
   That loses data and never invents a base.
2. Tip mutations are computed against each tip's row of the ASR input (mask_overhangs),
   where a partial end is N and an end past an annotated start or stop is a real gap.
   N and other ambiguity codes produce no token (TreeTime's report_ambiguous=False), so a
   tip carries its parent's reconstructed bases where it was not sequenced: the maximum-
   likelihood state of an unobserved base, and a full-length CDS for downstream models
   rather than a truncated one. Observed bases and real gaps rebuild exactly.

Tokens are <parent><1-based position><child> over A/C/G/T/-. Writes the node-data JSON
(annotations.nuc, nodes.<name>.muts, reference.nuc) and the harmonised internal-node
sequences, which the validator compares against.

Usage:
    python sequences_to_node_data.py --tree tree.nwk \
        --ancestral treetime/ancestral_sequences.fasta --alignment aligned_for_asr.fasta \
        --output nt_muts.json --harmonised ancestral_harmonised.fasta --stats stats.json
"""

import argparse
import json
import sys

from Bio import Phylo

UNAMBIGUOUS = frozenset("ACGT-")


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def harmonise_codon_gaps(seq):
    """Return (sequence with every partly-gapped codon set to ---, codons changed)."""
    out, changed = [], 0
    for i in range(0, len(seq), 3):
        codon = seq[i:i + 3]
        if "-" in codon and codon != "---":
            out.append("---")
            changed += 1
        else:
            out.append(codon)
    return "".join(out), changed


def diff(parent, child):
    tokens = []
    for i, (a, b) in enumerate(zip(parent, child)):
        if a != b and b in UNAMBIGUOUS and a in UNAMBIGUOUS:
            tokens.append(f"{a}{i + 1}{b}")
    return tokens


def tree_edges(tree_path):
    """Return (root_name, [(parent_name, child_name, child_is_tip)]) via an iterative walk."""
    tree = Phylo.read(tree_path, "newick")
    edges, stack = [], [tree.root]
    while stack:
        clade = stack.pop()
        for child in clade.clades:
            edges.append((clade.name, child.name, not child.clades))
            stack.append(child)
    return tree.root.name, edges


def main():
    p = argparse.ArgumentParser(description="Codon-harmonised nucleotide node data")
    p.add_argument("--tree", required=True, help="named tree (augur refine output)")
    p.add_argument("--ancestral", required=True, help="TreeTime ancestral_sequences.fasta")
    p.add_argument("--alignment", required=True, help="tip alignment given to TreeTime")
    p.add_argument("--output", required=True)
    p.add_argument("--harmonised", required=True, help="harmonised internal-node FASTA")
    p.add_argument("--stats", required=True)
    args = p.parse_args()

    root, edges = tree_edges(args.tree)
    ancestral = read_fasta(args.ancestral)
    alignment = read_fasta(args.alignment)
    internal = {root} | {parent for parent, _, _ in edges}
    missing = [n for n in internal if n not in ancestral]
    if missing:
        sys.exit(f"Error: {len(missing)} internal nodes missing from {args.ancestral}, e.g. {missing[:3]}")
    tips = [child for _, child, is_tip in edges if is_tip]
    missing = [t for t in tips if t not in alignment]
    if missing:
        sys.exit(f"Error: {len(missing)} tips missing from {args.alignment}, e.g. {missing[:3]}")
    length = len(ancestral[root])
    if length % 3:
        sys.exit(f"Error: alignment length {length} is not a multiple of 3")

    harmonised, codons_changed, nodes_changed = {}, 0, 0
    for name in internal:
        seq, changed = harmonise_codon_gaps(ancestral[name])
        harmonised[name] = seq
        codons_changed += changed
        nodes_changed += bool(changed)

    nodes = {root: {"muts": []}}
    n_tokens = 0
    for parent, child, is_tip in edges:
        child_seq = alignment[child] if is_tip else harmonised[child]
        tokens = diff(harmonised[parent], child_seq)
        nodes[child] = {"muts": tokens}
        n_tokens += len(tokens)

    out = {
        "annotations": {"nuc": {"start": 1, "end": length, "strand": "+", "type": "source"}},
        "nodes": nodes,
        "reference": {"nuc": harmonised[root]},
    }
    with open(args.output, "w") as handle:
        json.dump(out, handle)
    with open(args.harmonised, "w") as handle:
        for name in sorted(harmonised):
            handle.write(f">{name}\n{harmonised[name]}\n")
    stats = {
        "internal_nodes": len(internal), "tips": len(tips), "alignment_length": length,
        "partly_gapped_codons_set_to_gap": codons_changed,
        "internal_nodes_changed": nodes_changed,
        "root_codons_changed": harmonise_codon_gaps(ancestral[root])[1],
        "mutation_tokens": n_tokens,
    }
    with open(args.stats, "w") as handle:
        json.dump(stats, handle, indent=2)
        handle.write("\n")
    print(json.dumps(stats), file=sys.stderr)


if __name__ == "__main__":
    main()
