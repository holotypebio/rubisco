#!/usr/bin/env python3
"""Convert treetime ancestral output (AA or NT) to an augur node-data JSON.

Reads from --treetime-dir:
  annotated_tree.nexus      (newick with [&mutations="K12R,..."] comments)
  ancestral_sequences.fasta (per-node sequences)

Emits the format `augur export v2 --node-data` expects (--muts-key selects
aa_muts for protein reps, nt_muts for nucleotide reps):
  {nodes: {name: {<muts_key>: {marker: [...]}}}, reference: {marker: seq},
   annotations: {marker: {start, end, type, strand}}}

`annotations` is always in NUCLEOTIDE coordinates -- in aa mode the CDS spans
3 * len(protein) -- because that is how Auspice reads it. See `main`.

augur export then puts these under branch_attrs.mutations.<marker> in the
auspice JSON.

⚠ SHARED FILE -- this is the ONE canonical copy. `~/odb/phylogenetic/scripts/`
and `~/card/phylogenetic/scripts/` are symlinks to it, matching the direction
already used for trim_alignment.py and assign-colors.py (bac120 is the root of
the cross-repo dependency graph; nothing here symlinks outwards). It previously
existed as two independently-edited near-duplicates, and the aa CDS coordinate
defect had to be fixed twice as a result -- 28,280 published datasets were
repaired in Sep 2026. Do not re-fork it. Its tests live in
`~/odb/phylogenetic/tests/test_treetime_to_node_data.py` (odb has the pytest
setup) and reach this file through the symlink.
"""

import argparse
import json
import os
import re
import sys


NODE_RE = re.compile(r'([A-Za-z0-9_.]+)\s*:\s*[0-9.eE+\-]+\s*\[&mutations="([^"]*)"\]')
ROOT_RE = re.compile(r'\)([A-Za-z0-9_.]+)?\[&mutations="([^"]*)"\]\s*;')


def parse_muts(nexus_path):
    with open(nexus_path) as f:
        text = f.read()
    muts = {}
    for m in NODE_RE.finditer(text):
        muts_csv = m.group(2)
        muts[m.group(1)] = muts_csv.split(",") if muts_csv else []
    root_m = ROOT_RE.search(text)
    root_name = root_m.group(1) if root_m else None
    if root_m and root_name:
        muts_csv = root_m.group(2)
        muts[root_name] = muts_csv.split(",") if muts_csv else []
    return muts, root_name


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--treetime-dir", required=True)
    p.add_argument("--marker", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--mode", default="aa", choices=["aa", "nt"],
                   help="aa: per-gene aa_muts node-data (reference under marker name); "
                        "nt: augur nucleotide node-data (flat muts, reference under 'nuc')")
    args = p.parse_args()

    nexus = os.path.join(args.treetime_dir, "annotated_tree.nexus")
    fasta = os.path.join(args.treetime_dir, "ancestral_sequences.fasta")
    if not os.path.exists(fasta):
        fasta = os.path.join(args.treetime_dir, "ancestral.fasta")

    muts, root_name = parse_muts(nexus)
    seqs = read_fasta(fasta)
    if root_name is None or root_name not in seqs:
        root_name = "NODE_0000000"
    root_seq = seqs[root_name]

    if args.mode == "aa":
        # per-gene protein node-data -> branch_attrs.mutations.<marker>
        #
        # The CDS is declared in NUCLEOTIDE coordinates even though this is a
        # protein reconstruction. Auspice reads every genome_annotations entry
        # as a nucleotide interval and derives the codon count as length / 3, so
        # declaring the residue count (end=len(protein)) is wrong twice over:
        #   * length % 3 != 0  -> Auspice logs a warning and SILENTLY DROPS the
        #     CDS; the dataset still loads and the tree renders, but the entropy
        #     panel and genotype colouring lose the gene entirely (~2/3 of any
        #     collection, since protein lengths are arbitrary mod 3);
        #   * length % 3 == 0  -> the CDS survives but Auspice renders only
        #     len(protein)/3 codons, i.e. a THIRD of the gene, with no error.
        # Mutation positions are codon indices 1..L under either convention, so
        # `end` is the only thing that changes.
        #
        # Deliberately NO "nuc" entry. Auspice defines proteinOnly as "the nuc
        # annotation is absent", and that path is first-class supported: it
        # hides the nucleotide entropy track, restricts genotype colourings to
        # the CDS and makes the CDS the default entropy view. Synthesizing a nuc
        # here would advertise a nucleotide reconstruction this protein-only
        # dataset does not have.
        out = {
            "annotations": {args.marker: {
                "start": 1, "end": 3 * len(root_seq), "type": "CDS", "strand": "+"}},
            "nodes": {n: {"aa_muts": {args.marker: m}} for n, m in muts.items()},
            "reference": {args.marker: root_seq},
        }
    else:
        # augur nucleotide node-data -> branch_attrs.mutations.nuc (matches NT-core)
        out = {
            "annotations": {"nuc": {
                "start": 1, "end": len(root_seq), "strand": "+", "type": "source"}},
            "nodes": {n: {"muts": m} for n, m in muts.items()},
            "reference": {"nuc": root_seq},
        }
    with open(args.output, "w") as f:
        json.dump(out, f)


if __name__ == "__main__":
    main()
