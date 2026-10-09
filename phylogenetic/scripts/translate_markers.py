#!/usr/bin/env python3
"""
Translate in-frame CDS to protein, as the first step of the codon-aware alignment.

Adapted from odb phylogenetic/scripts/translate_markers.py (odb commit ccde49c). Two changes:

- The input must already be in frame with a length that is a multiple of 3; ingest
  guarantees it. Anything else is an error rather than being padded with N, because a
  padded codon would shift the back-translation.
- Every residue outside the 20 standard amino acids is written as X. Ambiguous codons
  translate to B, Z or J as well as X, and the strict back-translation that follows
  should not depend on how the aligner treats those letters.

One terminal stop is stripped (ingest has already removed them). An internal stop is an
error: ingest excludes every candidate whose translation contains one.

Usage:
    python translate_markers.py --input sequences.fasta --output proteins.fasta --table 11
"""
import argparse
import sys
from pathlib import Path

from Bio.Seq import Seq

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def translate(nt, table):
    if len(nt) % 3:
        raise ValueError(f"length {len(nt)} is not a multiple of 3")
    aa = str(Seq(nt).translate(table=table))
    if aa.endswith("*"):
        aa = aa[:-1]
    if "*" in aa:
        raise ValueError(f"internal stop at residue {aa.index('*') + 1}")
    return "".join(c if c in STANDARD_AA else "X" for c in aa)


def parse_fasta(handle):
    name, chunks = None, []
    for line in handle:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks)
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def main():
    p = argparse.ArgumentParser(description="Translate in-frame CDS to protein")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--table", type=int, default=11)
    args = p.parse_args()
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(args.input) as fin, open(args.output, "w") as fout:
        for name, nt in parse_fasta(fin):
            try:
                protein = translate(nt.upper(), args.table)
            except ValueError as error:
                sys.exit(f"Error: {name}: {error}")
            fout.write(f">{name}\n{protein}\n")
            n += 1
    print(f"translated {n} sequences with table {args.table}", file=sys.stderr)


if __name__ == "__main__":
    main()
