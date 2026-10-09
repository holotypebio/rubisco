#!/usr/bin/env python3
"""Back-translate per-marker NT FASTAs to AA.

Reads markers/{marker}/sequences.fasta (prodigal-emitted CDS) and writes
markers/{marker}/sequences.faa using the bacterial translation table (11).
"""

import argparse
import sys
from pathlib import Path

from Bio.Seq import Seq


def translate(nt):
    n = len(nt)
    if n % 3:
        nt = nt + "N" * (3 - n % 3)
    aa = str(Seq(nt).translate(table=11))
    return aa[:-1] if aa.endswith("*") else aa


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
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True, help="NT FASTA (sequences.fasta)")
    p.add_argument("--output", required=True, help="AA FASTA (sequences.faa)")
    args = p.parse_args()

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.input) as fin, open(args.output, "w") as fout:
        for name, nt in parse_fasta(fin):
            fout.write(f">{name}\n{translate(nt)}\n")


if __name__ == "__main__":
    main()
