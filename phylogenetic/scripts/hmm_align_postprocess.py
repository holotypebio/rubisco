#!/usr/bin/env python3
"""Strip insertion columns from hmmalign A2M/afa output.

Lowercase letters and `.` are insert states (non-homologous), uppercase and
`-` are match states. Keep only the match-state columns.
"""

import argparse
import sys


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


def keep_match(seq):
    return "".join(c for c in seq if c.isupper() or c == "-")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", default="-")
    p.add_argument("--output", required=True)
    args = p.parse_args()

    fin = sys.stdin if args.input == "-" else open(args.input)
    width = None
    with open(args.output, "w") as fout:
        for name, seq in parse_fasta(fin):
            t = keep_match(seq)
            if width is None:
                width = len(t)
            elif len(t) != width:
                sys.exit(f"width mismatch for {name}: {len(t)} != {width}")
            fout.write(f">{name}\n{t}\n")
    if fin is not sys.stdin:
        fin.close()


if __name__ == "__main__":
    main()
