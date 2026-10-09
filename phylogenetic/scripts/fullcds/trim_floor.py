#!/usr/bin/env python3
"""Drop sparsely occupied columns from a codon alignment, whole codons at a time.

A column is kept when at least `floor` sequences have a non-gap character in it (N and
other ambiguity codes count as occupied). The floor is 2 below 30 sequences, otherwise
max(min_count, ceil(frac * n)).

Why: a small tail of long sequences (N-terminal extensions, unusual C-terminal tails)
creates columns that are almost all gaps; bac120 called these the sparse flank columns of
defect B. With `treetime ancestral --keep-overhangs` they no longer corrupt the
reconstruction, so the floor mainly narrows the alignment. Keep it low: a high floor
deletes every insertion private to a clade smaller than the floor, which is why the
per-group loss report exists.

Adapted from odb phylogenetic/scripts/fullcds/trim_floor.py (odb commit ccde49c). Added:
argparse, the fractional floor, an assertion that the three columns of every codon have
identical occupancy (true for pal2nal output, whose gaps are whole codons, so whole
codons are always kept or dropped together), the kept-column list, and the report.

Usage:
    python trim_floor.py --input codon_aln.fasta --output aligned.fasta \
        --kept-columns kept_columns.txt --min-count 15 --frac 0.001 \
        --metadata metadata.tsv --id-column candidate_id --group-column clade \
        --report floor_by_clade.tsv
"""

import argparse
import csv
import math
import sys
from collections import defaultdict

import numpy as np

GAP = ord("-")


def rows(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def effective_floor(n, min_count, frac):
    return 2 if n < 30 else max(min_count, math.ceil(frac * n))


def column_counts(path):
    counts, n, width = None, 0, None
    for name, seq in rows(path):
        a = np.frombuffer(seq.encode(), dtype=np.uint8)
        if width is None:
            width = len(a)
            counts = np.zeros(width, dtype=np.int64)
        elif len(a) != width:
            sys.exit(f"Error: {name} has width {len(a)}, expected {width}")
        counts += a != GAP
        n += 1
    return counts, n, width


def main():
    p = argparse.ArgumentParser(description="Codon-safe column occupancy floor")
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--kept-columns", required=True, help="1-based input columns kept")
    p.add_argument("--min-count", type=int, default=15)
    p.add_argument("--frac", type=float, default=0.001)
    p.add_argument("--metadata", help="TSV for the per-group loss report")
    p.add_argument("--id-column", default="candidate_id")
    p.add_argument("--group-column", default="clade")
    p.add_argument("--report", help="per-group report of codons lost")
    args = p.parse_args()

    counts, n, width = column_counts(args.input)
    if width % 3:
        sys.exit(f"Error: alignment width {width} is not a multiple of 3")
    by_codon = counts.reshape(-1, 3)
    if not (by_codon == by_codon[:, :1]).all():
        bad = int(np.where((by_codon != by_codon[:, :1]).any(axis=1))[0][0])
        sys.exit(f"Error: codon {bad + 1} has unequal column occupancy {by_codon[bad].tolist()}; "
                 f"the input is not a whole-codon alignment")
    floor = effective_floor(n, args.min_count, args.frac)
    keep = counts >= floor
    keep_idx = np.where(keep)[0]
    drop_idx = np.where(~keep)[0]

    group_of = {}
    if args.metadata:
        with open(args.metadata, newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                group_of[row[args.id_column]] = row.get(args.group_column, "") or "unassigned"
    seqs = defaultdict(int)
    occupied = defaultdict(int)
    lost = defaultdict(int)
    with open(args.output, "w") as out:
        for name, seq in rows(args.input):
            a = np.frombuffer(seq.encode(), dtype=np.uint8)
            out.write(f">{name}\n{a[keep_idx].tobytes().decode()}\n")
            group = group_of.get(name, "unassigned")
            seqs[group] += 1
            occupied[group] += int((a != GAP).sum()) // 3
            lost[group] += int((a[drop_idx] != GAP).sum()) // 3

    with open(args.kept_columns, "w") as handle:
        handle.write("".join(f"{i + 1}\n" for i in keep_idx))
    if args.report:
        with open(args.report, "w") as handle:
            handle.write("group\tsequences\tcodons\tcodons_lost\tfraction_lost\t"
                         "mean_codons_lost_per_sequence\n")
            for group in sorted(seqs, key=lambda g: -seqs[g]):
                frac = lost[group] / occupied[group] if occupied[group] else 0.0
                handle.write(f"{group}\t{seqs[group]}\t{occupied[group]}\t{lost[group]}\t"
                             f"{frac:.6f}\t{lost[group] / seqs[group]:.3f}\n")
    print(f"floor {floor} (n={n}): kept {len(keep_idx) // 3} of {width // 3} codon columns; "
          f"codons lost {sum(lost.values())} of {sum(occupied.values())}", file=sys.stderr)


if __name__ == "__main__":
    main()
