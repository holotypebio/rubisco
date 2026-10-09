#!/usr/bin/env python3
"""Mark each tip's terminal gaps as missing data only where its sequence is actually partial.

A leading or trailing gap run in a tip means one of two things:

- the sequence is partial at that end (a near-complete CDS that stops short): the bases
  exist but were not observed, so the gap is missing data and should be written as N;
- the CDS is complete at that end (its start or stop codon is annotated): the protein is
  absent there, e.g. a 475-aa rbcL under the C-terminal tail of a 486-aa relative, or a
  standard start under an annotator's upstream-start extension. That gap is real.

TreeTime offers only all-or-nothing: --keep-overhangs makes every terminal gap a gap state,
and without it every terminal gap becomes missing data. The full build showed both are
wrong here. Treating every terminal gap as missing imputed C-terminal tails and N-terminal
extensions into ancestors, and TreeTime, resolving each codon position independently,
stitched chimeric codons there: 11% of internal nodes carried an internal stop. Treating
every terminal gap as a gap (bac120's --keep-overhangs) left only 23-61% of terminal codons
scoreable at internal nodes in the 2,000-tip pilot.

This script writes N over each tip's leading gaps if its 5' end is partial and over its
trailing gaps if its 3' end is partial, using ingest's five_prime_complete and
three_prime_complete. TreeTime then runs with --keep-overhangs, so it changes nothing
further. Interior gaps are untouched.

Usage:
    python mask_overhangs.py --alignment aligned.fasta --metadata metadata.tsv \
        --output aligned_for_asr.fasta --stats mask_overhangs.json
"""

import argparse
import csv
import json
import sys


def read_fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def mask(seq, five_prime_partial, three_prime_partial):
    """Return (masked sequence, leading gaps, trailing gaps, leading masked, trailing masked)."""
    lead = len(seq) - len(seq.lstrip("-"))
    if lead == len(seq):
        return seq, 0, 0, 0, 0
    trail = len(seq) - len(seq.rstrip("-"))
    n_lead = lead if five_prime_partial else 0
    n_trail = trail if three_prime_partial else 0
    body = seq[n_lead:len(seq) - n_trail]
    return "N" * n_lead + body + "N" * n_trail, lead, trail, n_lead, n_trail


def main():
    p = argparse.ArgumentParser(description="Missing-data overhangs by end completeness")
    p.add_argument("--alignment", required=True)
    p.add_argument("--metadata", required=True)
    p.add_argument("--id-column", default="candidate_id")
    p.add_argument("--output", required=True)
    p.add_argument("--stats", required=True)
    args = p.parse_args()

    ends = {}
    with open(args.metadata, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            ends[row[args.id_column]] = (row["five_prime_complete"], row["three_prime_complete"])

    stats = {"tips": 0, "tips_5p_masked": 0, "tips_3p_masked": 0,
             "positions_masked": 0, "terminal_gap_positions_kept": 0}
    with open(args.output, "w") as out:
        for name, seq in read_fasta(args.alignment):
            if name not in ends:
                sys.exit(f"Error: {name} has no completeness in {args.metadata}")
            five, three = ends[name]
            if five not in ("true", "false") or three not in ("true", "false"):
                sys.exit(f"Error: {name} has completeness {ends[name]!r}; expected true/false")
            masked, lead, trail, n_lead, n_trail = mask(seq, five == "false", three == "false")
            stats["tips"] += 1
            stats["tips_5p_masked"] += bool(n_lead)
            stats["tips_3p_masked"] += bool(n_trail)
            stats["positions_masked"] += n_lead + n_trail
            stats["terminal_gap_positions_kept"] += (lead - n_lead) + (trail - n_trail)
            out.write(f">{name}\n{masked}\n")
    with open(args.stats, "w") as handle:
        json.dump(stats, handle, indent=2)
        handle.write("\n")
    print(json.dumps(stats), file=sys.stderr)


if __name__ == "__main__":
    main()
