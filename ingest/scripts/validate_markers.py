#!/usr/bin/env python3
"""
Assert the contract that phylogenetic/ and the codon-aware nt-full chain rely on, on
the exported results/markers/rbcL/ files, and write validate.ok only if all checks pass.

The nt-full recipe this build descends from translates sequences.fasta itself with no
codon_start handling and no translation check, then back-translates three nucleotides
per residue. It silently pads a non-multiple-of-3 sequence and turns an internal stop
into X. Ingest-side frame defects were what nothing downstream could rescue on this
project before, so they are checked here, at the boundary:

  - IDs are unique, Newick-safe ([A-Za-z0-9._-]+), and identical between FASTA and TSV
  - every sequence is non-empty, a multiple of 3, gap-free, and A/C/G/T only
    (unless --allow-ambiguous)
  - translation with table 11 contains no stop codon at all (terminal stops stripped)

Usage:
    python validate_markers.py --sequences results/markers/rbcL/sequences.fasta \
        --metadata results/markers/rbcL/metadata.tsv --output results/markers/rbcL/validate.ok
"""

import argparse
import csv
import json
import re
import sys

from Bio.Seq import translate

ID_RE = re.compile(r"^[A-Za-z0-9._-]+$")


def read_fasta(path: str):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:], []
            elif line:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def validate(sequences_path: str, metadata_path: str, id_column: str, table: int,
             allow_ambiguous: bool):
    errors = []
    fasta_ids = []
    for header, sequence in read_fasta(sequences_path):
        name = header
        fasta_ids.append(name)
        if not ID_RE.match(name):
            errors.append(f"{name!r}: header is not a single Newick-safe ID")
        if not sequence:
            errors.append(f"{name}: empty sequence")
            continue
        if len(sequence) % 3:
            errors.append(f"{name}: length {len(sequence)} is not a multiple of 3")
        if "-" in sequence or "." in sequence:
            errors.append(f"{name}: contains gap characters")
        allowed = set("ACGT") if not allow_ambiguous else set("ACGTRYSWKMBDHVN")
        bad = set(sequence) - allowed
        if bad:
            errors.append(f"{name}: unexpected characters {''.join(sorted(bad))}")
        elif len(sequence) % 3 == 0 and "*" in translate(sequence, table=table):
            errors.append(f"{name}: translation (table {table}) contains a stop codon")

    with open(metadata_path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        if reader.fieldnames is None or reader.fieldnames[0] != id_column:
            errors.append(f"metadata's first column is {reader.fieldnames and reader.fieldnames[0]!r}, "
                          f"expected {id_column!r}")
        metadata_ids = [row[id_column] for row in reader]

    if len(set(fasta_ids)) != len(fasta_ids):
        errors.append("duplicate IDs in sequences.fasta")
    if len(set(metadata_ids)) != len(metadata_ids):
        errors.append("duplicate IDs in metadata.tsv")
    if set(fasta_ids) != set(metadata_ids):
        only_fasta = sorted(set(fasta_ids) - set(metadata_ids))[:5]
        only_meta = sorted(set(metadata_ids) - set(fasta_ids))[:5]
        errors.append(f"FASTA and metadata IDs differ: only in FASTA {only_fasta}, "
                      f"only in metadata {only_meta}")
    if not fasta_ids:
        errors.append("no sequences")
    return errors, len(fasta_ids)


def main():
    parser = argparse.ArgumentParser(description="Validate the phylogenetic input contract")
    parser.add_argument("--sequences", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--id-column", default="candidate_id")
    parser.add_argument("--transl-table", type=int, default=11)
    parser.add_argument("--allow-ambiguous", action="store_true")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    errors, n = validate(args.sequences, args.metadata, args.id_column, args.transl_table,
                         args.allow_ambiguous)
    if errors:
        for error in errors[:50]:
            print(f"  {error}", file=sys.stderr)
        sys.exit(f"Error: {len(errors)} contract violations in {args.sequences}")
    with open(args.output, "w") as handle:
        json.dump({"sequences": n, "transl_table": args.transl_table,
                   "allow_ambiguous": args.allow_ambiguous, "status": "ok"}, handle)
        handle.write("\n")
    print(f"Validated {n} sequences", file=sys.stderr)


if __name__ == "__main__":
    main()
