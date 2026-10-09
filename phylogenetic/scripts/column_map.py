#!/usr/bin/env python3
"""Map each codon column of the final alignment to a reference rbcL residue number.

Positions in the exported JSON are nucleotide positions in the floored codon alignment,
which match no sequence's own numbering. Published rbcL sites (e.g. the C4-associated
residues 309 and 328) use spinach numbering, so this table gives, for every final codon
column, the residue of the reference tip at that column, numbered along the reference
protein (NP_054944.1, initiator Met = 1).

The reference tip's ungapped aligned protein must equal the reference protein exactly,
so the numbering cannot drift.

Usage:
    python column_map.py --protein-aln protein_aln.fasta --kept-columns kept_columns.txt \
        --reference-protein NP_054944.1.faa --reference-tip AJ400848.1_cds132 \
        --output column_map.tsv
"""

import argparse
import sys


def parse_fasta(path):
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


def build_map(protein_rows, kept_nt_columns, reference_tip, reference_protein):
    """Return rows for every kept codon column and the reference residues lost to the floor."""
    if reference_tip not in protein_rows:
        raise ValueError(f"reference tip {reference_tip} is not in the alignment")
    ref_row = protein_rows[reference_tip]
    ungapped = ref_row.replace("-", "")
    if ungapped != reference_protein:
        raise ValueError(f"reference tip {reference_tip} does not translate to the reference protein")
    width = len(ref_row)
    n = len(protein_rows)
    occupancy = [0] * width
    for row in protein_rows.values():
        for j, residue in enumerate(row):
            if residue != "-":
                occupancy[j] += 1
    kept = set(kept_nt_columns)
    for j in range(width):
        triple = {3 * j + 1 in kept, 3 * j + 2 in kept, 3 * j + 3 in kept}
        if len(triple) != 1:
            raise ValueError(f"codon column {j + 1} is only partly kept")
    out, lost, residue_number, final_codon = [], [], 0, 0
    for j, residue in enumerate(ref_row):
        if residue != "-":
            residue_number += 1
        if 3 * j + 1 not in kept:
            if residue != "-":
                lost.append(residue_number)
            continue
        final_codon += 1
        out.append({
            "codon": final_codon,
            "nuc_start": 3 * final_codon - 2,
            "nuc_end": 3 * final_codon,
            "unfloored_codon": j + 1,
            "reference_residue": residue_number if residue != "-" else "",
            "reference_aa": residue if residue != "-" else "",
            "occupancy": round(occupancy[j] / n, 6),
        })
    return out, lost


def main():
    p = argparse.ArgumentParser(description="Final alignment codon -> reference residue")
    p.add_argument("--protein-aln", required=True, help="unfloored protein alignment")
    p.add_argument("--kept-columns", required=True, help="1-based codon-alignment columns kept")
    p.add_argument("--reference-protein", required=True)
    p.add_argument("--reference-tip", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()

    rows = dict(parse_fasta(args.protein_aln))
    reference = next(seq for _, seq in parse_fasta(args.reference_protein)).upper()
    with open(args.kept_columns) as handle:
        kept = [int(line) for line in handle if line.strip()]
    try:
        out, lost = build_map(rows, kept, args.reference_tip, reference)
    except ValueError as error:
        sys.exit(f"Error: {error}")
    columns = ["codon", "nuc_start", "nuc_end", "unfloored_codon", "reference_residue",
               "reference_aa", "occupancy"]
    with open(args.output, "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in out:
            handle.write("\t".join(str(row[c]) for c in columns) + "\n")
    print(f"{len(out)} codon columns; {sum(1 for r in out if r['reference_residue'] != '')} carry a "
          f"reference residue; reference residues dropped by the floor: {lost or 'none'}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
