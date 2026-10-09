#!/usr/bin/env python3
"""Back-translate a protein alignment to a codon alignment (pal2nal-style), strictly.

Each aligned residue becomes its 3 nt from the original CDS; each gap becomes '---'. Gaps
are therefore always whole codons, which is what keeps the codon alignment in frame.

Adapted from odb phylogenetic/scripts/fullcds/pal2nal.py (odb commit ccde49c), which
padded short CDS with N, skipped IDs missing from the CDS file, and never checked that
the protein was a translation of the CDS. Any of those would silently shift codons, so
here each is fatal:

- the protein alignment and the CDS file must hold exactly the same IDs;
- each CDS must be exactly 3 x the ungapped protein length;
- each ungapped aligned protein must equal the translation of its CDS (same
  normalisation as translate_markers.py: one terminal stop stripped, non-standard
  residues written as X).

Usage:
    python pal2nal.py --prot-aln protein_aln.fasta --nt-cds sequences.fasta \
        --output codon_aln.fasta --table 11
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from translate_markers import parse_fasta, translate  # noqa: E402


class BackTranslationError(Exception):
    pass


def back_translate(name, protein_aln, cds, table):
    protein = protein_aln.replace("-", "").replace(".", "").upper()
    if len(cds) != 3 * len(protein):
        raise BackTranslationError(
            f"{name}: CDS is {len(cds)} nt but the protein has {len(protein)} residues")
    expected = translate(cds.upper(), table)
    if expected != protein:
        first = next(i for i, (a, b) in enumerate(zip(expected, protein)) if a != b)
        raise BackTranslationError(
            f"{name}: aligned protein differs from the CDS translation at residue {first + 1} "
            f"({protein[first]} vs {expected[first]})")
    codons, pointer = [], 0
    for residue in protein_aln:
        if residue in "-.":
            codons.append("---")
        else:
            codons.append(cds[pointer:pointer + 3])
            pointer += 3
    return "".join(codons)


def main():
    p = argparse.ArgumentParser(description="Strict protein-to-codon back-translation")
    p.add_argument("--prot-aln", required=True)
    p.add_argument("--nt-cds", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--table", type=int, default=11)
    a = p.parse_args()

    with open(a.nt_cds) as handle:
        cds = dict(parse_fasta(handle))
    seen = set()
    with open(a.prot_aln) as handle, open(a.output, "w") as out:
        for name, protein_aln in parse_fasta(handle):
            if name not in cds:
                sys.exit(f"Error: {name} is in the protein alignment but not in the CDS file")
            if name in seen:
                sys.exit(f"Error: {name} appears twice in the protein alignment")
            seen.add(name)
            try:
                out.write(f">{name}\n{back_translate(name, protein_aln, cds[name], a.table)}\n")
            except BackTranslationError as error:
                sys.exit(f"Error: {error}")
    missing = set(cds) - seen
    if missing:
        sys.exit(f"Error: {len(missing)} CDS missing from the protein alignment, "
                 f"e.g. {sorted(missing)[:3]}")
    print(f"back-translated {len(seen)} sequences", file=sys.stderr)


if __name__ == "__main__":
    main()
