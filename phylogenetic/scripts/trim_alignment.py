"""
Trim alignment columns by occupancy.

Removes columns where fewer than --threshold fraction of sequences have a real
residue. With the default threshold of 0, this only removes columns that are
gap/ambiguous in EVERY sequence — pure padding that carries no information.
Every insertion, even a singleton, is preserved.

--alphabet selects what counts as occupied:
  nt (default) : A/C/G/T. N is ambiguous and does NOT count.
  aa           : anything that is not a gap (-.~) and not X (ambiguous).

⚠ The alphabet MUST match the data. Scoring a protein alignment with the nt
predicate counts only Ala/Cys/Gly/Thr, so any column whose residues happen to
exclude those four scores zero and is deleted — including fully variable
columns. That was a real defect; see phylogenetic/docs/AA_TRIM_ACGT_BUG.md.
"""
import argparse
import sys

import numpy as np
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Input alignment FASTA")
    parser.add_argument("--output", required=True, help="Output trimmed FASTA")
    parser.add_argument("--threshold", type=float, default=0.0,
                        help="Min fraction of sequences with a base to keep column (default: 0.0)")
    parser.add_argument("--alphabet", choices=("nt", "aa"), default="nt",
                        help="Residue alphabet of the input. 'nt' counts A/C/G/T only "
                             "(N is ambiguous); 'aa' counts any non-gap, non-X residue. "
                             "Default nt, preserving historical behaviour.")
    args = parser.parse_args()

    records = list(SeqIO.parse(args.input, "fasta"))
    if not records:
        sys.exit("No sequences found")

    n_seqs = len(records)
    aln_len = len(records[0].seq)

    # Build numpy byte matrix for fast vectorized occupancy computation
    mat = np.frombuffer(
        b"".join(bytes(str(r.seq), "ascii") for r in records),
        dtype=np.uint8
    ).reshape(n_seqs, aln_len)

    if args.alphabet == "nt":
        # A column is occupied where the byte is one of ACGTacgt. N is ambiguous
        # and deliberately does not count.
        is_base = (
            (mat == ord('A')) | (mat == ord('C')) | (mat == ord('G')) | (mat == ord('T')) |
            (mat == ord('a')) | (mat == ord('c')) | (mat == ord('g')) | (mat == ord('t'))
        )
    else:
        # Protein: occupied means any real residue. Enumerating residues would
        # repeat the original bug the moment an alphabet grew, so invert instead:
        # everything that is not a gap and not an ambiguity code counts.
        is_gap = (mat == ord('-')) | (mat == ord('.')) | (mat == ord('~'))
        is_ambig = (mat == ord('X')) | (mat == ord('x'))
        is_base = ~(is_gap | is_ambig)
    occupancy = is_base.sum(axis=0)

    # Find columns to keep
    if args.threshold == 0.0:
        keep = np.where(occupancy > 0)[0]
    else:
        keep = np.where(occupancy >= args.threshold * n_seqs)[0]

    # Build trimmed records using numpy slicing
    trimmed_mat = mat[:, keep]
    trimmed = []
    for i, r in enumerate(records):
        new_seq = trimmed_mat[i].tobytes().decode("ascii")
        trimmed.append(SeqRecord(Seq(new_seq), id=r.id, description=""))

    SeqIO.write(trimmed, args.output, "fasta")
    print(f"Trimmed: {aln_len} -> {len(keep)} columns "
          f"({aln_len - len(keep)} removed, threshold={args.threshold})")


if __name__ == "__main__":
    main()
