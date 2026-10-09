"""
Compute average pairwise sequence identity for FASTA alignments.

Excludes N-padded positions: identity for each pair is computed only over
columns where both sequences have a real base (A/C/G/T). This gives
biologically meaningful identity for MAFFT alignments inflated by gap-fill.

Uses two approaches:
- Exact average identity via column-sum trick: O(n*cols) instead of O(n^2*cols).
  For each column, count how many sequence pairs both have base b — this equals
  C(count_b, 2). Sum across bases for matches, sum across is_base for comparable.
- Sampled per-pair stats (median, std, min, max) from 100k random pairs.
"""
import argparse
import sys
import os
import time

import numpy as np
from Bio import SeqIO


_BASE_BYTES = [ord(c) for c in "ACGTacgt"]


def load_byte_matrix(fasta_path):
    """Load alignment as NumPy uint8 matrix."""
    records = list(SeqIO.parse(fasta_path, "fasta"))
    if not records:
        sys.exit(f"No sequences found in {fasta_path}")
    n_seqs = len(records)
    aln_len = len(records[0].seq)
    mat = np.frombuffer(
        b"".join(bytes(str(r.seq), "ascii") for r in records),
        dtype=np.uint8,
    ).reshape(n_seqs, aln_len)
    return mat


def compute_identity(mat, sample_size=100_000, seed=42):
    """Compute pairwise identity statistics.

    Average identity is exact (column-sum trick over all pairs).
    Median, std, min, max are from a random sample of pairs.

    Returns dict with stats.
    """
    n_seqs, n_cols = mat.shape

    # Precompute base mask
    is_base = np.zeros(mat.shape, dtype=bool)
    for b in _BASE_BYTES:
        is_base |= mat == b

    # --- Exact average identity via column-sum trick ---
    # For each column c, the number of pairs where both have a base is C(k_c, 2)
    # where k_c = number of sequences with a base at column c.
    # For matches: for each base b at column c, the number of matching pairs = C(n_bc, 2).

    # Column-wise count of sequences with any base
    col_base_counts = is_base.sum(axis=0).astype(np.int64)  # (n_cols,)
    total_comparable = (col_base_counts * (col_base_counts - 1) // 2).sum()

    # Column-wise count of matching pairs per base
    total_matches = np.int64(0)
    for b in _BASE_BYTES[:4]:  # Only uppercase ACGT (input is uppercase)
        col_b_counts = (mat == b).sum(axis=0).astype(np.int64)  # (n_cols,)
        total_matches += (col_b_counts * (col_b_counts - 1) // 2).sum()

    avg_identity = float(total_matches) / float(total_comparable) if total_comparable > 0 else 0.0

    # --- Sample pairs for median, std, min, max ---
    rng = np.random.default_rng(seed)
    total_possible = n_seqs * (n_seqs - 1) // 2
    n_sample = min(sample_size, total_possible)

    sample_ids = np.empty(n_sample, dtype=np.float64)
    idx = 0
    while idx < n_sample:
        batch = min(n_sample - idx, 50_000)
        ri = rng.integers(0, n_seqs, size=batch)
        rj = rng.integers(0, n_seqs, size=batch)
        valid_mask = ri != rj
        ri, rj = ri[valid_mask], rj[valid_mask]

        # Vectorized: compute identity for all valid pairs at once
        both = is_base[ri] & is_base[rj]  # (batch, cols)
        comp = both.sum(axis=1)  # (batch,)
        match = ((mat[ri] == mat[rj]) & both).sum(axis=1)  # (batch,)
        has_comp = comp > 0
        ri, rj = ri[has_comp], rj[has_comp]
        pair_id = match[has_comp].astype(np.float64) / comp[has_comp]

        end = min(idx + len(pair_id), n_sample)
        sample_ids[idx:end] = pair_id[:end - idx]
        idx = end

    sample_ids = sample_ids[:idx]
    median_identity = float(np.median(sample_ids)) if len(sample_ids) > 0 else 0.0
    std_identity = float(np.std(sample_ids)) if len(sample_ids) > 0 else 0.0
    min_identity = float(sample_ids.min()) if len(sample_ids) > 0 else 0.0
    max_identity = float(sample_ids.max()) if len(sample_ids) > 0 else 0.0

    return {
        "n_seqs": n_seqs,
        "n_cols": n_cols,
        "avg_identity": avg_identity,
        "median_identity": median_identity,
        "std_identity": std_identity,
        "min_identity": min_identity,
        "max_identity": max_identity,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--alignments", nargs="+", required=True,
                        help="Input alignment FASTA files")
    parser.add_argument("--output", required=True,
                        help="Output TSV file (use /dev/stdout for console)")
    args = parser.parse_args()

    header = "marker\tn_seqs\tn_cols\tavg_identity\tmedian_identity\tstd_identity\tmin_identity\tmax_identity"

    rows = []
    for fasta in args.alignments:
        marker = os.path.splitext(os.path.basename(fasta))[0]
        print(f"Processing {marker}...", file=sys.stderr)
        t0 = time.time()

        mat = load_byte_matrix(fasta)
        stats = compute_identity(mat)

        elapsed = time.time() - t0
        print(f"  {marker}: {stats['n_seqs']} seqs, {stats['n_cols']} cols, "
              f"avg_id={stats['avg_identity']:.4f}, {elapsed:.1f}s", file=sys.stderr)

        rows.append(f"{marker}\t{stats['n_seqs']}\t{stats['n_cols']}\t"
                    f"{stats['avg_identity']:.6f}\t{stats['median_identity']:.6f}\t"
                    f"{stats['std_identity']:.6f}\t{stats['min_identity']:.6f}\t"
                    f"{stats['max_identity']:.6f}")

    with open(args.output, "w") if args.output != "/dev/stdout" else sys.stdout as f:
        print(header, file=f)
        for row in rows:
            print(row, file=f)


if __name__ == "__main__":
    main()
