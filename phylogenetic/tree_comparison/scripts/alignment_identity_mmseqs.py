"""
Compute pairwise sequence identity using MMseqs2 on unaligned marker sequences.

Uses mmseqs easy-search in all-vs-all mode (nucleotide search) to compute
pairwise identity from local alignments, without relying on MAFFT MSA.

Reports pair_coverage: fraction of all possible pairs found by mmseqs prefilter.
Low coverage indicates the k-mer prefilter missed divergent pairs.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd


def count_sequences(fasta_path):
    """Count sequences in a FASTA file."""
    count = 0
    with open(fasta_path) as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count


def run_mmseqs(fasta_path, output_m8, tmp_dir, threads=16):
    """Run mmseqs easy-search all-vs-all on a FASTA file."""
    cmd = [
        "mmseqs", "easy-search",
        fasta_path, fasta_path, output_m8, tmp_dir,
        "--search-type", "3",
        "-s", "7.5",
        "--max-seqs", "100000",
        "-e", "10",
        "--format-output", "query,target,fident",
        "--threads", str(threads),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"mmseqs stderr:\n{result.stderr}", file=sys.stderr)
        sys.exit(f"mmseqs easy-search failed with return code {result.returncode}")


def compute_identity(m8_path, n_seqs):
    """Parse mmseqs m8 output and compute pairwise identity statistics."""
    df = pd.read_csv(m8_path, sep="\t", header=None, names=["query", "target", "fident"])

    # Remove self-hits
    df = df[df["query"] != df["target"]]

    n_pairs = len(df)
    n_expected = n_seqs * (n_seqs - 1)  # directed pairs (both i->j and j->i)
    pair_coverage = n_pairs / n_expected if n_expected > 0 else 0.0

    if n_pairs == 0:
        return {
            "n_seqs": n_seqs,
            "avg_identity": 0.0,
            "median_identity": 0.0,
            "std_identity": 0.0,
            "min_identity": 0.0,
            "max_identity": 0.0,
            "n_pairs": 0,
            "pair_coverage": 0.0,
        }

    fident = df["fident"].values

    return {
        "n_seqs": n_seqs,
        "avg_identity": float(np.mean(fident)),
        "median_identity": float(np.median(fident)),
        "std_identity": float(np.std(fident)),
        "min_identity": float(np.min(fident)),
        "max_identity": float(np.max(fident)),
        "n_pairs": n_pairs,
        "pair_coverage": pair_coverage,
    }


def main():
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--markers", nargs="+", required=True,
                        help="Marker names (directory names under input-dir)")
    parser.add_argument("--input-dir", required=True,
                        help="Base directory containing {marker}/filtered.fasta")
    parser.add_argument("--output", required=True,
                        help="Output TSV file (use /dev/stdout for console)")
    parser.add_argument("--threads", type=int, default=16,
                        help="Threads for mmseqs (default: 16)")
    args = parser.parse_args()

    header = ("marker\tn_seqs\tavg_identity\tmedian_identity\tstd_identity\t"
              "min_identity\tmax_identity\tn_pairs\tpair_coverage")

    rows = []
    for marker in args.markers:
        fasta_path = os.path.join(args.input_dir, marker, "filtered.fasta")
        if not os.path.exists(fasta_path):
            print(f"WARNING: {fasta_path} not found, skipping {marker}", file=sys.stderr)
            continue

        print(f"Processing {marker}...", file=sys.stderr)
        t0 = time.time()

        n_seqs = count_sequences(fasta_path)
        print(f"  {n_seqs} sequences", file=sys.stderr)

        # Create temp directory for mmseqs
        tmp_dir = tempfile.mkdtemp(prefix=f"mmseqs_{marker}_",
                                   dir=os.path.dirname(os.path.abspath(args.output))
                                   if args.output != "/dev/stdout"
                                   else "/tmp")
        m8_path = os.path.join(tmp_dir, "result.m8")

        try:
            run_mmseqs(fasta_path, m8_path, os.path.join(tmp_dir, "tmp"),
                       threads=args.threads)
            stats = compute_identity(m8_path, n_seqs)
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)

        elapsed = time.time() - t0
        print(f"  {marker}: avg_id={stats['avg_identity']:.4f}, "
              f"pairs={stats['n_pairs']:,}, coverage={stats['pair_coverage']:.4f}, "
              f"{elapsed:.1f}s", file=sys.stderr)

        rows.append(
            f"{marker}\t{stats['n_seqs']}\t"
            f"{stats['avg_identity']:.6f}\t{stats['median_identity']:.6f}\t"
            f"{stats['std_identity']:.6f}\t{stats['min_identity']:.6f}\t"
            f"{stats['max_identity']:.6f}\t{stats['n_pairs']}\t"
            f"{stats['pair_coverage']:.6f}"
        )

    with open(args.output, "w") if args.output != "/dev/stdout" else sys.stdout as f:
        print(header, file=f)
        for row in rows:
            print(row, file=f)


if __name__ == "__main__":
    main()
