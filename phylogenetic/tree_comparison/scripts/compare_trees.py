#!/usr/bin/env python3
"""Compare IQ-TREE and RAxML-NG trees for a single marker.

Computes:
- Robinson-Foulds distance (normalized) between the two topologies
- Log-likelihoods from each tool's log output
- Wall-clock time and peak memory from Snakemake benchmark files
- Alignment dimensions (n_seqs, n_cols)
"""

import argparse
import json
import re
import sys
from pathlib import Path

import dendropy
from dendropy.calculate import treecompare


def parse_benchmark(path):
    """Parse a Snakemake benchmark TSV file.

    Returns dict with 's' (wall-clock seconds) and 'max_rss' (MB).
    """
    p = Path(path)
    if not p.exists():
        return {"s": None, "max_rss": None}
    lines = p.read_text().strip().split("\n")
    if len(lines) < 2:
        return {"s": None, "max_rss": None}
    header = lines[0].split("\t")
    values = lines[1].split("\t")
    row = dict(zip(header, values))
    return {
        "s": float(row.get("s", 0)),
        "max_rss": float(row.get("max_rss", 0)),
    }


def parse_iqtree_lnl(log_path):
    """Extract final log-likelihood from IQ-TREE output (via augur log)."""
    p = Path(log_path)
    if not p.exists():
        return None
    text = p.read_text()
    # IQ-TREE prints: "BEST SCORE FOUND : -1234567.890"
    m = re.search(r"BEST SCORE FOUND\s*:\s*([-\d.]+)", text)
    if m:
        return float(m.group(1))
    # Fallback: "Log-likelihood of the tree: -1234567.890"
    m = re.search(r"Log-likelihood of the tree:\s*([-\d.]+)", text)
    if m:
        return float(m.group(1))
    return None


def parse_raxml_lnl(log_path):
    """Extract final log-likelihood from RAxML-NG log."""
    p = Path(log_path)
    if not p.exists():
        return None
    text = p.read_text()
    # RAxML-NG prints: "Final LogLikelihood: -1234567.890"
    m = re.search(r"Final LogLikelihood:\s*([-\d.]+)", text)
    if m:
        return float(m.group(1))
    return None


def count_alignment_dims(fasta_path):
    """Count sequences and alignment columns from a FASTA file."""
    n_seqs = 0
    n_cols = 0
    with open(fasta_path) as f:
        seq_len = 0
        for line in f:
            if line.startswith(">"):
                if n_seqs > 0 and n_cols == 0:
                    n_cols = seq_len
                n_seqs += 1
                seq_len = 0
            else:
                seq_len += len(line.strip())
        if n_seqs > 0 and n_cols == 0:
            n_cols = seq_len
    return n_seqs, n_cols


def compute_rf_distance(tree1_path, tree2_path):
    """Compute normalized Robinson-Foulds distance between two trees.

    Returns (rf_distance, normalized_rf, n_taxa).
    """
    tns = dendropy.TaxonNamespace()
    tree1 = dendropy.Tree.get(path=tree1_path, schema="newick", taxon_namespace=tns)
    tree2 = dendropy.Tree.get(path=tree2_path, schema="newick", taxon_namespace=tns)

    # Unweighted RF distance
    rf = treecompare.symmetric_difference(tree1, tree2)
    n_taxa = len(tns)
    # Maximum possible RF for unrooted binary trees: 2*(n-3)
    max_rf = 2 * (n_taxa - 3) if n_taxa > 3 else 1
    norm_rf = rf / max_rf

    return rf, norm_rf, n_taxa


def main():
    parser = argparse.ArgumentParser(description="Compare IQ-TREE vs RAxML-NG trees")
    parser.add_argument("--marker", required=True)
    parser.add_argument("--iqtree-tree", required=True)
    parser.add_argument("--raxml-tree", required=True)
    parser.add_argument("--iqtree-bench", required=True)
    parser.add_argument("--raxml-bench", required=True)
    parser.add_argument("--iqtree-log", required=True)
    parser.add_argument("--raxml-log", required=True)
    parser.add_argument("--alignment", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    # Alignment dimensions
    n_seqs, n_cols = count_alignment_dims(args.alignment)

    # Benchmarks
    iq_bench = parse_benchmark(args.iqtree_bench)
    rx_bench = parse_benchmark(args.raxml_bench)

    # Log-likelihoods
    iq_lnl = parse_iqtree_lnl(args.iqtree_log)
    rx_lnl = parse_raxml_lnl(args.raxml_log)

    # RF distance
    try:
        rf, norm_rf, n_taxa = compute_rf_distance(args.iqtree_tree, args.raxml_tree)
    except Exception as e:
        print(f"Warning: RF distance computation failed: {e}", file=sys.stderr)
        rf, norm_rf, n_taxa = None, None, n_seqs

    result = {
        "marker": args.marker,
        "n_seqs": n_seqs,
        "n_cols": n_cols,
        "iqtree_time_s": iq_bench["s"],
        "raxml_time_s": rx_bench["s"],
        "iqtree_mem_mb": iq_bench["max_rss"],
        "raxml_mem_mb": rx_bench["max_rss"],
        "iqtree_lnL": iq_lnl,
        "raxml_lnL": rx_lnl,
        "rf_distance": rf,
        "norm_rf": norm_rf,
    }

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w") as f:
        json.dump(result, f, indent=2)

    print(f"Comparison for {args.marker}:")
    for k, v in result.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
