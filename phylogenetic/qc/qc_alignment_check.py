#!/usr/bin/env python3
"""Inspect alignments of long-branch outliers to see if divergence is real or artifactual."""
import sys
from Bio import SeqIO
from collections import Counter

def fraction_gap_or_n(seq):
    s = str(seq).upper()
    return sum(1 for c in s if c in "-N") / len(s) if len(s) > 0 else 1.0

def hamming_acgt(a, b):
    """Count differences only at positions where both have ACGT."""
    diffs = 0
    compared = 0
    for x, y in zip(str(a).upper(), str(b).upper()):
        if x in "ACGT" and y in "ACGT":
            compared += 1
            if x != y:
                diffs += 1
    return diffs, compared

def analyze(fasta, query, refs=None):
    seqs = {r.id: r.seq for r in SeqIO.parse(fasta, "fasta")}
    if query not in seqs:
        print(f"  not found: {query}")
        return
    q = seqs[query]
    qlen = len(q)
    qgap = fraction_gap_or_n(q)
    print(f"\n  {query}: aligned_len={qlen}, gap/N fraction={qgap:.3f}")
    # Compare to a few random non-flagged refs (non-outlier genomes)
    if refs is None:
        all_ids = list(seqs.keys())
        # pick first 5 non-outlier refs (skip those with high gap fraction)
        refs = [i for i in all_ids if i != query][:5]
    for r in refs:
        if r == query: continue
        d, c = hamming_acgt(q, seqs[r])
        if c > 0:
            print(f"    vs {r}: {d}/{c} diffs ({100*d/c:.1f}% identity gap, {c} positions compared)")

if __name__ == "__main__":
    # TIGR00054: GCF_034092415.1 has bl=1.05 (over 1 substitution per site!)
    print("=== TIGR00054 outliers (max bl=1.05) ===")
    analyze("/home/ec2-user/bac120/phylogenetic/results/TIGR00054/aligned.fasta",
            "cyanobacteriota_GCF_034092415.1")
    analyze("/home/ec2-user/bac120/phylogenetic/results/TIGR00054/aligned.fasta",
            "cyanobacteriota_GCF_030285425.1")

    # PF01025.20: GCF_014695635.1 has bl=0.84
    print("\n=== PF01025.20 outliers (max bl=0.84) ===")
    analyze("/home/ec2-user/bac120/phylogenetic/results/PF01025.20/aligned.fasta",
            "cyanobacteriota_GCF_014695635.1")

    # TIGR02027: GCF_937871055.1 has bl=0.89
    print("\n=== TIGR02027 outliers (max bl=0.89) ===")
    analyze("/home/ec2-user/bac120/phylogenetic/results/TIGR02027/aligned.fasta",
            "cyanobacteriota_GCF_937871055.1")
