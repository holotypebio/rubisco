#!/usr/bin/env python3
"""Simulate GTR+Gamma evolution down an existing tree.

Inputs: tree.nwk (with branch lengths), GTR params, root sequence.
Output: simulated tip alignment (FASTA) with same tip IDs as the input tree.

Internal node states are also simulated; we discard them and only emit tips,
so that augur ancestral has to reconstruct them and we can measure how it does.
"""
import argparse, random, sys
import numpy as np
from scipy.linalg import expm
from Bio import Phylo, SeqIO

sys.setrecursionlimit(200000)

BASES = "ACGT"
IDX = {b: i for i, b in enumerate(BASES)}

def build_Q(freqs, rates_AC_AG_AT_CG_CT_GT):
    """Build a normalized rate matrix Q (per substitution per site)."""
    pi = np.array(freqs, dtype=float)
    r_AC, r_AG, r_AT, r_CG, r_CT, r_GT = rates_AC_AG_AT_CG_CT_GT
    R = np.array([
        [0,     r_AC, r_AG, r_AT],
        [r_AC,  0,    r_CG, r_CT],
        [r_AG,  r_CG, 0,    r_GT],
        [r_AT,  r_CT, r_GT, 0   ],
    ])
    Q = R * pi[np.newaxis, :]
    for i in range(4):
        Q[i, i] = -Q[i].sum()
    # Normalize so mean substitution rate = 1
    mean_rate = -float(np.dot(pi, np.diag(Q)))
    Q /= mean_rate
    return Q, pi

def simulate(tree, Q, pi, alpha, n_sites, root_seq=None, seed=0):
    rng = np.random.default_rng(seed)
    if root_seq is None:
        pi_norm = pi / pi.sum()
        root_seq = rng.choice(4, size=n_sites, p=pi_norm)
    else:
        root_seq = np.array([IDX.get(c, 0) for c in root_seq.upper()], dtype=int)
    if alpha and alpha > 0:
        site_rates = rng.gamma(alpha, 1.0/alpha, size=n_sites)
    else:
        site_rates = np.ones(n_sites)

    # Annotate parents, walk in pre-order
    tree.root.parent = None
    for clade in tree.find_clades(order="level"):
        for child in clade.clades:
            child.parent = clade

    tip_seqs = {}
    # Use iterative pre-order traversal storing per-node int-arrays
    stack = [(tree.root, root_seq)]
    n_processed = 0
    while stack:
        node, seq = stack.pop()
        n_processed += 1
        if node.is_terminal():
            tip_seqs[node.name] = "".join(BASES[s] for s in seq)
            continue
        for child in node.clades:
            t = child.branch_length or 0.0
            if t == 0.0:
                child_seq = seq.copy()
            else:
                # P(t) per-site varies because of rate heterogeneity
                # Compute P(t * r) for each site — expensive if done per site
                # Approximation: bin sites into rate categories
                child_seq = seq.copy()
                # Cluster sites by similar rate to avoid 519 matrix exponentials
                # Use discrete-rate Gamma approximation: 20 bins
                n_bins = 20
                bin_ids = np.clip((site_rates * 0 + np.argsort(np.argsort(site_rates))) * n_bins // n_sites, 0, n_bins-1)
                # Simpler: round each site's rate to one of N quantiles
                quantiles = np.quantile(site_rates, np.linspace(1/(2*n_bins), 1-1/(2*n_bins), n_bins))
                site_bin = np.searchsorted(quantiles[:-1], site_rates)
                site_bin = np.clip(site_bin, 0, n_bins-1)
                # Precompute P matrix for each bin
                Ps = [expm(Q * t * quantiles[b]) for b in range(n_bins)]
                for b in range(n_bins):
                    sites = np.where(site_bin == b)[0]
                    if len(sites) == 0: continue
                    parent_states = seq[sites]
                    P = Ps[b]
                    # For each site, sample new state from P[parent_state]
                    # Vectorize: cumulative probs then random
                    probs = P[parent_states]  # (n_sites, 4)
                    u = rng.random(len(sites))
                    cum = probs.cumsum(axis=1)
                    new_states = (u[:, None] < cum).argmax(axis=1)
                    child_seq[sites] = new_states
            stack.append((child, child_seq))
    return tip_seqs

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tree", required=True)
    ap.add_argument("--n-sites", type=int, required=True)
    ap.add_argument("--freqs", required=True, help="A,C,G,T equilibrium freqs")
    ap.add_argument("--rates", required=True, help="6 GTR rates AC,AG,AT,CG,CT,GT")
    ap.add_argument("--alpha", type=float, default=0.5, help="Gamma rate-heterogeneity alpha")
    ap.add_argument("--root-seq", default=None, help="optional fasta containing the root sequence")
    ap.add_argument("--output", required=True)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    freqs = [float(x) for x in args.freqs.split(",")]
    rates = [float(x) for x in args.rates.split(",")]
    Q, pi = build_Q(freqs, rates)

    tree = Phylo.read(args.tree, "newick")
    n_tips = sum(1 for _ in tree.get_terminals())
    print(f"tree: {n_tips} tips  sim sites: {args.n_sites}  alpha: {args.alpha}", file=sys.stderr)

    root_seq = None
    if args.root_seq:
        rec = next(SeqIO.parse(args.root_seq, "fasta"))
        root_seq = str(rec.seq)[:args.n_sites]
        # Pad if too short
        if len(root_seq) < args.n_sites:
            root_seq = root_seq + "A" * (args.n_sites - len(root_seq))

    tip_seqs = simulate(tree, Q, pi, args.alpha, args.n_sites, root_seq=root_seq, seed=args.seed)
    with open(args.output, "w") as f:
        for name, seq in tip_seqs.items():
            f.write(f">{name}\n{seq}\n")
    print(f"wrote {len(tip_seqs)} tips to {args.output}", file=sys.stderr)

if __name__ == "__main__":
    main()
