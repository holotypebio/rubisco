#!/usr/bin/env python3
"""Sanjay-style audit, with per-unique-internal-node deduplication.

For each forwards trajectory FASTA: find tip's longest ORF and the slice
of alignment columns it occupies. For each ancestor node in this
trajectory, classify the same slice. Then DEDUP by internal-node-name
across trajectories — each unique NODE_xxx counts once, classified by
the first trajectory we encountered it in.

Accepts one or many tarballs via --tars. Passing all forwards-train
shards for a marker maximizes tree coverage (a single shard only samples
a slice of the tree).

Reports both per-unique-node (Sanjay's metric) and per-encounter counts.
"""
import argparse, glob, os, subprocess, tempfile
from collections import Counter
from Bio import SeqIO
from Bio.Seq import Seq

CODON_TABLE = 11
ID_THRESHOLD = 0.70
STOPS = ("TAA", "TAG", "TGA")

def translate_clean(nuc):
    s = nuc[: len(nuc) - (len(nuc) % 3)]
    if not s:
        return ""
    try:
        return str(Seq(s).translate(table=CODON_TABLE))
    except Exception:
        return ""

def longest_run_without_stops(prot):
    if not prot:
        return ""
    return max(prot.split("*"), key=len)

def longest_orf_in_ungap(ungap):
    best = (0, 0, 0, "")
    for f in range(3):
        i = f
        while i + 3 <= len(ungap):
            if ungap[i : i + 3] == "ATG":
                j = i
                while j + 3 <= len(ungap):
                    codon = ungap[j : j + 3]
                    if codon in STOPS:
                        break
                    j += 3
                length = j - i
                if length > (best[1] - best[0]):
                    prot = translate_clean(ungap[i:j])
                    best = (i, j, f, prot)
                i = j + 3
            else:
                i += 3
    return best

def ungap_columns_to_aligned(aligned, start_ungap, end_ungap):
    start_col = end_col = None
    u = 0
    for col, ch in enumerate(aligned):
        if ch != "-":
            if u == start_ungap and start_col is None:
                start_col = col
            if u == end_ungap - 1:
                end_col = col
                break
            u += 1
    return start_col, end_col

def identity(p1, p2):
    n = min(len(p1), len(p2))
    if n == 0:
        return 0.0
    return sum(1 for i in range(n) if p1[i] == p2[i]) / n

def classify_slice(slice_aligned, tip_prot):
    has_gap = "-" in slice_aligned
    ungap = slice_aligned.replace("-", "")
    n = len(ungap)
    if n < 9:
        return ("UNKNOWN", has_gap)

    p0 = translate_clean(ungap)
    p0_trim = p0.rstrip("*")
    if p0_trim and "*" not in p0_trim:
        if identity(tip_prot, p0_trim) >= ID_THRESHOLD:
            return ("SAME_FRAME", has_gap)

    for f in (1, 2):
        run = max(translate_clean(ungap[f:]).split("*"), key=len, default="")
        if len(run) >= 0.7 * len(tip_prot) and identity(tip_prot, run) >= ID_THRESHOLD:
            return ("DIFFERENT_FRAME", has_gap)

    if p0 and "*" in p0[:-1]:
        p_masked = p0.replace("*", "X")
        if identity(tip_prot, p_masked) >= ID_THRESHOLD - 0.05:
            return ("NONSENSE", has_gap)

    if n % 3 == 0:
        return ("FRAMESHIFT_DEL", has_gap)

    return ("UNKNOWN", has_gap)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tars", nargs="+", required=True,
                    help="one or more trajectory tarballs; multiple = aggregate")
    ap.add_argument("--max-traj", type=int, default=0,
                    help="cap trajectories scanned PER tarball (0 = all)")
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    # Per-unique-internal-node: first-encounter classification
    unique_class = {}      # node_name -> category
    unique_disagreement = Counter()  # node_name -> n_different_classifications observed
    # Per-encounter: cumulative
    encounter_class = Counter()

    n_traj = 0
    n_skip = 0
    for tar in args.tars:
        with tempfile.TemporaryDirectory() as td:
            subprocess.run(
                ["tar", "--use-compress-program=unzstd", "-xf", tar, "-C", td],
                check=True,
            )
            fastas = sorted(glob.glob(f"{td}/*.fasta"))
            if args.max_traj > 0:
                fastas = fastas[: args.max_traj]

            for fp in fastas:
                records = list(SeqIO.parse(fp, "fasta"))
                if len(records) < 2:
                    n_skip += 1
                    continue
                tip = records[-1]
                tip_aligned = str(tip.seq).upper()
                tip_ungap = tip_aligned.replace("-", "")
                s_u, e_u, _frame, tip_prot = longest_orf_in_ungap(tip_ungap)
                if len(tip_prot) < 30:
                    n_skip += 1
                    continue
                s_col, e_col = ungap_columns_to_aligned(tip_aligned, s_u, e_u)
                if s_col is None or e_col is None:
                    n_skip += 1
                    continue
                for r in records[:-1]:
                    node_name = r.id.split("|")[0]  # strip |n_subs|cumulative
                    slice_aligned = str(r.seq).upper()[s_col : e_col + 1]
                    cat, _ = classify_slice(slice_aligned, tip_prot)
                    encounter_class[cat] += 1
                    if node_name not in unique_class:
                        unique_class[node_name] = cat
                    elif unique_class[node_name] != cat:
                        unique_disagreement[node_name] += 1
                n_traj += 1

    label = args.label or os.path.basename(args.tars[0])
    if len(args.tars) > 1:
        label += f" (+{len(args.tars)-1} more shards)"
    cats = ("SAME_FRAME", "DIFFERENT_FRAME", "NONSENSE", "FRAMESHIFT_DEL", "UNKNOWN")

    n_unique = len(unique_class)
    n_encounter = sum(encounter_class.values())
    print(f"=== {label} ===")
    print(f"trajectories audited: {n_traj}  skipped: {n_skip}")
    print(f"unique internal nodes seen: {n_unique}")
    print(f"total encounters across trajectories: {n_encounter}  (avg {n_encounter/max(1,n_unique):.1f} encounters/node)")
    n_disagree = len(unique_disagreement)
    if n_disagree:
        print(f"nodes with >1 classification across trajectories: {n_disagree} ({100*n_disagree/n_unique:.1f}%)")

    print()
    print(f"{'category':<16} {'per-unique':>12} {'per-encounter':>15}")
    unique_counts = Counter(unique_class.values())
    for cat in cats:
        u = unique_counts.get(cat, 0)
        e = encounter_class.get(cat, 0)
        upct = 100 * u / max(1, n_unique)
        epct = 100 * e / max(1, n_encounter)
        print(f"  {cat:<14} {u:>6} {upct:>5.2f}%  {e:>9} {epct:>5.2f}%")

if __name__ == "__main__":
    main()
