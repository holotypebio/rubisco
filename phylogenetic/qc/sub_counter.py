#!/usr/bin/env python3
"""Count substitutions per edge, grouped by classification of the child node.

Trajectory FASTA headers are NAME|n_subs|cumulative, so n_subs on each
record is the substitution count on the edge from its parent (the
previous record) to it.

We classify each non-root record (using the tip's ORF slice) and bin
its n_subs into SAME_FRAME / NONSENSE / FRAMESHIFT_DEL / UNKNOWN etc.
The excess subs per edge on problematic-classified records vs clean
ones is a proxy for the alignment-artifact substitution count.
"""
import argparse, glob, os, subprocess, tempfile
from collections import Counter, defaultdict
from Bio import SeqIO
from Bio.Seq import Seq

CODON_TABLE = 11
ID_THRESHOLD = 0.70
STOPS = ("TAA", "TAG", "TGA")

def translate_clean(nuc):
    s = nuc[: len(nuc) - (len(nuc) % 3)]
    if not s: return ""
    try: return str(Seq(s).translate(table=CODON_TABLE))
    except: return ""

def longest_orf_in_ungap(ungap):
    best = (0, 0, 0, "")
    for f in range(3):
        i = f
        while i + 3 <= len(ungap):
            if ungap[i:i+3] == "ATG":
                j = i
                while j + 3 <= len(ungap):
                    if ungap[j:j+3] in STOPS: break
                    j += 3
                length = j - i
                if length > (best[1] - best[0]):
                    best = (i, j, f, translate_clean(ungap[i:j]))
                i = j + 3
            else: i += 3
    return best

def ungap_columns_to_aligned(aligned, start_ungap, end_ungap):
    start_col = end_col = None; u = 0
    for col, ch in enumerate(aligned):
        if ch != "-":
            if u == start_ungap and start_col is None: start_col = col
            if u == end_ungap - 1: end_col = col; break
            u += 1
    return start_col, end_col

def identity(p1, p2):
    n = min(len(p1), len(p2))
    if n == 0: return 0.0
    return sum(1 for i in range(n) if p1[i] == p2[i]) / n

def classify_slice(slice_aligned, tip_prot):
    ungap = slice_aligned.replace("-", "")
    n = len(ungap)
    if n < 9: return "UNKNOWN"
    p0 = translate_clean(ungap)
    p0_trim = p0.rstrip("*")
    if p0_trim and "*" not in p0_trim and identity(tip_prot, p0_trim) >= ID_THRESHOLD:
        return "SAME_FRAME"
    for f in (1, 2):
        run = max(translate_clean(ungap[f:]).split("*"), key=len, default="")
        if len(run) >= 0.7 * len(tip_prot) and identity(tip_prot, run) >= ID_THRESHOLD:
            return "DIFFERENT_FRAME"
    if p0 and "*" in p0[:-1]:
        if identity(tip_prot, p0.replace("*","X")) >= ID_THRESHOLD - 0.05:
            return "NONSENSE"
    if n % 3 == 0: return "FRAMESHIFT_DEL"
    return "UNKNOWN"

def parse_n_subs(header):
    parts = header.split("|")
    if len(parts) >= 2:
        try: return int(parts[1])
        except: return 0
    return 0

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tar", required=True)
    ap.add_argument("--max-traj", type=int, default=0)
    ap.add_argument("--label", default="")
    args = ap.parse_args()

    with tempfile.TemporaryDirectory() as td:
        subprocess.run(["tar","--use-compress-program=unzstd","-xf",args.tar,"-C",td],check=True)
        fastas = sorted(glob.glob(f"{td}/*.fasta"))
        if args.max_traj > 0: fastas = fastas[:args.max_traj]

        subs_by_cat = defaultdict(int)      # total subs by classification
        edges_by_cat = defaultdict(int)     # total edges by classification
        for fp in fastas:
            records = list(SeqIO.parse(fp, "fasta"))
            if len(records) < 2: continue
            tip = records[-1]
            tip_aligned = str(tip.seq).upper()
            tip_ungap = tip_aligned.replace("-","")
            s_u, e_u, _, tip_prot = longest_orf_in_ungap(tip_ungap)
            if len(tip_prot) < 30: continue
            s_col, e_col = ungap_columns_to_aligned(tip_aligned, s_u, e_u)
            if s_col is None or e_col is None: continue
            # Skip root (no parent edge). Tip subs are also informative -
            # include them as "TERMINAL" so we can compare terminal vs
            # internal edges.
            for i, r in enumerate(records):
                if i == 0: continue  # root has no parent
                n_subs = parse_n_subs(r.id)
                slice_aligned = str(r.seq).upper()[s_col:e_col+1]
                cat = classify_slice(slice_aligned, tip_prot)
                # mark terminal edges separately
                if i == len(records) - 1:
                    bucket = f"{cat}_tip"
                else:
                    bucket = cat
                subs_by_cat[bucket] += n_subs
                edges_by_cat[bucket] += 1

    label = args.label or os.path.basename(args.tar)
    total_edges = sum(edges_by_cat.values())
    total_subs = sum(subs_by_cat.values())
    print(f"=== {label} ===")
    print(f"total edges: {total_edges}  total subs across all edges: {total_subs}")
    print(f"avg subs/edge overall: {total_subs/max(1,total_edges):.2f}")
    print()
    print(f"{'category':<18} {'edges':>7} {'subs':>9} {'avg':>6} {'% of subs':>10}")
    for cat in ("SAME_FRAME","DIFFERENT_FRAME","NONSENSE","FRAMESHIFT_DEL","UNKNOWN",
                "SAME_FRAME_tip","DIFFERENT_FRAME_tip","NONSENSE_tip","FRAMESHIFT_DEL_tip","UNKNOWN_tip"):
        e = edges_by_cat[cat]; s = subs_by_cat[cat]
        avg = s/e if e else 0
        pct = 100*s/total_subs if total_subs else 0
        print(f"  {cat:<16} {e:>7} {s:>9} {avg:>6.1f} {pct:>9.1f}%")

if __name__ == "__main__":
    main()
