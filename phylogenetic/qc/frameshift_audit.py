#!/usr/bin/env python3
"""Count frameshift indels in post-QC cyano tip + internal node sequences.

Frameshift = an internal gap run (surrounded by ACGT on both sides) whose
length is not a multiple of 3. For a protein-coding marker gene, real
evolution very rarely introduces frameshifts (strong negative selection),
so frameshifts mostly indicate alignment artifacts or sequencing errors.

Terminal gap runs (at the start/end of the aligned sequence) are NOT counted
— those are missing data, not frameshifts.
"""
import os
import json
import re
from Bio import SeqIO

POSTQC_DIR = "/tmp/cyano_postqc"
ALIGNMENT_GAP_RE = re.compile(r"-+")

def count_frameshift_runs(seq):
    """Count internal gap runs that aren't divisible by 3."""
    seq = str(seq).upper()
    # Find first and last ACGT position to identify "internal" region
    first = next((i for i, c in enumerate(seq) if c in "ACGT"), None)
    last = next((i for i in range(len(seq)-1, -1, -1) if seq[i] in "ACGT"), None)
    if first is None or last is None:
        return 0, 0
    interior = seq[first:last+1]
    n_gap_runs = 0
    n_frameshift = 0
    for m in ALIGNMENT_GAP_RE.finditer(interior):
        n_gap_runs += 1
        if (m.end() - m.start()) % 3 != 0:
            n_frameshift += 1
    return n_frameshift, n_gap_runs

def reconstruct_node_sequences(nt_muts_path):
    """Walk the nt_muts.json tree applying mutations from root to each node."""
    data = json.load(open(nt_muts_path))
    nodes = data.get("nodes", {})
    annotations = data.get("annotations", {}).get("nuc", {})
    # The reference is the root sequence (annotations may carry it)
    # but for joint inference, "reference" is the root
    ref = data.get("reference", {}).get("nuc", "")
    if not ref:
        # in the new format, reference is in annotations
        ref = nodes.get(list(nodes.keys())[0], {}).get("sequence")
    if not ref:
        return {}
    # nt_muts.json has muts per node *relative to parent*
    # but nodes dict is flat — to walk parent→child we need the tree topology.
    # Easiest: load tree.nwk, walk it.
    return None  # signal to use a different approach

def per_node_seqs_from_aligned_and_mutations(work_dir):
    """For tips: read aligned.fasta directly. For internal: reconstruct via tree+nt_muts."""
    from Bio import Phylo
    aligned = {r.id: str(r.seq) for r in SeqIO.parse(f"{work_dir}/aligned.fasta", "fasta")}
    tree = Phylo.read(f"{work_dir}/tree.nwk", "newick")
    nt_muts = json.load(open(f"{work_dir}/nt_muts.json"))
    # Find a tip to seed: nt_muts.json gives muts per node relative to parent.
    # The "muts" entries describe mutations from parent → this node.
    # To get internal-node sequence, walk root → node applying muts.
    # But we need ROOT sequence. With --keep-overhangs, augur ancestral does
    # NOT write a "reference" sequence in nt_muts.json by default — only muts.
    # We can get root sequence by: any tip's sequence, then apply muts in
    # reverse from that tip back to root, then forward to all nodes.
    # Easier: apply augur ancestral with --output-sequences, but we didn't.
    # Workaround: compute root sequence from first tip + mutations along its path.
    nodes = nt_muts.get("nodes", {})
    annotations = nt_muts.get("annotations", {})
    # Hmm — see if we have stored sequences per node
    sample_tip = next(iter(aligned))
    sample_node = nodes.get(sample_tip, {})
    if "sequence" in sample_node:
        # We have full sequences cached — easy
        return {n: nodes[n]["sequence"] for n in nodes if "sequence" in nodes[n]}, aligned

    # Otherwise: walk tree from root, applying mutations
    # First annotate parents
    tree.root.parent = None
    for clade in tree.find_clades(order="level"):
        for child in clade.clades:
            child.parent = clade
    # Find root mutations and root sequence — this is the tricky bit.
    # nt_muts gives muts per node. The root's "muts" should be empty
    # (or describe muts relative to the reference sequence which IS the root).
    # The reference for the alignment is the alignment's root (NODE_0000000 typically).
    # Look at any tip and reverse-apply its path mutations
    tip = sample_tip
    if tip not in aligned:
        return {}, aligned
    seq = list(aligned[tip])
    # walk from tip up to root, reversing mutations
    cur = next(c for c in tree.get_terminals() if c.name == tip)
    while cur.parent is not None:
        muts = nodes.get(cur.name, {}).get("muts", [])
        for mut in muts:
            # mut format: e.g. "A123T" -> at pos 122 (0-indexed), parent had A, child has T
            # to revert (child→parent): set seq[122] = A
            old = mut[0]; new = mut[-1]; pos = int(mut[1:-1]) - 1
            if 0 <= pos < len(seq):
                seq[pos] = old
        cur = cur.parent
    root_seq = "".join(seq)
    # Now propagate from root forward to all nodes
    node_seq = {tree.root.name: root_seq}
    for clade in tree.find_clades(order="preorder"):
        if clade.parent is None:
            continue
        parent_seq = list(node_seq[clade.parent.name])
        for mut in nodes.get(clade.name, {}).get("muts", []):
            old = mut[0]; new = mut[-1]; pos = int(mut[1:-1]) - 1
            if 0 <= pos < len(parent_seq):
                parent_seq[pos] = new
        node_seq[clade.name] = "".join(parent_seq)
    return node_seq, aligned

def audit_marker(marker, work_dir):
    """Return (tip_stats, internal_stats) where each is (n_with_frameshift, n_total, total_frameshifts)."""
    if not os.path.isdir(work_dir):
        return None
    if not os.path.exists(f"{work_dir}/nt_muts.json"):
        return None
    try:
        node_seqs, aligned = per_node_seqs_from_aligned_and_mutations(work_dir)
    except Exception as e:
        return f"err: {e}"

    tip_with_fs = 0; tip_total = 0; tip_fs_count = 0
    for name, seq in aligned.items():
        tip_total += 1
        nf, _ = count_frameshift_runs(seq)
        if nf > 0: tip_with_fs += 1
        tip_fs_count += nf

    internal_with_fs = 0; internal_total = 0; internal_fs_count = 0
    tip_set = set(aligned.keys())
    for name, seq in node_seqs.items():
        if name in tip_set: continue  # only internals
        internal_total += 1
        nf, _ = count_frameshift_runs(seq)
        if nf > 0: internal_with_fs += 1
        internal_fs_count += nf

    return {
        "tips_with_frameshift": tip_with_fs,
        "tips_total": tip_total,
        "tip_frameshift_count": tip_fs_count,
        "internal_with_frameshift": internal_with_fs,
        "internal_total": internal_total,
        "internal_frameshift_count": internal_fs_count,
    }

def main():
    markers = sorted(os.listdir(POSTQC_DIR)) if os.path.isdir(POSTQC_DIR) else []
    print(f"Auditing {len(markers)} markers in {POSTQC_DIR}")
    print(f"{'marker':<14} {'tip_fs':>8} {'tip_n':>8} {'tip_fs_total':>14} {'int_fs':>8} {'int_n':>8} {'int_fs_total':>14}")
    print("-"*88)
    agg = {"tips_with_frameshift":0, "tips_total":0, "tip_frameshift_count":0,
           "internal_with_frameshift":0, "internal_total":0, "internal_frameshift_count":0}
    bad = []
    for m in markers[:None]:
        wd = f"{POSTQC_DIR}/{m}"
        r = audit_marker(m, wd)
        if r is None or isinstance(r, str):
            continue
        for k in agg: agg[k] += r[k]
        if r["tip_frameshift_count"] + r["internal_frameshift_count"] > 0:
            print(f"{m:<14} {r['tips_with_frameshift']:>8} {r['tips_total']:>8} "
                  f"{r['tip_frameshift_count']:>14} {r['internal_with_frameshift']:>8} "
                  f"{r['internal_total']:>8} {r['internal_frameshift_count']:>14}")
    print("-"*88)
    print(f"AGGREGATE   tips_with_fs={agg['tips_with_frameshift']}/{agg['tips_total']}  "
          f"tip_fs_total={agg['tip_frameshift_count']}  "
          f"internal_with_fs={agg['internal_with_frameshift']}/{agg['internal_total']}  "
          f"internal_fs_total={agg['internal_frameshift_count']}")

if __name__ == "__main__":
    main()
