#!/usr/bin/env python3
"""Cross-phylum tabular summary for Sanjay's classifier, per-unique-internal-node.

Expects trajectory tarballs at $TARBALL_DIR (default /tmp/sanjay_audit_dl/) with
naming pattern: {phylum-short}-{marker}-forwards-train-000.tar.zst
(except PF00380.20 which has historical name without the marker tag).

Download command:
  mkdir -p /tmp/sanjay_audit_dl
  # see sanjay_audit.py docstring for the per-phylum S3 prefix table
"""
import os, subprocess, re, sys

TARBALL_DIR = os.environ.get("TARBALL_DIR", "/tmp/sanjay_audit_dl")
HERE = os.path.dirname(os.path.abspath(__file__))
AUDIT_SCRIPT = os.path.join(HERE, "sanjay_audit.py")

# (phylum_short, marker, tarball_filename_in_TARBALL_DIR)
cases = [
    ("cyano",     "PF00380.20", "cyano-forwards-train-000.tar.zst"),
    ("cyano",     "PF00410.20", "cyano-PF00410.20-forwards-train-000.tar.zst"),
    ("cyano",     "PF01025.20", "cyano-PF01025.20-forwards-train-000.tar.zst"),
    ("bacter",    "PF00380.20", "bacteroidota-forwards-train-000.tar.zst"),
    ("bacter",    "PF00410.20", "bacter-PF00410.20-forwards-train-000.tar.zst"),
    ("bacter",    "PF01025.20", "bacter-PF01025.20-forwards-train-000.tar.zst"),
    ("actino",    "PF00380.20", "actinomycetota-forwards-train-000.tar.zst"),
    ("actino",    "PF00410.20", "actino-PF00410.20-forwards-train-000.tar.zst"),
    ("actino",    "PF01025.20", "actino-PF01025.20-forwards-train-000.tar.zst"),
    ("bacillota", "PF00380.20", "bacillota-forwards-train-000.tar.zst"),
    ("bacillota", "PF00410.20", "bacillota-PF00410.20-forwards-train-000.tar.zst"),
    ("bacillota", "PF01025.20", "bacillota-PF01025.20-forwards-train-000.tar.zst"),
    ("pseudo",    "PF00380.20", "pseudomonadota-forwards-train-000.tar.zst"),
    ("pseudo",    "PF00410.20", "pseudo-PF00410.20-forwards-train-000.tar.zst"),
    ("pseudo",    "PF01025.20", "pseudo-PF01025.20-forwards-train-000.tar.zst"),
]

print(f"{'phylum':<10} {'marker':<11} | {'SAME':>5} {'DIFF':>5} {'NONS':>5} {'FSDEL':>5} {'UNK':>5} | {'unique':>7} {'enc.':>7}")
print("-"*73)
for ph, mk, fname in cases:
    path = os.path.join(TARBALL_DIR, fname)
    if not os.path.exists(path):
        print(f"{ph:<10} {mk:<11} MISSING ({path})", file=sys.stderr)
        continue
    try:
        out = subprocess.check_output(
            ["python3", AUDIT_SCRIPT, "--tars", path, "--max-traj", "500"],
            stderr=subprocess.DEVNULL, text=True)
    except Exception:
        print(f"{ph:<10} {mk:<11} ERR")
        continue
    pcts = {}
    for cat in ("SAME_FRAME","DIFFERENT_FRAME","NONSENSE","FRAMESHIFT_DEL","UNKNOWN"):
        m = re.search(rf"{cat}\s+\d+\s+([\d.]+)%\s+\d+\s+[\d.]+%", out)
        pcts[cat] = float(m.group(1)) if m else 0.0
    m_u = re.search(r"unique internal nodes seen: (\d+)", out)
    m_e = re.search(r"total encounters across trajectories: (\d+)", out)
    n_u = m_u.group(1) if m_u else "?"
    n_e = m_e.group(1) if m_e else "?"
    print(f"{ph:<10} {mk:<11} | {pcts['SAME_FRAME']:>4.1f}% {pcts['DIFFERENT_FRAME']:>4.1f}% {pcts['NONSENSE']:>4.1f}% {pcts['FRAMESHIFT_DEL']:>4.1f}% {pcts['UNKNOWN']:>4.1f}% | {n_u:>7} {n_e:>7}")
