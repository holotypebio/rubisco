#!/usr/bin/env python3
"""Stream an auspice.json from S3, emit sorted leaf names (gzipped) for one analysis."""
import sys, json, gzip, os, io, subprocess

def leaves_of(node, out):
    ch = node.get('children')
    if ch:
        for c in ch: leaves_of(c, out)
    else:
        out.append(node['name'])

def main():
    analysis = sys.argv[1]; outdir = sys.argv[2]
    dest = os.path.join(outdir, analysis + '.txt.gz')
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return 0
    url = f"s3://pegasus-training-data/trajectories/{analysis}/auspice.json"
    p = subprocess.run(["aws","s3","cp",url,"-"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode != 0:
        sys.stderr.write(f"FAIL_DOWNLOAD\t{analysis}\t{p.stderr.decode()[:200]}\n"); return 1
    try:
        d = json.loads(p.stdout)
    except Exception as e:
        sys.stderr.write(f"FAIL_PARSE\t{analysis}\t{e}\n"); return 1
    tree = d.get('tree')
    if tree is None:
        sys.stderr.write(f"FAIL_NOTREE\t{analysis}\n"); return 1
    if isinstance(tree, list): tree = tree[0]
    out = []
    sys.setrecursionlimit(2000000)
    leaves_of(tree, out)
    if len(out) != len(set(out)):
        sys.stderr.write(f"WARN_DUP_LEAFNAMES\t{analysis}\t{len(out)}\t{len(set(out))}\n")
    tmp = dest + '.tmp'
    with gzip.open(tmp,'wt') as fh:
        for n in sorted(set(out)): fh.write(n+'\n')
    os.replace(tmp, dest)
    print(f"{analysis}\t{len(set(out))}")
    return 0

sys.exit(main())
