#!/usr/bin/env python3
"""Reference reader/verifier for the packed bitvectors.

Usage: verify_bitvector.py <collection-name> [analysis]
  collection-name = bac120-nt-full | odb-mammalia-nt-full | odb-fungi-nt-full

Checks, for every analysis (or one named analysis), that the packed bits
reproduce the `keep` column of the canonical TSV exactly.
"""
import sys, gzip, csv, os, collections
_here = os.path.dirname(os.path.abspath(__file__))
# artifacts live either beside this script, or in ./out relative to it
OUT = _here if os.path.exists(os.path.join(_here, 'README.md')) and \
      any(f.endswith('.bitvectors.bin') for f in os.listdir(_here)) else os.path.join(_here, 'out')
name = sys.argv[1]
only = sys.argv[2] if len(sys.argv) > 2 else None

idx = {}
order = []
for r in csv.DictReader(open(f'{OUT}/{name}.index.tsv'), delimiter='\t'):
    idx[r['analysis']] = (int(r['n_leaves']), int(r['byte_offset']), int(r['n_bytes']))
    order.append(r['analysis'])

blob = open(f'{OUT}/{name}.bitvectors.bin', 'rb').read()

def bits(analysis):
    n, off, nb = idx[analysis]
    b = blob[off:off + nb]
    return [(b[i >> 3] >> (7 - (i & 7))) & 1 for i in range(n)]

cur = None; buf = []
bad = 0; checked = 0
with gzip.open(f'{OUT}/{name}.selection.tsv.gz', 'rt') as fh:
    rd = csv.reader(fh, delimiter='\t'); next(rd)
    for a, leaf, sp, k in rd:
        if a != cur:
            if cur is not None and (only is None or cur == only):
                names = [x[0] for x in buf]
                assert names == sorted(names), f'{cur}: TSV not in sorted leaf order'
                if [x[1] for x in buf] != bits(cur): bad += 1; print('MISMATCH', cur)
                checked += 1
            cur = a; buf = []
        buf.append((leaf, int(k)))
if cur is not None and (only is None or cur == only):
    names = [x[0] for x in buf]
    assert names == sorted(names), f'{cur}: TSV not in sorted leaf order'
    if [x[1] for x in buf] != bits(cur): bad += 1; print('MISMATCH', cur)
    checked += 1
print(f'{name}: verified {checked} analyses, {bad} mismatches, blob {len(blob)} bytes')
