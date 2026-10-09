#!/usr/bin/env python3
"""CANONICAL bac120 per-tree selection, DERIVED FROM THE PUBLISHED weights file.

Reads `species` / `keep` / `is_gtdb_rep` straight out of the published
derep_weights.tsv.gz (v2, reconciled binomials) and applies the selection per tree.
Supersedes both earlier variants (GTDB-only and prefixed-namespace 'augmented').
"""
import gzip, os, re, csv, json, collections
ACC = re.compile(r'GC[AF]_\d+(?:\.\d+)?')
W = '/mnt/raid/derep_bitvectors/published_v2.tsv.gz'
LEAFDIR = '/mnt/raid/derep_bitvectors/leaves/bac120'
OUT = '/mnt/raid/derep_bitvectors/out'
NAME = 'bac120-nt-full'

rec = {}
with gzip.open(W, 'rt') as fh:
    for r in csv.DictReader(fh, delimiter='\t'): rec[r['genome_id']] = r
unv = {}
for a, r in rec.items(): unv.setdefault(a.split('.')[0], r)

tsv = gzip.open(f'{OUT}/{NAME}.selection.tsv.gz', 'wt')
tsv.write('analysis\tleaf_name\tspecies\tkeep\n')
bits = open(f'{OUT}/{NAME}.bitvectors.bin', 'wb')
idx = []; off = 0; tot = keep = 0
fallback = collections.Counter(); src = collections.Counter()
spc = collections.Counter(); fam = collections.Counter(); gen = collections.Counter()
uniq_kept = set(); uniq_leaf = set()
for fn in sorted(os.listdir(LEAFDIR)):
    if not fn.endswith('.txt.gz'): continue
    a = fn[:-7]
    with gzip.open(os.path.join(LEAFDIR, fn), 'rt') as fh:
        leaves = sorted(set(l.strip() for l in fh if l.strip()))
    info = []
    for l in leaves:
        m = ACC.search(l); acc = m.group(0) if m else None
        r = (rec.get(acc) or unv.get(acc.split('.')[0])) if acc else None
        sp = r['species'] if r is not None else 'UNMAPPED:' + l
        info.append((l, sp, r, acc))
        src[r['species_source'] if r is not None else 'unmapped'] += 1
    groups = collections.defaultdict(list)
    for x in info: groups[x[1]].append(x)
    chosen = set()
    for sp, mem in groups.items():
        glob = [x[0] for x in mem if x[2] is not None and x[2]['keep'] == '1']
        if glob:
            chosen.add(min(glob)); fallback['global_keeper_present'] += 1
        else:
            reps = [x[0] for x in mem if x[2] is not None and x[2]['is_gtdb_rep'] == '1']
            chosen.add(min(reps) if reps else min(x[0] for x in mem))
            fallback['per_tree_fallback'] += 1
        spc[len(mem)] += 1
    bb = bytearray((len(leaves) + 7) // 8)
    for i, (l, sp, r, acc) in enumerate(info):
        k = 1 if l in chosen else 0
        tsv.write(f'{a}\t{l}\t{sp}\t{k}\n')
        uniq_leaf.add(acc or l)
        if k:
            bb[i >> 3] |= (1 << (7 - (i & 7)))
            uniq_kept.add(acc or l)
            f = (r['family'] if r is not None else 'NA') or 'NA'
            fam[f[3:] if f.startswith('f__') else f] += 1
            g = sp.replace('s__', '').replace('NCBI:', '').split()[0] if not sp.startswith(('UNMAPPED', 'UNRESOLVED')) else 'NA'
            gen[re.sub(r'_[A-Z]+$', '', g)] += 1
    bits.write(bb)
    idx.append((a, len(leaves), len(groups), len(chosen), sum(1 for x in info if x[2] is None), off, len(bb)))
    off += len(bb); tot += len(leaves); keep += len(chosen)
tsv.close(); bits.close()
with open(f'{OUT}/{NAME}.index.tsv', 'w') as fh:
    fh.write('analysis\tn_leaves\tn_species\tn_keep\tn_unmapped\tbyte_offset\tn_bytes\n')
    for r in idx: fh.write('\t'.join(map(str, r)) + '\n')
st = dict(source_weights='published derep_weights.tsv.gz (v2)', species_source=dict(src),
          representative_choice=dict(fallback), tot_leaves=tot, tot_keep=keep,
          pct=round(100*keep/tot, 2), n_analyses=len(idx),
          distinct_genomes_in_trees=len(uniq_leaf), distinct_genomes_kept=len(uniq_kept),
          pct_distinct=round(100*len(uniq_kept)/len(uniq_leaf), 2),
          species_count_hist=dict(sorted(spc.items())),
          top_families_keep=fam.most_common(20), top_genera_keep=gen.most_common(20),
          n_families_keep=len(fam), n_genera_keep=len(gen))
json.dump(st, open(f'{OUT}/{NAME}.stats.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in st.items() if k != 'species_count_hist'}, indent=1)[:1800])
