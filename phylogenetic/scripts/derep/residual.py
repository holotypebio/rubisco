#!/usr/bin/env python3
"""Residual phylogenetic non-independence after one-leaf-per-species selection."""
import gzip, csv, sys, json, math, re, collections, taxlib
NAME = sys.argv[1]
OUT = '/mnt/raid/derep_bitvectors/out'

# species-string -> (genus, family)
gm = {}
if NAME.startswith('bac120'):
    with gzip.open('/mnt/raid/bac120_derep/derep_weights.tsv.gz', 'rt') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['gtdb_species'] != 'NA':
                k = ('GTDB:' if 'augmented' in NAME else '') + r['gtdb_species']
                gm[k] = (r['gtdb_species'].replace('s__', '').split()[0], r['gtdb_family'])
    if 'augmented' in NAME:
        ns = json.load(open('/mnt/raid/derep_bitvectors/bac120_ncbi_species.json'))
        for a, (sp, g, f) in ns.items(): gm[sp] = (g or 'NA', f or 'NA')
else:
    coll = 'mammalia' if 'mammalia' in NAME else 'fungi'
    sp_ids = set()
    with open(f'/mnt/raid/derep_bitvectors/lineage_{coll}.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['species_id']:
                gm[f"{r['species_id']}|{r['species']}"] = (r['genus'] or 'NA', r['family'] or 'NA')

fam = collections.Counter(); gen = collections.Counter()
per_tree_fam_top = []
tot = 0
cur = None; tf = collections.Counter(); tg = collections.Counter(); tn = 0
shared_gen = 0
def flush():
    global tn
    if tn:
        cl = {k: v for k, v in tf.items() if k not in ('NA', '?', 'f__?', '')}
        ct = sum(cl.values())
        share = (max(cl.values()) / ct) if ct else 0.0
        per_tree_fam_top.append((cur, tn, share, len(cl),
                                 len([k for k in tg if k not in ('NA', '')])))
with gzip.open(f'{OUT}/{NAME}.selection.tsv.gz', 'rt') as fh:
    rd = csv.reader(fh, delimiter='\t'); next(rd)
    for a, leaf, sp, k in rd:
        if a != cur:
            flush(); cur = a; tf = collections.Counter(); tg = collections.Counter(); tn = 0
        if k != '1': continue
        g, f = gm.get(sp, ('NA', 'NA'))
        if sp.startswith('SINGLETON'): g, f = 'NA', 'NA'
        f = f[3:] if f.startswith('f__') else f
        g = re.sub(r'_[A-Z]+$', '', g)
        fam[f] += 1; gen[g] += 1; tf[f] += 1; tg[g] += 1; tn += 1; tot += 1
flush()

def conc(c, tot, drop_na=True):
    items = [(k, v) for k, v in c.items() if not (drop_na and k in ('NA', 'f__?', ''))]
    t = sum(v for _, v in items)
    items.sort(key=lambda x: -x[1])
    H = -sum((v/t) * math.log(v/t) for _, v in items) if t else 0
    return dict(n_groups=len(items), n_classified=t, pct_classified=round(100*t/tot, 2),
                top1=round(100*items[0][1]/t, 2) if items else 0,
                top5=round(100*sum(v for _, v in items[:5])/t, 2) if items else 0,
                top10=round(100*sum(v for _, v in items[:10])/t, 2) if items else 0,
                top25=round(100*sum(v for _, v in items[:25])/t, 2) if items else 0,
                effective_n=round(math.exp(H), 1), top=items[:15])
res = dict(name=NAME, total_retained_leaf_slots=tot,
           family=conc(fam, tot), genus=conc(gen, tot),
           median_per_tree_top_family_share=round(sorted(x[2] for x in per_tree_fam_top)[len(per_tree_fam_top)//2], 4),
           median_families_per_tree=sorted(x[3] for x in per_tree_fam_top)[len(per_tree_fam_top)//2],
           median_genera_per_tree=sorted(x[4] for x in per_tree_fam_top)[len(per_tree_fam_top)//2],
           median_retained_per_tree=sorted(x[1] for x in per_tree_fam_top)[len(per_tree_fam_top)//2])
json.dump(res, open(f'{OUT}/{NAME}.residual.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items()}, indent=1)[:2600])
