#!/usr/bin/env python3
"""Aggregate the epsilon sweep: retention + residual non-independence per epsilon."""
import gzip, os, sys, json, math, re, pickle, collections
COLL = sys.argv[1]
EPS = ['0.001','0.003','0.01','0.03','0.1','0.3','1.0','3.0']
ACC = re.compile(r'GC[AF]_\d+(?:\.\d+)?')
tax = pickle.load(open(f'/mnt/raid/derep_bitvectors/tax_{"bac120" if COLL=="bac120" else "fungi"}.pkl','rb'))
D = f'/mnt/raid/derep_bitvectors/thin/{COLL}'

cols = ['keep_species'] + ['e'+e for e in EPS]
fam = {c: collections.Counter() for c in cols}
gen = {c: collections.Counter() for c in cols}
tot = collections.Counter(); shg = collections.Counter(); shf = collections.Counter()
agree = collections.Counter()
per_tree = collections.defaultdict(list)
nleaves = 0; ntrees = 0
for fn in sorted(os.listdir(D)):
    if not fn.endswith('.tsv.gz'): continue
    ntrees += 1
    tf = {c: collections.Counter() for c in cols}
    tg = {c: collections.Counter() for c in cols}
    n = 0
    with gzip.open(os.path.join(D, fn), 'rt') as fh:
        hdr = fh.readline().rstrip('\n').split('\t')
        ci = {c: hdr.index(c) for c in cols}
        for line in fh:
            p = line.rstrip('\n').split('\t')
            n += 1
            a = ACC.search(p[0]); a = a.group(0) if a else p[0]
            t = tax.get(a) or tax.get(a.split('.')[0]) or ('NA','NA','NA')
            g, f = t[0] or 'NA', t[1] or 'NA'
            f = f[3:] if f.startswith('f__') else f
            g = re.sub(r'_[A-Z]+$','',g)
            sp_keep = p[ci['keep_species']] == '1'
            for c in cols:
                if p[ci[c]] == '1':
                    tf[c][f] += 1; tg[c][g] += 1; tot[c] += 1
                    if c != 'keep_species':
                        agree[c] += 1 if sp_keep else 0
    nleaves += n
    for c in cols:
        for k, v in tf[c].items():
            fam[c][k] += v
            if k not in ('NA','?','') and v > 1: shf[c] += v
        for k, v in tg[c].items():
            gen[c][k] += v
            if k not in ('NA','') and v > 1: shg[c] += v
        per_tree[c].append(sum(tf[c].values()))

def conc(cnt, t):
    it = [(k,v) for k,v in cnt.items() if k not in ('NA','?','')]
    s = sum(v for _,v in it); it.sort(key=lambda x:-x[1])
    if not s: return {}
    H = -sum((v/s)*math.log(v/s) for _,v in it)
    return dict(n_groups=len(it), pct_classified=round(100*s/t,1),
                top1=round(100*it[0][1]/s,1), top5=round(100*sum(v for _,v in it[:5])/s,1),
                top10=round(100*sum(v for _,v in it[:10])/s,1),
                effective_n=round(math.exp(H),1), top=it[:8])
out = dict(collection=COLL, n_trees=ntrees, total_leaf_slots=nleaves, rows={})
for c in cols:
    t = tot[c]
    pt = sorted(per_tree[c])
    out['rows'][c] = dict(retained=t, pct=round(100*t/nleaves,2),
        median_retained_per_tree=pt[len(pt)//2],
        pct_sharing_genus=round(100*shg[c]/t,1) if t else 0,
        pct_sharing_family=round(100*shf[c]/t,1) if t else 0,
        agree_with_species_rule_pct=(round(100*agree[c]/t,1) if (t and c!='keep_species') else None),
        family=conc(fam[c],t), genus=conc(gen[c],t))
json.dump(out, open(f'/mnt/raid/derep_bitvectors/out/thin_sweep_{COLL}.json','w'), indent=1)
print(f"{COLL}: {ntrees} trees, {nleaves} leaf slots")
print(f"{'rule':>12} {'retained':>10} {'%':>7} {'shGen%':>7} {'shFam%':>7} {'effFam':>7} {'effGen':>7} {'agree%':>7}")
for c in cols:
    r = out['rows'][c]
    print(f"{c:>12} {r['retained']:>10} {r['pct']:>7} {r['pct_sharing_genus']:>7} {r['pct_sharing_family']:>7} "
          f"{r['family'].get('effective_n',0):>7} {r['genus'].get('effective_n',0):>7} "
          f"{(r['agree_with_species_rule_pct'] if r['agree_with_species_rule_pct'] is not None else '-'):>7}")
