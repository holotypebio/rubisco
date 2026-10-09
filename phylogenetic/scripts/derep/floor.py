"""Minimum possible genus-sharing given (retained R, distinct genera G) per tree.
If a tree retains R leaves spread over G genera, at best G-? ... at most G leaves can be
alone (one per genus), so at least R-G leaves MUST share a genus. Floor = (R-G)/R."""
import gzip,os,sys,pickle,re,collections,json
COLL=sys.argv[1]
EPS=['0.001','0.003','0.01','0.03','0.1','0.3','1.0','3.0']
cols=['keep_species']+['e'+e for e in EPS]
ACC=re.compile(r'GC[AF]_\d+(?:\.\d+)?')
tax=pickle.load(open(f'/mnt/raid/derep_bitvectors/tax_{"bac120" if COLL=="bac120" else "fungi"}.pkl','rb'))
D=f'/mnt/raid/derep_bitvectors/thin/{COLL}'
R=collections.Counter(); FLOOR=collections.Counter()
for fn in sorted(os.listdir(D)):
    if not fn.endswith('.tsv.gz'): continue
    g={c:set() for c in cols}; n={c:0 for c in cols}
    with gzip.open(os.path.join(D,fn),'rt') as fh:
        hdr=fh.readline().rstrip('\n').split('\t'); ci={c:hdr.index(c) for c in cols}
        for line in fh:
            p=line.rstrip('\n').split('\t')
            a=ACC.search(p[0]); a=a.group(0) if a else p[0]
            t=tax.get(a) or tax.get(a.split('.')[0]) or ('NA','NA','NA')
            gg=re.sub(r'_[A-Z]+$','',t[0] or 'NA')
            for c in cols:
                if p[ci[c]]=='1':
                    n[c]+=1
                    if gg not in ('NA',''): g[c].add(gg)
    for c in cols:
        R[c]+=n[c]; FLOOR[c]+=max(0,n[c]-len(g[c]))
out={c:dict(retained=R[c], pigeonhole_floor_pct=round(100*FLOOR[c]/R[c],1) if R[c] else 0) for c in cols}
json.dump(out,open(f'/mnt/raid/derep_bitvectors/out/pigeonhole_{COLL}.json','w'),indent=1)
for c in cols: print(f'{c:>12} retained {out[c]["retained"]:>9}  min possible genus-sharing {out[c]["pigeonhole_floor_pct"]:>5}%')
