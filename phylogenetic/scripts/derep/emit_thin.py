#!/usr/bin/env python3
"""Emit the shippable artifacts (selection TSV + packed bitvector + index) for one epsilon."""
import gzip, os, sys, json, re, pickle, collections
COLL, EPS = sys.argv[1], sys.argv[2]
NAME = ('bac120-nt-full' if COLL == 'bac120' else 'odb-fungi-nt-full') + f'.thin-eps{EPS}'
OUT = '/mnt/raid/derep_bitvectors/out'
ACC = re.compile(r'GC[AF]_\d+(?:\.\d+)?')
tax = pickle.load(open(f'/mnt/raid/derep_bitvectors/tax_{"bac120" if COLL=="bac120" else "fungi"}.pkl','rb'))
D = f'/mnt/raid/derep_bitvectors/thin/{COLL}'
col = 'e' + EPS
tsv = gzip.open(f'{OUT}/{NAME}.selection.tsv.gz','wt'); tsv.write('analysis\tleaf_name\tspecies\tkeep\n')
bits = open(f'{OUT}/{NAME}.bitvectors.bin','wb')
idx=[]; off=0; tot=keep=0
for fn in sorted(os.listdir(D)):
    if not fn.endswith('.tsv.gz'): continue
    a = fn[:-7]
    rows=[]
    with gzip.open(os.path.join(D,fn),'rt') as fh:
        hdr=fh.readline().rstrip('\n').split('\t'); ci=hdr.index(col)
        for line in fh:
            p=line.rstrip('\n').split('\t'); rows.append((p[0], p[ci]=='1'))
    rows.sort(key=lambda x:x[0])
    bb=bytearray((len(rows)+7)//8); nk=0
    for i,(leaf,k) in enumerate(rows):
        acc=ACC.search(leaf); acc=acc.group(0) if acc else leaf
        t=tax.get(acc) or tax.get(acc.split('.')[0]) or ('NA','NA','NA')
        tsv.write(f'{a}\t{leaf}\t{t[2]}\t{1 if k else 0}\n')
        if k: bb[i>>3] |= (1<<(7-(i&7))); nk+=1
    bits.write(bb)
    idx.append((a,len(rows),'',nk,0,off,len(bb))); off+=len(bb); tot+=len(rows); keep+=nk
tsv.close(); bits.close()
with open(f'{OUT}/{NAME}.index.tsv','w') as fh:
    fh.write('analysis\tn_leaves\tn_species\tn_keep\tn_unmapped\tbyte_offset\tn_bytes\n')
    for r in idx: fh.write('\t'.join(map(str,r))+'\n')
sw=json.load(open(f'{OUT}/thin_sweep_{COLL}.json'))['rows'][col]
ph=json.load(open(f'{OUT}/pigeonhole_{COLL}.json'))[col]
json.dump(dict(rule=f'distance-thinned, epsilon={EPS}', collection=COLL,
               tot_leaves=tot, tot_keep=keep, pct=round(100*keep/tot,2),
               residual=sw, pigeonhole_floor=ph),
          open(f'{OUT}/{NAME}.stats.json','w'), indent=1)
print(NAME, tot, keep, round(100*keep/tot,2))
