import gzip, csv, sys, json, re, collections
NAME=sys.argv[1]
gm={}
if NAME.startswith('bac120'):
    with gzip.open('/mnt/raid/bac120_derep/derep_weights.tsv.gz','rt') as fh:
        for r in csv.DictReader(fh,delimiter='\t'):
            if r['gtdb_species']!='NA':
                k=('GTDB:' if 'augmented' in NAME else '')+r['gtdb_species']
                gm[k]=(r['gtdb_species'].replace('s__','').split()[0], r['gtdb_family'])
    if 'augmented' in NAME:
        for a,(sp,g,f) in json.load(open('bac120_ncbi_species.json')).items(): gm[sp]=(g or 'NA',f or 'NA')
else:
    coll='mammalia' if 'mammalia' in NAME else 'fungi'
    for r in csv.DictReader(open(f'lineage_{coll}.tsv'),delimiter='\t'):
        if r['species_id']: gm[f"{r['species_id']}|{r['species']}"]=(r['genus'] or 'NA', r['family'] or 'NA')
tot=0; shg=0; shf=0; unclass_g=0
cur=None; g=collections.Counter(); f=collections.Counter(); n=0
def flush():
    global tot,shg,shf,unclass_g
    for k,v in g.items():
        if k in ('NA',''): unclass_g+=v
        elif v>1: shg+=v
    for k,v in f.items():
        if k not in ('NA','?','') and v>1: shf+=v
    tot+=n
with gzip.open(f'out/{NAME}.selection.tsv.gz','rt') as fh:
    rd=csv.reader(fh,delimiter='\t'); next(rd)
    for a,leaf,sp,k in rd:
        if a!=cur:
            if cur: flush()
            cur=a; g=collections.Counter(); f=collections.Counter(); n=0
        if k!='1': continue
        gg,ff=gm.get(sp,('NA','NA'))
        if sp.startswith('SINGLETON'): gg,ff='NA','NA'
        ff=ff[3:] if ff.startswith('f__') else ff
        gg=re.sub(r'_[A-Z]+$','',gg)
        g[gg]+=1; f[ff]+=1; n+=1
flush()
print(json.dumps(dict(name=NAME, retained=tot,
  pct_sharing_genus_in_same_tree=round(100*shg/tot,2),
  pct_sharing_family_in_same_tree=round(100*shf/tot,2),
  pct_genus_unclassified=round(100*unclass_g/tot,2))))
