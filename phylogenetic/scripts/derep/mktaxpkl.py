import gzip,csv,json,pickle,re
# bac120: accession -> (genus, family) from published v2 weights
b={}
for r in csv.DictReader(gzip.open('/mnt/raid/derep_bitvectors/published_v2.tsv.gz','rt'),delimiter='\t'):
    sp=r['species']; f=r['family'] or 'NA'
    f=f[3:] if f.startswith('f__') else f
    g=sp.replace('s__','').replace('NCBI:','').split()[0] if not sp.startswith('UNRESOLVED') else 'NA'
    b[r['genome_id']]=(re.sub(r'_[A-Z]+$','',g), f, sp)
pickle.dump(b,open('/mnt/raid/derep_bitvectors/tax_bac120.pkl','wb'),2)
print('bac120',len(b))
# fungi: accession -> (genus, family, species) via tax2 + lineage
t={r['accession']:r['tax_id'] for r in csv.DictReader(open('/mnt/raid/derep_bitvectors/tax2_fungi.tsv'),delimiter='\t')}
lin={r['tax_id']:r for r in csv.DictReader(open('/mnt/raid/derep_bitvectors/lineage_fungi.tsv'),delimiter='\t')}
f={}
for a,tid in t.items():
    c=lin.get(tid,{})
    f[a]=(c.get('genus') or 'NA', c.get('family') or 'NA',
          (f"{c['species_id']}|{c['species']}" if c.get('species_id') else 'NA'))
pickle.dump(f,open('/mnt/raid/derep_bitvectors/tax_fungi.pkl','wb'),2)
print('fungi',len(f))
