import sys, json
for l in sys.stdin:
    l = l.strip()
    if not l.startswith('{'): continue
    try: o = json.loads(l)
    except: continue
    org = o.get('organism') or {}
    ai = o.get('assembly_info') or {}
    print(o.get('accession',''), org.get('tax_id',''), org.get('organism_name',''),
          ai.get('refseq_category',''), ai.get('assembly_level',''), sep='\t')
