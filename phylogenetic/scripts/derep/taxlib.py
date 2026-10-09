import os, pickle
TD = '/mnt/raid/derep_bitvectors/taxdump'
CACHE = TD + '/tax_resolved.pkl'

def build():
    parent = {}; rank = {}
    with open(TD + '/nodes.dmp') as fh:
        for line in fh:
            p = line.split('\t|\t')
            parent[int(p[0])] = int(p[1]); rank[int(p[0])] = p[2]
    name = {}
    with open(TD + '/names.dmp') as fh:
        for line in fh:
            p = line.split('\t|\t')
            if p[3].startswith('scientific name'):
                name[int(p[0])] = p[1]
    return parent, rank, name

def resolve_all(taxids):
    """taxid -> dict(species_id, species, genus, family, order, class)"""
    parent, rank, name = build()
    WANT = {'species', 'genus', 'family', 'order', 'class', 'phylum'}
    out = {}
    for t in taxids:
        t = int(t)
        res = {}
        cur = t; seen = 0
        while cur and cur != 1 and seen < 60:
            r = rank.get(cur)
            if r in WANT and r not in res:
                res[r] = (cur, name.get(cur, ''))
            cur = parent.get(cur, 1); seen += 1
        out[t] = res
    return out
