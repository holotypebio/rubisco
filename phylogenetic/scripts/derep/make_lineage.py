import sys, csv, taxlib
src, out = sys.argv[1], sys.argv[2]
tids = set()
for r in csv.DictReader(open(src), delimiter='\t'):
    if r.get('tax_id'): tids.add(int(r['tax_id']))
res = taxlib.resolve_all(tids)
n_nosp = 0
with open(out, 'w') as fh:
    fh.write('tax_id\tspecies_id\tspecies\tgenus\tfamily\torder\tclass\n')
    for t in sorted(tids):
        d = res.get(t, {})
        g = lambda k: d.get(k, ('', ''))
        if not g('species')[0]: n_nosp += 1
        fh.write('\t'.join([str(t), str(g('species')[0]), g('species')[1], g('genus')[1],
                            g('family')[1], g('order')[1], g('class')[1]]) + '\n')
print(f'{out}: {len(tids)} taxids, {n_nosp} without a species rank')
