#!/usr/bin/env python3
"""Per-tree one-leaf-per-species selection for odb-{mammalia,fungi}-nt-full."""
import gzip, os, re, csv, sys, json, collections

COLL = sys.argv[1]                      # mammalia | fungi
ANALYSIS_PREFIX = f'odb-{COLL}-nt-full-'
LEAFDIR = f'/mnt/raid/derep_bitvectors/leaves/{COLL}'
OUT = '/mnt/raid/derep_bitvectors/out'
NAME = f'odb-{COLL}-nt-full'
LEVEL = {'Complete Genome': 0, 'Chromosome': 1, 'Scaffold': 2, 'Contig': 3}

def load():
    g = {}
    with open(f'/mnt/raid/derep_bitvectors/tax2_{COLL}.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            g[r['accession']] = r
    lin = {}
    with open(f'/mnt/raid/derep_bitvectors/lineage_{COLL}.tsv') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            lin[r['tax_id']] = r
    unv = {}
    for a, r in g.items(): unv.setdefault(a.split('.')[0], r)
    return g, unv, lin

def main():
    g, unv, lin = load()
    tsv = gzip.open(f'{OUT}/{NAME}.selection.tsv.gz', 'wt')
    tsv.write('analysis\tleaf_name\tspecies\tkeep\n')
    bits = open(f'{OUT}/{NAME}.bitvectors.bin', 'wb')
    idx_rows = []; offset = 0
    matchstat = collections.Counter(); spc_hist = collections.Counter()
    fam_keep = collections.Counter(); gen_keep = collections.Counter()
    ord_keep = collections.Counter(); fam_all = collections.Counter()
    tot_leaves = tot_keep = 0
    for fn in sorted(os.listdir(LEAFDIR)):
        if not fn.endswith('.txt.gz'): continue
        analysis = fn[:-7]
        with gzip.open(os.path.join(LEAFDIR, fn), 'rt') as fh:
            leaves = sorted(set(l.strip() for l in fh if l.strip()))
        info = []
        for l in leaves:
            r = None; how = 'miss'
            if l in g: r, how = g[l], 'exact'
            elif l.split('.')[0] in unv: r, how = unv[l.split('.')[0]], 'unver'
            else:
                b = l.split('.')[0]
                alt = ('GCF_' + b[4:]) if b.startswith('GCA_') else ('GCA_' + b[4:])
                if alt in unv: r, how = unv[alt], 'swap'
            matchstat[how] += 1
            cls = lin.get(r['tax_id'], {}) if r else {}
            if cls.get('species_id'):
                sp = f"{cls['species_id']}|{cls['species']}"
            elif r and r['organism_name']:
                sp = 'NAME|' + r['organism_name']
            else:
                sp = 'SINGLETON:' + l
            info.append((l, sp, r, cls))
        groups = collections.defaultdict(list)
        for rec in info: groups[rec[1]].append(rec)
        chosen = set()
        for sp, members in groups.items():
            def key(m):
                l, _s, r, _c = m
                isref = 0 if (r and r['refseq_category'] == 'reference genome') else 1
                lev = LEVEL.get(r['assembly_level'], 9) if r else 9
                return (isref, lev, l)
            chosen.add(min(members, key=key)[0])
            spc_hist[len(members)] += 1
        bb = bytearray((len(leaves) + 7) // 8)
        n_un = 0
        for i, (l, sp, r, cls) in enumerate(info):
            k = 1 if l in chosen else 0
            if r is None: n_un += 1
            tsv.write(f'{analysis}\t{l}\t{sp}\t{k}\n')
            if k: bb[i >> 3] |= (1 << (7 - (i & 7)))
            f = cls.get('family') or 'NA'
            fam_all[f] += 1
            if k:
                fam_keep[f] += 1
                gen_keep[cls.get('genus') or 'NA'] += 1
                ord_keep[cls.get('order') or 'NA'] += 1
        bits.write(bb)
        idx_rows.append((analysis, len(leaves), len(groups), len(chosen), n_un, offset, len(bb)))
        offset += len(bb); tot_leaves += len(leaves); tot_keep += len(chosen)
    tsv.close(); bits.close()
    with open(f'{OUT}/{NAME}.index.tsv', 'w') as fh:
        fh.write('analysis\tn_leaves\tn_species\tn_keep\tn_unmapped\tbyte_offset\tn_bytes\n')
        for r in idx_rows: fh.write('\t'.join(map(str, r)) + '\n')
    stats = dict(match=dict(matchstat), tot_leaves=tot_leaves, tot_keep=tot_keep,
                 n_analyses=len(idx_rows), species_count_hist=dict(sorted(spc_hist.items())),
                 top_families_keep=fam_keep.most_common(20), top_genera_keep=gen_keep.most_common(20),
                 top_orders_keep=ord_keep.most_common(20), top_families_all=fam_all.most_common(10),
                 n_families_keep=len(fam_keep), n_genera_keep=len(gen_keep),
                 total_keep_occurrences=sum(fam_keep.values()))
    json.dump(stats, open(f'{OUT}/{NAME}.stats.json', 'w'), indent=1)
    print(json.dumps({k: v for k, v in stats.items() if k != 'species_count_hist'}, indent=1)[:2500])
main()
