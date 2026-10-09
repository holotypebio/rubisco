#!/usr/bin/env python3
"""derep_weights v2: give every bac120 genome a real species key.

v1 defect: 98,547 of 450,770 rows are not in GTDB r226. v1 gave them
gtdb_species=NA, keep=1, species_count=1 and therefore w_soft = w_sqrt = 1.0 --
no down-weighting at all, on 21.9% of the corpus carrying 64.6% of the sampling mass.

v2 species key: GTDB species where GTDB r226 covers the genome, else the NCBI
species-rank ancestor (accession -> tax_id -> species, via local NCBI taxdump).
The two namespaces are RECONCILED on the normalised binomial, not merely prefixed.
"""
import gzip, csv, json, math, collections, re, os

V1 = '/mnt/raid/bac120_derep/derep_weights.tsv.gz'
OUT = '/mnt/raid/derep_bitvectors/weights_v2'
os.makedirs(OUT, exist_ok=True)

def norm(s):
    """Normalised binomial used to reconcile the GTDB and NCBI namespaces."""
    return ' '.join(s.split()).casefold()

# --- load v1 -------------------------------------------------------------
rows = list(csv.DictReader(gzip.open(V1, 'rt'), delimiter='\t'))

# --- load NCBI resolution for the non-GTDB genomes ------------------------
ncbi = json.load(open('/mnt/raid/derep_bitvectors/bac120_ncbi_species.json'))
ncbi_tax = {}
for r in csv.reader(open('/mnt/raid/derep_bitvectors/bac120_ncbi_tax.tsv'), delimiter='\t'):
    if len(r) >= 3: ncbi_tax[r[0]] = (r[1], r[2])

# GTDB namespace: normalised binomial -> canonical GTDB species string
gtdb_norm = {}
for r in rows:
    if r['in_gtdb'] == '1' and r['gtdb_species'] != 'NA':
        gtdb_norm.setdefault(norm(r['gtdb_species'][3:]), r['gtdb_species'])

# --- assign the unified species key --------------------------------------
UNSAFE = re.compile(r'\b(sp|cf|aff|nom)\.|^\[|\bcandidatus\b', re.I)
src = collections.Counter()
merged_genomes = 0
merged_species = set()
unsafe_kept_separate = collections.Counter()
for r in rows:
    if r['in_gtdb'] == '1' and r['gtdb_species'] != 'NA':
        r['species'] = r['gtdb_species']
        r['species_source'] = 'gtdb'
        r['ncbi_taxid'] = ''; r['ncbi_species'] = ''; r['family'] = r['gtdb_family']
        src['gtdb'] += 1
        continue
    e = ncbi.get(r['genome_id'])
    if e is None or e[0].startswith('NCBI_NOSPECIES'):
        r['species'] = 'UNRESOLVED:' + r['genome_id']
        r['species_source'] = 'unresolved'
        r['ncbi_taxid'] = ''; r['ncbi_species'] = ''; r['family'] = 'NA'
        src['unresolved'] += 1
        continue
    key, gen, fam = e
    taxid, name = key.split(':', 1)[1].split('|', 1)
    n = norm(name)
    if n in gtdb_norm:                       # reconcile onto the GTDB name
        r['species'] = gtdb_norm[n]
        r['species_source'] = 'ncbi_merged_into_gtdb'
        merged_genomes += 1; merged_species.add(gtdb_norm[n])
    else:
        r['species'] = 'NCBI:' + name
        r['species_source'] = 'ncbi'
        if UNSAFE.search(name): unsafe_kept_separate[name] += 1
    r['ncbi_taxid'] = taxid; r['ncbi_species'] = name
    r['family'] = fam or 'NA'
    src[r['species_source']] += 1

# --- recompute derived columns -------------------------------------------
groups = collections.defaultdict(list)
for r in rows: groups[r['species']].append(r)
for sp, mem in groups.items():
    n = len(mem)
    reps = [m['genome_id'] for m in mem if m['is_gtdb_rep'] == '1']
    keeper = min(reps) if reps else min(m['genome_id'] for m in mem)
    for m in mem:
        m['species_count'] = str(n)
        m['keep'] = '1' if m['genome_id'] == keeper else '0'
        m['w_hard'] = m['keep']
        m['w_soft'] = '%.6g' % (1.0/n)
        m['w_sqrt'] = '%.6g' % (1.0/math.sqrt(n))

COLS = ['genome_id','phylum','gtdb_species','gtdb_family','in_gtdb','is_gtdb_rep','keep',
        'species_count','w_hard','w_soft','w_sqrt',
        'species','species_source','ncbi_taxid','ncbi_species','family']
with gzip.open(f'{OUT}/derep_weights_v2.tsv.gz', 'wt') as fh:
    wr = csv.DictWriter(fh, fieldnames=COLS, delimiter='\t', extrasaction='ignore', lineterminator='\n')
    wr.writeheader()
    for r in rows: wr.writerow(r)

# --- report ---------------------------------------------------------------
v1 = {r['genome_id']: r for r in csv.DictReader(gzip.open(V1, 'rt'), delimiter='\t')}
rep = {}
rep['n_rows'] = len(rows)
rep['species_source'] = dict(src)
rep['n_species_v1'] = len(set(r['gtdb_species'] if r['in_gtdb'] == '1' and r['gtdb_species'] != 'NA'
                              else 'SINGLETON:' + r['genome_id'] for r in rows))
rep['n_species_v2'] = len(groups)
rep['reconciliation'] = dict(
    gtdb_species_names=len(gtdb_norm),
    ncbi_species_names=len(set(r['ncbi_species'] for r in rows if r['ncbi_species'])),
    species_names_in_both=len(set(gtdb_norm) & set(norm(r['ncbi_species']) for r in rows if r['ncbi_species'])),
    gtdb_species_that_absorbed_ncbi_genomes=len(merged_species),
    genomes_merged_into_gtdb=merged_genomes,
    n_unsafe_name_forms_kept_separate=len(unsafe_kept_separate),
    genomes_in_unsafe_name_forms=sum(unsafe_kept_separate.values()))
for tag, get in [('v1', lambda r: float(v1[r['genome_id']]['w_sqrt'])), ('v2', lambda r: float(r['w_sqrt']))]:
    rep[f'total_w_sqrt_{tag}'] = round(sum(get(r) for r in rows), 1)
rep['keep_v1'] = sum(1 for r in rows if v1[r['genome_id']]['keep'] == '1')
rep['keep_v2'] = sum(1 for r in rows if r['keep'] == '1')
rep['retention_v1_pct'] = round(100 * rep['keep_v1'] / len(rows), 2)
rep['retention_v2_pct'] = round(100 * rep['keep_v2'] / len(rows), 2)
# undownweighted (w_sqrt == 1.0) share of total mass, per phylum
for tag, get in [('v1', lambda r: float(v1[r['genome_id']]['w_sqrt'])), ('v2', lambda r: float(r['w_sqrt']))]:
    tot = collections.Counter(); und = collections.Counter()
    for r in rows:
        m = get(r); tot[r['phylum']] += m
        if m >= 0.999999: und[r['phylum']] += m
    rep[f'undownweighted_mass_pct_{tag}'] = {p: round(100 * und[p] / tot[p], 1) for p in sorted(tot)}
    rep[f'undownweighted_mass_pct_{tag}']['ALL'] = round(100 * sum(und.values()) / sum(tot.values()), 1)
# species_count distribution
for tag, get in [('v1', lambda r: int(v1[r['genome_id']]['species_count'])), ('v2', lambda r: int(r['species_count']))]:
    b = collections.Counter()
    for r in rows:
        k = get(r)
        b['1' if k == 1 else '2-4' if k < 5 else '5-9' if k < 10 else '10-49' if k < 50
          else '50-199' if k < 200 else '200-999' if k < 1000 else '1000+'] += 1
    rep[f'genomes_by_species_count_{tag}'] = dict(b)
# top species
top = sorted(groups.items(), key=lambda kv: -len(kv[1]))[:10]
rep['top10_species_v2'] = [dict(species=sp, n=len(m),
                                w_sqrt_v2=round(1/math.sqrt(len(m)), 6),
                                w_sqrt_v1_min=round(min(float(v1[x['genome_id']]['w_sqrt']) for x in m), 6),
                                w_sqrt_v1_max=round(max(float(v1[x['genome_id']]['w_sqrt']) for x in m), 6),
                                v1_mass=round(sum(float(v1[x['genome_id']]['w_sqrt']) for x in m), 1),
                                v2_mass=round(len(m)/math.sqrt(len(m)), 1)) for sp, m in top]
# sanity: GTDB-covered rows whose weight changed
chg = [r for r in rows if r['in_gtdb'] == '1' and r['w_sqrt'] != v1[r['genome_id']]['w_sqrt']]
chg_sp = collections.Counter(r['species'] for r in chg)
rep['gtdb_rows_with_changed_weight'] = len(chg)
rep['gtdb_rows_with_changed_weight_all_explained_by_merge'] = all(
    s in merged_species for s in chg_sp)
rep['n_gtdb_species_affected_by_merge'] = len(chg_sp)
rep['example_changed_gtdb_species'] = chg_sp.most_common(8)
chgk = [r for r in rows if r['in_gtdb'] == '1' and r['keep'] != v1[r['genome_id']]['keep']]
rep['gtdb_rows_with_changed_keep'] = len(chgk)
rep['unresolved_rows'] = src['unresolved']
json.dump(rep, open(f'{OUT}/report_v2.json', 'w'), indent=1)
print(json.dumps(rep, indent=1))
