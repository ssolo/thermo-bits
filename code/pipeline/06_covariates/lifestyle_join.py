"""Join our genomes to GTDB metadata (isolation source, genome category, species taxid) and to the Madin et al. trait table.
usage: lifestyle_join.py cov.tsv bac120_metadata.tsv.gz condensed_species_NCBI.csv out.tsv"""
import sys, gzip, csv
csv.field_size_limit(10**9)
cov, meta, madin, out = sys.argv[1:5]
acc = set(l.split('\t')[0] for l in open(cov)); acc.discard('acc')
keep = ['ncbi_genome_category', 'ncbi_isolation_source', 'ncbi_country', 'ncbi_species_taxid', 'ncbi_translation_table', 'ncbi_assembly_level', 'ncbi_organism_name', 'gtdb_taxonomy']
M = {}
with gzip.open(meta, 'rt') as f:
    h = f.readline().rstrip('\n').split('\t'); ix = [h.index(k) for k in keep]
    for l in f:
        r = l.rstrip('\n').split('\t')
        if r[0] in acc: M[r[0]] = [r[i].replace('\t', ' ') for i in ix]
tr = ['metabolism', 'sporulation', 'motility', 'range_tmp', 'range_salinity', 'cell_shape', 'gram_stain', 'isolation_source', 'doubling_h', 'optimum_tmp', 'optimum_ph', 'growth_tmp', 'd1_lo', 'd1_up', 'pathways']
S = {}
for r in csv.DictReader(open(madin, encoding='utf-8', errors='replace')): S[r['species_tax_id']] = [r[k] for k in tr]
n = 0
with open(out, 'w') as o:
    o.write('\t'.join(['acc'] + keep + ['madin_' + k for k in tr]) + '\n')
    for a in sorted(acc):
        if a not in M: continue
        m = S.get(M[a][3]); n += m is not None
        o.write('\t'.join([a] + M[a] + (m or ['NA'] * len(tr))) + '\n')
print('genomes', len(acc), 'in GTDB metadata', len(M), 'with Madin species', n)
