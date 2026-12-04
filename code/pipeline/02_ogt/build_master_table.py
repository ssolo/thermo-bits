#!/usr/bin/env python3
"""Build data/genomes/master_genomes.tsv.gz: one row per genome that entered the study.

Rows: every GTDB R232 genome of the proteome database with completeness >= 90 and
contamination <= 5 (the filter of 01_genomes/predict.sbatch), plus the genomes with a
measured growth temperature. Columns are joined from
  genomes_all.tsv   GTDB taxonomy, completeness, contamination, GC (written by predict.sbatch)
  pred_ogt.tsv      predicted growth temperature (predict_ogt.py)
  ogt.tsv           measured growth temperature (BacDive and TEMPURA, as compiled for Koldaeva et al.)
  genomes.tsv       genomes selected for the families of the measured set (pick step, measured)
  pred_genomes.tsv  genomes selected for the families of the predicted set (pick_genomes.py)
  gtdb_r232_metadata_subset.tsv.gz   columns of the GTDB R232 metadata tables
  rate_cov.tsv      covariates of the selected genomes (06_covariates)
usage: build_master_table.py SRC_DIR RATE_COV OUT
"""
import sys
import pandas as pd

src, rate_cov, out = sys.argv[1:4]
ga = pd.read_csv(src + '/genomes_all.tsv.gz', sep='\t')
pr = pd.read_csv(src + '/pred_ogt.tsv.gz', sep='\t')
og = pd.read_csv(src + '/ogt.tsv', sep='\t', header=None, names=['acc', 'ogt_measured'])
ms = pd.read_csv(src + '/genomes.tsv.gz', sep='\t')
ps = pd.read_csv(src + '/pred_genomes.tsv.gz', sep='\t')
md = pd.read_csv(src + '/gtdb_r232_metadata_subset.tsv.gz', sep='\t', low_memory=False)
md = md[md.accession != 'accession'].rename(columns={'accession': 'acc'})
rc = pd.read_csv(rate_cov, sep='\t')

assert ga.acc.is_unique and set(pr.acc) == set(ga.acc)
t = ga.merge(pr, on='acc', how='left').merge(og, on='acc', how='left')
t['in_measured_set'] = t.acc.isin(ms.acc).astype(int)
t['in_predicted_set'] = t.acc.isin(ps.acc).astype(int)

def tbin(x):
    # temperature classes of pick_genomes.py
    if pd.isna(x): return ''
    return 'C' if x < 20 else 'M' if x < 40 else 'X' if x < 50 else 'W' if x < 60 else 'T' if x < 75 else 'H'
t['class_predicted'] = t.ogt_pred.map(tbin)
t['class_measured'] = t.ogt_measured.map(tbin)

mcols = ['acc', 'gtdb_representative', 'checkm2_completeness', 'checkm2_contamination', 'checkm_completeness',
         'checkm_contamination', 'genome_size', 'coding_density', 'protein_count', 'trna_count', 'ssu_count',
         'ncbi_taxid', 'ncbi_organism_name', 'ncbi_assembly_level', 'ncbi_genome_category', 'ncbi_isolation_source']
t = t.merge(md[mcols], on='acc', how='left')
assert t.genome_size.notna().all(), 'genome missing from the GTDB R232 metadata'
dup = [c for c in rc.columns if c in t.columns and c != 'acc']
t = t.merge(rc.drop(columns=dup), on='acc', how='left')
t['has_covariates'] = t.acc.isin(rc.acc).astype(int)
t = t.sort_values(['domain', 'phylum', 'class', 'order', 'family', 'genus', 'species', 'acc'])
t.to_csv(out, sep='\t', index=False, na_rep='NA', compression='gzip')
print(len(t), 'genomes;', int(t.ogt_measured.notna().sum()), 'measured;', int(t.in_measured_set.sum()),
      'in the measured set;', int(t.in_predicted_set.sum()), 'in the predicted set;', len(t.columns), 'columns')
