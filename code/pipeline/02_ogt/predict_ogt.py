#!/usr/bin/env python3
"""Predict growth temperature for GTDB genomes from root-COG counts with the 10-split
noise-robust mixture-of-experts. usage: predict_ogt.py cogcounts.tsv out.tsv
Also validates against the training table: our counts vs the training counts, and
held-out prediction error per split (test genomes of that split only)."""
import sys, os, pickle
import numpy as np, pandas as pd
# OGT_TRAINING_DIR: training table ogt_cog.csv of Koldaeva et al. (genomes x root-COG counts)
# THERMO_WORK: working directory, with annots/ (held-out genomes of every split)
# OGT_MODEL: the ten fitted models (ogt_robust_refit10.pkl, written by assemble_ogt_model.py)
A = os.environ['OGT_TRAINING_DIR']
W = os.environ['THERMO_WORK']
cols = open(A + '/ogt_cog.csv').readline().strip().split(',')[1:]
ci = {c: i for i, c in enumerate(cols)}
accs, rows = [], []
with open(sys.argv[1]) as f:
    for l in f:
        a, s = l.rstrip('\n').split('\t')
        v = np.zeros(len(cols), np.float32)
        for kv in s.split(','):
            k, n = kv.split(':')
            j = ci.get(k)
            if j is not None: v[j] = float(n)
        accs.append(a); rows.append(v)
X = np.vstack(rows); ai = {a: i for i, a in enumerate(accs)}
print('genomes', X.shape, flush=True)
models = pickle.load(open(os.environ['OGT_MODEL'], 'rb'))
print('splits', sorted(models), flush=True)
P, PH = [], []
for s in sorted(models):
    clf, rlo, rhi = models[s][0], models[s][1], models[s][2]
    pr = clf.predict_proba(X)
    P.append(pr[:, 0] * rlo.predict(X) + pr[:, 1] * rhi.predict(X)); PH.append(pr[:, 1])
    print('predicted split', s, flush=True)
P = np.array(P); PH = np.array(PH)
pd.DataFrame({'acc': accs, 'ogt_pred': P.mean(0), 'sd_splits': P.std(0), 'p_hot': PH.mean(0)}).to_csv(sys.argv[2], sep='\t', index=False, float_format='%.3f')
# validation 1: our counts vs training counts
df = pd.read_csv(A + '/ogt_cog.csv')
common = [a for a in df['accession'] if a in ai]
M = df.set_index('accession').loc[common, cols].to_numpy(np.float32)
O = X[[ai[a] for a in common]]
print('training genomes found', len(common), 'of', len(df))
print('count agreement: identical cells %.4f, presence agreement %.4f, mean per-genome |diff| sum %.1f of %.1f' % ((M == O).mean(), ((M > 0) == (O > 0)).mean(), np.abs(M - O).sum(1).mean(), M.sum(1).mean()))
# validation 2: held-out error with our counts
err = []; tt = []; pp = []
for k, s in enumerate(sorted(models)):
    fn = '%s/annots/test_annot_phylum_tax_level_split_%d' % (W, s)
    if not os.path.exists(fn): continue
    te = pd.read_csv(fn, sep='\t')
    for a, y in zip(te['accession'], te['annotation']):
        if a in ai: tt.append(float(y)); pp.append(P[k, ai[a]])
tt = np.array(tt); pp = np.array(pp)
print('held-out n %d  RMSE %.2f  MAE %.2f  r %.3f' % (len(tt), np.sqrt(((tt - pp) ** 2).mean()), np.abs(tt - pp).mean(), np.corrcoef(tt, pp)[0, 1]))
for lo, hi in ((0, 20), (20, 40), (40, 50), (50, 60), (60, 75), (75, 200)):
    m = (tt >= lo) & (tt < hi)
    if m.sum(): print('  true %3d-%3d n %4d  mean pred %.1f  RMSE %.2f  frac pred>=60 %.2f  frac pred in 20-40 %.2f' % (lo, hi, m.sum(), pp[m].mean(), np.sqrt(((tt[m] - pp[m]) ** 2).mean()), (pp[m] >= 60).mean(), ((pp[m] >= 20) & (pp[m] <= 40)).mean()))
