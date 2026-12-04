#!/usr/bin/env python3
"""Summary of the PAML estimates (dnds_ml.py) and one table per genome joining them with the counting estimates (dnds_summ.py).
usage: dnds_ml_summ.py mldir alndir cov_rate.tsv dnds_genome.tsv out_table.tsv
dS window 0.1 to 1.2 as in Kuo, Moran and Ochman (2009) and Novichkov et al. (2009). ASCII only."""
import sys, glob, os
import numpy as np
def fl(x):
    try: return float(x)
    except Exception: return np.nan
M = {}
for fn in sorted(glob.glob(os.path.join(sys.argv[1], 'part_*.tsv'))):
    for l in open(fn):
        p = l.rstrip('\n').split('\t')
        if p[0] != 'acc': M.setdefault(p[0], {})[p[2]] = p
ogt = {}
for fn in glob.glob(os.path.join(sys.argv[2], '*.aln')):
    for l in open(fn):
        if l[0] == '>': p = l[1:].strip().split('|'); ogt[p[0]] = float(p[1])
L = [l.rstrip('\n').split('\t') for l in open(sys.argv[3])]; h = L[0]; C = {r[0]: dict(zip(h, r)) for r in L[1:]}
NG = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(sys.argv[4])}
cols = ['genes', 'codons', 'gc3', 'gc3_nearest', 'ml_t', 'ml_S', 'ml_N', 'ml_omega', 'ml_dN', 'ml_dS', 'yn_kappa', 'yn_omega', 'yn_dN', 'yn_dS']
with open(sys.argv[5], 'w') as f:
    f.write('\t'.join(['acc', 'nearest', 'tree_dist'] + [c + '_all' for c in cols] + [c + '_core' for c in cols] + ['ng_pS_all', 'ng_pN_all', 'ng_dS_all', 'ng_dN_all', 'ng_omega_all', 'ng_pS_core', 'ng_pN_core', 'ng_omega_core']) + '\n')
    for a in sorted(M):
        g = NG.get(a, ['NA'] * 13); e = ['NA'] * 14
        f.write('\t'.join([a, (M[a].get('all') or M[a]['core'])[1], g[2]] + (M[a]['all'][3:] if 'all' in M[a] else e) + (M[a]['core'][3:] if 'core' in M[a] else e) + g[4:9] + g[10:13]) + '\n')
def rank(x): return np.argsort(np.argsort(x)).astype(float)
def sp(x, y):
    k = np.isfinite(x) & np.isfinite(y); return np.corrcoef(rank(x[k]), rank(y[k]))[0, 1] if k.sum() > 10 else np.nan
for S in ('core', 'all'):
    R = np.array([[ogt[a], fl(C[a]['genome_size']) / 1e6, fl(C[a]['gc_percentage']), fl(C[a]['rate_phy']), fl(C[a].get('host_any', 'NA'))] + [fl(x) for x in M[a][S][5:]] for a in M if S in M[a] and a in C and a in ogt])
    o, sz, gc, rate, host, g3a, g3b, t, Ss, Nn, w, dN, dS, yk, yw, ydN, ydS = R.T
    print('\n==== gene set', S, 'pairs', len(R))
    for nm, d in (('codeml', dS), ('yn00', ydS)):
        print('%s dS: share <0.1 %.3f, 0.1-0.3 %.3f, 0.3-1.2 %.3f, 1.2-3 %.3f, >=3 or failed %.3f' % (nm, (d < 0.1).mean(), ((d >= 0.1) & (d < 0.3)).mean(), ((d >= 0.3) & (d < 1.2)).mean(), ((d >= 1.2) & (d < 3)).mean(), 1 - (d < 3).mean()))
    win = (dS >= 0.1) & (dS < 1.2); ywin = (ydS >= 0.1) & (ydS < 1.2); m = (o >= 20) & (o < 40.01); th = o >= 60
    print('pairs in window: codeml %d, yn00 %d; |GC3 difference| inside the pair, median %.3f (window), %.3f (all)' % (win.sum(), ywin.sum(), np.median(np.abs(g3a - g3b)[win]), np.median(np.abs(g3a - g3b))))
    print('Spearman inside the window: codeml omega with GC %.2f, GC3 %.2f, log size %.2f, dS %.2f, rate %.2f; yn00 omega with GC %.2f, size %.2f; codeml against yn00 omega %.2f' % (sp(w[win], gc[win]), sp(w[win], g3a[win]), sp(w[win], sz[win]), sp(w[win], dS[win]), sp(w[win], rate[win]), sp(yw[ywin], gc[ywin]), sp(yw[ywin], sz[ywin]), sp(w[win & ywin], yw[win & ywin])))
    k = win & (np.abs(g3a - g3b) < 0.05)
    print('pairs with GC3 difference below 0.05: n %d, omega with GC %.2f, with log size %.2f' % (k.sum(), sp(w[k], gc[k]), sp(w[k], sz[k])))
    GCC = ((0, 40), (40, 55), (55, 65), (65, 100))
    def row(name, k):
        print('%-26s' % name + ' '.join('%7.3f %5d' % ((np.nanmedian(w[k & win & (gc >= a) & (gc < b)]) if (k & win & (gc >= a) & (gc < b)).sum() else np.nan), (k & win & (gc >= a) & (gc < b)).sum()) for a, b in GCC) + '  all %7.3f %5d' % (np.nanmedian(w[k & win]) if (k & win).sum() else np.nan, (k & win).sum()))
    print('codeml omega, median (n), dS 0.1 to 1.2, by GC class ' + ' '.join('%d-%d' % g for g in GCC))
    for a, b in ((0, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 5.5), (5.5, 99)): row('mesophiles %.1f-%.1f Mb' % (a, b), m & (sz >= a) & (sz < b))
    row('mesophiles', m); row('50-60', (o >= 50) & (o < 60)); row('thermophiles >=60', th)
    row('meso 1.5-3.5 Mb', m & (sz >= 1.5) & (sz < 3.5)); row('thermo 1.5-3.5 Mb', th & (sz >= 1.5) & (sz < 3.5))
    row('meso slow rate', m & (rate < -0.1)); row('meso middle rate', m & (rate >= -0.1) & (rate < 0.15)); row('meso fast rate', m & (rate >= 0.15))
    row('meso host', m & (host == 1)); row('meso free', m & (host == 0))
    k = win & (m | th) & np.isfinite(w) & (w > 0) & np.isfinite(gc + sz + rate)
    X = np.c_[np.ones(k.sum()), (gc[k] - 50) / 10, np.log2(sz[k] / 3), th[k].astype(float), np.log2(dS[k] / 0.5), rate[k]]; y = np.log2(w[k])
    b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(1); B = []
    for _ in range(500):
        i = rng.integers(0, len(y), len(y)); B.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
    B = np.array(B); print('regression of log2 codeml omega, n %d, R2 %.3f' % (len(y), 1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()))
    for nm, v, lo, hi in zip(('intercept', 'GC per 10 points', 'log2 genome size', 'thermophile', 'log2 dS', 'rate_phy'), b, np.percentile(B, 2.5, 0), np.percentile(B, 97.5, 0)): print('%-18s %+.3f (%+.3f to %+.3f)' % (nm, v, lo, hi))
