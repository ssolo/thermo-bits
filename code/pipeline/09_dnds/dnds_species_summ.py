#!/usr/bin/env python3
"""Summary of the same-species dN/dS (dnds_species.py): one table of pairs, classes at matched dS, and the comparison with the
nearest-genome estimates (dnds_ml.py) and between the counting and the PAML estimates.
usage: dnds_species_summ.py spdir alndir cov_rate.tsv genome_dnds.tsv species_dnds.tsv
ASCII only."""
import sys, glob, os, math
import numpy as np
def fl(x):
    try: return float(x)
    except Exception: return np.nan
jc = lambda x: -0.75 * math.log(1 - 4 * x / 3) if x < 0.7 else float('nan')
H = ['rep', 'partner', 'gene_set', 'genes', 'codons', 'gc3', 'gc3_partner', 'ng_S', 'ng_N', 'ng_Sd', 'ng_Nd', 'ml_t', 'ml_S', 'ml_N', 'ml_omega', 'ml_dN', 'ml_dS', 'yn_kappa', 'yn_omega', 'yn_dN', 'yn_dS']
P = []
for fn in sorted(glob.glob(os.path.join(sys.argv[1], 'pairs_*.tsv'))): P += [l.rstrip('\n').split('\t') for l in open(fn)]
nf = sum(1 for fn in glob.glob(os.path.join(sys.argv[1], 'fail_*.tsv')) for l in open(fn))
with open(sys.argv[5], 'w') as f:
    f.write('\t'.join(H + ['ng_dS', 'ng_dN', 'ng_omega']) + '\n')
    for p in P:
        dS, dN = jc(fl(p[9]) / fl(p[7])), jc(fl(p[10]) / fl(p[8])); p += ['%.5f' % dS, '%.5f' % dN, '%.4f' % (dN / dS) if dS > 0 else 'NA']; f.write('\t'.join(p) + '\n')
print('pair rows', len(P), 'failed pairs', nf)
ogt = {}
for fn in glob.glob(os.path.join(sys.argv[2], '*.aln')):
    for l in open(fn):
        if l[0] == '>': q = l[1:].strip().split('|'); ogt[q[0]] = float(q[1])
L = [l.rstrip('\n').split('\t') for l in open(sys.argv[3])]; h = L[0]; C = {r[0]: dict(zip(h, r)) for r in L[1:]}
G = [l.rstrip('\n').split('\t') for l in open(sys.argv[4])]; gh = G[0]; NN = {r[0]: dict(zip(gh, r)) for r in G[1:]}
def rank(x): return np.argsort(np.argsort(x)).astype(float)
def sp(x, y):
    k = np.isfinite(x) & np.isfinite(y); return np.corrcoef(rank(x[k]), rank(y[k]))[0, 1] if k.sum() > 10 else np.nan
for S in ('core', 'all'):
    Q = [p for p in P if p[2] == S]; dS = np.array([fl(p[16]) for p in Q]); w = np.array([fl(p[14]) for p in Q]); yw = np.array([fl(p[18]) for p in Q]); nw = np.array([fl(p[23]) for p in Q]); nS = np.array([fl(p[21]) for p in Q])
    print('\n==== gene set', S, 'pairs', len(Q), 'representatives', len({p[0] for p in Q}))
    print('codeml dS: share <0.01 %.3f, 0.01-0.05 %.3f, 0.05-0.1 %.3f, 0.1-0.3 %.3f, 0.3-1.2 %.3f, >=1.2 %.3f' % tuple(((dS >= a) & (dS < b)).mean() for a, b in ((0, .01), (.01, .05), (.05, .1), (.1, .3), (.3, 1.2), (1.2, 999))))
    k = (dS >= 0.02) & (dS < 1.2)
    print('counting against PAML, dS 0.02 to 1.2: Spearman omega NG86 vs codeml %.3f, yn00 vs codeml %.3f; median omega NG86 %.4f, codeml %.4f, yn00 %.4f; median dS NG86 %.4f, codeml %.4f' % (sp(nw[k], w[k]), sp(yw[k], w[k]), np.nanmedian(nw[k]), np.nanmedian(w[k]), np.nanmedian(yw[k]), np.nanmedian(nS[k]), np.nanmedian(dS[k])))
    print('median codeml omega by dS band (time dependence): ' + ' '.join('%s-%s %.3f (%d)' % (a, b, np.nanmedian(w[(dS >= a) & (dS < b)]) if ((dS >= a) & (dS < b)).sum() else np.nan, ((dS >= a) & (dS < b)).sum()) for a, b in ((.005, .02), (.02, .05), (.05, .1), (.1, .2), (.2, .3), (.3, .6), (.6, 1.2))))
    for lo, hi in ((0.1, 0.3), (0.03, 0.3)):
        best = {}
        for p, d, x in zip(Q, dS, w):
            if lo <= d < hi and np.isfinite(x) and p[0] in C and p[0] in ogt:
                if p[0] not in best or abs(math.log(d / 0.15)) < abs(math.log(best[p[0]][0] / 0.15)): best[p[0]] = (d, x)
        A = sorted(best); d = np.array([best[a][0] for a in A]); x = np.array([best[a][1] for a in A])
        o = np.array([ogt[a] for a in A]); sz = np.array([fl(C[a]['genome_size']) / 1e6 for a in A]); gc = np.array([fl(C[a]['gc_percentage']) for a in A]); rate = np.array([fl(C[a]['rate_phy']) for a in A]); host = np.array([fl(C[a].get('host_any', 'NA')) for a in A])
        m = (o >= 20) & (o < 40.01); th = o >= 60
        print('\n-- one pair per representative, dS %.2f to %.2f: n %d (mesophiles %d, 50-60 %d, thermophiles %d)' % (lo, hi, len(A), m.sum(), ((o >= 50) & (o < 60)).sum(), th.sum()))
        print('Spearman of omega with GC %.2f, log size %.2f, dS %.2f, rate %.2f' % (sp(x, gc), sp(x, sz), sp(x, d), sp(x, rate)))
        nn = np.array([fl(NN[a]['ml_omega_' + S]) if a in NN and 0.1 <= fl(NN[a]['ml_dS_' + S]) < 1.2 else np.nan for a in A])
        print('replicate: same species omega against nearest genome omega (codeml, nearest pair at dS 0.1 to 1.2): n %d, Spearman %.2f, medians %.3f and %.3f' % (np.isfinite(nn).sum(), sp(x, nn), np.nanmedian(x[np.isfinite(nn)]) if np.isfinite(nn).sum() else np.nan, np.nanmedian(nn)))
        def row(name, k): print('%-26s median %.3f  mean log2 %.2f  n %d' % (name, np.nanmedian(x[k]) if k.sum() else np.nan, np.mean(np.log2(x[k & (x > 0)])) if (k & (x > 0)).sum() else np.nan, k.sum()))
        for a, b in ((0, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 5.5), (5.5, 99)): row('mesophiles %.1f-%.1f Mb' % (a, b), m & (sz >= a) & (sz < b))
        row('mesophiles', m); row('50-60', (o >= 50) & (o < 60)); row('thermophiles >=60', th); row('meso 1.5-3.5 Mb', m & (sz >= 1.5) & (sz < 3.5)); row('thermo 1.5-3.5 Mb', th & (sz >= 1.5) & (sz < 3.5))
        row('meso slow rate', m & (rate < -0.1)); row('meso middle rate', m & (rate >= -0.1) & (rate < 0.15)); row('meso fast rate', m & (rate >= 0.15)); row('meso host', m & (host == 1)); row('meso free', m & (host == 0))
        k = (m | th) & (x > 0) & np.isfinite(gc + sz + rate)
        if k.sum() > 50:
            X = np.c_[np.ones(k.sum()), (gc[k] - 50) / 10, np.log2(sz[k] / 3), th[k].astype(float), np.log2(d[k] / 0.15), rate[k]]; y = np.log2(x[k]); b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(1)
            B = np.array([np.linalg.lstsq(X[i], y[i], rcond=None)[0] for i in (rng.integers(0, len(y), len(y)) for _ in range(500))])
            print('regression of log2 omega, n %d' % len(y))
            for nm, v, l2, h2 in zip(('intercept', 'GC per 10 points', 'log2 genome size', 'thermophile', 'log2 dS', 'rate_phy'), b, np.percentile(B, 2.5, 0), np.percentile(B, 97.5, 0)): print('%-18s %+.3f (%+.3f to %+.3f)' % (nm, v, l2, h2))
