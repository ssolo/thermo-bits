#!/usr/bin/env python3
"""Per genome dN, dS and dN/dS from the per gene counts of dnds_pairs.py, and their relation to genome properties.
usage: dnds_summ.py outdir alndir cov_rate.tsv nearest_tip.tsv dnds_genome.tsv
All shared single-copy KO genes are pooled (sums of sites and differences, Jukes-Cantor correction). A second estimate uses only
the core KOs found in at least 80 percent of the pairs. ASCII only."""
import sys, glob, os, math, collections
import numpy as np
T = collections.defaultdict(lambda: np.zeros(5)); G = collections.defaultdict(dict); nb = {}
for fn in sorted(glob.glob(os.path.join(sys.argv[1], 'part_*.tsv'))):
    for l in open(fn):
        p = l.rstrip('\n').split('\t')
        if p[0] == 'acc': continue
        v = np.array([1.0] + [float(x) for x in p[5:9]]); T[p[0]] += v; G[p[0]][p[2]] = v; nb[p[0]] = p[1]
cnt = collections.Counter(k for a in G for k in G[a]); core = {k for k, c in cnt.items() if c >= 0.8 * len(G)}
print('pairs', len(T), 'core KOs', len(core), flush=True)
jc = lambda x: -0.75 * math.log(1 - 4 * x / 3) if x < 0.7 else float('nan')
ogt = {}
for fn in glob.glob(os.path.join(sys.argv[2], '*.aln')):
    for l in open(fn):
        if l[0] == '>': p = l[1:].strip().split('|'); ogt[p[0]] = float(p[1])
L = [l.rstrip('\n').split('\t') for l in open(sys.argv[3])]; h = L[0]; C = {r[0]: dict(zip(h, r)) for r in L[1:]}
dist = {l.split('\t')[0]: l.split('\t')[2] for l in open(sys.argv[4])}
def fl(x):
    try: return float(x)
    except Exception: return np.nan
R = []
with open(sys.argv[5], 'w') as f:
    f.write('acc\tnearest\ttree_dist\tgenes\tpS\tpN\tdS\tdN\tomega\tcore_genes\tpS_core\tpN_core\tomega_core\n')
    for a in sorted(T):
        t = T[a]; pS, pN = t[3] / t[1], t[4] / t[2]; dS, dN = jc(pS), jc(pN); w = dN / dS
        c = sum((G[a][k] for k in G[a] if k in core), np.zeros(5)); pSc, pNc = (c[3] / c[1], c[4] / c[2]) if c[0] >= 20 else (np.nan, np.nan)
        wc = jc(pNc) / jc(pSc) if c[0] >= 20 else np.nan
        f.write('%s\t%s\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%.4f\t%.4f\t%.4f\n' % (a, nb[a], dist[a], t[0], pS, pN, dS, dN, w, c[0], pSc, pNc, wc))
        if a in C: R.append([ogt[a], fl(C[a]['genome_size']) / 1e6, fl(C[a]['gc_percentage']), fl(C[a]['rate_phy']), fl(C[a].get('host_any', 'NA')), pS, pN, dS, dN, w, wc, pSc, t[0]])
R = np.array(R); o, sz, gc, rate, host, pS, pN, dS, dN, w, wc, pSc, ng = R.T
print('genomes', len(R), 'share with pS<0.6: %.2f, dS<1: %.2f, dS<0.5: %.2f' % ((pS < 0.6).mean(), (dS < 1).mean(), (dS < 0.5).mean()))
m = (o >= 20) & (o < 40.01); th = o >= 60
def rank(x): return np.argsort(np.argsort(x)).astype(float)
BANDS = ((0.02, 0.2), (0.2, 0.5), (0.5, 1.0), (1.0, 1.6))
def table(title, classes, val, lab):
    print('\n' + title + ' (median ' + lab + ', n) by dS band ' + ' '.join('%.2f-%.1f' % b for b in BANDS))
    for name, k in classes:
        print('%-26s' % name + ' '.join('%7.3f %5d' % ((np.nanmedian(val[k & (dS >= a) & (dS < b)]) if (k & (dS >= a) & (dS < b)).sum() else np.nan), (k & (dS >= a) & (dS < b)).sum()) for a, b in BANDS))
size = [('mesophiles %.1f-%.1f Mb' % (a, b), m & (sz >= a) & (sz < b)) for a, b in ((0, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 5.5), (5.5, 99))]
size += [('AT rich reduced', m & (sz < 1.5) & (gc < 40)), ('GC rich small', m & (sz < 1.8) & (gc >= 45))]
temp = [('mesophiles', m), ('50-60', (o >= 50) & (o < 60)), ('thermophiles >=60', th), ('meso 1.5-3.5 Mb', m & (sz >= 1.5) & (sz < 3.5)), ('thermo 1.5-3.5 Mb', th & (sz >= 1.5) & (sz < 3.5))]
rt = [('meso slow rate', m & (rate < -0.1)), ('meso middle rate', m & (rate >= -0.1) & (rate < 0.15)), ('meso fast rate', m & (rate >= 0.15))]
hs = [('meso host', m & (host == 1)), ('meso free', m & (host == 0))]
for val, lab in ((w, 'dN/dS all genes'), (wc, 'dN/dS core genes'), (ng, 'genes')):
    for title, cl in (('genome size', size), ('temperature', temp), ('relative rate', rt), ('host label', hs)): table(title, cl, val, lab)
k = m & (dS >= 0.05) & (dS < 1)
print('\nmesophiles with dS 0.05 to 1: n', k.sum())
for name, x in (('genome size', sz), ('GC', gc), ('rate_phy', rate), ('dS', dS)):
    kk = k & ~np.isnan(x) & ~np.isnan(wc); print('Spearman of core dN/dS with %-12s %+.3f   all genes %+.3f' % (name, np.corrcoef(rank(x[kk]), rank(wc[kk]))[0, 1], np.corrcoef(rank(x[kk]), rank(w[kk]))[0, 1]))

print('\nINSIDE GC CLASSES, dS 0.2 to 1: median core dN/dS (n)')
GCB = ((0, 40), (40, 55), (55, 65), (65, 100)); d = (dS >= 0.2) & (dS < 1)
def row(name, k): print('%-26s' % name + ' '.join('%7.3f %5d' % ((np.nanmedian(wc[k & d & (gc >= a) & (gc < b)]) if (k & d & (gc >= a) & (gc < b)).sum() else np.nan), (k & d & (gc >= a) & (gc < b)).sum()) for a, b in GCB))
print('%-26s' % 'GC class' + ' '.join('%9s    ' % ('%d-%d' % b) for b in GCB))
for name, k in size[:7] + temp + rt + hs: row(name, k)
print('\nregression of log2 core dN/dS (dS 0.2 to 1, mesophiles and thermophiles), coefficient and bootstrap 95% interval')
k = d & (m | th) & ~np.isnan(wc) & (wc > 0) & ~np.isnan(rate)
X = np.column_stack([np.ones(k.sum()), (gc[k] - 50) / 10, np.log2(sz[k] / 3), th[k].astype(float), np.log2(dS[k] / 0.5), rate[k]]); y = np.log2(wc[k])
names = ['intercept', 'GC per 10 points', 'log2 genome size', 'thermophile', 'log2 dS', 'rate_phy']
b = np.linalg.lstsq(X, y, rcond=None)[0]; rng = np.random.default_rng(1); Bs = []
for _ in range(500):
    i = rng.integers(0, len(y), len(y)); Bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
Bs = np.array(Bs); print('n', len(y), 'R2 %.3f' % (1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum()))
for nme, bb, lo, hi in zip(names, b, np.percentile(Bs, 2.5, 0), np.percentile(Bs, 97.5, 0)): print('%-18s %+.3f (%+.3f to %+.3f)' % (nme, bb, lo, hi))
print('\nmedian pN core (amino acid level divergence per nonsynonymous site) over tree distance, by class, tree distance 0.02 to 0.1')
