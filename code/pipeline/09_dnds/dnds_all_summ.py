#!/usr/bin/env python3
"""Summary of pairwise dN/dS (PAML codeml) of every GTDB species representative against its nearest genome (dnds_ml_all.py).
usage: dnds_all_summ.py ml_all_dir cov_all.tsv pred_ogt.tsv nearest_all.tsv out_pairs.tsv
Each pair is one row (class by the mean predicted growth temperature of its two genomes, both needed). Prints: dS distribution,
omega by temperature class for the gene sets all, core and ribo, time dependence (omega against dS) by class, dN and dS against
the distance in the marker gene tree, regressions (plain and with GTDB order fixed effects), and the share of conservative
amino acid exchanges. ASCII only."""
import sys, glob, os, collections
import numpy as np
from Bio.Align import substitution_matrices
rng = np.random.default_rng(1)
def tab(fn):
    L = [l.rstrip('\n').split('\t') for l in open(fn)]; return L[0], L[1:]
h, R = tab(sys.argv[2]); cov = {r[0]: dict(zip(h, r)) for r in R}
ogt = {}
for l in open(sys.argv[3]):
    p = l.split('\t')
    if p[0] != 'acc': ogt[p[0]] = float(p[1])
dist = {}
for l in open(sys.argv[4]):
    p = l.split('\t')
    if p[0] != 'acc': dist[p[0]] = float(p[2])
def fl(x):
    try:
        v = float(x); return v if np.isfinite(v) else np.nan
    except ValueError: return np.nan
D = collections.defaultdict(dict)
for fn in sorted(glob.glob(os.path.join(sys.argv[1], 'part_*.tsv'))):
    for l in open(fn):
        p = l.rstrip('\n').split('\t')
        if p[0] == 'acc': continue
        D[(p[0], p[1])][p[2]] = (int(p[3]), int(p[4]), fl(p[5]), fl(p[6]), fl(p[10]), fl(p[11]), fl(p[12]), fl(p[14]))
A20 = 'ACDEFGHIKLMNPQRSTVWY'; BL = substitution_matrices.load('BLOSUM62')
prs = [(i, j) for i in range(20) for j in range(i + 1, 20)]; bsc = np.array([BL[A20[i]][A20[j]] for i, j in prs])
AAc = {}
for fn in sorted(glob.glob(os.path.join(sys.argv[1], 'part_*.tsv.aa'))):
    for l in open(fn):
        p = l.rstrip('\n').split('\t'); AAc[(p[0], p[1])] = np.array(p[2:], dtype=np.int64)
print('pairs', len(D), 'with amino acid counts', len(AAc))
rows = []
with open(sys.argv[5], 'w') as f:
    f.write('acc\tnearest\ttree_dist\togt_a\togt_b\tgc\tgenome_size\tphylum\torder' + ''.join('\t%s_%s' % (x, s) for s in ('all', 'core', 'ribo') for x in ('genes', 'codons', 'gc3_a', 'gc3_b', 'omega', 'dN', 'dS', 'yn_omega')) + '\taa_sites\taa_diff\taa_diff_cons\n')
    for (a, b), d in sorted(D.items()):
        ca, cb = cov.get(a), cov.get(b)
        if ca is None or cb is None: continue
        gc = (float(ca['gc_percentage']) + float(cb['gc_percentage'])) / 2; gs = np.sqrt(float(ca['genome_size']) * float(cb['genome_size']))
        m = AAc.get((a, b)); st = (m.sum(), m[20:].sum(), m[20:][bsc > 0].sum()) if m is not None else (0, 0, 0)
        r = dict(a=a, b=b, td=dist.get(a, np.nan), ta=ogt.get(a, np.nan), tb=ogt.get(b, np.nan), gc=gc, gs=gs, ph=ca['phylum'], od=ca['order'], sites=st[0], diff=st[1], cons=st[2], m=m)
        for s in ('all', 'core', 'ribo'):
            v = d.get(s, (0, 0) + (np.nan,) * 6); r[s] = v
        rows.append(r)
        f.write('\t'.join([a, b, '%.6f' % r['td'], '%.2f' % r['ta'], '%.2f' % r['tb'], '%.2f' % gc, '%d' % gs, r['ph'], r['od']] + ['\t'.join(str(x) for x in r[s]) for s in ('all', 'core', 'ribo')] + [str(x) for x in st]) + '\n')
print('pairs with covariates', len(rows))
T = np.array([(r['ta'] + r['tb']) / 2 for r in rows]); spread = np.array([abs(r['ta'] - r['tb']) for r in rows])
CL = [('below 20', -99, 20), ('20-40', 20, 40), ('40-50', 40, 50), ('50-60', 50, 60), ('60-70', 60, 70), ('70 up', 70, 999)]
def cls(lo, hi): return (T >= lo) & (T < hi)
GC = np.array([r['gc'] for r in rows]); GS = np.array([r['gs'] for r in rows]); TD = np.array([r['td'] for r in rows])
OD = np.array([r['od'] for r in rows]); PH = np.array([r['ph'] for r in rows])
def col(s, i): return np.array([r[s][i] for r in rows], dtype=float)
def med(x): return '%.4f (%d)' % (np.median(x), len(x)) if len(x) else 'NA (0)'
print('pairs with both temperatures', int(np.isfinite(T).sum()), 'by class', [(n, int(cls(lo, hi).sum())) for n, lo, hi in CL])
for s in ('all', 'core', 'ribo'):
    om, dN, dS = col(s, 4), col(s, 5), col(s, 6); ok = np.isfinite(om) & np.isfinite(dS) & (dS > 0)
    print('\n==== set', s, 'pairs with estimate', int(ok.sum()))
    print('dS shares: <0.03 %.3f, 0.03-0.1 %.3f, 0.1-0.3 %.3f, 0.3-1.2 %.3f, 1.2-3 %.3f, >=3 %.3f' % tuple(((dS[ok] >= lo) & (dS[ok] < hi)).mean() for lo, hi in ((0, .03), (.03, .1), (.1, .3), (.3, 1.2), (1.2, 3), (3, 1e9))))
    w = ok & (dS >= 0.1) & (dS <= 1.2) & (om > 0.001) & (om < 2)
    print('median omega, dS 0.1 to 1.2, by temperature class:', '; '.join('%s %s' % (n, med(om[w & cls(lo, hi)])) for n, lo, hi in CL))
    print('same, genome size 1.5 to 3.5 Mb:', '; '.join('%s %s' % (n, med(om[w & cls(lo, hi) & (GS > 1.5e6) & (GS < 3.5e6)])) for n, lo, hi in CL))
    print('time dependence, median omega by dS band (mesophile 20-40 | 50-60 | 60 up):')
    for lo, hi in ((0.005, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 0.8), (0.8, 1.2), (1.2, 2)):
        b = ok & (dS >= lo) & (dS < hi) & (om > 0.001) & (om < 2)
        print('  dS %.3f-%.3f: %s | %s | %s' % (lo, hi, med(om[b & cls(20, 40)]), med(om[b & cls(50, 60)]), med(om[b & cls(60, 999)])))
    print('by GC class, dS window (mesophile | 60 up):', '; '.join('GC %d-%d %s | %s' % (lo, hi, med(om[w & cls(20, 40) & (GC >= lo) & (GC < hi)]), med(om[w & cls(60, 999) & (GC >= lo) & (GC < hi)])) for lo, hi in ((0, 40), (40, 55), (55, 65), (65, 100))))
    print('by genome size, dS window, mesophiles:', '; '.join('%.1f-%.1f Mb %s' % (lo, hi, med(om[w & cls(20, 40) & (GS >= lo * 1e6) & (GS < hi * 1e6)])) for lo, hi in ((0, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 5.5), (5.5, 99))))
    print('dN and dS against tree distance, pairs with tree distance 0.05 to 0.2 and dS 0.1 to 1.2: median dN/tree, dS/tree')
    for n, lo, hi in CL:
        b = w & cls(lo, hi) & (TD >= 0.05) & (TD < 0.2)
        if b.sum(): print('  %s: dN/tree %.3f, dS/tree %.2f, tree %.3f (%d)' % (n, np.median(dN[b] / TD[b]), np.median(dS[b] / TD[b]), np.median(TD[b]), b.sum()))
    # regression of log2 omega
    b = w & np.isfinite(T) & (T >= 20)
    X = np.column_stack([GC[b] / 10, np.log2(GS[b]), np.log2(dS[b]), (T[b] >= 60).astype(float), ((T[b] >= 50) & (T[b] < 60)).astype(float), ((T[b] >= 40) & (T[b] < 50)).astype(float)]); y = np.log2(om[b]); g = OD[b]
    names = ['GC per 10 points', 'log2 genome size', 'log2 dS', 'thermophile 60 up', '50-60', '40-50']
    def fit(X, y):
        Z = np.column_stack([X, np.ones(len(y))]); c = np.linalg.lstsq(Z, y, rcond=None)[0]; return c[:-1], 1 - ((y - Z @ c) ** 2).sum() / ((y - y.mean()) ** 2).sum()
    def boot(X, y, grp=None, nb=300):
        c0, r2 = fit(X, y); B = []
        if grp is None:
            for _ in range(nb):
                i = rng.integers(0, len(y), len(y)); B.append(fit(X[i], y[i])[0])
        else:
            u, inv = np.unique(grp, return_inverse=True); members = [np.flatnonzero(inv == k) for k in range(len(u))]
            for _ in range(nb):
                i = np.concatenate([members[k] for k in rng.integers(0, len(u), len(u))]); B.append(fit(X[i], y[i])[0])
        B = np.array(B); return c0, np.percentile(B, 2.5, 0), np.percentile(B, 97.5, 0), r2
    c, lo, hi, r2 = boot(X, y, g)
    print('regression of log2 omega (n %d, R2 %.3f, CI by resampling GTDB orders):' % (len(y), r2), '; '.join('%s %+.3f (%+.3f to %+.3f)' % (n, a, l, u) for n, a, l, u in zip(names, c, lo, hi)))
    u, inv = np.unique(g, return_inverse=True); cnt = np.bincount(inv)
    def dem(v): return v - (np.bincount(inv, v) / cnt)[inv]
    Xd = np.column_stack([dem(X[:, k]) for k in range(X.shape[1])]); yd = dem(y)
    c, lo, hi, r2 = boot(Xd, yd, g)
    mixed = len(set(g[X[:, 3] > 0]) & set(g[X[:, 3] == 0]))
    print('same with GTDB order fixed effects (orders %d, with both thermophile and other pairs %d):' % (len(u), mixed), '; '.join('%s %+.3f (%+.3f to %+.3f)' % (n, a, l, u2) for n, a, l, u2 in zip(names, c, lo, hi)))
    fam = np.array([r['a'] for r in rows])
# ribosomal against core in the same pairs
oc, orb, dc, dr = col('core', 4), col('ribo', 4), col('core', 6), col('ribo', 6)
b = np.isfinite(oc) & np.isfinite(orb) & (dc >= 0.1) & (dc <= 1.2) & (dr >= 0.05) & (dr <= 1.5) & (oc > 0.001) & (orb > 0.001)
print('\n==== ribosomal protein genes against core genes in the same pairs (core dS 0.1 to 1.2)')
for n, lo, hi in CL:
    k = b & cls(lo, hi)
    if k.sum(): print('  %s: omega ribo %.4f, core %.4f, dS ribo %.3f, core %.3f, dS ribo/core %.3f, dN ribo/core %.3f (%d)' % (n, np.median(orb[k]), np.median(oc[k]), np.median(dr[k]), np.median(dc[k]), np.median(dr[k] / dc[k]), np.median(col('ribo', 5)[k] / col('core', 5)[k]), k.sum()))
# amino acid exchanges
sites = np.array([r['sites'] for r in rows], dtype=float); diff = np.array([r['diff'] for r in rows], dtype=float); cons = np.array([r['cons'] for r in rows], dtype=float)
pd = np.where(sites > 0, diff / np.maximum(sites, 1), np.nan); fc = np.where(diff > 0, cons / np.maximum(diff, 1), np.nan)
print('\n==== amino acid exchanges (all genes): share of differences with BLOSUM62 score above 0, by protein divergence band (20-40 | 50-60 | 60 up)')
for lo, hi in ((0.01, 0.03), (0.03, 0.06), (0.06, 0.1), (0.1, 0.15), (0.15, 0.25), (0.25, 0.4)):
    k = (pd >= lo) & (pd < hi) & (diff >= 200)
    print('  divergence %.2f-%.2f: %s | %s | %s' % (lo, hi, med(fc[k & cls(20, 40)]), med(fc[k & cls(50, 60)]), med(fc[k & cls(60, 999)])))
k = (pd >= 0.03) & (pd < 0.25) & (diff >= 200)
P = {}
for n, lo, hi in (('meso', 20, 40), ('thermo', 60, 999)):
    idx = np.flatnonzero(k & cls(lo, hi)); M = np.array([rows[i]['m'][20:] / rows[i]['m'][20:].sum() for i in idx]); P[n] = M.mean(0); P[n + '_M'] = M
ratio = np.log2((P['thermo'] + 1e-6) / (P['meso'] + 1e-6)); o = np.argsort(ratio)
def pr(i): return '%s%s %.4f vs %.4f (log2 %+.2f, BLOSUM %+d)' % (A20[prs[i][0]], A20[prs[i][1]], P['thermo'][i], P['meso'][i], ratio[i], bsc[i])
big = [i for i in o if max(P['thermo'][i], P['meso'][i]) > 0.005]
print('exchanges (share of all differences, thermophile vs mesophile pairs, protein divergence 0.03 to 0.25), shares above 0.005 only')
print('  most enriched in thermophiles:', '; '.join(pr(i) for i in big[::-1][:12]))
print('  most depleted in thermophiles:', '; '.join(pr(i) for i in big[:12]))
print('  mean BLOSUM62 score of a difference: thermophile %.3f, mesophile %.3f' % ((P['thermo'] * bsc).sum(), (P['meso'] * bsc).sum()))
