#!/usr/bin/env python3
"""dN/dS against growth temperature on a clean set of genome pairs and with a synonymous divergence that codon usage does
not move as much: divergence at fourfold degenerate sites of the genes of low codon usage bias (dnds_4d.py).
usage: dnds_clean_summ.py pairs_all.tsv d4dir measured_ogt.tsv genomes_all.tsv meta.tsv [meta2.tsv] > summary
Clean set: both genomes of a pair are isolates (NCBI genome category none) or both have a measured growth temperature, both
are in the same temperature class (below 20, 20-40, 40-50, 50-60, 60 and above), CheckM2 contamination of both at most 2% and
completeness at least 90%, Patescibacteriota and Omnitrophota left out. Temperature of a genome: measured where there is one,
predicted otherwise. omega' = dN (codeml, of the gene set) / d4 (genes of low codon usage bias), used for d4 in 0.1 to 1.2.
Regressions of log2 omega as in dnds_all_summ.py (GC, log2 genome size, log2 of the denominator, temperature classes), plain
and with GTDB order fixed effects, optionally with codon usage bias S (mean of the pair) as a covariate; intervals by resampling
GTDB orders. ASCII only."""
import sys, glob, os
import numpy as np
rng = np.random.default_rng(1)
def table(fn):
    with open(fn) as f:
        h = f.readline().rstrip('\n').split('\t'); return h, [l.rstrip('\n').split('\t') for l in f]
def fl(x):
    try: return float(x)
    except ValueError: return np.nan
h, R = table(sys.argv[1]); P = {c: [r[i] for r in R] for i, c in enumerate(h)}
n = len(R); acc = P['acc']; nb = P['nearest']
num = lambda c: np.array([fl(x) for x in P[c]])
meas = {l.split('\t')[0]: float(l.split('\t')[1]) for l in open(sys.argv[3]) if l.strip() and l.split('\t')[0] != 'acc'}
tax = {}
th, TR_ = table(sys.argv[4])
for r in TR_: tax[r[0]] = r[2]
meta = {}
for fn in sys.argv[5:]:
    mh, MR = table(fn); ic, ik, im = mh.index('ncbi_genome_category'), mh.index('checkm2_contamination'), mh.index('checkm2_completeness')
    for r in MR: meta.setdefault(r[0], (r[ic], fl(r[ik]), fl(r[im])))
d4 = {}
for fn in sorted(glob.glob(os.path.join(sys.argv[2], 'part_*.tsv'))):
    dh, DR = table(fn)
    for r in DR: d4[r[0]] = dict(zip(dh[2:], [fl(x) for x in r[2:]]))
print('pairs', n, 'with fourfold site data', sum(a in d4 for a in acc), 'genomes with metadata', sum(a in meta for a in acc), 'of', n)
g = lambda c: np.array([d4.get(a, {}).get(c, np.nan) for a in acc])
Ta = np.array([meas.get(a, t) for a, t in zip(acc, num('ogt_a'))]); Tb = np.array([meas.get(b, t) for b, t in zip(nb, num('ogt_b'))])
EDG = [-99, 20, 40, 50, 60, 999]; CLN = ['<20', '20-40', '40-50', '50-60', '60+']
ca, cb = np.digitize(Ta, EDG) - 1, np.digitize(Tb, EDG) - 1; ok_t = np.isfinite(Ta) & np.isfinite(Tb)
Tm = (Ta + Tb) / 2; cm = np.digitize(Tm, EDG) - 1
iso = np.array([meta.get(a, ('?',))[0] == 'none' and meta.get(b, ('?',))[0] == 'none' for a, b in zip(acc, nb)])
bm = np.array([a in meas and b in meas for a, b in zip(acc, nb)])
cont = np.array([meta.get(a, (0, 99, 0))[1] <= 2 and meta.get(b, (0, 99, 0))[1] <= 2 and meta.get(a, (0, 0, 0))[2] >= 90 and meta.get(b, (0, 0, 0))[2] >= 90 for a, b in zip(acc, nb)])
phy = np.array(P['phylum']); phb = np.array([tax.get(b, '') for b in nb])
xp = np.array([p.startswith('Patescibacter') or p.startswith('Omnitroph') or q.startswith('Patescibacter') or q.startswith('Omnitroph') for p, q in zip(phy, phb)])
same = ok_t & (ca == cb)
clean = same & (iso | bm) & cont & ~xp
print('both temperatures', ok_t.sum(), '| same class', same.sum(), '| both isolates', (ok_t & iso).sum(), '| both measured', (ok_t & bm).sum(), '| contamination and completeness', (ok_t & cont).sum(),
      '| Patescibacteriota or Omnitrophota', (ok_t & xp).sum(), '| clean', clean.sum())
print('clean pairs by class:', '; '.join('%s %d' % (CLN[k], (clean & (ca == k)).sum()) for k in range(5)))
print('clean pairs 60+, phyla:', ', '.join('%s %d' % (p, c) for p, c in sorted(zip(*np.unique(phy[clean & (ca == 4)], return_counts=True)), key=lambda t: -t[1])[:12]))
GC = num('gc'); GS = num('genome_size'); OD = np.array(P['order']); S = (g('S_a') + g('S_b')) / 2; d4l = g('d4_low')
def med(x): return '%.4f (n %d)' % (np.median(x), len(x)) if len(x) >= 5 else 'NA (n %d)' % len(x)
def regress(y, X, grp, names, fe):
    def fit(y, X, grp):
        if fe:
            u, inv = np.unique(grp, return_inverse=True); cnt = np.bincount(inv)
            y = y - (np.bincount(inv, y) / cnt)[inv]; X = X - np.column_stack([np.bincount(inv, X[:, j]) / cnt for j in range(X.shape[1])])[inv]
            return np.linalg.lstsq(X, y, rcond=None)[0]
        return np.linalg.lstsq(np.column_stack([X, np.ones(len(y))]), y, rcond=None)[0][:X.shape[1]]
    c = fit(y, X, grp); u = np.unique(grp); idx = {o: np.where(grp == o)[0] for o in u}; bs = []
    for _ in range(300):
        k = np.concatenate([idx[o] for o in rng.choice(u, len(u))]); gg = np.concatenate([np.full(len(idx[o]), i) for i, o in enumerate(rng.choice(u, len(u)))]) if False else None
        pick = rng.choice(u, len(u)); k = np.concatenate([idx[o] for o in pick]); gg = np.concatenate([np.full(len(idx[o]), i) for i, o in enumerate(pick)])
        bs.append(fit(y[k], X[k], gg))
    lo, hi = np.percentile(bs, 2.5, 0), np.percentile(bs, 97.5, 0)
    return '; '.join('%s %+.3f (%+.3f to %+.3f)' % (nm, a, l, u2) for nm, a, l, u2 in zip(names, c, lo, hi))
def block(title, sel, cls_, om, den, extra=None):
    w = sel & np.isfinite(om) & np.isfinite(den) & (den >= 0.1) & (den <= 1.2) & (om > 0.001) & (om < 2) & np.isfinite(GC) & np.isfinite(GS)
    if extra is not None: w &= np.isfinite(extra)
    print('  ' + title, '| pairs', w.sum()); print('     median by class:', '; '.join('%s %s' % (CLN[k], med(om[w & (cls_ == k)])) for k in range(5)))
    print('     by denominator band (20-40 | 50-60 | 60+):', '; '.join('%.1f-%.1f %s | %s | %s' % (lo, hi, med(om[w & (cls_ == 1) & (den >= lo) & (den < hi)]), med(om[w & (cls_ == 3) & (den >= lo) & (den < hi)]),
          med(om[w & (cls_ == 4) & (den >= lo) & (den < hi)])) for lo, hi in ((0.1, 0.2), (0.2, 0.4), (0.4, 0.8), (0.8, 1.2))))
    cols = [GC[w] / 10, np.log2(GS[w]), np.log2(den[w]), (cls_[w] == 4).astype(float), (cls_[w] == 3).astype(float), (cls_[w] == 2).astype(float)]
    names = ['GC per 10 points', 'log2 genome size', 'log2 denominator', '60 up', '50-60', '40-50']
    if extra is not None: cols.append(extra[w]); names.append('codon bias S')
    X = np.column_stack(cols); y = np.log2(om[w]); grp = OD[w]
    mixed = sum(1 for o in np.unique(grp) if 0 < (cls_[w][grp == o] == 4).sum() < (grp == o).sum())
    print('     regression:', regress(y, X, grp, names, False))
    print('     with order fixed effects (orders %d, with both 60+ and other pairs %d):' % (len(np.unique(grp)), mixed), regress(y, X, grp, names, True))
for st in ('core', 'ribo', 'all'):
    om0 = num('omega_' + st); dS = num('dS_' + st); dN = num('dN_' + st); om4 = dN / d4l
    print('\n==== gene set', st)
    block('A) all pairs, class by mean temperature, codeml dN/dS (as before)', ok_t, cm, om0, dS)
    block('B) clean pairs, codeml dN/dS', clean, ca, om0, dS)
    block('C) all pairs with both genomes in one class, dN / d4 of low bias genes', same, ca, om4, d4l)
    block('D) clean pairs, dN / d4 of low bias genes', clean, ca, om4, d4l)
    block('E) clean pairs, dN / d4 of low bias genes, codon bias S as covariate', clean, ca, om4, d4l, S)
print('\n==== diagnostics, clean pairs with d4 of low bias genes in 0.1 to 1.2 (medians by class)')
w = clean & np.isfinite(d4l) & (d4l >= 0.1) & (d4l <= 1.2)
for nm, v in (('codon bias S', S), ('d4 ribosomal / d4 low bias', g('d4_ribo') / d4l), ('d4 high bias / d4 low bias', g('d4_high') / d4l), ('d4 core / d4 low bias', g('d4_core') / d4l),
              ('codeml dS core / d4 low bias', num('dS_core') / d4l), ('codeml dS ribo / d4 low bias', num('dS_ribo') / d4l), ('dN ribo / dN core', num('dN_ribo') / num('dN_core')),
              ('GC at fourfold sites, low bias genes', (g('gc4_a_low') + g('gc4_b_low')) / 2), ('genome size Mb', GS / 1e6)):
    print('  %-38s' % nm, '; '.join('%s %s' % (CLN[k], med(v[w & (ca == k) & np.isfinite(v)])) for k in range(5)))
print('  same for all pairs with both genomes in one class:')
w = same & np.isfinite(d4l) & (d4l >= 0.1) & (d4l <= 1.2)
for nm, v in (('codon bias S', S), ('d4 ribosomal / d4 low bias', g('d4_ribo') / d4l), ('codeml dS core / d4 low bias', num('dS_core') / d4l)):
    print('  %-38s' % nm, '; '.join('%s %s' % (CLN[k], med(v[w & (ca == k) & np.isfinite(v)])) for k in range(5)))
