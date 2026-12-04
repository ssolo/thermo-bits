#!/usr/bin/env python3
"""Bits per domain in thermophile vs mesophile members of the same family.
usage: analyze.py alndir out.tsv [n=8] [reps=200] [hotbins=TH]
Samples n genomes from n distinct units (column 5 of the header) in each class, the same
number of units from the same phyla on both sides. Control: a second,
independent mesophile sample with the same profile."""
import sys, os, glob, random, math, collections
import numpy as np
aln, out = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]) if len(sys.argv) > 3 else 8
R = int(sys.argv[4]) if len(sys.argv) > 4 else 200
HOT = sys.argv[5] if len(sys.argv) > 5 else 'TH'
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
random.seed(1)
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    A = np.array([[IDX.get(c, 20) for c in ''.join(s).upper()] for s in S], dtype=np.int8)
    return H, A
files = sorted(glob.glob(os.path.join(aln, '*.aln')))
data = {}
bg = {'hot': np.zeros(20), 'meso': np.zeros(20)}
for fn in files:
    H, A = read(fn)
    data[fn] = (H, A)
    for cls, bins in (('hot', HOT), ('meso', 'M')):
        rows = [i for i, h in enumerate(H) if h[2] in bins]
        if rows: bg[cls] += np.bincount(A[rows].ravel(), minlength=21)[:20]
for k in bg: bg[k] = bg[k] / bg[k].sum()
print('background entropy bits: hot %.4f meso %.4f' % tuple(-(bg[k] * np.log2(bg[k])).sum() for k in ('hot', 'meso')))
def groups(H, bins):
    g = collections.defaultdict(lambda: collections.defaultdict(list))   # phylum -> order -> rows
    for i, h in enumerate(H):
        if h[2] in bins: g[h[3]][h[4]].append(i)
    return g
def sample_pair(gh, gm, n):
    # same phyla on both sides: per phylum, as many units as both classes can supply
    slots = [p for p in gh if p in gm for _ in range(min(len(gh[p]), len(gm[p])))]
    if len(slots) < n: return None
    ch = collections.Counter(random.sample(slots, n))
    def draw(g): return [random.choice(g[p][o]) for p in sorted(ch) for o in random.sample(sorted(g[p]), ch[p])]
    return draw(gh), draw(gm), draw(gm)
def stats(A, rows, cols, b):
    sub = A[rows][:, cols]
    n = len(rows)
    Hs = np.zeros(len(cols)); KL = np.zeros(len(cols)); okc = np.ones(len(cols), bool)
    for j in range(len(cols)):
        c = np.bincount(sub[:, j], minlength=21)
        if c[20] > 1: okc[j] = False; continue
        p = c[:20] / c[:20].sum(); nz = p > 0
        Hs[j] = -(p[nz] * np.log2(p[nz])).sum()
        KL[j] = (p[nz] * np.log2(p[nz] / b[nz])).sum()
    ident = np.mean([(sub[a] == sub[c])[(sub[a] < 20) & (sub[c] < 20)].mean() for a in range(n) for c in range(a + 1, n)])
    return Hs, KL, okc, ident
with open(out, 'w') as fo:
    fo.write('cog\tL\treps\tH_hot\tH_meso\tH_meso2\tKL_hot\tKL_meso\tKL_meso2\tid_hot\tid_meso\tid_meso2\togt_hot\togt_meso\n')
    for fn in files:
        H, A = data[fn]
        gh, gm = groups(H, HOT), groups(H, 'M')
        cols = np.where((A == 20).mean(0) < 0.2)[0]
        if len(cols) < 50: continue
        acc = []
        for r in range(R * 5):
            if len(acc) >= R: break
            sp = sample_pair(gh, gm, N)
            if sp is None: break
            rh, r1, r2 = sp
            a = stats(A, rh, cols, bg['hot']); b = stats(A, r1, cols, bg['meso']); c = stats(A, r2, cols, bg['meso'])
            ok = a[2] & b[2] & c[2]
            if ok.sum() < 40: continue
            acc.append((ok.sum(), a[0][ok].mean(), b[0][ok].mean(), c[0][ok].mean(), a[1][ok].mean(), b[1][ok].mean(), c[1][ok].mean(), a[3], b[3], c[3],
                        np.mean([float(H[i][1]) for i in rh]), np.mean([float(H[i][1]) for i in r1])))
        if len(acc) < 20: continue
        m = np.mean(np.array(acc), 0)
        fo.write('%s\t%d\t%d\t' % (os.path.basename(fn)[:-4], round(m[0]), len(acc)) + '\t'.join('%.4f' % x for x in m[1:]) + '\n')
