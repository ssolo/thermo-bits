#!/usr/bin/env python3
"""Composition control for analyze_mp.py: the same design, and in addition the column entropies after the residues of
every sampled sequence are permuted among its own aligned positions (the composition of each sequence, hence of each
family and genome, is kept, the positions are lost). Columns Hs_*: entropy per column after the permutation.
usage: analyze_shuf.py alndir out.tsv n reps hotbins [task ntasks]
Design: n genomes per class, each from a different order; the number of orders drawn from each
phylum is the same in both classes (profile redrawn every replicate). Control: second mesophile
sample with the same profile. Header of sequences: acc|ogt|bin|phylum|order|genus."""
import sys, os, glob, random, collections
import numpy as np
aln, out = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]); R = int(sys.argv[4]); HOT = sys.argv[5]
K = int(sys.argv[6]) if len(sys.argv) > 6 else 0
NT = int(sys.argv[7]) if len(sys.argv) > 7 else 1
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
random.seed(1 + K); np.random.seed(1 + K)
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    A = np.array([[IDX.get(c, 20) for c in ''.join(s).upper()] for s in S], dtype=np.int8)
    return H, A
files = sorted(glob.glob(os.path.join(aln, '*.aln')))
bg = {'hot': np.zeros(20), 'meso': np.zeros(20)}
for fn in files:
    H, A = read(fn)
    for cls, bins in (('hot', HOT), ('meso', 'M')):
        rows = [i for i, h in enumerate(H) if h[2] in bins]
        if rows: bg[cls] += np.bincount(A[rows].ravel(), minlength=21)[:20]
for k in bg: bg[k] = bg[k] / bg[k].sum()
print('background entropy bits: hot %.4f meso %.4f' % tuple(-(bg[k] * np.log2(bg[k])).sum() for k in ('hot', 'meso')), flush=True)
LB = {k: np.log2(bg[k]) for k in bg}
def groups(H, bins):
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, h in enumerate(H):
        if h[2] in bins: g[h[3]][h[4]].append(i)
    return g
def draw(g, prof):
    rows = []
    for p, m in prof.items():
        for o in random.sample(sorted(g[p]), m): rows.append(random.choice(g[p][o]))
    return rows
def shuf(sub):
    out = sub.copy()
    for r in range(out.shape[0]):
        j = np.where(out[r] != 20)[0]; out[r, j] = out[r, np.random.permutation(j)]
    return out
def stats(A, rows, cols, cls, perm=False):
    sub = A[rows][:, cols]
    if perm: sub = shuf(sub)
    c = (sub[:, :, None] == np.arange(21)[None, None, :]).sum(0).astype(float)   # cols x 21
    okc = c[:, 20] <= max(1, len(rows) // 8)
    m = c[:, :20].sum(1); p = c[:, :20] / np.maximum(m, 1)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        lp = np.where(p > 0, np.log2(p), 0.0)
    Hs = -(p * lp).sum(1); KL = (p * (lp - LB[cls][None, :])).sum(1)
    ident = (c[:, :20] * (c[:, :20] - 1)).sum() / max((m * (m - 1)).sum(), 1)
    return Hs, KL, okc, ident
with open(out, 'w') as fo:
    fo.write('cog\tL\treps\tH_hot\tH_meso\tH_meso2\tKL_hot\tKL_meso\tKL_meso2\tid_hot\tid_meso\tid_meso2\togt_hot\togt_meso\tnphy\tHs_hot\tHs_meso\tHs_meso2\n')
    for fi, fn in enumerate(files):
        if fi % NT != K: continue
        H, A = read(fn)
        gh, gm = groups(H, HOT), groups(H, 'M')
        slots = []
        for p in sorted(set(gh) & set(gm)): slots += [p] * min(len(gh[p]), len(gm[p]))
        if len(slots) < N: continue
        cols = np.where((A == 20).mean(0) < 0.2)[0]
        if len(cols) < 50: continue
        acc = []
        for r in range(R):
            prof = collections.Counter(random.sample(slots, N))
            rh, r1, r2 = draw(gh, prof), draw(gm, prof), draw(gm, prof)
            a = stats(A, rh, cols, 'hot'); b = stats(A, r1, cols, 'meso'); c = stats(A, r2, cols, 'meso')
            ok = a[2] & b[2] & c[2]
            if ok.sum() < 40: continue
            sa = stats(A, rh, cols, 'hot', True)[0][ok].mean(); sb = stats(A, r1, cols, 'meso', True)[0][ok].mean(); sc = stats(A, r2, cols, 'meso', True)[0][ok].mean()
            acc.append((ok.sum(), a[0][ok].mean(), b[0][ok].mean(), c[0][ok].mean(), a[1][ok].mean(), b[1][ok].mean(), c[1][ok].mean(), a[3], b[3], c[3],
                        np.mean([float(H[i][1]) for i in rh]), np.mean([float(H[i][1]) for i in r1]), len(prof), sa, sb, sc))
        if len(acc) < R // 2: continue
        m = np.mean(np.array(acc), 0)
        fo.write('%s\t%d\t%d\t' % (os.path.basename(fn)[:-4], round(m[0]), len(acc)) + '\t'.join('%.4f' % x for x in m[1:]) + '\n'); fo.flush()
print('done', flush=True)
