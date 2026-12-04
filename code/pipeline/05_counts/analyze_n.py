#!/usr/bin/env python3
"""Sample-size ladder for the extra bits, with a bias-corrected estimator.
usage: analyze_n.py alndir out.tsv nmax reps hotbins [task ntasks]
Same design as analyze_mp.py (n genomes per class, each from a different order, matched phylum profile, second mesophile
sample as control), but every family that supports nmax is measured at every n of the ladder up to nmax, so the values
at different n are from the same families. Two estimates of the information per site are written:
KL   plug-in (as before); the plug-in entropy is biased down by (K - 1) / (2 m ln 2), K residues seen among m sequences
KLmm Miller-Madow: the plug-in value minus that term, column by column
One row per family and n. ASCII only."""
import sys, os, glob, random, collections
import numpy as np
aln, out = sys.argv[1], sys.argv[2]
NMAX = int(sys.argv[3]); R = int(sys.argv[4]); HOT = sys.argv[5]
K = int(sys.argv[6]) if len(sys.argv) > 6 else 0
NT = int(sys.argv[7]) if len(sys.argv) > 7 else 1
LADDER = [n for n in (4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256) if n <= NMAX]
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
random.seed(1 + K)
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    return H, np.array([[IDX.get(c, 20) for c in ''.join(s).upper()] for s in S], dtype=np.int8)
files = sorted(glob.glob(os.path.join(aln, '*.aln')))
bg = {'hot': np.zeros(20), 'meso': np.zeros(20)}
for fn in files:
    H, A = read(fn)
    for cls, bins in (('hot', HOT), ('meso', 'M')):
        rows = [i for i, h in enumerate(H) if h[2] in bins]
        if rows: bg[cls] += np.bincount(A[rows].ravel(), minlength=21)[:20]
LB = {k: np.log2(bg[k] / bg[k].sum()) for k in bg}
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
def stats(A, rows, cols, cls):
    sub = A[rows][:, cols]
    c = (sub[:, :, None] == np.arange(21)[None, None, :]).sum(0).astype(float)
    okc = c[:, 20] <= max(1, len(rows) // 8)
    m = c[:, :20].sum(1); p = c[:, :20] / np.maximum(m, 1)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        lp = np.where(p > 0, np.log2(p), 0.0)
    KL = (p * (lp - LB[cls][None, :])).sum(1)
    mm = KL - ((c[:, :20] > 0).sum(1) - 1) / (2 * np.maximum(m, 1) * np.log(2))
    return KL, mm, okc
with open(out, 'w') as fo:
    fo.write('cog\tn\tL\treps\tKL_hot\tKL_meso\tKL_meso2\tKLmm_hot\tKLmm_meso\tKLmm_meso2\togt_hot\togt_meso\n')
    for fi, fn in enumerate(files):
        if fi % NT != K: continue
        H, A = read(fn)
        gh, gm = groups(H, HOT), groups(H, 'M')
        slots = []
        for p in sorted(set(gh) & set(gm)): slots += [p] * min(len(gh[p]), len(gm[p]))
        if len(slots) < NMAX: continue
        cols = np.where((A == 20).mean(0) < 0.2)[0]
        if len(cols) < 50: continue
        for n in LADDER:
            acc = []
            for r in range(R):
                prof = collections.Counter(random.sample(slots, n))
                rh, r1, r2 = draw(gh, prof), draw(gm, prof), draw(gm, prof)
                a = stats(A, rh, cols, 'hot'); b = stats(A, r1, cols, 'meso'); c = stats(A, r2, cols, 'meso')
                ok = a[2] & b[2] & c[2]
                if ok.sum() < 40: continue
                acc.append((ok.sum(), a[0][ok].mean(), b[0][ok].mean(), c[0][ok].mean(), a[1][ok].mean(), b[1][ok].mean(), c[1][ok].mean(),
                            np.mean([float(H[i][1]) for i in rh]), np.mean([float(H[i][1]) for i in r1])))
            if len(acc) < R // 2: continue
            m = np.mean(np.array(acc), 0)
            fo.write('%s\t%d\t%d\t%d\t' % (os.path.basename(fn)[:-4], n, round(m[0]), len(acc)) + '\t'.join('%.4f' % x for x in m[1:]) + '\n'); fo.flush()
print('done', flush=True)
