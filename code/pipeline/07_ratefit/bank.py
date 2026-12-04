#!/usr/bin/env python3
"""Profile bank for ratefit: K amino acid profiles learned from alignment columns of all families (all genomes of the
alignment, columns with < 20% gaps), by EM of a mixture of multinomials (each column = counts over 20 amino acids),
started from k-means++ on the column frequencies. Profiles floored at 1e-4 and renormalised.
usage: bank.py alndir K out.npy [max columns, default 200000] [bins, e.g. M: only rows of these temperature bins]
ASCII only."""
import sys, glob, os, numpy as np
aln, K, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]; MAXC = int(sys.argv[4]) if len(sys.argv) > 4 else 200000
BINS = set(sys.argv[5]) if len(sys.argv) > 5 else None
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
rng = np.random.default_rng(0); X = []
for fn in sorted(glob.glob(os.path.join(aln, '*.aln'))):
    S = []; cur = []; use = []
    for l in open(fn):
        if l[0] == '>':
            if cur: S.append(''.join(cur)); cur = []
            use.append(BINS is None or l[1:].split('|')[2] in BINS)
        else: cur.append(l.strip())
    if cur: S.append(''.join(cur))
    S = [s for s, u in zip(S, use) if u]
    if len(S) < 10: continue
    A = np.array([[IDX.get(c, 20) for c in s.upper()] for s in S], dtype=np.int8)
    keep = (A == 20).mean(0) < 0.2
    for j in np.flatnonzero(keep): X.append(np.bincount(A[:, j][A[:, j] < 20], minlength=20))
X = np.array(X, float); print('columns', len(X))
if len(X) > MAXC: X = X[rng.choice(len(X), MAXC, replace=False)]
F = (X + 0.1) / (X + 0.1).sum(1, keepdims=True)
# k-means++ seeds
c = [F[rng.integers(len(F))]]
for _ in range(K - 1):
    d = np.min([((F - ci) ** 2).sum(1) for ci in c], axis=0); c.append(F[rng.choice(len(F), p=d / d.sum())])
P = np.array(c); w = np.full(K, 1.0 / K)
for it in range(200):
    LL = X @ np.log(P).T + np.log(w)                     # columns x K
    m = LL.max(1, keepdims=True); R = np.exp(LL - m); s = R.sum(1, keepdims=True); R /= s
    ll = (np.log(s) + m).sum()
    w = R.mean(0); P = R.T @ X + 0.01; P /= P.sum(1, keepdims=True); P = np.maximum(P, 1e-4); P /= P.sum(1, keepdims=True)
    if it % 20 == 0: print(it, '%.1f' % ll)
np.save(out, P); np.save(out.replace('.npy', '_w.npy'), w)
H = -(P * np.log2(P)).sum(1); print('profile entropies (bits): min %.2f median %.2f max %.2f' % (H.min(), np.median(H), H.max()))
