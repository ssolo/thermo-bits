#!/usr/bin/env python3
"""Mutational robustness of alignment columns in two classes of genomes (sampling as analyze_x3.py, without time matching).
usage: robust_cols.py alndir out.tsv n reps specA specB - cov|- [task ntasks]
For every sampled column (n sequences per class, orders matched within phyla) with residue frequencies p:
 r   share of the nonsynonymous single nucleotide changes (stops left out, codons of a residue weighted equally) of the residues in
     the column that give a residue also present in the column (accepted share),
 d   mean minimum number of nucleotide changes between two different residues of the column (weights p_i p_j),
 b   mean BLOSUM62 score of two different residues of the column (weights p_i p_j),
 rn, dn, bn the same after the residues of the column are replaced by random residues drawn without replacement with the
     amino acid frequencies of the class (the counts of the column are kept), KL information of the column against the class background.
Output: one line per family, class (hot = A, meso = B, meso2 = second B sample) and number k of different residues, column means."""
import sys, os, glob, random, collections, re
import numpy as np
aln, out = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]); R = int(sys.argv[4]); SA, SB, CH, CV = sys.argv[5:9]
K = int(sys.argv[9]) if len(sys.argv) > 9 else 0
NT_ = int(sys.argv[10]) if len(sys.argv) > 10 else 1
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
random.seed(1 + K); np.random.seed(1 + K)
XP = set(filter(None, os.environ.get('EXCL_PHYLA', '').split(','))); XO = set(filter(None, os.environ.get('EXCL_ORDERS', '').split(',')))
OO = set(filter(None, os.environ.get('ONLY_ORDERS', '').split(','))); UC = int(os.environ.get('UNIT_COL', '4')); MC = int(os.environ.get('MATCH_COL', '3'))
cov = {}
if CV != '-':
    L = [l.rstrip('\n').split('\t') for l in open(CV)]
    for r in L[1:]:
        cov[r[0]] = {c: float(x) for c, x in zip(L[0][1:], r[1:]) if x not in ('', 'none', 'NA', 'nan')}
anc, el = {}, {}
if CH != '-':
    for l in open(CH):
        a, c = l.rstrip('\n').split('\t'); ids = []
        for t in c.split(','):
            x, v = t.split(':'); x = int(x); el[x] = float(v); ids.append(x)
        anc[a] = frozenset(ids)
def read(fn):
    H, S = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip().split('|')); S.append([])
        else: S[-1].append(l.strip())
    A = np.array([[IDX.get(c, 20) for c in ''.join(s).upper()] for s in S], dtype=np.int8)
    if anc:
        k = [i for i, h in enumerate(H) if h[0] in anc]; H = [H[i] for i in k]; A = A[k]
    if XP or XO or OO:
        k = [i for i, h in enumerate(H) if h[3] not in XP and h[4] not in XO and (not OO or h[4] in OO)]; H = [H[i] for i in k]; A = A[k]
    return H, A
files = sorted(glob.glob(os.path.join(aln, '*.aln')))
DATA = [(fn,) + read(fn) for fn in files]
gen = {}
for fn, H, A in DATA:
    for h in H: gen[h[0]] = float(h[1])
def val(a, v): return gen[a] if v == 'ogt' else cov.get(a, {}).get(v)
def parse(spec):
    conds = []
    for t in spec.split(','):
        v, r = t.split(':'); lo, hi = re.match(r'^(q?-?[0-9.]+)-(q?-?[0-9.]+)$', r).groups(); conds.append((v, lo, hi))
    fixed = [(v, float(lo), float(hi)) for v, lo, hi in conds if lo[0] != 'q']
    base = [a for a in gen if all(val(a, v) is not None and lo <= val(a, v) < hi for v, lo, hi in fixed)]
    for v, lo, hi in conds:
        if lo[0] != 'q': continue
        x = np.array([val(a, v) for a in base if val(a, v) is not None])
        ql, qh = float(lo[1:]), float(hi[1:])
        fixed.append((v, -np.inf if ql <= 0 else np.percentile(x, 100 * ql), np.inf if qh >= 1 else np.percentile(x, 100 * qh)))
    S = set(a for a in gen if all(val(a, v) is not None and lo <= val(a, v) < hi for v, lo, hi in fixed))
    print(spec, [(v, round(float(lo), 3), round(float(hi), 3)) for v, lo, hi in fixed], 'genomes', len(S), flush=True)
    return S
SET = {'hot': parse(SA), 'meso': parse(SB)}
bg = {'hot': np.zeros(20), 'meso': np.zeros(20)}
for fn, H, A in DATA:
    for cls in bg:
        rows = [i for i, h in enumerate(H) if h[0] in SET[cls]]
        if rows: bg[cls] += np.bincount(A[rows].ravel(), minlength=21)[:20]
for k in bg: bg[k] = bg[k] / bg[k].sum()
print('background entropy bits: A %.4f B %.4f' % tuple(-(bg[k] * np.log2(bg[k])).sum() for k in ('hot', 'meso')), flush=True)
LB = {k: np.log2(bg[k]) for k in bg}
def groups(H, S):
    g = collections.defaultdict(lambda: collections.defaultdict(list))
    for i, h in enumerate(H):
        if h[0] in S: g[h[MC]][h[UC]].append(i)
    return g
def draw(g, prof):
    rows = []
    for p, m in prof.items():
        for o in random.sample(sorted(g[p]), m): rows.append(random.choice(g[p][o]))
    return rows

from Bio.Align import substitution_matrices
B62 = substitution_matrices.load('BLOSUM62'); BL = np.array([[B62[a][b] for b in AA] for a in AA], float)
NT = 'TCAG'; CODE = dict(zip([a + b + c for a in NT for b in NT for c in NT], 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
Q = np.zeros((20, 20)); DM = np.full((20, 20), 3.0)
for a in AA:
    cod = [c for c in CODE if CODE[c] == a]
    for c in cod:
        nb = [CODE[c[:i] + x + c[i + 1:]] for i in range(3) for x in NT if x != c[i]]; nb = [x for x in nb if x != '*' and x != a]
        for x in nb: Q[IDX[a], IDX[x]] += 1.0 / len(nb) / len(cod)
    for b in AA:
        DM[IDX[a], IDX[b]] = min(sum(x != y for x, y in zip(c1, c2)) for c1 in cod for c2 in CODE if CODE[c2] == b)
np.fill_diagonal(DM, 0); OFF = 1 - np.eye(20)
def measures(c):
    m = c.sum(1); p = c / np.maximum(m, 1)[:, None]; pres = (c > 0).astype(float)
    r = ((p @ Q) * pres).sum(1); w = 1 - (p * p).sum(1)
    with np.errstate(divide='ignore', invalid='ignore'):
        d = ((p @ DM) * p).sum(1) / w; b = ((p @ (BL * OFF)) * p).sum(1) / w
    return r, d, b
def colstats(A, rows, cols, cls):
    sub = A[rows][:, cols]
    c = (sub[:, :, None] == np.arange(21)[None, None, :]).sum(0).astype(float)
    okc = c[:, 20] <= max(1, len(rows) // 8); c = c[:, :20]
    p = c / np.maximum(c.sum(1), 1)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'): lp = np.where(p > 0, np.log2(p), 0.0)
    KL = (p * (lp - LB[cls][None, :])).sum(1); k = (c > 0).sum(1)
    r, d, b = measures(c)
    sig = np.argsort(-(LB[cls][None, :] + np.random.gumbel(size=c.shape)), axis=1); order = np.argsort(-c, axis=1, kind='stable')
    cn = np.zeros_like(c); ii = np.arange(c.shape[0])
    for q in range(20): cn[ii, sig[:, q]] = c[ii, order[:, q]]
    rn, dn, bn = measures(cn)
    return okc, k, np.stack([r, rn, d, dn, b, bn, KL], 1)
CL = ('hot', 'meso', 'meso2')
with open(out, 'w') as fo:
    fo.write('cog\tL\tcls\tk\tn\tr\trn\td\tdn\tb\tbn\tKL\n')
    for fi, (fn, H, A) in enumerate(DATA):
        if fi % NT_ != K: continue
        gh, gm = groups(H, SET['hot']), groups(H, SET['meso'])
        slots = []
        for p in sorted(set(gh) & set(gm)): slots += [p] * min(len(gh[p]), len(gm[p]))
        if len(slots) < N: continue
        cols = np.where((A == 20).mean(0) < 0.2)[0]
        if len(cols) < 50: continue
        acc = np.zeros((3, N + 1, 8)); nrep = 0; Ls = 0
        for rep in range(R):
            prof = collections.Counter(random.sample(slots, N))
            S = [colstats(A, draw(gh, prof), cols, 'hot'), colstats(A, draw(gm, prof), cols, 'meso'), colstats(A, draw(gm, prof), cols, 'meso')]
            ok = S[0][0] & S[1][0] & S[2][0]
            if ok.sum() < 40: continue
            nrep += 1; Ls += ok.sum()
            for ci, (_, k, M) in enumerate(S):
                for kk in range(1, N + 1):
                    j = ok & (k == kk)
                    if j.any(): acc[ci, kk, 0] += j.sum(); acc[ci, kk, 1:] += np.nan_to_num(M[j]).sum(0)
        if nrep < R // 2: continue
        for ci, cl in enumerate(CL):
            for kk in range(1, N + 1):
                if acc[ci, kk, 0] > 0:
                    fo.write('%s\t%d\t%s\t%d\t%.2f\t' % (os.path.basename(fn)[:-4], round(Ls / nrep), cl, kk, acc[ci, kk, 0] / nrep) + '\t'.join('%.5f' % x for x in acc[ci, kk, 1:] / acc[ci, kk, 0]) + '\n')
        fo.flush()
print('done', flush=True)
