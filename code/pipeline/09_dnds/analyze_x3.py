#!/usr/bin/env python3
"""Bits per domain between two classes of genomes, orders matched within phyla, optionally matched on divergence time.
usage: analyze_x.py alndir out.tsv n reps specA specB chains|- cov|- [task ntasks]
spec: var:lo-hi[,var:lo-hi]; var 'ogt' is read from the sequence header (acc|ogt|bin|phylum|order|genus), any other var
from the covariate table (tab separated, header, first column acc). lo/hi written q0.75 are quantiles of that variable over
the genomes that satisfy the other conditions of the spec. Class A is written to the 'hot' columns, class B to 'meso'.
chains: output of tree_red.py. If given, 10 samples of class B are drawn per replicate and the one whose relative-time
tree length (sum of RED branch spans of the induced subtree) is closest to that of the A sample is used; the second
closest is the control; 'rand' columns are an unmatched B sample.
analyze_x2.py adds: env EXCL_PHYLA and EXCL_ORDERS (comma separated, genomes of these taxa are dropped), columns Hs_hot and
Hs_meso (column entropy after the residues of every sampled sequence are permuted among its own aligned positions), and the
mean genome size and GC content of the sampled genomes of both classes.
analyze_x3.py adds: env UNIT_COL (header field of the sampling unit, 4 order (default), 5 genus), MATCH_COL (header field whose
profile is matched between the classes, 3 phylum (default), 4 order) and ONLY_ORDERS (comma separated, only these orders are kept)."""
import sys, os, glob, random, collections, re
import numpy as np
aln, out = sys.argv[1], sys.argv[2]
N = int(sys.argv[3]); R = int(sys.argv[4]); SA, SB, CH, CV = sys.argv[5:9]
K = int(sys.argv[9]) if len(sys.argv) > 9 else 0
NT = int(sys.argv[10]) if len(sys.argv) > 10 else 1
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
def pd(H, rows):
    if not anc: return 0.0
    sets = [anc[H[i][0]] for i in rows]
    u = frozenset().union(*sets); c = frozenset.intersection(*sets)
    return sum(el[x] for x in u) - sum(el[x] for x in c)
def stats(A, rows, cols, cls, perm=False):
    sub = A[rows][:, cols]
    if perm:
        sub = sub.copy()
        for q in range(sub.shape[0]):
            j = np.where(sub[q] != 20)[0]; sub[q, j] = sub[q, np.random.permutation(j)]
    c = (sub[:, :, None] == np.arange(21)[None, None, :]).sum(0).astype(float)
    okc = c[:, 20] <= max(1, len(rows) // 8)
    m = c[:, :20].sum(1); p = c[:, :20] / np.maximum(m, 1)[:, None]
    with np.errstate(divide='ignore', invalid='ignore'):
        lp = np.where(p > 0, np.log2(p), 0.0)
    Hs = -(p * lp).sum(1); KL = (p * (lp - LB[cls][None, :])).sum(1)
    ident = (c[:, :20] * (c[:, :20] - 1)).sum() / max((m * (m - 1)).sum(), 1)
    return Hs, KL, okc, ident
ND = 10 if anc else 2
PC = open(out + '.cols', 'w') if os.environ.get('PERCOL') else None
if PC: PC.write('cog\tcol\treps\tKL_hot\tKL_meso\tH_hot\tH_meso\n')
with open(out, 'w') as fo:
    fo.write('cog\tL\treps\tH_hot\tH_meso\tH_meso2\tKL_hot\tKL_meso\tKL_meso2\tKL_rand\tid_hot\tid_meso\tid_meso2\tid_rand\togt_hot\togt_meso\tpd_hot\tpd_meso\tpd_meso2\tpd_rand\tnphy\tHs_hot\tHs_meso\tsize_hot\tsize_meso\tgc_hot\tgc_meso\n')
    for fi, (fn, H, A) in enumerate(DATA):
        if fi % NT != K: continue
        gh, gm = groups(H, SET['hot']), groups(H, SET['meso'])
        slots = []
        for p in sorted(set(gh) & set(gm)): slots += [p] * min(len(gh[p]), len(gm[p]))
        if len(slots) < N: continue
        cols = np.where((A == 20).mean(0) < 0.2)[0]
        if len(cols) < 50: continue
        acc = []; pc = np.zeros((5, len(cols)))
        for r in range(R):
            prof = collections.Counter(random.sample(slots, N))
            rh = draw(gh, prof); ph = pd(H, rh)
            D = [draw(gm, prof) for _ in range(ND)]; P = [pd(H, d) for d in D]
            o = sorted(range(ND), key=lambda i: abs(P[i] - ph)) if anc else [0, 1]
            r1, r2, r3 = D[o[0]], D[o[1]], D[0]
            a = stats(A, rh, cols, 'hot'); b = stats(A, r1, cols, 'meso'); c = stats(A, r2, cols, 'meso'); d = stats(A, r3, cols, 'meso')
            ok = a[2] & b[2] & c[2] & d[2]
            if ok.sum() < 40: continue
            pc[0] += ok; pc[1] += ok * a[1]; pc[2] += ok * b[1]; pc[3] += ok * a[0]; pc[4] += ok * b[0]
            acc.append((ok.sum(), a[0][ok].mean(), b[0][ok].mean(), c[0][ok].mean(), a[1][ok].mean(), b[1][ok].mean(), c[1][ok].mean(), d[1][ok].mean(),
                        a[3], b[3], c[3], d[3], np.mean([float(H[i][1]) for i in rh]), np.mean([float(H[i][1]) for i in r1]), ph, P[o[0]], P[o[1]], P[0], len(prof),
                        stats(A, rh, cols, 'hot', True)[0][ok].mean(), stats(A, r1, cols, 'meso', True)[0][ok].mean()) +
                       tuple(np.mean([cov.get(H[i][0], {}).get(v, np.nan) for i in rr]) for v in ('genome_size', 'gc_percentage') for rr in (rh, r1)))
        if len(acc) < R // 2: continue
        m = np.mean(np.array(acc), 0)
        if PC:
            for j in np.where(pc[0] >= len(acc) / 2)[0]: PC.write('%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\n' % ((os.path.basename(fn)[:-4], cols[j], pc[0][j]) + tuple(pc[1:, j] / pc[0][j])))
            PC.flush()
        fo.write('%s\t%d\t%d\t' % (os.path.basename(fn)[:-4], round(m[0]), len(acc)) + '\t'.join('%.4f' % x for x in m[1:]) + '\n'); fo.flush()
print('done', flush=True)
