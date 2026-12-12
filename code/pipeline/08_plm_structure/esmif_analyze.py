#!/usr/bin/env python3
"""ESM-IF1 next to ProSST: calibration against measured ddG, and thermophiles against mesophiles.
usage: esmif_analyze.py <tsu set dir> <plm set dir> <out prefix>
Both sets hold score/*.npz (ProSST, prosst_score.py) and score_if/*.npz (ESM-IF1, esmif_score.py).
Scores of a substitution, all log p(mutant) - log p(native):
  prosst   ProSST, one pass, nothing masked
  if_full  ESM-IF1, whole sequence scored again
  if_site  ESM-IF1, one pass, at the site only (residues before the site native)
Part 1 (Tsuboyama 2023): correlation with ddG = dG(mutant) - dG(wild type), slopes, agreement between the models.
Part 2 (756 families): per protein I = sum over sites of log2 p(native) / q(native) with q the background of its class
(ESM-IF1: the sequence log-likelihood given the backbone), h and v = minus the mean and the variance of the score of all
19 L substitutions; per family the mean over thermophile minus the mean over mesophile sequences. Tilt k: substitutions
seen between two sequences of the same class and family are scored in the first; k solves <s> of all 19 alternatives
tilted by exp(k s) = <s> seen. ASCII only."""
import sys, glob, csv, collections, numpy as np
TS, S, out = sys.argv[1:4]; AA = 'ACDEFGHIKLMNPQRSTVWY'; ix = {a: i for i, a in enumerate(AA)}; LN2 = np.log(2)
def load(d, sub, keys):
    P = {}
    for f in sorted(glob.glob('%s/%s/*.npz' % (d, sub))):
        Z = np.load(f); off = np.concatenate([[0], np.cumsum(Z['lens'])])
        for i, n in enumerate(Z['names']):
            a, b = off[i], off[i + 1]; P[str(n).split('.')[0]] = dict(nat=Z['nat'][a:b].astype(int), conf=float(Z['plddt'][a:b].mean()), **{k: Z[k][a:b].astype(np.float32) for k in keys})
    return P
def rel(t, nat): return t - t[np.arange(len(nat)), nat][:, None]
def rank(x): return np.argsort(np.argsort(x))
def models(d):
    A, B = load(d, 'score', ('lp_wt', 'lp_mask')), load(d, 'score_if', ('lp_wt', 'lp_full')); M = {}
    for n in A:
        if n not in B or len(A[n]['nat']) != len(B[n]['nat']) or (A[n]['nat'] != B[n]['nat']).any(): continue
        nat = A[n]['nat']
        M[n] = dict(nat=nat, prosst=rel(A[n]['lp_wt'], nat), if_full=B[n]['lp_full'], if_site=rel(B[n]['lp_wt'], nat), conf=A[n]['conf'],
                    lp_prosst=A[n]['lp_mask'][np.arange(len(nat)), nat], lp_if=B[n]['lp_wt'][np.arange(len(nat)), nat])
    print('%s: ProSST %d, ESM-IF1 %d, both %d' % (d, len(A), len(B), len(M))); return M
NM = ('prosst', 'if_full', 'if_site')
# ---- part 1
print('==== 1. measured stability changes (Tsuboyama 2023)')
C = models(TS); X = collections.defaultdict(list)
for r in csv.DictReader(open(TS + '/tsu.tsv'), delimiter='\t'):
    if r['id'] not in C: continue
    c = C[r['id']]; j = int(r['mut'][1:-1]) - 1
    if j >= len(c['nat']) or AA[c['nat'][j]] != r['mut'][0]: continue
    try: d = float(r['ddG_ML'])
    except ValueError: continue
    if np.isfinite(d): X[r['id']].append([d] + [c[m][j, ix[r['mut'][-1]]] for m in NM])
A = np.array([t for v in X.values() for t in v]); d = A[:, 0]
print('domains %d, substitutions %d' % (len(X), len(A)))
Z = {}
for i, m in enumerate(NM):
    s = A[:, i + 1]; Z[m] = (s - s.mean()) / s.std()
    pd = [np.corrcoef(np.array(v)[:, i + 1], np.array(v)[:, 0])[0, 1] for v in X.values() if len(v) >= 200]
    sd = [rank(np.array(v)[:, i + 1]) for v in X.values() if len(v) >= 200]
    ps = [np.corrcoef(rank(np.array(v)[:, i + 1]), rank(np.array(v)[:, 0]))[0, 1] for v in X.values() if len(v) >= 200]
    print('  %-8s score mean %.2f sd %.2f | pooled Pearson %.3f Spearman %.3f | per domain median Pearson %.3f Spearman %.3f (%d domains) | score = %.3f x ddG %+.2f; sd ratio %.2f score units per kcal/mol'
          % (m, s.mean(), s.std(), np.corrcoef(s, d)[0, 1], np.corrcoef(rank(s), rank(d))[0, 1], np.median(pd), np.median(ps), len(pd), *np.polyfit(d, s, 1), s.std() / d.std()))
for a, b in (('prosst', 'if_full'), ('prosst', 'if_site'), ('if_full', 'if_site')):
    print('  between models %s, %s: Pearson %.3f' % (a, b, np.corrcoef(Z[a], Z[b])[0, 1]))
for lab, z in (('prosst + if_full', Z['prosst'] + Z['if_full']), ('prosst + if_site', Z['prosst'] + Z['if_site'])):
    print('  mean of standardised scores %s: pooled Pearson %.3f Spearman %.3f' % (lab, np.corrcoef(z, d)[0, 1], np.corrcoef(rank(z), rank(d))[0, 1]))
r1, r2 = np.corrcoef(Z['prosst'], d)[0, 1], np.corrcoef(Z['if_full'], d)[0, 1]; r12 = np.corrcoef(Z['prosst'], Z['if_full'])[0, 1]
print('  partial correlation with ddG: prosst given if_full %.3f, if_full given prosst %.3f' % ((r1 - r2 * r12) / np.sqrt((1 - r2 ** 2) * (1 - r12 ** 2)), (r2 - r1 * r12) / np.sqrt((1 - r1 ** 2) * (1 - r12 ** 2))))
# ---- part 2
print('==== 2. thermophiles against mesophiles')
P = models(S); M = {r['id']: r for r in csv.DictReader(open(S + '/map.tsv'), delimiter='\t')}
bg = {c: np.zeros(20) for c in ('hot', 'meso')}
for n, p in P.items(): bg[M[n]['cls']] += np.bincount(p['nat'], minlength=20)
LQ = {c: np.log(bg[c] / bg[c].sum()) for c in bg}; rows = []
for n, p in P.items():
    L = len(p['nat']); c = M[n]['cls']; q = LQ[c][p['nat']]; mask = np.ones((L, 20), bool); mask[np.arange(L), p['nat']] = False
    r = dict(id=n, cog=M[n]['cog'], cls=c, L=L, conf=p['conf'], I_prosst=float((p['lp_prosst'] - q).sum() / LN2), I_if=float((p['lp_if'] - q).sum() / LN2))
    for m in NM: r['h_' + m] = float(-p[m][mask].mean()); r['v_' + m] = float(p[m][mask].var())
    rows.append(r)
keys = ['L', 'conf', 'I_prosst', 'I_if'] + ['h_' + m for m in NM] + ['v_' + m for m in NM]
with open(out + '.proteins.tsv', 'w') as fo:
    fo.write('\t'.join(['id', 'cog', 'cls'] + keys) + '\n')
    for r in rows: fo.write('\t'.join([r['id'], r['cog'], r['cls']] + ['%.4f' % r[k] for k in keys]) + '\n')
F = collections.defaultdict(lambda: collections.defaultdict(list))
for r in rows: F[r['cog']][r['cls']].append(r)
fam = sorted(c for c in F if len(F[c]['hot']) >= 4 and len(F[c]['meso']) >= 4); rng = np.random.default_rng(1)
print('proteins %d, families with at least 4 + 4: %d' % (len(rows), len(fam)))
print('%-10s %9s %9s   %s' % ('quantity', 'hot', 'meso', 'difference per family, median [95% interval], share positive'))
D = {}
for k in keys:
    hm = np.array([[np.mean([r[k] for r in F[c][cl]]) for cl in ('hot', 'meso')] for c in fam]); dd = hm[:, 0] - hm[:, 1]; D[k] = dd
    b = [np.median(rng.choice(dd, len(dd))) for _ in range(2000)]
    print('%-10s %9.3f %9.3f   %+.3f [%+.3f, %+.3f]  %.0f%%' % (k, np.median(hm[:, 0]), np.median(hm[:, 1]), np.median(dd), np.percentile(b, 2.5), np.percentile(b, 97.5), 100 * (dd > 0).mean()))
print('across families, difference in I: ProSST against ESM-IF1 Pearson %.3f; difference in h: %.3f' % (np.corrcoef(D['I_prosst'], D['I_if'])[0, 1], np.corrcoef(D['h_prosst'], D['h_if_full'])[0, 1]))
pr = np.array([[r['I_prosst'] / r['L'], r['I_if'] / r['L'], r['h_prosst'], r['h_if_full']] for r in rows])
print('across proteins: I per residue ProSST against ESM-IF1 Pearson %.3f; h %.3f' % (np.corrcoef(pr[:, 0], pr[:, 1])[0, 1], np.corrcoef(pr[:, 2], pr[:, 3])[0, 1]))
sub = rng.choice(sorted(P), 400, replace=False)
a = np.concatenate([P[n]['prosst'].ravel() for n in sub]); b = np.concatenate([P[n]['if_full'].ravel() for n in sub]); nz = np.concatenate([(np.arange(20)[None] != P[n]['nat'][:, None]).ravel() for n in sub])
print('across substitutions (400 proteins, %d): ProSST against ESM-IF1 whole sequence Pearson %.3f' % (nz.sum(), np.corrcoef(a[nz], b[nz])[0, 1]))
def read(fn):
    H, Q = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip()); Q.append('')
        else: Q[-1] += l.strip()
    return H, Q
def tilt(s, p):
    lo, hi = 0.0, 20.0; t = s.mean()
    for _ in range(60):
        k = (lo + hi) / 2; w = np.exp(k * (p - p.max())); m = (w * p).sum() / w.sum()
        if m < t: lo = k
        else: hi = k
    w = np.exp(k * (p - p.max())); return k, (k * (t - p.max()) - np.log(w.mean())) / LN2
AI = np.full(256, -1); AI[[ord(c) for c in AA]] = np.arange(20)
acc = {m: {c: ([], []) for c in bg} for m in NM}; perfam = {m: [] for m in NM}
for c in fam:
    H, Q = read('%s/aln/%s.aln' % (S, c)); G = np.array([AI[np.frombuffer(q.encode(), np.uint8)] for q in Q]); pf = {m: {} for m in NM}
    gap = np.array([[ch == '-' for ch in q] for q in Q])
    for cl in bg:
        ids = [i for i, h in enumerate(H) if h in P and M[h]['cls'] == cl]; col = {m: ([], []) for m in NM}
        for x in ids:
            pos = np.cumsum(~gap[x]) - 1; px = P[H[x]]
            for y in ids:
                if y == x: continue
                j = np.where((G[x] >= 0) & (G[y] >= 0) & (G[x] != G[y]))[0]
                if not len(j): continue
                for m in NM:
                    sr = px[m][pos[j]]; col[m][0].append(sr[np.arange(len(j)), G[y][j]]); keep = np.ones(sr.shape, bool); keep[np.arange(len(j)), G[x][j]] = False; col[m][1].append(sr[keep])
        for m in NM:
            if col[m][0]:
                s_, p_ = np.concatenate(col[m][0]), np.concatenate(col[m][1]); acc[m][cl][0].append(s_); acc[m][cl][1].append(p_); pf[m][cl] = (s_, p_)
    for m in NM:
        if len(pf[m]) == 2: perfam[m].append(pf[m])
print('substitutions between sequences of the same class, scored in the first sequence')
for m in NM:
    for cl in bg:
        s_, p_ = np.concatenate(acc[m][cl][0]), np.concatenate(acc[m][cl][1]); k, info = tilt(s_, p_)
        print('  %-8s %-5s seen %d  mean score seen %.3f, proposed %.3f, variance proposed %.3f  tilt k %.3f  1/k %.3f  bits per substituted site %.3f' % (m, cl, len(s_), s_.mean(), p_.mean(), p_.var(), k, 1 / k, info))
    dk = np.array([[tilt(*pf[cl])[0] for cl in ('hot', 'meso')] for pf in perfam[m]]); dd = dk[:, 0] - dk[:, 1]
    b = [np.median(rng.choice(dd, len(dd))) for _ in range(2000)]
    print('  %-8s tilt per family: hot %.3f meso %.3f, difference %+.3f [%+.3f, %+.3f], %.0f%% positive (%d families)' % (m, np.median(dk[:, 0]), np.median(dk[:, 1]), np.median(dd), np.percentile(b, 2.5), np.percentile(b, 97.5), 100 * (dd > 0).mean(), len(dd)))
print('ANALYZE_DONE')
