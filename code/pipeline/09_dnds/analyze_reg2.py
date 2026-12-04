"""Random samples of n sequences (one per order) drawn inside random windows of one covariate, information per family and the
mean covariates of every sample, for a regression of information on known factors.
analyze_reg2.py: only genomes with a dN/dS value (column omega of the covariate table), windows also on log2 dN/dS, and for
half of the temperature draws a window open above a lower bound drawn between 40 and 62 C (to reach thermophiles).
usage: analyze_reg2.py alndir out.tsv n draws chains|- cov task ntasks
Draw r: a variable v (none, ogt, genome_size, gc_percentage, n_repair, host_any) and a quantile window of width 1/3 are drawn
from a seed shared by all tasks; in every family n genomes are sampled from the window. Output: one row per family and draw."""
import sys, os, glob, random, collections
import numpy as np
aln, out, N, R, CH, CV, K, NT = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6], int(sys.argv[7]), int(sys.argv[8])
AA = 'ACDEFGHIKLMNPQRSTVWY'; IDX = {a: i for i, a in enumerate(AA)}
L = [l.rstrip('\n').split('\t') for l in open(CV)]
cov = {r[0]: {c: float(x) for c, x in zip(L[0][1:], r[1:]) if x not in ('', 'none', 'NA', 'nan')} for r in L[1:]}
cov = {a: d for a, d in cov.items() if d.get('omega', 0) > 0}
for a in cov: cov[a]['lomega'] = float(np.log2(cov[a]['omega']))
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
    k = [i for i, h in enumerate(H) if h[0] in cov and (not anc or h[0] in anc)]
    return [H[i] for i in k], A[k]
files = sorted(glob.glob(os.path.join(aln, '*.aln')))
gen = {}; bg = np.zeros(20)
for fn in files:
    H, A = read(fn); bg += np.bincount(A.ravel(), minlength=21)[:20]
    for h in H: gen[h[0]] = (float(h[1]), h[3])
bg /= bg.sum(); LB = np.log2(bg)
for a in gen: cov[a]['ogt'] = gen[a][0]
VARS = ['none', 'ogt', 'ogt', 'genome_size', 'gc_percentage', 'lomega', 'lomega']
Q = {v: np.sort([cov[a][v] for a in gen if v in cov[a]]) for v in VARS[1:]}
rs = random.Random(12345); DR = []
for r in range(R):
    v = rs.choice(VARS); s = rs.random() * 2 / 3
    if v == 'none': DR.append((v, -np.inf, np.inf))
    elif v == 'ogt' and rs.random() < 0.5: DR.append((v, 40 + 22 * rs.random(), np.inf))
    else: DR.append((v, Q[v][int(s * (len(Q[v]) - 1))], Q[v][int((s + 1 / 3) * (len(Q[v]) - 1))]))
COVS = ['ogt', 'genome_size', 'gc_percentage', 'coding_density', 'n_repair', 'core_frac', 'n_ko', 'trna_count', 'mag', 'host_any', 'aqua_iso', 'soil_iso', 'eng_iso', 'tt4', 'lomega', 'p_aerobe']
PHY = ['Patescibacteriota', 'Bacillota', 'Pseudomonadota', 'Bacteroidota', 'Actinomycetota', 'Chloroflexota', 'Desulfobacterota', 'Acidobacteriota', 'Planctomycetota', 'Omnitrophota']
random.seed(1 + K); 
def pd(H, rows):
    if not anc: return 0.0
    sets = [anc[H[i][0]] for i in rows]
    return sum(el[x] for x in frozenset().union(*sets)) - sum(el[x] for x in frozenset.intersection(*sets))
with open(out, 'w') as fo:
    fo.write('cog\tdraw\tvar\tL\tH\tKL\tid\tpd\tnphy\tlogsize\t' + '\t'.join(COVS) + '\thost_known\t' + '\t'.join('ph_' + p for p in PHY) + '\n')
    for fi, fn in enumerate(files):
        if fi % NT != K: continue
        H, A = read(fn); cols = np.where((A == 20).mean(0) < 0.2)[0]
        if len(cols) < 50: continue
        cog = os.path.basename(fn)[:-4]
        for r, (v, lo, hi) in enumerate(DR):
            g = collections.defaultdict(lambda: collections.defaultdict(list))
            for i, h in enumerate(H):
                if v == 'none' or (v in cov[h[0]] and lo <= cov[h[0]][v] <= hi): g[h[3]][h[4]].append(i)
            slots = [p for p in sorted(g) for _ in g[p]]
            if len(slots) < N: continue
            prof = collections.Counter(random.sample(slots, N)); rows = []
            for p, m in prof.items():
                for o in random.sample(sorted(g[p]), m): rows.append(random.choice(g[p][o]))
            sub = A[rows][:, cols]
            c = (sub[:, :, None] == np.arange(21)[None, None, :]).sum(0).astype(float)
            ok = c[:, 20] <= max(1, N // 8)
            if ok.sum() < 40: continue
            c = c[ok]; m = c[:, :20].sum(1); p = c[:, :20] / m[:, None]
            with np.errstate(divide='ignore', invalid='ignore'): lp = np.where(p > 0, np.log2(p), 0.0)
            Hs = -(p * lp).sum(1).mean(); KL = (p * (lp - LB[None, :])).sum(1).mean()
            ident = (c[:, :20] * (c[:, :20] - 1)).sum() / (m * (m - 1)).sum()
            acc = [H[i][0] for i in rows]
            mean = lambda k: np.mean([cov[a][k] for a in acc if k in cov[a]]) if any(k in cov[a] for a in acc) else np.nan
            fo.write('%s\t%d\t%s\t%d\t%.4f\t%.4f\t%.4f\t%.4f\t%d\t%.4f\t' % (cog, r, v, ok.sum(), Hs, KL, ident, pd(H, rows), len(prof), np.mean([np.log10(cov[a]['genome_size']) for a in acc]))
                     + '\t'.join('%.4f' % mean(k) for k in COVS) + '\t%.3f\t' % np.mean(['host_any' in cov[a] for a in acc])
                     + '\t'.join('%.3f' % np.mean([H[i][3] == q for i in rows]) for q in PHY) + '\n')
        fo.flush()
print('done', flush=True)
