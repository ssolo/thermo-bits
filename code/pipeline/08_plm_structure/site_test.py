"""Where do the extra bits sit? Per alignment column: extra information of thermophiles (Miller-Madow KL against the
class background, 8 + 8 sequences) against the cost of substitutions at that site (minus the mean ProSST score of the 19
alternatives, averaged over the sequences with a residue there). If stability alone is selected, with one tilt, the extra
bits should be proportional to the cost. usage: site_test.py <set dir> <out prefix>   ASCII only."""
import sys, glob, csv, collections, numpy as np
S, out = sys.argv[1], sys.argv[2]; AA = 'ACDEFGHIKLMNPQRSTVWY'; ix = {a: i for i, a in enumerate(AA)}; LN2 = np.log(2)
M = {r['id']: r for r in csv.DictReader(open(S + '/map.tsv'), delimiter='\t')}
C = {}
for f in sorted(glob.glob(S + '/score/*.npz')):
    Z = np.load(f); off = np.concatenate([[0], np.cumsum(Z['lens'])])
    for i, n in enumerate(Z['names']):
        a, b = off[i], off[i + 1]; w = Z['lp_wt'][a:b].astype(np.float32); nat = Z['nat'][a:b].astype(int)
        s = w - w[np.arange(b - a), nat][:, None]; C[str(n).split('.')[0]] = (-s.sum(1) / 19, Z['plddt'][a:b].astype(np.float32))
fam = collections.defaultdict(list)
for i, r in M.items(): fam[r['cog']].append(i)
A = {}
for c in fam:
    H, Q = [], []
    for l in open('%s/aln/%s.aln' % (S, c)):
        if l[0] == '>': H.append(l[1:].strip()); Q.append('')
        else: Q[-1] += l.strip()
    A[c] = (H, Q)
bg = {cl: np.zeros(20) for cl in ('hot', 'meso')}
for c, (H, Q) in A.items():
    for h, q in zip(H, Q):
        for ch in q:
            if ch in ix: bg[M[h]['cls']][ix[ch]] += 1
bg = {cl: v / v.sum() for cl, v in bg.items()}
R = []
for c, (H, Q) in A.items():
    nc = len(Q[0]); cost = {cl: np.full((len(H), nc), np.nan) for cl in bg}; cnt = {cl: np.zeros((nc, 21)) for cl in bg}
    for k, (h, q) in enumerate(zip(H, Q)):
        cl = M[h]['cls']; a = np.array([ix.get(ch, 20) for ch in q]); cnt[cl][np.arange(nc), a] += 1
        res = np.array([ch != '-' for ch in q])
        if h in C and res.sum() == len(C[h][0]): cost[cl][k, res] = C[h][0]
    keep = (cnt['hot'][:, 20] <= 4) & (cnt['meso'][:, 20] <= 4) & (cnt['hot'][:, :20].sum(1) >= 4) & (cnt['meso'][:, :20].sum(1) >= 4)
    v = {}
    for cl in bg:
        n = cnt[cl][:, :20]; m = np.maximum(n.sum(1, keepdims=True), 1); f = n / m
        kl = np.where(f > 0, f * np.log2(np.where(f > 0, f, 1) / bg[cl]), 0).sum(1)
        v[cl] = kl - ((n > 0).sum(1) - 1) / (2 * m[:, 0] * LN2)
        with np.errstate(all='ignore'): v['c' + cl] = np.nanmean(cost[cl], 0)
    for j in np.where(keep)[0]:
        if np.isfinite(v['chot'][j]) and np.isfinite(v['cmeso'][j]): R.append((v['hot'][j], v['meso'][j], v['chot'][j], v['cmeso'][j]))
R = np.array(R); d = R[:, 0] - R[:, 1]; cost = (R[:, 2] + R[:, 3]) / 2; dc = R[:, 2] - R[:, 3]
print('columns %d; extra bits per column %.4f; mean cost %.2f; cost hot - meso %.3f' % (len(R), d.mean(), cost.mean(), dc.mean()))
q = np.quantile(cost, np.linspace(0, 1, 11)); b = np.clip(np.searchsorted(q, cost, 'right') - 1, 0, 9)
print('cost decile: mean cost, KL meso, KL hot, extra bits (se), extra as share of KL meso')
with open(out + '.site.tsv', 'w') as fo:
    fo.write('decile\tcost\tKL_meso\tKL_hot\textra\tse\n')
    for k in range(10):
        m = b == k; t = (k, cost[m].mean(), R[m, 1].mean(), R[m, 0].mean(), d[m].mean(), d[m].std() / np.sqrt(m.sum()))
        fo.write('%d\t%.3f\t%.4f\t%.4f\t%.4f\t%.4f\n' % t); print('  %d  %.2f  %.3f  %.3f  %+.4f (%.4f)  %.1f%%' % (t + (100 * t[4] / t[2],)))
p = np.polyfit(cost, d, 1); rng = np.random.default_rng(1); bs = np.array([np.polyfit(cost[i], d[i], 1) for i in (rng.integers(0, len(d), len(d)) for _ in range(300))])
print('extra bits = %.4f [%.4f, %.4f] x cost + %.4f [%.4f, %.4f]' % (p[0], *np.percentile(bs[:, 0], [2.5, 97.5]), p[1], *np.percentile(bs[:, 1], [2.5, 97.5])))
print('share of the extra bits carried by the intercept: %.0f%%' % (100 * p[1] / d.mean()))
p2 = np.polyfit(R[:, 1], d, 1); print('against KL meso instead: slope %.4f intercept %.4f' % tuple(p2))
