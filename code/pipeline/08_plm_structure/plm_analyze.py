#!/usr/bin/env python3
"""Thermophile against mesophile from ProSST scores of OmegaFold models.
usage: plm_analyze.py <set dir with map.tsv, aln/, score/*.npz> <out prefix>
Per protein (bits, natural log-probabilities converted):
  I_seq     sum over sites of log2 p(native | rest of sequence, own structure) / q(native), q = background of its class
  I_shuf    the same with the structure tokens permuted; I_str = I_seq - I_shuf is what the structure adds
  h, v      minus the mean, and the variance, of the score of all 19 L substitutions, log p(mutant) - log p(native)
  conf      mean OmegaFold confidence
Per family the mean over the thermophile sequences minus the mean over the mesophile ones; medians over families.
Effective temperature: substitutions seen between two sequences of the same class and family (aligned, both residues
present, different) are scored in the first sequence; the proposal is all 19 alternatives at the same sites. The tilt k
solves <s>_proposal tilted by exp(k s) = <s>_seen; 1 / k is the effective temperature in score units and
k <s>_seen - log Z(k) the information per substituted site. ASCII only."""
import sys, glob, csv, collections, numpy as np
MINN = int(sys.argv[3]) if len(sys.argv) > 3 else 4; S, out = sys.argv[1], sys.argv[2]; AA = 'ACDEFGHIKLMNPQRSTVWY'; LN2 = np.log(2)
M = {r['id']: r for r in csv.DictReader(open(S + '/map.tsv'), delimiter='\t')}
P = {}
for f in sorted(glob.glob(S + '/score/*.npz')):
    Z = np.load(f); off = np.concatenate([[0], np.cumsum(Z['lens'])])
    for i, n in enumerate(Z['names']):
        a, b = off[i], off[i + 1]; n = str(n).split('.')[0]
        P[n] = dict(nat=Z['nat'][a:b].astype(int), wt=Z['lp_wt'][a:b].astype(np.float32), mk=Z['lp_mask'][a:b].astype(np.float32),
                    sh=Z['lp_shuf'][a:b].astype(np.float32), conf=float(Z['plddt'][a:b].mean()))
bg = {c: np.zeros(20) for c in ('hot', 'meso')}
for n, p in P.items(): bg[M[n]['cls']] += np.bincount(p['nat'], minlength=20)
LQ = {c: np.log(bg[c] / bg[c].sum()) for c in bg}
rows = []
for n, p in P.items():
    L = len(p['nat']); ar = np.arange(L); c = M[n]['cls']; q = LQ[c][p['nat']]
    s = p['wt'] - p['wt'][ar, p['nat']][:, None]; mask = np.ones((L, 20), bool); mask[ar, p['nat']] = False
    p['s'] = s
    rows.append(dict(id=n, cog=M[n]['cog'], cls=c, ogt=float(M[n]['ogt']), L=L, conf=p['conf'],
                     I_seq=float((p['mk'][ar, p['nat']] - q).sum() / LN2), I_shuf=float((p['sh'][ar, p['nat']] - q).sum() / LN2),
                     nll_wt=float(-p['wt'][ar, p['nat']].mean()), h=float(-s[mask].mean()), v=float(s[mask].var()),
                     acc=float((p['mk'].argmax(1) == p['nat']).mean()), acc_shuf=float((p['sh'].argmax(1) == p['nat']).mean())))
for r in rows: r['I_str'] = r['I_seq'] - r['I_shuf']
keys = ['L', 'conf', 'I_seq', 'I_shuf', 'I_str', 'nll_wt', 'h', 'v', 'acc', 'acc_shuf', 'ogt']
with open(out + '.proteins.tsv', 'w') as fo:
    fo.write('\t'.join(['id', 'cog', 'cls'] + keys) + '\n')
    for r in rows: fo.write('\t'.join([r['id'], r['cog'], r['cls']] + ['%.4f' % r[k] for k in keys]) + '\n')
F = collections.defaultdict(lambda: collections.defaultdict(list))
for r in rows: F[r['cog']][r['cls']].append(r)
fam = [c for c in F if len(F[c]['hot']) >= MINN and len(F[c]['meso']) >= MINN]
rng = np.random.default_rng(1)
print('proteins %d, families with at least 4 + 4: %d' % (len(rows), len(fam)))
print('%-9s %9s %9s   %s' % ('quantity', 'hot', 'meso', 'difference per family, median [95% interval], share positive'))
for k in keys:
    hm = np.array([[np.mean([r[k] for r in F[c][cl]]) for cl in ('hot', 'meso')] for c in fam]); d = hm[:, 0] - hm[:, 1]
    b = [np.median(rng.choice(d, len(d))) for _ in range(2000)]
    print('%-9s %9.3f %9.3f   %+.3f [%+.3f, %+.3f]  %.0f%%' % (k, np.median(hm[:, 0]), np.median(hm[:, 1]), np.median(d), np.percentile(b, 2.5), np.percentile(b, 97.5), 100 * (d > 0).mean()))
# effective temperature from substitutions between sequences of the same class
def read(fn):
    H, Q = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip()); Q.append('')
        else: Q[-1] += l.strip()
    return H, Q
seen = {c: [] for c in bg}; prop = {c: [] for c in bg}; perfam = []
for c in fam:
    H, Q = read('%s/aln/%s.aln' % (S, c)); pf = {}
    for cl in bg:
        ids = [h for h in H if h in P and M[h]['cls'] == cl]; a_s, a_p = [], []
        for x in ids:
            qx = Q[H.index(x)]; pos = np.cumsum([ch != '-' for ch in qx]) - 1
            for y in ids:
                if y == x: continue
                qy = Q[H.index(y)]
                for j in range(len(qx)):
                    if qx[j] != '-' and qy[j] in AA and qx[j] in AA and qy[j] != qx[j]:
                        sr = P[x]['s'][pos[j]]; a_s.append(sr[AA.index(qy[j])]); a_p.append(np.delete(sr, AA.index(qx[j])))
        if a_s: seen[cl].append(np.array(a_s)); prop[cl].append(np.concatenate(a_p)); pf[cl] = (np.array(a_s), np.concatenate(a_p))
    if len(pf) == 2: perfam.append(pf)
def tilt(s, p):
    lo, hi = 0.0, 20.0; t = s.mean()
    for _ in range(60):
        k = (lo + hi) / 2; w = np.exp(k * (p - p.max())); m = (w * p).sum() / w.sum()
        if m < t: lo = k
        else: hi = k
    w = np.exp(k * p); return k, (k * t - np.log(w.mean())) / LN2
print('substitutions between sequences of the same class, scored in the first sequence')
for cl in bg:
    s, p = np.concatenate(seen[cl]), np.concatenate(prop[cl]); k, info = tilt(s, p)
    ed = np.linspace(-14, 4, 37); ha = np.histogram(s, ed)[0]; hp = np.histogram(p, ed)[0]; mid = (ed[1:] + ed[:-1]) / 2
    ok = (ha >= 50) & (hp >= 50); lr = np.log(ha[ok] / ha.sum()) - np.log(hp[ok] / hp.sum()); x = mid[ok]
    wgt = np.sqrt(ha[ok]); c2 = np.polyfit(x, lr, 2, w=wgt); c1 = np.polyfit(x, lr, 1, w=wgt)
    neg = x <= 0; cn = np.polyfit(x[neg], lr[neg], 1, w=wgt[neg])
    with open('%s.logratio.%s.tsv' % (out, cl), 'w') as fo:
        fo.write('s\tn_seen\tn_prop\tlogratio\n'); [fo.write('%.2f\t%d\t%d\t%.4f\n' % t) for t in zip(x, ha[ok], hp[ok], lr)]
    print('  %-5s log ratio seen / proposed against score: slope %.3f (all bins), %.3f (score <= 0), quadratic term %.4f' % (cl, c1[0], cn[0], c2[0]))
    print('  %-5s seen %d  mean score seen %.3f, proposed %.3f, variance proposed %.3f  tilt k %.3f  1/k %.3f  bits per substituted site %.3f' % (cl, len(s), s.mean(), p.mean(), p.var(), k, 1 / k, info))
d = np.array([[tilt(*pf[cl])[0] for cl in ('hot', 'meso')] for pf in perfam]); dd = d[:, 0] - d[:, 1]
b = [np.median(rng.choice(dd, len(dd))) for _ in range(2000)]
print('  tilt per family: hot %.3f meso %.3f, difference %+.3f [%+.3f, %+.3f], %.0f%% positive (%d families)' % (np.median(d[:, 0]), np.median(d[:, 1]), np.median(dd), np.percentile(b, 2.5), np.percentile(b, 97.5), 100 * (dd > 0).mean(), len(dd)))
