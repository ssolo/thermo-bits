"""ProSST score against measured stability change (Tsuboyama 2023): score s = log p(mutant) - log p(native) at the site,
ddG = dG(mutant) - dG(wild type) in kcal/mol. usage: tsu_calib.py <set dir> <out prefix>   ASCII only."""
import sys, glob, csv, collections, numpy as np
S, out = sys.argv[1], sys.argv[2]; AA = 'ACDEFGHIKLMNPQRSTVWY'; ix = {a: i for i, a in enumerate(AA)}
C = {}
for f in sorted(glob.glob(S + '/score/*.npz')):
    Z = np.load(f); off = np.concatenate([[0], np.cumsum(Z['lens'])])
    for i, n in enumerate(Z['names']):
        a, b = off[i], off[i + 1]; w = Z['lp_wt'][a:b].astype(np.float64); nat = Z['nat'][a:b].astype(int)
        C[str(n).split('.')[0]] = (w - w[np.arange(b - a), nat][:, None], nat)
X = collections.defaultdict(list); bad = 0
for r in csv.DictReader(open(S + '/tsu.tsv'), delimiter='\t'):
    if r['id'] not in C: continue
    s, nat = C[r['id']]; j = int(r['mut'][1:-1]) - 1
    if j >= len(nat) or AA[nat[j]] != r['mut'][0]: bad += 1; continue
    try: d, g = float(r['ddG_ML']), float(r['dG_ML'])
    except ValueError: continue
    if np.isfinite(d): X[r['id']].append((s[j, ix[r['mut'][-1]]], d, g - d))
print('domains %d, substitutions %d, index mismatches %d' % (len(X), sum(map(len, X.values())), bad))
A = np.array([t for v in X.values() for t in v]); s, d, gw = A.T
def rank(x): return np.argsort(np.argsort(x))
print('ddG: mean %.2f sd %.2f median %.2f; share destabilising %.2f; score mean %.2f sd %.2f' % (d.mean(), d.std(), np.median(d), (d < 0).mean(), s.mean(), s.std()))
print('pooled: Pearson %.3f Spearman %.3f' % (np.corrcoef(s, d)[0, 1], np.corrcoef(rank(s), rank(d))[0, 1]))
for lab, m in (('all', np.ones(len(d), bool)), ('wild type dG 1.5 to 4 (inside the dynamic range)', (gw > 1.5) & (gw < 4))):
    p = np.polyfit(d[m], s[m], 1); q = np.polyfit(s[m], d[m], 1)
    print('%s, n %d: score = %.3f x ddG %+.3f; ddG = %.3f x score %+.3f; r %.3f; sd ratio %.3f score units per kcal/mol' % (lab, m.sum(), p[0], p[1], q[0], q[1], np.corrcoef(s[m], d[m])[0, 1], s[m].std() / d[m].std()))
R = []
for k, v in X.items():
    v = np.array(v)
    if len(v) < 200: continue
    r = np.corrcoef(v[:, 0], v[:, 1])[0, 1]; R.append((k, len(v), v[0, 2], r, np.polyfit(v[:, 1], v[:, 0], 1)[0], v[:, 0].std() / v[:, 1].std(), v[:, 1].mean(), v[:, 1].std()))
with open(out + '.domains.tsv', 'w') as fo:
    fo.write('id\tn\tdG_wt\tr\tslope_score_on_ddG\tsd_ratio\tddG_mean\tddG_sd\n')
    for t in R: fo.write('%s\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\t%.3f\n' % t)
Q = np.array([t[1:] for t in R])
for lab, c in (('r', 2), ('slope of score on ddG', 3), ('sd ratio', 4), ('ddG mean', 5), ('ddG sd', 6)):
    print('per domain %s: median %.3f [quartiles %.3f, %.3f]' % (lab, np.median(Q[:, c]), *np.percentile(Q[:, c], [25, 75])))
q = np.quantile(s, np.linspace(0, 1, 13)); b = np.clip(np.searchsorted(q, s, 'right') - 1, 0, 11)
print('score bin: mean score, mean ddG, sd ddG')
with open(out + '.bins.tsv', 'w') as fo:
    fo.write('score\tddG\tsd\tn\n')
    for k in range(12):
        m = b == k; fo.write('%.3f\t%.3f\t%.3f\t%d\n' % (s[m].mean(), d[m].mean(), d[m].std(), m.sum())); print('  %6.2f  %6.2f  %.2f' % (s[m].mean(), d[m].mean(), d[m].std()))
