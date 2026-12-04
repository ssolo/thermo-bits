"""Summary of robust_cols.py output: column means per class over families, differences with bootstrap over families.
usage: robust_summ.py res.tsv [res.tsv ...]"""
import sys, numpy as np, collections
rng = np.random.default_rng(1); V = ['r', 'rn', 'd', 'dn', 'b', 'bn', 'KL']
for f in sys.argv[1:]:
    L = [l.rstrip('\n').split('\t') for l in open(f)][1:]
    fam = sorted(set(r[0] for r in L)); fi = {c: i for i, c in enumerate(fam)}; K = max(int(r[3]) for r in L)
    n = np.zeros((len(fam), 3, K + 1)); s = np.zeros((len(fam), 3, K + 1, 7)); ci = {'hot': 0, 'meso': 1, 'meso2': 2}
    for r in L:
        i, c, k = fi[r[0]], ci[r[2]], int(r[3]); n[i, c, k] = float(r[4]); s[i, c, k] = float(r[4]) * np.array([float(x) for x in r[5:]])
    print('==', f, 'families', len(fam))
    def stat(idx, ks, fn):
        return fn(n[idx][:, :, ks].sum((0, 2)), s[idx][:, :, ks].sum((0, 2)))
    def line(lab, ks, fn, fmt='%.4f'):
        x = stat(np.arange(len(fam)), ks, fn); bs = np.array([stat(rng.integers(0, len(fam), len(fam)), ks, fn) for _ in range(500)])
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
        print('  %-44s' % lab + ' | '.join((fmt + ' (' + fmt + ' to ' + fmt + ')') % (a, b, c) for a, b, c in zip(x, lo, hi)))
    allk = list(range(1, K + 1)); var = list(range(2, K + 1))
    print('  columns: A, B, then differences A - B and B - B2 (control)')
    for v, lab in ((0, 'accepted share r'), (6, 'information KL (bits)')):
        line(lab + ', all columns: A, B', allk, lambda N, S: S[:2, v] / N[:2]); line(lab + ': A-B, B-B2', allk, lambda N, S: np.array([S[0, v] / N[0] - S[1, v] / N[1], S[1, v] / N[1] - S[2, v] / N[2]]))
    print('  share of columns by k (A | B):', ' '.join('%d:%.3f|%.3f' % (k, n[:, 0, k].sum() / n[:, 0].sum(), n[:, 1, k].sum() / n[:, 1].sum()) for k in allk))
    for a, b, lab in ((0, 1, 'r minus null (same counts, random residues)'), (2, 3, 'nucleotide distance d minus null'), (4, 5, 'BLOSUM62 b minus null')):
        ks = allk if a == 0 else var
        line(lab + ': A, B', ks, lambda N, S: (S[:2, a] - S[:2, b]) / N[:2])
        line('   difference A-B, B-B2', ks, lambda N, S: np.array([(S[0, a] - S[0, b]) / N[0] - (S[1, a] - S[1, b]) / N[1], (S[1, a] - S[1, b]) / N[1] - (S[2, a] - S[2, b]) / N[2]]))
    for k in range(2, min(K, 6) + 1):
        line('k=%d: r A-B, B-B2' % k, [k], lambda N, S: np.array([S[0, 0] / N[0] - S[1, 0] / N[1], S[1, 0] / N[1] - S[2, 0] / N[2]]))
        line('k=%d: r, null r in B' % k, [k], lambda N, S: np.array([S[1, 0] / N[1], S[1, 1] / N[1]]))
        line('k=%d: d A-B, B-B2' % k, [k], lambda N, S: np.array([S[0, 2] / N[0] - S[1, 2] / N[1], S[1, 2] / N[1] - S[2, 2] / N[2]]))
        line('k=%d: b A-B, B-B2' % k, [k], lambda N, S: np.array([S[0, 4] / N[0] - S[1, 4] / N[1], S[1, 4] / N[1] - S[2, 4] / N[2]]), '%.3f')
        line('k=%d: KL A-B, B-B2' % k, [k], lambda N, S: np.array([S[0, 6] / N[0] - S[1, 6] / N[1], S[1, 6] / N[1] - S[2, 6] / N[2]]))
