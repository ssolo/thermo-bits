"""Excess information per alignment column against burial, split into the entropy part and the background term:
D_KL(psi||phi) = -H(psi) - sum_a psi(a) log2 phi(a). Columns of structure/percol_hot60_n16.cols.tsv.gz (n = 16, mean of
200 draws) joined with the contact numbers of structure/burial.tsv.gz (AFDB models); quintiles of contact number;
95% bootstrap intervals over families. usage: burial_split.py [out.tsv, default results/analysis/burial_split.tsv]     ASCII only."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(paths.ANALYSIS, 'burial_split.tsv')
B = pd.read_csv(paths.STRUCTURE + '/burial.tsv.gz', sep='\t'); C = pd.read_csv(paths.STRUCTURE + '/percol_hot60_n16.cols.tsv.gz', sep='\t')
d = C.merge(B, on=['cog', 'col']); d = d[np.isfinite(d.cn)].copy()
d['total'] = d.KL_hot - d.KL_meso; d['entropy'] = d.H_meso - d.H_hot; d['background'] = d.total - d.entropy
d['q'] = pd.qcut(d.cn, 5, labels=False); G = {c: g for c, g in d.groupby('cog')}; fams = list(G); rng = np.random.default_rng(1)
K = ['total', 'entropy', 'background']
point = d.groupby('q')[K + ['cn']].mean()
boots = []
for _ in range(1000):
    s = pd.concat([G[c] for c in rng.choice(fams, len(fams))]); boots.append(s.groupby('q')[K].mean().values)
boots = np.array(boots); lo = np.percentile(boots, 2.5, axis=0); hi = np.percentile(boots, 97.5, axis=0)
with open(out, 'w') as f:
    f.write('quintile\tcn\t' + '\t'.join('%s\t%s_lo\t%s_hi' % (k, k, k) for k in K) + '\tcolumns\n')
    for q in range(5):
        f.write('%d\t%.2f\t' % (q + 1, point.cn[q]) + '\t'.join('%.4f\t%.4f\t%.4f' % (point[k][q], lo[q, j], hi[q, j]) for j, k in enumerate(K)) + '\t%d\n' % (d.q == q).sum())
print('columns %d families %d' % (len(d), d.cog.nunique()))
