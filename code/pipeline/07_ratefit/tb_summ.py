#!/usr/bin/env python3
"""Thermophiles of one band of growth temperature against mesophiles (run_tb_mac.sh; axis.sbatch with a temperature
window on Deigo): excess in bits per domain per band, mean over families of the mean over draws, 95% bootstrap over
families; also restricted to the families present in every band of a resolution. usage: tb_summ.py <out dir>  ASCII only."""
import sys, glob, os, numpy as np, pandas as pd
rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 3: return 'n=%d' % len(x)
    b = [rng.choice(x, len(x)).mean() for _ in range(4000)]; return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
A = {}
for b in ("50_60", "60_70", "70_200", "50_55", "55_60", "60_65", "65_70"):
    fs = [f for f in glob.glob(os.path.join(sys.argv[1], 'axisR_s*_o4_t' + b, 'part_*.tsv')) if os.path.getsize(f) > 0]
    if not fs: continue
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); d = d[d.cog.notna()]
    for k in ('counts', 'red', 'iqfree'): d['dD_' + k] = d[k + ('_t' if k == 'counts' else '_D_t')] - d[k + ('_m' if k == 'counts' else '_D_m')]
    d['lr'] = np.log2(d.iqfree_len_t / d.iqfree_len_m)
    p = d.groupby('cog')[['dD_counts', 'dD_red', 'dD_iqfree', 'n', 'nphyla', 'L', 'lr']].mean(); A[b] = p
    print('T %-7s families %3d n per class %.1f phyla %.1f | counts %s | rate per class, RED %s | IQ-TREE free %s | log2 tree length t/m %+.2f' % (
        b, len(p), p.n.mean(), p.nphyla.mean(), mci(p.dD_counts), mci(p.dD_red), mci(p.dD_iqfree), p.lr.mean()))
for res in (("50_60", "60_70", "70_200"), ("50_55", "55_60", "60_65", "65_70", "70_200"), ("50_60", "60_70"), ("50_55", "55_60", "60_65", "65_70")):
    if not all(b in A for b in res): continue
    c = set.intersection(*[set(A[b].dropna(subset=['dD_iqfree']).index) for b in res])
    print('same %d families in %s: ' % (len(c), ' '.join(res)) + ' | '.join('IQ free %s, RED %s' % (mci(A[b].loc[list(c)].dD_iqfree), mci(A[b].loc[list(c)].dD_red)) for b in res))
