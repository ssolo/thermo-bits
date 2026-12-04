#!/usr/bin/env python3
"""Excess per column against burial with the rate separated: per-column posterior stationary information of each class
from rf2 --savecols (fit_LG_RED_tm_cols_s*/part_*.tsv.cols.tsv; rate per class on RED), averaged over draws per family
and column, joined with the contact numbers of structure/burial.tsv.gz (AFDB models); quintiles of contact number;
mean difference thermophiles minus mesophiles per column with a bootstrap over families; also the difference in column
entropy of the same samples (counts). usage: burial_rate.py <cols dir glob> <burial.tsv.gz>     ASCII only."""
import sys, glob, numpy as np, pandas as pd
fs = sorted(glob.glob(sys.argv[1])); B = pd.read_csv(sys.argv[2], sep='\t')
d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True)
d['stat'] = d.Dpost_t - d.Dpost_m; d['ent'] = d.H_m - d.H_t
d = d.groupby(['cog', 'col'])[['stat', 'ent']].mean().reset_index().merge(B[['cog', 'col', 'cn']], on=['cog', 'col'])
d = d[np.isfinite(d.cn)].copy(); d['q'] = pd.qcut(d.cn, 5, labels=False)
G = {c: g for c, g in d.groupby('cog')}; fam = list(G); rng = np.random.default_rng(1)
pt = d.groupby('q')[['cn', 'stat', 'ent']].mean()
bs = np.array([pd.concat([G[c] for c in rng.choice(fam, len(fam))]).groupby('q')[['stat', 'ent']].mean().values for _ in range(500)])
lo, hi = np.percentile(bs, 2.5, axis=0), np.percentile(bs, 97.5, axis=0)
print('columns %d, families %d (files %d)' % (len(d), d.cog.nunique(), len(fs)))
for q in range(5):
    print('  quintile %d (contact number %.1f): stationary excess %+.4f (%+.4f to %+.4f) bits per column; entropy difference %+.4f (%+.4f to %+.4f)' % (
        q + 1, pt.cn[q], pt.stat[q], lo[q, 0], hi[q, 0], pt.ent[q], lo[q, 1], hi[q, 1]))
db = bs[:, 4, 0] - bs[:, 0, 0]
print('  buried minus exposed fifth: stationary %+.4f (%+.4f to %+.4f)' % (pt.stat[4] - pt.stat[0], *np.percentile(db, [2.5, 97.5])))
