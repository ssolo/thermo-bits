#!/usr/bin/env python3
"""Where a uniform steepening of site-wise selection would put the excess (the site relation, SI Eq. S9, per column) against where it is.
Per column, from rf2 --savecols with the variance (fit_LG_RED_tm_colsv_s*/part_*.tsv.cols.tsv; rate per class on RED):
the measured stationary excess Dpost_t - Dpost_m (bits) and Vpost_m = sum_k p_m(k|i) Var_{P_k}[ln(P_k/phi_m)] (nats^2),
so that SI Eq. S9 predicts eps * Vpost_m / ln 2 bits for the column. Averaged over draws per family and column, joined with
the contact numbers (structure/burial.tsv.gz), by quintile of contact number: the measured excess, the prediction per
unit eps, the prediction with the matched steepening (eps 0.010), and the prediction scaled to the measured total (the
shape of a uniform steepening); bootstrap over families. usage: burial_eq5.py '<cols glob>' <burial.tsv.gz>     ASCII only."""
import sys, glob, numpy as np, pandas as pd
fs = sorted(glob.glob(sys.argv[1])); B = pd.read_csv(sys.argv[2], sep='\t'); LN2 = np.log(2)
d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True)
d['stat'] = d.Dpost_t - d.Dpost_m; d['v'] = d.Vpost_m / LN2
d = d.groupby(['cog', 'col'])[['stat', 'v', 'Dpost_m']].mean().reset_index().merge(B[['cog', 'col', 'cn']], on=['cog', 'col'])
d = d[np.isfinite(d.cn)].copy(); d['q'] = pd.qcut(d.cn, 5, labels=False)
G = {c: g for c, g in d.groupby('cog')}; fam = list(G); rng = np.random.default_rng(1)
def summ(x):
    q = x.groupby('q')[['cn', 'stat', 'v', 'Dpost_m']].mean(); k = x.stat.sum() / x.v.sum()          # eps that gives the measured total
    return np.c_[q.stat.values, q.v.values, k * q.v.values, q.Dpost_m.values], k
pt, k0 = summ(d); bs = []; ks = []
for _ in range(500):
    x = pd.concat([G[c] for c in rng.choice(fam, len(fam))]); s_, k_ = summ(x); bs.append(s_); ks.append(k_)
bs = np.array(bs); lo, hi = np.percentile(bs, 2.5, 0), np.percentile(bs, 97.5, 0)
cn = d.groupby('q').cn.mean().values
print('columns %d, families %d (files %d)' % (len(d), d.cog.nunique(), len(fs)))
print('eps that puts the measured total into SI Eq. S9 with these profiles: %.4f (%.4f to %.4f)' % (k0, *np.percentile(ks, [2.5, 97.5])))
print('fifth  contact  measured excess          Eq.S9 per unit eps  uniform steepening, same total   eps 0.010   D_m per column')
for q in range(5):
    print('  %d    %5.1f    %+.4f (%+.4f to %+.4f)   %.3f                %+.4f (%+.4f to %+.4f)          %+.4f     %.3f' % (
        q + 1, cn[q], pt[q, 0], lo[q, 0], hi[q, 0], pt[q, 1], pt[q, 2], lo[q, 2], hi[q, 2], 0.010 * pt[q, 1], pt[q, 3]))
r = bs[:, 4, 0] - bs[:, 0, 0]; rp = bs[:, 4, 2] - bs[:, 0, 2]; dd = (bs[:, 4, 0] - bs[:, 0, 0]) - (bs[:, 4, 2] - bs[:, 0, 2])
print('buried minus exposed fifth: measured %+.4f (%+.4f to %+.4f); uniform steepening %+.4f (%+.4f to %+.4f); measured minus uniform %+.4f (%+.4f to %+.4f)' % (
    pt[4, 0] - pt[0, 0], *np.percentile(r, [2.5, 97.5]), pt[4, 2] - pt[0, 2], *np.percentile(rp, [2.5, 97.5]), (pt[4, 0] - pt[0, 0]) - (pt[4, 2] - pt[0, 2]), *np.percentile(dd, [2.5, 97.5])))
