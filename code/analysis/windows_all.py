#!/usr/bin/env python3
"""Windows of growth temperature, every estimator on the same alignments (SI table and figure): counts, free branch
lengths (IQ-TREE), a rate per class on RED (our model; IQ-TREE with the RED tree scaled), marker branch lengths, and
the three rate ratios (markers per RED, rate per class on RED, free tree length per RED). Family means over the
draws of analysis/win_src.py (eight on Deigo by default; WINDOWS_SRC=mac2 for the two of 3 Dec), mean over families, 95% bootstrap over families. Writes analysis/windows_all.json. Reads only. ASCII only.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/windows_all.py > analysis/windows_all.txt"""
import glob, os, sys, json, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); rng = np.random.default_rng(2)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
sys.path.insert(0, HERE); import win_src
WN = ["50_55", "55_60", "60_65", "65_70", "70_200"]
print('source %s, draws %s' % (win_src.SRC, ' '.join(str(v) for v in win_src.SEEDS)))
def ci(x, B_=4000):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; bs = [np.mean(x[rng.integers(0, len(x), len(x))]) for _ in range(B_)]
    return [float(np.mean(x))] + [float(v) for v in np.percentile(bs, [2.5, 97.5])] + [int(len(x))]
out = {}
for w in WN:
    d = win_src.raw(w).copy()
    d = d[np.isfinite(d.iqfree_D_t - d.iqfree_D_m) & np.isfinite(np.log(d.iqfree_len_t / d.iqfree_len_m))]
    q = {'counts': d.counts_t - d.counts_m, 'free': d.iqfree_D_t - d.iqfree_D_m, 'red': d.red_D_t - d.red_D_m,
         'sub': d.sub_D_t - d.sub_D_m, 'iqred': d.iqred_D_t - d.iqred_D_m,
         'l_markers': np.log((d.tsub_t / d.tred_t) / (d.tsub_m / d.tred_m)), 'l_red': np.log(d.red_mu_t / d.red_mu_m),
         'l_free': np.log(d.iqfree_len_t / d.iqfree_len_m) - np.log(d.tred_t / d.tred_m), 'l_sub': np.log(d.sub_mu_t / d.sub_mu_m)}
    o = {}
    for k, v in q.items():
        s = pd.Series(np.asarray(v, float), index=d.cog.values); s = s[np.isfinite(s)].groupby(level=0).mean(); o[k] = ci(s.values)
    out[w] = o
    print(w, ' '.join('%s %+.2f (%+.2f to %+.2f; %d)' % ((k,) + tuple(o[k])) if not k.startswith('l_') else '%s %.3f (%.3f to %.3f; %d)' % ((k,) + tuple(np.exp(o[k][:3])) + (o[k][3],)) for k in o))
json.dump(out, open(os.environ.get('WINDOWS_ALL_JSON', paths.ANALYSIS + '/windows_all.json'), 'w'), indent=1)
