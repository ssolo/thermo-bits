#!/usr/bin/env python3
"""Window rows of the SI table of rates (tab:rates): geometric mean over families of the ratio thermophiles over mesophiles of
the RED spanned, the marker tree length, the rate per class on RED and the free tree length (each family averaged over its
draws, 95% bootstrap over families). Draws of analysis/win_src.py (eight on Deigo by default; WINDOWS_SRC=mac2 for the two of
3 Dec). Writes tables/tab_rates_windows.tex and results/analysis/tab_rates.json. Reads only. ASCII only.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): /usr/bin/python3 analysis/tab_rates.py > analysis/tab_rates.txt"""
import os, sys, json, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); rng = np.random.default_rng(5)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths; sys.path.insert(0, HERE); import win_src
WN = ["50_55", "55_60", "60_65", "65_70", "70_200"]; NM = ['50 to 55\\,$^\\circ$C', '55 to 60\\,$^\\circ$C', '60 to 65\\,$^\\circ$C', '65 to 70\\,$^\\circ$C', '70\\,$^\\circ$C and above']
print('source %s, draws %s' % (win_src.SRC, ' '.join(str(v) for v in win_src.SEEDS)))
def ci(x, B_=4000):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; bs = [np.mean(x[rng.integers(0, len(x), len(x))]) for _ in range(B_)]
    return [float(np.exp(np.mean(x)))] + [float(np.exp(v)) for v in np.percentile(bs, [2.5, 97.5])] + [int(len(x))]
def iv(v): return '%.2f (%.2f to %.2f)' % tuple(v[:3])
OUT = {}; rows = []
J = json.load(open(os.path.join(paths.ANALYSIS, 'windows.json'))); A = json.load(open(os.path.join(paths.ANALYSIS, 'windows_all.json')))
for w, nm in zip(WN, NM):
    d = win_src.raw(w).copy()
    d = d[np.isfinite(d.iqfree_D_t - d.iqfree_D_m) & np.isfinite(np.log(d.iqfree_len_t / d.iqfree_len_m))]
    q = {'red': np.log(d.tred_t / d.tred_m), 'markers': np.log(d.tsub_t / d.tsub_m), 'rate': np.log(d.red_mu_t / d.red_mu_m), 'free': np.log(d.iqfree_len_t / d.iqfree_len_m)}
    o = {}
    for k, v in q.items():
        s = pd.Series(np.asarray(v, float), index=d.cog.values); s = s[np.isfinite(s)].groupby(level=0).mean(); o[k] = ci(s.values)
    if win_src.SRC == 'deigo8':                      # the same values as in tab:winrates and tab:winexcess (one bootstrap per quantity in the SI)
        i = WN.index(w); o['rate'] = [float(np.exp(v)) for v in A[w]['l_red'][:3]] + [A[w]['l_red'][3]]; o['free'] = list(J['windows'][i]['len_ratio'][:3]) + [J['windows'][i]['fam']]
    OUT[w] = o; fam = d.cog.nunique()
    rows.append('%s & %d & %.2f & %s & %s & %s\\\\' % (nm, fam, o['red'][0], iv(o['markers']), iv(o['rate']), iv(o['free'])))
    print(rows[-1])
if win_src.SRC == 'deigo8':
    open(os.path.join(paths.TABLES, 'tab_rates_windows.tex'), 'w').write('\n'.join(rows) + '\n'); json.dump(OUT, open(os.path.join(paths.ANALYSIS, 'tab_rates.json'), 'w'), indent=1)
