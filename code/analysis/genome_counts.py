"""Genomes of the set by predicted growth temperature, and the genomes and phyla drawn in the windows (SI sections S1 and S4).
Sources: streamlined/genomes.tsv (acc, ogt, domain, phylum, ...), the draws and fits of analysis/win_src.py (family, class t/m, genome).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/genome_counts.py > analysis/genome_counts.txt      ASCII only."""
import os, sys, json
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
sys.path.insert(0, HERE); import win_src
g = pd.read_csv(paths.GENOMES, sep='\t'); b = g[g.domain == 'Bacteria'].copy()
b['t1'] = b.ogt.map(lambda x: float('%.1f' % x))   # classes as the sampler draws them (ratefit/rf2.py candidates): temperatures with one decimal, as in the alignment
                                                   # headers; thermophiles of a window lo <= t < hi, mesophiles 20 <= t <= 40 (40.05 below); means from the table values
print('genomes %d, bacterial %d, with a predicted growth temperature %d (min %.1f, max %.1f C)' % (len(g), len(b), int(b.ogt.notna().sum()), b.ogt.min(), b.ogt.max()))
E = [-1e9, 20, 30, 35, 40.05, 50, 52.5, 55, 60, 65, 70, 1e9]; BINS = []
for lo, hi in zip(E[:-1], E[1:]):
    s = b[(b.t1 >= lo) & (b.t1 < hi)]; BINS.append(dict(lo=float(lo), hi=float(hi), n=int(len(s)), phyla=int(s.phylum.nunique()))); print('   %6s to %6s C: %6d genomes, %3d phyla' % (('%g' % lo) if lo > -1e8 else 'below', ('%g' % hi) if hi < 1e8 else 'above', len(s), s.phylum.nunique()))
POOLS = {}
for nm, lo, hi in (('mesophile pool, 20 to 40 C', 20, 40.05), ('50 C and above', 50, 1e9), ('60 C and above', 60, 1e9), ('60 to 65 C', 60, 65)):
    s = b[(b.t1 >= lo) & (b.t1 < hi)]; print('%s: %d genomes, %d phyla, mean %.2f C' % (nm, len(s), s.phylum.nunique(), s.ogt.mean())); POOLS[nm] = dict(n=int(len(s)), phyla=int(s.phylum.nunique()), T=float(s.ogt.mean()))
ph = dict(zip(g.acc, g.phylum)); T = dict(zip(g.acc, g.ogt)); K = ['50_55', '55_60', '60_65', '65_70', '70_200']; allt, allm = set(), set(); OUT = dict(windows={}, pools={}, bins=BINS)
print()
print('source %s, draws %s (family-draws fitted only)' % (win_src.SRC, ' '.join(str(v) for v in win_src.SEEDS)))
print('window: thermophile genomes drawn (distinct, all draws), their phyla, mean T | mesophile genomes drawn, their phyla, mean T | phyla of either class')
for k in K:
    d = win_src.draws(k).rename(columns={'cls': 'cl'}); r = win_src.raw(k); r = r[np.isfinite(r.iqfree_D_t - r.iqfree_D_m) & np.isfinite(np.log(r.iqfree_len_t / r.iqfree_len_m))]
    d = d[pd.MultiIndex.from_frame(d[['seed', 'cog']]).isin(pd.MultiIndex.from_frame(r[['seed', 'cog']].astype({'seed': int})))]   # the family-draws fitted
    t = set(d.acc[d.cl == 't']); m = set(d.acc[d.cl == 'm']); allt |= t; allm |= m
    pt = {ph[a] for a in t}; pm = {ph[a] for a in m}
    OUT['windows'][k] = dict(t=len(t), pt=len(pt), Tt=float(np.mean([T[a] for a in t])), m=len(m), pm=len(pm), Tm=float(np.mean([T[a] for a in m])), phyla=len(pt | pm), fam=int(d.cog.nunique()),
                             pool=int(((b.t1 >= float(k.split('_')[0])) & (b.t1 < float(k.split('_')[1]))).sum()))
    print('   %-7s %5d %3d %.2f | %6d %3d %.2f | %3d   (families %d)' % (k, len(t), len(pt), np.mean([T[a] for a in t]), len(m), len(pm), np.mean([T[a] for a in m]), len(pt | pm), d.cog.nunique()))
print('all windows: thermophile genomes %d, mesophile genomes %d, phyla of the thermophiles %d, of the mesophiles %d, of either %d'
      % (len(allt), len(allm), len({ph[a] for a in allt}), len({ph[a] for a in allm}), len({ph[a] for a in allt | allm})))
OUT['pools'] = POOLS; OUT['all'] = dict(t=len(allt), m=len(allm), pt=len({ph[a] for a in allt}), pm=len({ph[a] for a in allm}), phyla=len({ph[a] for a in allt | allm}))
OUT['set'] = dict(genomes=int(len(g)), bacterial=int(len(b)), with_T=int(b.ogt.notna().sum()), Tmin=float(b.ogt.min()), Tmax=float(b.ogt.max())); OUT['source'] = win_src.SRC; OUT['seeds'] = [int(v) for v in win_src.SEEDS]
json.dump(OUT, open(os.path.join(paths.ANALYSIS, 'genome_counts.json'), 'w'), indent=1)
