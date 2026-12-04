#!/usr/bin/env python3
"""Thermophiles against mesophiles of the same band of relative marker rate, paired by family with the main design:
for the families of each band, the excess with every fit in the band (axisR_s7401/8401_r<band>_o4) and in the main
design (axisR_s7101/8101/9101) on the same families, means over families with 95% bootstrap intervals; and, from the
replays (out2/replay/<design>_s<seed>.tsv, axis_replay.py), the mean relative marker rate of the drawn genomes per class.
usage: band_pairs.py <out2 local copy>     ASCII only."""
import sys, os, glob, numpy as np, pandas as pd
root = sys.argv[1]; rng = np.random.default_rng(1)
def tab(prefix, seeds):
    fs = [f for s in seeds for f in glob.glob(os.path.join(root, prefix + s, 'part_*.tsv')) if os.path.getsize(f) > 0]
    return pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True)
def per(d, key):
    x = d['counts_t'] - d['counts_m'] if key == 'counts' else d[key + '_D_t'] - d[key + '_D_m']
    return pd.Series(x.values, index=d.cog.values).groupby(level=0).mean()
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; b = [rng.choice(x, len(x)).mean() for _ in range(2000)]
    return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
M = tab('axisR_s', ['7101', '8101', '9101'])
for band in ('mid', 'fast', 'slow'):
    B = tab('axisR_s', ['7401_r%s_o4' % band, '8401_r%s_o4' % band])
    print('== %s band: %d families, %d family draws, median n %d' % (band, B.cog.nunique(), len(B), B.n.median()))
    for key, lab in (('counts', 'counts'), ('red', 'rate per class, RED'), ('sub', 'marker branch lengths'), ('iqred', 'IQ-TREE, RED scaled'), ('iqfree', 'free branch lengths')):
        b = per(B, key); m = per(M, key); j = pd.concat([b, m], axis=1, keys=['b', 'm']).dropna()
        print('  %-22s band %s | same %d families in the main design %s | band minus main %s' % (lab, mci(b), len(j), mci(j.m), mci(j.b - j.m)))
    lr = np.log2(B.red_mu_t / B.red_mu_m); print('  log2 rate ratio on RED (rf2) %s' % mci(lr.groupby(B.cog).mean()))
for des in ('rmid', 'rfast', 'main'):
    fs = glob.glob(os.path.join(root, 'replay', '%s_s*.tsv' % des))
    if not fs: continue
    R = pd.concat([pd.read_csv(f, sep='\t') for f in fs])
    print('replay %-5s: %d family draws; mean relative marker rate of the drawn genomes, thermophiles %+.3f, mesophiles %+.3f (median over families %+.3f, %+.3f); growth temperature %.1f and %.1f C' % (
        des, len(R), R.rate_t.mean(), R.rate_m.mean(), R.rate_t.median(), R.rate_m.median(), R.ogt_t.mean(), R.ogt_m.mean()))
