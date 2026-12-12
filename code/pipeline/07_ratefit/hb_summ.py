#!/usr/bin/env python3
"""Summary of hbsim.py: per setting, fitted minus realised difference for the three estimators, the fitted log2 rate
ratio against the true mutation-rate ratio, and the slope of fitted on realised across families.
usage: hb_summ.py out2/hbsim_e0.04_s31001 [more dirs]     ASCII only."""
import sys, glob, os, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; b = [rng.choice(x, len(x)).mean() for _ in range(2000)]
    return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
for dr in sys.argv[1:]:
    fs = [f for f in sorted(glob.glob(os.path.join(dr, 'part_*.tsv'))) if os.path.getsize(f) > 0]
    if not fs: print(dr, 'no output'); continue
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs])
    print('== %s: %d families' % (os.path.basename(dr), d.cog.nunique()))
    for s, q in d.groupby('setting'):
        print('  %-5s realised %s | fitted-realised: rate per class %s, one rate %s, counts %s | log2 rate fit %+.2f (true %+.2f) | slope %.2f' % (
            s, mci(q.real_dD), mci(q.fit_dD - q.real_dD), mci(q.one_dD - q.real_dD), mci(q.counts_dD - q.real_dD), q.fit_lr.mean(), np.log2(q.true_mu_ratio).mean(),
            np.polyfit(q.real_dD, q.fit_dD, 1)[0] if len(q) > 2 else np.nan))
        if 'iqfree_dD' in q and q.iqfree_dD.notna().any(): print('        free branch lengths (IQ-TREE): fitted-realised %s, slope %.2f' % (mci(q.iqfree_dD - q.real_dD), np.polyfit(q.real_dD[q.iqfree_dD.notna()], q.iqfree_dD.dropna(), 1)[0]))
