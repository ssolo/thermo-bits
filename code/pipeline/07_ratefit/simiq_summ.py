#!/usr/bin/env python3
"""Summary of simiq.py: per setting, fitted minus realised difference in stationary information for rf2 (rate per
class, RED), IQ-TREE with the RED tree scaled, IQ-TREE with free branch lengths and the counts; slopes of fitted on
realised across families. usage: simiq_summ.py out2/simiq_s33001     ASCII only."""
import sys, glob, os, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore'); rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; b = [rng.choice(x, len(x)).mean() for _ in range(2000)]
    return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
d = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(os.path.join(sys.argv[1], 'part_*.tsv'))) if os.path.getsize(f) > 0])
print('%d families' % d.cog.nunique())
for s, q in d.groupby('setting'):
    print('  %-7s realised %s' % (s, mci(q.real_dD)))
    for k, lab in (('rf2_dD', 'rf2, rate per class'), ('iqred_dD', 'IQ-TREE, RED scaled'), ('iqfree_dD', 'IQ-TREE, free branches'), ('counts_dD', 'counts')):
        print('     %-24s fitted minus realised %s  slope %.2f' % (lab, mci(q[k] - q.real_dD), np.polyfit(q.real_dD, q[k], 1)[0] if len(q) > 2 else np.nan))
