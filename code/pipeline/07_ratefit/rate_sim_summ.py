#!/usr/bin/env python3
"""Summary of rate_sim.py (SI Table S15): per setting, the geometric mean over families of the ratio of the fitted rates
(rf2, rate per class on RED) and of the ratio of the tree lengths fitted by IQ-TREE with free branch lengths,
thermophiles over mesophiles, with 95% bootstrap intervals over families; for the setting with a rate difference
and the profiles, the ratio of tree lengths by thirds of the simulated branch length of the mesophile sample.
usage: rate_sim_summ.py <dir with part_*.tsv>     ASCII only."""
import sys, glob, os, numpy as np, pandas as pd
rng = np.random.default_rng(1)
def gci(x):
    x = np.log(np.asarray(x, float)); x = x[np.isfinite(x)]; b = [rng.choice(x, len(x)).mean() for _ in range(2000)]
    return '%.2f (%.2f to %.2f)' % (np.exp(x.mean()), *np.exp(np.percentile(b, [2.5, 97.5])))
d = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(os.path.join(sys.argv[1], 'part_*.tsv'))) if os.path.getsize(f) > 0])
d = d[(d.free_len_t > 0) & (d.free_len_m > 0)]
print('%d families' % d.cog.nunique())
for s in ('rate', 'both', 'profile'):
    q = d[d.setting == s]
    print('%-8s fam %3d | simulated ratio %.2f | fitted rate ratio %s | ratio of tree lengths, free branch lengths %s' % (s, len(q), q.true_ratio.iloc[0], gci(q.rf2_ratio), gci(q.free_len_t / q.free_len_m)))
q = d[d.setting == 'both'].copy(); q['bl'] = q.true_len_m / (2 * q.n - 3); q = q.sort_values('bl', kind='stable')
for j, ix in enumerate(np.array_split(np.arange(len(q)), 3)):
    part = q.iloc[ix]
    print('both, third %d of branch length: median %.2f substitutions per site and branch, ratio of tree lengths %s (%d families)' % (j + 1, part.bl.median(), gci(part.free_len_t / part.free_len_m), len(part)))
