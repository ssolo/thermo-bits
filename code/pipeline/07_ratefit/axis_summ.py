#!/usr/bin/env python3
"""Summary of the time axis test (axis.py output, out2/axis_s<seed>/part_*.tsv): per family the mean over draws of
the difference thermophiles minus mesophiles in stationary information under every fit (rf2 with a rate per class
on the chronogram, RED and bac120 substitution trees; IQ-TREE with the RED tree or the chronogram scaled, and with
free branch lengths) and of the counts; paired differences between fits; log2 rate ratios; log-likelihoods of the
same alignments on the different trees (rf2: same parameters on every tree; IQ-TREE: per class, summed). Means over
families with 95% bootstrap intervals over families. usage: axis_summ.py out2 [seeds]     ASCII only."""
import sys, glob, os, warnings, numpy as np, pandas as pd
warnings.filterwarnings('ignore', category=FutureWarning)
rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]; b = [rng.choice(x, len(x)).mean() for _ in range(4000)]
    return '%+7.2f (%+7.2f to %+7.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
root = sys.argv[1]; seeds = sys.argv[2].split(',') if len(sys.argv) > 2 else ['7001', '8001', '9001']; pref = sys.argv[3] if len(sys.argv) > 3 else 'axis_s'
T = []
for s in seeds:
    fs = [f for f in sorted(glob.glob(os.path.join(root, pref + s, 'part_*.tsv'))) if os.path.getsize(f) > 0]
    if fs: T.append(pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True))
d = pd.concat(T, ignore_index=True); d = d[d.cog.notna()]
FITS = [('counts', 'counts'), ('rf2, chronogram', 'chr'), ('rf2, RED', 'red'), ('rf2, bac120 branch lengths', 'sub'),
        ('IQ-TREE, chronogram scaled', 'iqchr'), ('IQ-TREE, RED scaled', 'iqred'), ('IQ-TREE, free branch lengths', 'iqfree')]
for lab, k in FITS:
    d['dD_' + k] = d['counts_t'] - d['counts_m'] if k == 'counts' else d[k + '_D_t'] - d[k + '_D_m']
for k in ('chr', 'red', 'sub'): d['lr_' + k] = np.log2(d[k + '_mu_t'] / d[k + '_mu_m'])
for k in ('iqchr', 'iqred', 'iqfree'): d['ll_' + k] = d[k + '_ll_t'] + d[k + '_ll_m']
for k in ('chr', 'red', 'sub'): d['ll_' + k] = d[k + '_ll']
cols = [c for c in d.columns if c.startswith(('dD_', 'lr_', 'll_'))] + ['split_agree', 'L', 'n']
per = d.groupby('cog')[cols].mean(); k_ = d.groupby('cog').size()
print('time axis test: %d family draws, %d families, median %d draws per family, median n %d, median L %d' % (len(d), len(per), k_.median(), per.n.median(), per.L.median()))
print('share of the splits of the GTDB tree of a sample found in its chronogram tree: mean %.3f' % per.split_agree.mean())
print('\n== difference in stationary information, thermophiles minus mesophiles (bits per domain), mean over families')
for lab, k in FITS:
    if per['dD_' + k].notna().sum() > 2: print('  %-30s %s   per column %.4f' % (lab, mci(per['dD_' + k]), (per['dD_' + k] / per.L).mean()))
print('\n== paired differences between fits (same alignments)')
for a_, b_ in (('red', 'chr'), ('sub', 'chr'), ('sub', 'red'), ('iqred', 'iqchr'), ('iqfree', 'iqred'), ('iqfree', 'iqchr'), ('iqred', 'red'), ('iqchr', 'chr')):
    ok = per['dD_' + a_].notna() & per['dD_' + b_].notna()
    if ok.sum() < 3: continue
    print('  %-8s minus %-8s %s   r across families %.2f' % (a_, b_, mci(per['dD_' + a_] - per['dD_' + b_]), np.corrcoef(per['dD_' + a_][ok], per['dD_' + b_][ok])[0, 1]))
print('\n== log2 rate ratio, thermophiles over mesophiles (rf2)')
for k in ('chr', 'red', 'sub'):
    if per['lr_' + k].notna().sum() > 2: print('  %-4s %s' % (k, mci(per['lr_' + k])))
print('\n== log-likelihood of the same alignments, per family and draw (mean over draws), differences')
for a_, b_ in (('red', 'chr'), ('sub', 'chr'), ('sub', 'red'), ('iqred', 'iqchr'), ('iqfree', 'iqred'), ('iqfree', 'iqchr')):
    x = per['ll_' + a_] - per['ll_' + b_]
    if x.notna().sum() < 3: continue
    print('  %-8s minus %-8s mean %s  median %+8.2f  share of families > 0: %.2f' % (a_, b_, mci(x), x.median(), (x > 0).mean()))
