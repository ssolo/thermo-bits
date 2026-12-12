#!/usr/bin/env python3
"""Thermophiles against mesophiles within bands of GC content of the genome (launch11.sh, run_gc_runB.sh): excess in
bits per domain per band, mean over families of the mean over draws, 95% bootstrap over families.
usage: gc_summ.py out2_runB      (band "all": the reference of run_ref_runB.sh)     ASCII only."""
import sys, glob, os, numpy as np, pandas as pd
rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 3: return 'n=%d' % len(x)
    b = [rng.choice(x, len(x)).mean() for _ in range(4000)]; return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
A = {}
for b in ("all", "0_45", "45_55", "55_100"):
    fs = [f for f in glob.glob(os.path.join(sys.argv[1], 'axisR_s*_o4_gc' + b, 'part_*.tsv')) if os.path.getsize(f) > 0]
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); d = d[d.cog.notna()]
    for k in ('counts', 'red', 'iqred', 'iqfree'): d['dD_' + k] = d[k + ('_t' if k == 'counts' else '_D_t')] - d[k + ('_m' if k == 'counts' else '_D_m')]
    p = d.groupby('cog')[['dD_counts', 'dD_red', 'dD_iqred', 'dD_iqfree', 'n', 'nphyla', 'L']].mean(); A[b] = p
    print('GC %-7s draws %4d families %3d  n per class %.1f phyla %.1f L %.0f | counts %s | rate per class, RED %s | IQ-TREE RED scaled %s | IQ-TREE free %s' % (
        b, len(d), len(p), p.n.mean(), p.nphyla.mean(), p.L.mean(), mci(p.dD_counts), mci(p.dD_red), mci(p.dD_iqred), mci(p.dD_iqfree)))
allb = pd.concat(A, names=['band']).reset_index(); q = allb.groupby('cog')[['dD_counts', 'dD_red', 'dD_iqfree']].mean()
print('mean over bands per family: families %d | counts %s | RED %s | IQ-TREE free %s' % (len(q), mci(q.dD_counts), mci(q.dD_red), mci(q.dD_iqfree)))
