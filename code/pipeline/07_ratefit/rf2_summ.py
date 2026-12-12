#!/usr/bin/env python3
"""Summary of the ratefit v2 runs (out2/<run>/part_*.tsv). Fits: mean (95% bootstrap over families) and median of the
difference thermophiles minus mesophiles (or sample 1 minus sample 2 in the mesophile control) in stationary
information per domain with a rate per class, with one shared rate, and of the plug-in counts; log2 rate ratio; share
of families with a positive difference. Simulations: fitted against true rate ratio, and fitted against realised
difference (mean, slope, correlation), per scenario. usage: rf2_summ.py out2     ASCII only (numpy, pandas)."""
import sys, glob, os, numpy as np, pandas as pd
rng = np.random.default_rng(1)
def mci(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if not len(x): return 'n=0'
    b = [rng.choice(x, len(x)).mean() for _ in range(2000)]; return '%+6.2f (%+6.2f to %+6.2f)' % (x.mean(), *np.percentile(b, [2.5, 97.5]))
root = sys.argv[1]
for run in sorted(glob.glob(os.path.join(root, '*'))):
    fs = sorted(glob.glob(os.path.join(run, 'part_*.tsv')))
    if not fs: continue
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True)
    name = os.path.basename(run)
    if name.startswith('fit'):
        dD = d.D_t - d.D_m
        print('%-28s fam %3d n %2d | per class %s med %+5.1f | one rate %s | counts %s | log2 rate %s | >0 %.2f' % (
            name, len(d), d.n.median(), mci(dD), dD.median(), mci(d.D0_t - d.D0_m), mci(d.counts_t - d.counts_m), mci(np.log2(d.mu_t / d.mu_m)), (dD > 0).mean()))
    else:
        for scen in ('sim_rate', 'sim_profile', 'sim_both'):
            q = d[d['mode'] == scen]
            if not len(q): continue
            rT = q.real_D_t - q.real_D_m; F = q.D_t - q.D_m
            print('%-28s %-11s fam %3d | log2 rate true %+.2f fit %s | realised %s fitted %s slope %.2f r %.2f | one rate %s | counts %s' % (
                name, scen, len(q), np.log2(q.true_mu_t / q.true_mu_m).mean(), mci(np.log2(q.mu_t / q.mu_m)), mci(rT), mci(F),
                np.polyfit(rT, F, 1)[0] if len(q) > 2 else np.nan, np.corrcoef(rT, F)[0, 1] if len(q) > 2 else np.nan, mci(q.D0_t - q.D0_m), mci(q.counts_t - q.counts_m)))
