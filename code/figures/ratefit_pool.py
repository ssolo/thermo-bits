"""Pooling of the ratefit v2 tables (local copy of ratefit/out2): per family the mean over independent draws of genomes
of the differences thermophiles minus mesophiles (or sample 1 minus sample 2 in the controls) in stationary
information per domain, with a rate per class (D), with one shared rate (D0) and from the plug-in counts; log2 of the
rate ratio. Then mean over families with a 95% bootstrap interval over families. ASCII only."""
import glob, os, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore", category=FutureWarning)
RUNS = {'red': ['fit_LG_RED_tm', 'fit_LG_RED_tm_seed2', 'fit_LG_RED_tm_seed2001', 'fit_LG_RED_tm_seed3001', 'fit_LG_RED_tm_seed4001'],
        'chr': ['fit_LG_CHRONO_tm', 'fit_LG_CHRONO_tm_seed2001', 'fit_LG_CHRONO_tm_seed3001', 'fit_LG_CHRONO_tm_seed4001'],
        'red_ctrl': ['fit_LG_RED_mm_sym', 'fit_LG_RED_mm_sym_seed5001', 'fit_LG_RED_mm_sym_seed6001'],
        'chr_ctrl': ['fit_LG_CHRONO_mm_sym', 'fit_LG_CHRONO_mm_sym_seed5001', 'fit_LG_CHRONO_mm_sym_seed6001']}
def load(root, run):
    fs = glob.glob(os.path.join(root, run, 'part_*.tsv'))
    if not fs: return None
    d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); d['draw'] = run; return d
def per_family(root, runs):
    d = pd.concat([x for x in (load(root, r) for r in runs) if x is not None], ignore_index=True)
    d['dD'] = d.D_t - d.D_m; d['d0'] = d.D0_t - d.D0_m; d['dc'] = d.counts_t - d.counts_m; d['lr'] = np.log2(d.mu_t / d.mu_m)
    return d.groupby('cog').agg(dD=('dD', 'mean'), d0=('d0', 'mean'), dc=('dc', 'mean'), lr=('lr', 'mean'), k=('dD', 'size'), L=('L', 'mean')), d.draw.nunique()
def mci(x, B=4000, seed=1):
    r = np.random.default_rng(seed); x = np.asarray(x, float); x = x[np.isfinite(x)]
    b = [r.choice(x, len(x)).mean() for _ in range(B)]; return x.mean(), np.percentile(b, 2.5), np.percentile(b, 97.5)
