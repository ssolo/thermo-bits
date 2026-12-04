"""Summary of contrast tables: median extra bits per family (KL and entropy drop) with bootstrap interval over families.
usage: summ_res.py res1.tsv [res2.tsv ...]"""
import sys, numpy as np
rng = np.random.default_rng(1)
def ci(d):
    b = [np.median(rng.choice(d, len(d))) for _ in range(2000)]
    return '%+6.1f (%+5.1f to %+5.1f)' % (np.median(d), np.percentile(b, 2.5), np.percentile(b, 97.5))
for f in sys.argv[1:]:
    L = [l.rstrip('\n').split('\t') for l in open(f)]
    if len(L) < 6: print('%-34s %d families' % (f.split('/')[-1][4:-4], len(L) - 1)); continue
    D = {c: np.array([float(r[i]) for r in L[1:]]) for i, c in enumerate(L[0]) if c != 'cog'}
    d = (D['KL_hot'] - D['KL_meso']) * D['L']; h = (D['H_meso'] - D['H_hot']) * D['L']
    x = ' ctl ' + ci((D['KL_meso'] - D['KL_meso2']) * D['L']) if 'KL_meso2' in D else ''
    print('%-34s fam %4d L %4.0f | KL %s %3.0f%% | Hdrop %s | per res %+.3f | ogt %.1f %.1f%s' % (f.split('/')[-1][4:-4], len(d), np.median(D['L']), ci(d), 100 * (d > 0).mean(), ci(h), np.median(d / D['L']), D['ogt_hot'].mean(), D['ogt_meso'].mean(), x))
