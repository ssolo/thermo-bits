"""Summary of the sample-size ladder: median extra bits per protein against n, plug-in and Miller-Madow, with the
extrapolation to infinite n (fit of the family medians to a + b / n over the three largest n). usage: ladder_summ.py dir"""
import sys, os, csv, collections, numpy as np
rng = np.random.default_rng(1)
for m in (64, 128, 256):
    if not os.path.exists('%s/res_ladder_nmax%d.tsv' % (sys.argv[1], m)): continue
    R = list(csv.DictReader(open('%s/res_ladder_nmax%d.tsv' % (sys.argv[1], m)), delimiter='\t'))
    by = collections.defaultdict(dict)
    for r in R: by[r['cog']][int(r['n'])] = r
    ns = sorted({int(r['n']) for r in R}); fams = [c for c in by if len(by[c]) == len(ns)]
    if len(fams) < 10: print('nmax', m, 'families', len(fams)); continue
    g = lambda c, n, k: float(by[c][n][k])
    print('nmax %d: %d families, median L %.0f, dT %.1f K' % (m, len(fams), np.median([g(c, ns[-1], 'L') for c in fams]),
          np.mean([g(c, ns[-1], 'ogt_hot') - g(c, ns[-1], 'ogt_meso') for c in fams])))
    print('   n   plug-in  control |  corrected  control   (bits per protein, median over families)')
    T = {}
    for n in ns:
        d = {k: np.array([(g(c, n, a) - g(c, n, b)) * g(c, n, 'L') for c in fams]) for k, a, b in
             (('pi', 'KL_hot', 'KL_meso'), ('pc', 'KL_meso', 'KL_meso2'), ('mm', 'KLmm_hot', 'KLmm_meso'), ('mc', 'KLmm_meso', 'KLmm_meso2'))}
        T[n] = d; print('%4d  %7.2f  %7.2f |  %7.2f  %7.2f' % (n, np.median(d['pi']), np.median(d['pc']), np.median(d['mm']), np.median(d['mc'])))
    for k in ('pi', 'mm'):
        x = 1 / np.array(ns[-3:]); Y = np.array([T[n][k] for n in ns[-3:]])
        a = np.array([np.polyfit(x, Y[:, i], 1)[1] for i in range(len(fams))])
        b = [np.median(rng.choice(a, len(a))) for _ in range(2000)]
        print('   extrapolated %s: %.2f [%.2f, %.2f]' % ({'pi': 'plug-in', 'mm': 'corrected'}[k], np.median(a), np.percentile(b, 2.5), np.percentile(b, 97.5)))
    n = ns[-1]; L = np.array([g(c, n, 'L') for c in fams]); dT = np.array([g(c, n, 'ogt_hot') - g(c, n, 'ogt_meso') for c in fams])
    print('   at n = %d corrected: %.1f mbit per residue, %.2f mbit per residue per K; KL per site hot %.3f meso %.3f' % (n, 1000 * np.median(T[n]['mm'] / L),
          1000 * np.median(T[n]['mm'] / L / dT), np.median([g(c, n, 'KLmm_hot') for c in fams]), np.median([g(c, n, 'KLmm_meso') for c in fams])))
