#!/usr/bin/env python3
"""For genomes whose nearest genome is too close: keep the first partner up the tree whose core dS is in the window.
usage: dnds_next_pick.py dnds_dir out.tsv   (reads next_b1..3.tsv and ml_next_b1..3/part_*.tsv; window 0.1 to 1.2)
One row per genome (wide: sets all, core, ribo), column step = 1, 2, 3 (tree distance at least 0.005, 0.01, 0.02). ASCII only."""
import sys, glob, pandas as pd
D = sys.argv[1]; rows = {}
for i in (1, 2, 3):
    N = pd.read_csv('%s/next_b%d.tsv' % (D, i), sep='\t')
    X = pd.concat([pd.read_csv(f, sep='\t', na_values=['NA', 'nan']) for f in glob.glob('%s/ml_next_b%d/part_*.tsv' % (D, i))])
    W = X.pivot_table(index=['acc', 'nearest'], columns='set', values=['genes', 'codons', 'omega', 'dN', 'dS', 'yn_omega'], aggfunc='first')
    W.columns = ['%s_%s' % c for c in W.columns]; W = W.reset_index()
    both = pd.concat([W, W.rename(columns={'acc': 'nearest', 'nearest': 'acc'})])     # a pair run once serves both genomes
    M = N[['acc', 'nearest', 'dist']].merge(both, on=['acc', 'nearest'], how='left'); M['step'] = i
    ok = M[(M.dS_core >= 0.1) & (M.dS_core <= 1.2)]
    print('step', i, 'genomes', len(N), 'with result', M.dS_core.notna().sum(), 'in window', len(ok), flush=True)
    for r in ok.to_dict('records'): rows.setdefault(r['acc'], r)
O = pd.DataFrame(list(rows.values())).rename(columns={'dist': 'tree_dist'}); O.to_csv(sys.argv[2], sep='\t', index=False, na_rep='NA')
print('genomes with a partner in the window', len(O), 'by step', O.step.value_counts().sort_index().to_dict())
print('median dS core', round(O.dS_core.median(), 3), 'median omega core', round(O.omega_core.median(), 4), 'median tree distance', round(O.tree_dist.median(), 4))
