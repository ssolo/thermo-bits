#!/usr/bin/env python3
"""Covariate table with dN/dS: the rate table plus a column omega, the codeml estimate for the core genes of a genome
and its nearest neighbour (column ml_omega_core of the table of dnds_ml_summ.py), kept where dS of the core genes is
0.1 to 1.2 and NA otherwise.
usage: cov_dnds.py cov_rate.tsv genome_dnds.tsv cov_dnds.tsv
ASCII only."""
import sys
L = [l.rstrip('\n').split('\t') for l in open(sys.argv[2])]
h = L[0]; io, ids = h.index('ml_omega_core'), h.index('ml_dS_core')
om = {}
for r in L[1:]:
    try: w, ds = float(r[io]), float(r[ids])
    except ValueError: continue
    if 0.1 <= ds <= 1.2: om[r[0]] = r[io]
n = 0
with open(sys.argv[3], 'w') as o:
    for i, l in enumerate(open(sys.argv[1])):
        r = l.rstrip('\n').split('\t')
        v = 'omega' if i == 0 else om.get(r[0], 'NA'); n += v not in ('omega', 'NA')
        o.write('\t'.join(r + [v]) + '\n')
print('genomes with omega', n)
