"""Orders, taxonomic families and genomes per order in the two classes of every design (SI section S4): the draws replayed in
ratefit/out3/draws (family, class t/m, genome) with the GTDB taxonomy of streamlined/genomes.tsv. Means over family-draws.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): /usr/bin/python3 analysis/class_orders.py > analysis/class_orders.txt      (writes analysis/class_orders.json)  ASCII only."""
import os, json
import numpy as np
import pandas as pd
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
D = paths.OUT3_DRAWS; S8 = [71001 + 1000 * i for i in range(8)]
g = pd.read_csv(paths.GENOMES, sep='\t').set_index('acc')
def stat(pat):
    out = []
    for s in S8:
        d = pd.read_csv(os.path.join(D, pat % s), sep='\t', header=None, names=['cog', 'cl', 'acc'])
        for c in ('phylum', 'order', 'family'): d[c] = g[c].reindex(d.acc).values
        assert d.phylum.notna().all(), pat
        q = d.groupby(['cog', 'cl']).agg(n=('acc', 'size'), phyla=('phylum', 'nunique'), orders=('order', 'nunique'), fams=('family', 'nunique')).unstack('cl')
        po = d.groupby(['cog', 'cl', 'order']).size().groupby(['cog', 'cl']).mean().unstack('cl'); q[('gpo', 'm')] = po['m']; q[('gpo', 't')] = po['t']
        q[('shared', 'x')] = d.groupby(['cog', 'order']).cl.nunique().eq(2).groupby('cog').sum(); out.append(q)
    q = pd.concat(out); m = q.mean()
    return dict(family_draws=int(len(q)), n=[float(m[('n', 't')]), float(m[('n', 'm')])], phyla=[float(m[('phyla', 't')]), float(m[('phyla', 'm')])], orders=[float(m[('orders', 't')]), float(m[('orders', 'm')])],
                tax_families=[float(m[('fams', 't')]), float(m[('fams', 'm')])], genomes_per_order=[float(m[('gpo', 't')]), float(m[('gpo', 'm')])], orders_in_both=float(m[('shared', 'x')]),
                more_orders_t=float((q[('orders', 't')] > q[('orders', 'm')]).mean()), more_orders_m=float((q[('orders', 't')] < q[('orders', 'm')]).mean()))
OUT = {}
print('design: family-draws | genomes per class t/m | phyla t/m | orders t/m | taxonomic families t/m | genomes per order t/m | orders in both classes | share of family-draws with more orders in t, in m')
print('(t: thermophiles, or the warm class of the mesophile comparison; m: mesophiles, or the cool class)')
for k, pat in [('50_55', 'win_s%d_t50_55.tsv'), ('55_60', 'win_s%d_t55_60.tsv'), ('60_65', 'win_s%d_t60_65.tsv'), ('65_70', 'win_s%d_t65_70.tsv'), ('70_200', 'hot_o4_s%d.tsv'),
               ('meso', 'meso_s%d.tsv'), ('mesofree', 'mesofree_s%d.tsv'), ('mesobal', 'mesobal_s%d.tsv'), ('mesomatch', 'mesomatch_s%d.tsv')]:
    r = OUT[k] = stat(pat)
    print('%-10s %6d | %.1f/%.1f | %.1f/%.1f | %.2f/%.2f | %.2f/%.2f | %.2f/%.2f | %.2f | %.2f %.2f' % (k, r['family_draws'], r['n'][0], r['n'][1], r['phyla'][0], r['phyla'][1], r['orders'][0], r['orders'][1],
          r['tax_families'][0], r['tax_families'][1], r['genomes_per_order'][0], r['genomes_per_order'][1], r['orders_in_both'], r['more_orders_t'], r['more_orders_m']))
json.dump(OUT, open(os.path.join(paths.ANALYSIS, 'class_orders.json'), 'w'), indent=1)
