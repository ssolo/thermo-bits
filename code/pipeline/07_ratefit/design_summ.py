#!/usr/bin/env python3
"""Compare the two sampling designs from design_stats.py output: mean growth temperature per class, orders per class,
bac120 tree length per genome, and the phyla of the thermophile samples. usage: design_summ.py a.tsv b.tsv"""
import sys, collections, numpy as np, pandas as pd
for fn in sys.argv[1:]:
    d = pd.read_csv(fn, sep='\t'); c = collections.Counter(p for s in d.phyla_t.dropna() for p in s.split(','))
    tot = sum(c.values())
    print('== %s: %d families, n %.1f, phyla %.1f | growth temperature thermophiles %.2f, mesophiles %.2f | orders %.1f / %.1f | bac120 length per genome %.3f / %.3f' % (
        fn, len(d), d.n.mean(), d.nphyla.mean(), d.ogt_t.mean(), d.ogt_m.mean(), d.orders_t.mean(), d.orders_m.mean(), d.subpg_t.mean(), d.subpg_m.mean()))
    print('   thermophile genomes by phylum: ' + ', '.join('%s %.2f' % (p, v / tot) for p, v in c.most_common(8)))
