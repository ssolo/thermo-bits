"""Genomes of the set in the two classes of the mesophile comparison (SI section S4): warm 33 <= t < 38 C, cool 20 <= t <= 27 C
(the bounds of ratefit/rf2.py candidates(): thermophile class tlo <= t < thi, mesophile class mlo <= t <= mhi).
Classes on temperatures with one decimal, as in the alignment headers that the sampler reads; means from the table values.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): /usr/bin/python3 analysis/meso_pools.py > analysis/meso_pools.txt      ASCII only."""
import os, json
import pandas as pd
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
g = pd.read_csv(paths.GENOMES, sep='\t'); b = g[g.domain == 'Bacteria'].copy()
b['t1'] = b.ogt.map(lambda x: float('%.1f' % x))
aln = os.path.join(paths.TESTALN, 'COG0290.aln')
if os.path.exists(aln):                                                      # check on one alignment that the headers carry exactly these values
    T1 = dict(zip(b.acc, b.t1)); H = [l[1:].strip().split('|') for l in open(aln) if l[0] == '>']; bad = [h[0] for h in H if h[0] in T1 and float(h[1]) != T1[h[0]]]
    print('header check (COG0290): %d sequences, %d with a temperature that differs from the table at one decimal' % (len(H), len(bad))); assert not bad
OUT = {}
CL = (('warm', b[(b.t1 >= 33) & (b.t1 < 38)]), ('cool', b[(b.t1 >= 20) & (b.t1 <= 27)]), ('between', b[(b.t1 > 27) & (b.t1 < 33)]), ('above_40_below_50', b[(b.t1 > 40) & (b.t1 < 50)]))
for nm, s in CL:
    OUT[nm] = dict(n=int(len(s)), phyla=int(s.phylum.nunique()), orders=int(s['order'].nunique()), T=float(s.ogt.mean()) if len(s) else None,
                   Tmin=float(s.ogt.min()) if len(s) else None, Tmax=float(s.ogt.max()) if len(s) else None)
    print('%-18s %6d genomes, %3d phyla, %4d orders' % (nm, len(s), s.phylum.nunique(), s['order'].nunique()) + (', mean %.2f C (%.2f to %.2f)' % (s.ogt.mean(), s.ogt.min(), s.ogt.max()) if len(s) else ''))
w, c = CL[0][1], CL[1][1]
OUT['phyla_both'] = int(len(set(w.phylum) & set(c.phylum))); OUT['orders_both'] = int(len(set(w['order']) & set(c['order'])))
wb = w[w.phylum.isin(set(c.phylum))]; cb = c[c.phylum.isin(set(w.phylum))]
OUT['warm_in_shared'] = dict(n=int(len(wb)), orders=int(wb['order'].nunique())); OUT['cool_in_shared'] = dict(n=int(len(cb)), orders=int(cb['order'].nunique()))
print('phyla with both classes %d, orders with both %d; in these phyla: warm %d genomes of %d orders, cool %d genomes of %d orders'
      % (OUT['phyla_both'], OUT['orders_both'], len(wb), wb['order'].nunique(), len(cb), cb['order'].nunique()))
json.dump(OUT, open(os.path.join(paths.ANALYSIS, 'meso_pools.json'), 'w'), indent=1)
