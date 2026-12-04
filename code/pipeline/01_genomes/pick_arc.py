#!/usr/bin/env python3
"""Archaea, second attempt. Keeps genomes inside the predictor's training range of gene content
(>= 798 distinct COGs, the 1st percentile of genomes with measured temperatures), drops halophile
classes, and writes the GTDB family into the 'order' column so that families are the sampling unit.
usage: pick_arc.py genomes_all.tsv pred_ogt.tsv cogcounts.tsv out_genomes.tsv out_acc.tsv"""
import sys, collections
ga, pr, cc, og, oa = sys.argv[1:6]
P = {}
with open(pr) as f:
    f.readline()
    for l in f:
        a, t, sd, ph = l.split('\t'); P[a] = float(t)
N = {}
with open(cc) as f:
    for l in f:
        a, s = l.rstrip('\n').split('\t')[:2]; N[a] = s.count(',') + 1
best = {}; cnt = collections.Counter()
with open(ga) as f:
    h = f.readline().rstrip('\n').split('\t')
    for l in f:
        r = dict(zip(h, l.rstrip('\n').split('\t')))
        if r['domain'] != 'Archaea' or r['acc'] not in P: continue
        if float(r['completeness']) < 90 or float(r['contamination']) > 5: continue
        if N.get(r['acc'], 0) < 798: cnt['small'] += 1; continue
        if r['class'] in ('Halobacteria', 'Nanohaloarchaea'): cnt['halo'] += 1; continue
        t = P[r['acc']]
        b = 'M' if 20 <= t <= 45 else 'H' if t >= 60 else None
        if b is None: continue
        r['ogt'] = '%.2f' % t
        r['order'] = r['family'] if r['family'] else 'g_' + r['genus']
        k = (r['genus'], b); q = float(r['completeness']) - float(r['contamination'])
        if k not in best or q > best[k][0]: best[k] = (q, r)
        cnt[b] += 1
cols = ['acc', 'ogt'] + [c for c in h if c != 'acc']
with open(og, 'w') as fo, open(oa, 'w') as fa:
    fo.write('\t'.join(cols) + '\n')
    for k in sorted(best):
        r = best[k][1]; fo.write('\t'.join(r[c] for c in cols) + '\n'); fa.write(r['acc'] + '\n')
print(dict(cnt), 'picked', len(best), collections.Counter(k[1] for k in best))
