#!/usr/bin/env python3
"""One genome per (GTDB genus, predicted temperature bin), best completeness.
usage: pick_genomes.py genomes_all.tsv pred_ogt.tsv out_genomes.tsv out_acc.tsv"""
import sys, collections
ga, pr, og, oa = sys.argv[1:5]
P = {}
with open(pr) as f:
    f.readline()
    for l in f:
        a, t, sd, ph = l.split('\t'); P[a] = (float(t), float(sd))
def tbin(t):
    if t < 20: return 'C'
    if t <= 40: return 'M'
    if t < 50: return 'X'
    if t < 60: return 'W'
    if t < 75: return 'T'
    return 'H'
best = {}
with open(ga) as f:
    h = f.readline().rstrip('\n').split('\t')
    for l in f:
        r = dict(zip(h, l.rstrip('\n').split('\t')))
        if r['acc'] not in P: continue
        if float(r['completeness']) < 90 or float(r['contamination']) > 5: continue
        t, sd = P[r['acc']]
        b = tbin(t)
        if b in 'CX': continue
        r['ogt'] = '%.2f' % t
        k = (r['domain'], r['genus'], b)
        q = float(r['completeness']) - float(r['contamination'])
        if k not in best or q > best[k][0]: best[k] = (q, r)
cols = ['acc', 'ogt'] + [c for c in h if c != 'acc']
cnt = collections.Counter()
with open(og, 'w') as fo, open(oa, 'w') as fa:
    fo.write('\t'.join(cols) + '\n')
    for k in sorted(best):
        r = best[k][1]; fo.write('\t'.join(r[c] for c in cols) + '\n'); fa.write(r['acc'] + '\n'); cnt[(k[0], k[2])] += 1
for k in sorted(cnt): print(k, cnt[k])
