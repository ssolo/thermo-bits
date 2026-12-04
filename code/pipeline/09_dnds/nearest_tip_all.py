#!/usr/bin/env python3
"""Nearest other genome in the GTDB bac120 tree for every tip of the tree (for pairwise dN/dS).
usage: nearest_tip_all.py tree.nwk.gz alndir cov.tsv out.tsv
Writes acc, nearest tip, patristic distance (amino acid substitutions per site of the 120 markers). ASCII only."""
import sys, gzip, glob, os, collections
import numpy as np
s = gzip.open(sys.argv[1], 'rt').read().strip()
tax = {}; ogt = {}
for fn in glob.glob(os.path.join(sys.argv[2], '*.aln')):
    for l in open(fn):
        if l[0] == '>':
            p = l[1:].strip().split('|'); tax[p[0]] = (p[3], p[4]); ogt[p[0]] = float(p[1])
par, bl, name, kids = [-1], [0.0], [''], [[]]
cur, i, n = 0, 0, len(s)
def new(p):
    par.append(p); bl.append(0.0); name.append(''); kids.append([]); kids[p].append(len(par) - 1); return len(par) - 1
if s[0] == '(': i = 1; cur = new(0)
while i < n:
    c = s[i]
    if c == '(': cur = new(cur); i += 1
    elif c == ',': cur = new(par[cur]); i += 1
    elif c == ')': cur = par[cur]; i += 1
    elif c == ';': break
    elif c == "'":
        j = s.index("'", i + 1); name[cur] = s[i + 1:j]; i = j + 1
    elif c == ':':
        j = i + 1
        while s[j] not in ',();': j += 1
        bl[cur] = float(s[i + 1:j]); i = j
    else:
        j = i
        while s[j] not in ':,();': j += 1
        name[cur] = s[i:j]; i = j
N = len(par)
order = [0]
for v in order: order.extend(kids[v])
depth = [0] * N; rtt = [0.0] * N
for v in order[1:]: depth[v] = depth[par[v]] + 1; rtt[v] = rtt[par[v]] + bl[v]
tip = {name[v]: v for v in range(N) if not kids[v]}
print('nodes', N, 'tips', len(tip), 'genomes in alignments', len(tax), 'of which in tree', sum(a in tip for a in tax), flush=True)

INF = 1e9
d1 = [(INF, -1, -1)] * N; d2 = [(INF, -1, -1)] * N   # best and second best (distance, leaf, child) to a leaf below
for v in reversed(order):
    if not kids[v]: d1[v] = (0.0, v, -1); continue
    c = sorted((d1[k][0] + bl[k], d1[k][1], k) for k in kids[v]); d1[v] = c[0]
    if len(c) > 1: d2[v] = c[1]
up = [(INF, -1)] * N                                   # nearest leaf outside the subtree
for v in order[1:]:
    p = par[v]; o = d2[p] if d1[p][2] == v else d1[p]
    b = min((up[p][0], up[p][1]), (o[0], o[1])); up[v] = (b[0] + bl[v], b[1])
with open(sys.argv[4], 'w') as f:
    f.write('acc\tnearest\tdist\tnearest_in_set\n')
    for a in sorted(tip):
        d, w = up[tip[a]]; f.write('%s\t%s\t%.6f\t%d\n' % (a, name[w], d, name[w] in tax))
print('written', len(tip))
