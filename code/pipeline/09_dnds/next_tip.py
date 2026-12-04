#!/usr/bin/env python3
"""Next genomes up the GTDB tree for pairwise dN/dS when the nearest genome is too close (dS below the window).
usage: next_tip.py tree.nwk.gz accs.txt out_prefix thr1 [thr2 ...]
For every accession of accs.txt and every threshold: walk from the tip towards the root and take, at the first ancestor where
it lies at a patristic distance of at least the threshold, the nearest tip of the other branches of that ancestor.
Writes out_prefix.<i>.tsv (acc, nearest, dist, nearest_in_set) per threshold, in the format of nearest_tip_all.py. ASCII only."""
import sys, gzip
s = gzip.open(sys.argv[1], 'rt').read().strip()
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
N = len(par); order = [0]
for v in order: order.extend(kids[v])
tip = {name[v]: v for v in range(N) if not kids[v]}
INF = 1e9; d1 = [(INF, -1)] * N
for v in reversed(order):
    d1[v] = (0.0, v) if not kids[v] else min((d1[k][0] + bl[k], d1[k][1]) for k in kids[v])
accs = [a for a in open(sys.argv[2]).read().split() if a in tip]; thr = [float(x) for x in sys.argv[4:]]
print('tips', len(tip), 'accessions in tree', len(accs), flush=True)
for ti, t in enumerate(thr):
    nf = 0
    with open('%s.%d.tsv' % (sys.argv[3], ti + 1), 'w') as f:
        f.write('acc\tnearest\tdist\tnearest_in_set\n')
        for a in accs:
            v = tip[a]; up = 0.0; hit = None
            while par[v] >= 0 and hit is None:
                p = par[v]; up += bl[v]
                c = min((d1[k][0] + bl[k], d1[k][1]) for k in kids[p] if k != v) if len(kids[p]) > 1 else (INF, -1)
                if c[1] >= 0 and up + c[0] >= t: hit = (up + c[0], c[1])
                v = p
            if hit: f.write('%s\t%s\t%.6f\t1\n' % (a, name[hit[1]], hit[0])); nf += 1
    print('threshold', t, 'written', nf, flush=True)
