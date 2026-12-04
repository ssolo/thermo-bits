#!/usr/bin/env python3
"""Relative evolutionary divergence (RED) on the GTDB bac120 tree, and ancestor chains for a set of genomes.
usage: tree_red.py tree.nwk.gz accs.txt out_chains.tsv
RED: root 0, tips 1, node = parent + d/(d+u) * (1-parent), d branch to parent, u mean distance from the node to its tips.
Output per genome: acc, then node:len pairs up to the root, len = RED(node) - RED(parent) (relative time on that branch)."""
import sys, gzip
sys.setrecursionlimit(100000)
s = gzip.open(sys.argv[1], 'rt').read().strip()
want = set(l.split()[0] for l in open(sys.argv[2]))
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
N = len(par); print('nodes', N, flush=True)
order = [0]
for v in order: order.extend(kids[v])
nt = [0] * N; sd = [0.0] * N
for v in reversed(order):
    if not kids[v]: nt[v] = 1; sd[v] = 0.0
    if par[v] >= 0: nt[par[v]] += nt[v]; sd[par[v]] += sd[v] + bl[v] * nt[v]
red = [0.0] * N
for v in order[1:]:
    if not kids[v]: red[v] = 1.0; continue
    u = sd[v] / nt[v]; d = bl[v]; p = red[par[v]]
    red[v] = p + (d / (d + u) if d + u > 0 else 0.0) * (1 - p)
k = 0
with open(sys.argv[3], 'w') as f:
    for v in range(N):
        if kids[v] or name[v] not in want: continue
        ch = []; x = v
        while par[x] >= 0: ch.append('%d:%.5f' % (x, red[x] - red[par[x]])); x = par[x]
        f.write(name[v] + '\t' + ','.join(ch) + '\n'); k += 1
print('tips', nt[0], 'written', k, flush=True)
