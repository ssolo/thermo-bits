#!/usr/bin/env python3
"""Relative substitution rate of each genome from the GTDB bac120 tree (branch lengths in substitutions per site).
usage: tree_rate.py tree.nwk.gz alndir cov_in.tsv cov_out.tsv
For a genome, d_ord (d_phy) is the path length from the tip to the last common ancestor of all genomes of its order (phylum) in our
set; rate_ord (rate_phy) = log2 of d over the median d of the order (phylum). Genomes of one clade share the time since its ancestor,
so the ratio is a relative rate of the 120 marker proteins. Orders with fewer than 5 genomes get NA. Columns d_ord, rate_ord, d_phy,
rate_phy are appended to the covariate table. ASCII only."""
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
def mrca(vs):
    a = vs[0]
    for b in vs[1:]:
        while a != b:
            if depth[a] >= depth[b]: a = par[a]
            else: b = par[b]
    return a
out = {}
for lev, key in ((1, 'ord'), (0, 'phy')):
    G = collections.defaultdict(list)
    for a, t in tax.items():
        if a in tip: G[t[lev]].append(a)
    for g, A in G.items():
        if len(A) < 5: continue
        m = mrca([tip[a] for a in A]); d = np.array([rtt[tip[a]] - rtt[m] for a in A]); md = np.median(d)
        for a, x in zip(A, d): out.setdefault(a, {})[key] = (x, np.log2(max(x, 1e-6) / md))
L = [l.rstrip('\n').split('\t') for l in open(sys.argv[3])]
with open(sys.argv[4], 'w') as f:
    f.write('\t'.join(L[0] + ['d_ord', 'rate_ord', 'd_phy', 'rate_phy']) + '\n')
    for r in L[1:]:
        o = out.get(r[0], {})
        f.write('\t'.join(r + [('%.5f' % o[k][j]) if k in o else 'NA' for k in ('ord', 'phy') for j in (0, 1)]) + '\n')
h = L[0]; C = {r[0]: dict(zip(h, r)) for r in L[1:]}
def fl(x):
    try: return float(x)
    except Exception: return np.nan
M = [a for a in out if 20 <= ogt[a] < 40.01 and a in C and 'ord' in out[a] and 'phy' in out[a]]
ro = np.array([out[a]['ord'][1] for a in M]); rp = np.array([out[a]['phy'][1] for a in M])
print('mesophiles with rates', len(M)); print('rate_ord quantiles 5 25 50 75 95:', np.round(np.percentile(ro, [5, 25, 50, 75, 95]), 3)); print('rate_phy quantiles:', np.round(np.percentile(rp, [5, 25, 50, 75, 95]), 3))
def rank(x): return np.argsort(np.argsort(x)).astype(float)
for v in ('genome_size', 'gc_percentage', 'n_ko', 'n_repair', 'core_frac', 'host_any', 'p_aerobe', 'coding_density', 'dt_grodon'):
    x = np.array([fl(C[a][v]) for a in M]); k = ~np.isnan(x)
    print('Spearman with %-15s n %5d  rate_ord %+.3f  rate_phy %+.3f' % (v, k.sum(), np.corrcoef(rank(x[k]), rank(ro[k]))[0, 1], np.corrcoef(rank(x[k]), rank(rp[k]))[0, 1]))
sz = np.array([fl(C[a]['genome_size']) for a in M]) / 1e6
print('size band: n, median rate_ord, median rate_phy, relative rate 2^rate_phy')
for a, b in ((0, 1), (1, 1.5), (1.5, 2), (2, 3), (3, 4), (4, 5.5), (5.5, 99)):
    k = (sz >= a) & (sz < b); print('%4.1f-%4.1f %5d %+.3f %+.3f  %.2f' % (a, b, k.sum(), np.median(ro[k]), np.median(rp[k]), 2 ** np.median(rp[k])))
x = np.array([fl(C[a]['genome_size']) for a in M]); gc = np.array([fl(C[a]['gc_percentage']) for a in M])
k = (sz < 1.5) & (gc < 40); print('AT rich reduced (<1.5 Mb, GC<40): n %d median rate_ord %+.3f rate_phy %+.3f' % (k.sum(), np.median(ro[k]), np.median(rp[k])))
k = (sz < 1.8) & (gc >= 45); print('GC rich small (<1.8 Mb, GC>=45): n %d median rate_ord %+.3f rate_phy %+.3f' % (k.sum(), np.median(ro[k]), np.median(rp[k])))
