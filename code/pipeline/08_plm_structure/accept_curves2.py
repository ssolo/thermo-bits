#!/usr/bin/env python3
"""Per-family histograms of accepted and possible substitutions against their ProSST score and the identity of the pair, for
tilts matched on divergence within families. As plm_analyze.py: substitutions between two sequences of the same class and family, scored in the
first sequence (log p(mutant) - log p(native)); the possible ones are the 19 alternatives at the same sites. Bins of
0.5 score units from -14 to 4 and identity bins (IDE). Writes edges, idedges, families, seen[fam, class, idbin, bin],
prop[fam, class, idbin, bin] (class 0 thermophiles, 1 mesophiles). usage: accept_curves.py <set dir> <out.npz>     ASCII only."""
import sys, glob, csv, collections, numpy as np
S, out = sys.argv[1], sys.argv[2]; AA = 'ACDEFGHIKLMNPQRSTVWY'; E = np.arange(-14.0, 4.01, 0.5)
IDE = np.array([0.0, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.7, 1.01])
M = {r['id']: r for r in csv.DictReader(open(S + '/map.tsv'), delimiter='\t')}
P = {}
for f in sorted(glob.glob(S + '/score/*.npz')):
    Z = np.load(f); off = np.concatenate([[0], np.cumsum(Z['lens'])])
    for i, n in enumerate(Z['names']):
        a, b = off[i], off[i + 1]; n = str(n).split('.')[0]; nat = Z['nat'][a:b].astype(int); wt = Z['lp_wt'][a:b].astype(np.float32)
        P[n] = wt - wt[np.arange(len(nat)), nat][:, None]
F = collections.defaultdict(lambda: collections.defaultdict(list))
for n in P: F[M[n]['cog']][M[n]['cls']].append(n)
fam = sorted(c for c in F if len(F[c]['hot']) >= 4 and len(F[c]['meso']) >= 4)
def read(fn):
    H, Q = [], []
    for l in open(fn):
        if l[0] == '>': H.append(l[1:].strip()); Q.append('')
        else: Q[-1] += l.strip()
    return dict(zip(H, Q))
seen = np.zeros((len(fam), 2, len(IDE) - 1, len(E) - 1)); prop = np.zeros((len(fam), 2, len(IDE) - 1, len(E) - 1))
for fi, c in enumerate(fam):
    Q = read('%s/aln/%s.aln' % (S, c))
    for ci, cl in enumerate(('hot', 'meso')):
        ids = [h for h in F[c][cl] if h in Q]
        for x in ids:
            qx = Q[x]; pos = np.cumsum([ch != '-' for ch in qx]) - 1
            for y in ids:
                if y == x: continue
                qy = Q[y]
                both = [j for j in range(len(qx)) if qx[j] in AA and qy[j] in AA]
                if len(both) < 20: continue
                ib = np.searchsorted(IDE, np.mean([qx[j] == qy[j] for j in both]), side='right') - 1
                sv, pv = [], []
                for j in both:
                    if qy[j] != qx[j]:
                        sr = P[x][pos[j]]; a_ = AA.index(qy[j]); b_ = AA.index(qx[j]); sv.append(sr[a_]); pv.append(np.delete(sr, b_))
                if sv:
                    seen[fi, ci, ib] += np.histogram(sv, E)[0]; prop[fi, ci, ib] += np.histogram(np.concatenate(pv), E)[0]
np.savez_compressed(out, edges=E, idedges=IDE, families=np.array(fam), seen=seen, prop=prop)
print('families', len(fam), 'seen', seen.sum(axis=(0, 2, 3)), 'prop', prop.sum(axis=(0, 2, 3)))
