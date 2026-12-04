#!/usr/bin/env python3
"""Pairwise dN and dS (Nei and Gojobori 1986) of each genome against its nearest genome in the GTDB tree.
usage: dnds_pairs.py extdir nearest_tip.tsv part_index out.tsv
For the genomes of ours stored in part <part_index>, every KO present in single copy in both genomes is translated (table 11),
aligned as protein (global, BLOSUM62) and turned into a codon alignment. Codons with gaps, ambiguous bases or stops are dropped.
Synonymous and nonsynonymous sites and differences are counted per gene (paths through stop codons excluded, changes to stop not
counted as sites). Output: one row per genome pair and KO: acc, nearest, ko, codons, aa identity, S, N, Sd, Nd. ASCII only."""
import sys, os, glob, itertools, collections
import numpy as np, pyarrow.parquet as pq, pyarrow.compute as pc
from Bio import Align
from Bio.Align import substitution_matrices
B = 'TCAG'; AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = [a + b + c for a in B for b in B for c in B]; TR = dict(zip(COD, AA)); IDX = {c: i for i, c in enumerate(COD)}
def nsyn(c):
    s = 0.0
    for p in range(3):
        alt = [c[:p] + b + c[p + 1:] for b in B if b != c[p]]; ok = [a for a in alt if TR[a] != '*']
        if ok: s += sum(TR[a] == TR[c] for a in ok) / 3.0
    return s
SS = np.array([nsyn(c) if TR[c] != '*' else 0.0 for c in COD])
SD = np.zeros((64, 64)); ND = np.zeros((64, 64))
for i, a in enumerate(COD):
    for j, b in enumerate(COD):
        if i == j or TR[a] == '*' or TR[b] == '*': continue
        pos = [p for p in range(3) if a[p] != b[p]]; sd = nd = 0.0; npath = 0
        for perm in itertools.permutations(pos):
            cur = a; s = n = 0; bad = False
            for p in perm:
                nxt = cur[:p] + b[p] + cur[p + 1:]
                if TR[nxt] == '*': bad = True; break
                if TR[nxt] == TR[cur]: s += 1
                else: n += 1
                cur = nxt
            if not bad: sd += s; nd += n; npath += 1
        if npath: SD[i, j] = sd / npath; ND[i, j] = nd / npath
        else: ND[i, j] = len(pos)
def codons(d):
    d = d.upper(); n = len(d) // 3
    if len(d) % 3 or n < 30: return None
    c = [d[3 * i:3 * i + 3] for i in range(n)]
    if TR.get(c[-1]) == '*': c = c[:-1]
    return c
al = Align.PairwiseAligner(); al.mode = 'global'; al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -11; al.extend_gap_score = -1
al.target_end_gap_score = 0; al.query_end_gap_score = 0
ext, part = sys.argv[1], int(sys.argv[3])
near = {}
for l in open(sys.argv[2]):
    p = l.split('\t')
    if p[0] != 'acc': near[p[0]] = p[1]
files = sorted(glob.glob(os.path.join(ext, 'part_*.parquet'))); where = {}
for fn in files:
    for a in pc.unique(pq.read_table(fn, columns=['acc'])['acc']).to_pylist(): where[a] = fn
def load(fn, accs):
    t = pq.read_table(fn, filters=[('acc', 'in', list(accs))]).to_pydict(); G = collections.defaultdict(dict)
    for a, k, d in zip(t['acc'], t['kegg_ko'], t['dna_seq']): G[a][k] = d
    return G
me = os.path.join(ext, 'part_%04d.parquet' % part)
mine = sorted(a for a in near if where.get(a) == me and near[a] in where)
print('genomes of ours in this part', len(mine), flush=True)
GA = load(me, mine) if mine else {}
need = collections.defaultdict(set)
for a in mine: need[where[near[a]]].add(near[a])
GB = {}
for fn, accs in need.items(): GB.update(load(fn, accs))
with open(sys.argv[4] + '.tmp', 'w') as f:
    f.write('acc\tnearest\tko\tcodons\taa_id\tS\tN\tSd\tNd\n')
    for a in mine:
        b = near[a]; A, Bg = GA.get(a, {}), GB.get(b, {}); ng = 0
        for ko in sorted(set(A) & set(Bg)):
            ca, cb = codons(A[ko]), codons(Bg[ko])
            if ca is None or cb is None: continue
            pa = ''.join(TR.get(c, 'X') for c in ca); pb = ''.join(TR.get(c, 'X') for c in cb)
            if '*' in pa or '*' in pb: continue
            if min(len(pa), len(pb)) < 0.7 * max(len(pa), len(pb)): continue
            if pa == pb: ia = ib = np.arange(len(pa))
            else:
                x = al.align(pa, pb)[0].aligned
                if len(x[0]) == 0: continue
                ia = np.concatenate([np.arange(s, e) for s, e in x[0]]); ib = np.concatenate([np.arange(s, e) for s, e in x[1]])
            if len(ia) < 0.7 * max(len(pa), len(pb)): continue
            xa = np.array([IDX.get(ca[i], -1) for i in ia]); xb = np.array([IDX.get(cb[i], -1) for i in ib]); k = (xa >= 0) & (xb >= 0)
            xa, xb = xa[k], xb[k]
            if len(xa) < 30: continue
            aid = float(np.mean(np.array(list(pa))[ia[k]] == np.array(list(pb))[ib[k]]))
            if aid < 0.4: continue
            S = float((SS[xa] + SS[xb]).sum() / 2); N = 3.0 * len(xa) - S
            f.write('%s\t%s\t%s\t%d\t%.4f\t%.2f\t%.2f\t%.3f\t%.3f\n' % (a, b, ko, len(xa), aid, S, N, SD[xa, xb].sum(), ND[xa, xb].sum())); ng += 1
        print(a, b, 'genes', ng, flush=True)
os.rename(sys.argv[4] + '.tmp', sys.argv[4])
