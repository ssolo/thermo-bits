#!/usr/bin/env python3
"""Synonymous divergence at fourfold degenerate sites, codon usage bias, and genes of low codon usage bias, for every GTDB
species representative against its nearest genome in the GTDB tree (the pairs of dnds_ml_all.py).
usage: dnds_4d.py extdir nearest_all.tsv part_index out.tsv core_kos.txt acc_part_index.tsv ribosomal_kos.txt
Genes and codon alignments as in dnds_ml_all.py. A fourfold site is the third position of an aligned codon pair in which both
codons start with the same two bases of a fourfold degenerate family (CT, GT, TC, CC, AC, GC, CG, GG). p4 is the share of such
sites that differ, d4 = -b ln(1 - p4/b) with b = 1 - sum of squared base frequencies at these sites (both genomes pooled).
Codon usage bias of a genome: S of Sharp et al. 2005, the mean over Phe, Tyr, Ile and Asn of ln[(C/U in ribosomal protein
genes) / (C/U in all genes)], weighted by the codon counts in ribosomal protein genes (pseudocount 0.5), from the shared genes.
Bias of a gene: mean over its codons of ln[f_ribo(codon | amino acid) / f_all(codon | amino acid)], averaged over the two
genomes. Set "low": the half of the non-ribosomal shared genes (80 codons or more) with the lower gene bias; "high": the other
half. Output per pair: S of both genomes and genes, sites, p4, d4, GC at fourfold sites of both genomes, for the sets all, core,
ribo, low, high. ASCII only."""
import sys, os, collections
import numpy as np, pyarrow.parquet as pq
from Bio import Align
from Bio.Align import substitution_matrices
B = 'TCAG'; AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
COD = [a + b + c for a in B for b in B for c in B]; TR = dict(zip(COD, AA)); IDX = {c: i for i, c in enumerate(COD)}
F4 = set(['CT', 'GT', 'TC', 'CC', 'AC', 'GC', 'CG', 'GG']); NI = {c: i for i, c in enumerate('TCAG')}
AAI = np.array([ord(TR[c]) for c in COD])
def codons(d):
    d = d.upper(); n = len(d) // 3
    if len(d) % 3 or n < 30: return None
    c = [d[3 * i:3 * i + 3] for i in range(n)]
    if TR.get(c[-1]) == '*': c = c[:-1]
    return c
al = Align.PairwiseAligner(); al.mode = 'global'; al.substitution_matrix = substitution_matrices.load('BLOSUM62'); al.open_gap_score = -11; al.extend_gap_score = -1
al.target_end_gap_score = 0; al.query_end_gap_score = 0
ext, part = sys.argv[1], int(sys.argv[3])
CORE = set(open(sys.argv[5]).read().split())
near = {}
for l in open(sys.argv[2]):
    p = l.split('\t')
    if p[0] != 'acc': near[p[0]] = p[1]
RIBO = set(open(sys.argv[7]).read().split()); where = {}
for l in open(sys.argv[6]):
    p = l.split('\t'); where[p[0]] = os.path.join(ext, 'part_%s.parquet' % p[1])
A20 = 'ACDEFGHIKLMNPQRSTVWY'; AI = {c: i for i, c in enumerate(A20)}
def load(fn, accs):
    t = pq.read_table(fn, filters=[('acc', 'in', list(accs))]).to_pydict(); G = collections.defaultdict(dict)
    for a, k, d in zip(t['acc'], t['kegg_ko'], t['dna_seq']): G[a][k] = d
    return G
me = os.path.join(ext, 'part_%04d.parquet' % part)
mine = sorted(a for a in near if where.get(a) == me and near[a] in where and not (near.get(near[a]) == a and near[a] < a))
print('genomes of ours in this part', len(mine), flush=True)
GA = load(me, mine) if mine else {}
need = collections.defaultdict(set)
for a in mine: need[where[near[a]]].add(near[a])
GB = {}
for fn, accs in need.items(): GB.update(load(fn, accs))

def cusage(cnt):
    """codon counts (64) -> log conditional frequency of each codon given its amino acid, pseudocount 0.5"""
    lf = np.zeros(64)
    for a in set(AAI):
        k = np.where(AAI == a)[0]; x = cnt[k] + 0.5; lf[k] = np.log(x / x.sum())
    return lf
def sharp(cr, ca):
    num = den = 0.0
    for c, u in (('TTC', 'TTT'), ('TAC', 'TAT'), ('ATC', 'ATT'), ('AAC', 'AAT')):
        w = cr[IDX[c]] + cr[IDX[u]]
        num += w * np.log(((cr[IDX[c]] + 0.5) / (cr[IDX[u]] + 0.5)) / ((ca[IDX[c]] + 0.5) / (ca[IDX[u]] + 0.5))); den += w
    return num / den if den > 0 else float('nan')
def four(genes):
    M = np.zeros((4, 4))
    for ka, kb in genes:
        for u, v in zip(ka, kb):
            if u[:2] == v[:2] and u[:2] in F4: M[NI[u[2]], NI[v[2]]] += 1
    n = M.sum()
    if n < 200: return [len(genes), int(n), 'NA', 'NA', 'NA', 'NA']
    p = 1 - np.trace(M) / n; pi = (M.sum(0) + M.sum(1)) / (2 * n); b = 1 - (pi ** 2).sum()
    d = -b * np.log(1 - p / b) if p < 0.97 * b else float('nan')
    return [len(genes), int(n), '%.5f' % p, '%.5f' % d, '%.4f' % ((M.sum(1)[1] + M.sum(1)[3]) / n), '%.4f' % ((M.sum(0)[1] + M.sum(0)[3]) / n)]
SETS = ('all', 'core', 'ribo', 'low', 'high')
with open(sys.argv[4] + '.tmp', 'w') as f:
    f.write('acc\tnearest\tS_a\tS_b\t' + '\t'.join('%s_%s' % (x, s) for s in SETS for x in ('genes', 'n4', 'p4', 'd4', 'gc4_a', 'gc4_b')) + '\n')
    for a in mine:
        b = near[a]; A, Bg = GA.get(a, {}), GB.get(b, {}); G = {}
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
            keep = [(ca[i], cb[j]) for i, j in zip(ia, ib) if ca[i] in IDX and cb[j] in IDX]
            if len(keep) < 30: continue
            if np.mean([TR[u] == TR[v] for u, v in keep]) < 0.4: continue
            G[ko] = ([u for u, v in keep], [v for u, v in keep])
        if len(G) < 10: continue
        C = {ko: (np.bincount([IDX[c] for c in g[0]], minlength=64).astype(float), np.bincount([IDX[c] for c in g[1]], minlength=64).astype(float)) for ko, g in G.items()}
        rib = [ko for ko in G if ko in RIBO]; S = ['NA', 'NA']; score = {}
        if len(rib) >= 10:
            tot = [sum(C[ko][q] for ko in G) for q in (0, 1)]; tr = [sum(C[ko][q] for ko in rib) for q in (0, 1)]
            S = ['%.4f' % sharp(tr[q], tot[q]) for q in (0, 1)]
            w = [cusage(tr[q]) - cusage(tot[q]) for q in (0, 1)]
            for ko in G:
                if ko in RIBO or len(G[ko][0]) < 80: continue
                score[ko] = 0.5 * sum((C[ko][q] * w[q]).sum() / C[ko][q].sum() for q in (0, 1))
        med = np.median(list(score.values())) if score else 0.0
        sel = {'all': list(G), 'core': [k for k in G if k in CORE], 'ribo': rib, 'low': [k for k in score if score[k] <= med], 'high': [k for k in score if score[k] > med]}
        row = [a, b] + S
        for s in SETS: row += [str(x) for x in four([G[k] for k in sel[s]])]
        f.write('\t'.join(row) + '\n'); f.flush()
os.rename(sys.argv[4] + '.tmp', sys.argv[4])
print('done', flush=True)
