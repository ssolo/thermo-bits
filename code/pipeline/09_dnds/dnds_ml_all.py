#!/usr/bin/env python3
"""Pairwise dN and dS by maximum likelihood (PAML codeml, runmode -2, F3x4 codon frequencies, kappa estimated) and by yn00
(Yang and Nielsen 2000) of every GTDB species representative against its nearest genome in the GTDB tree.
usage: dnds_ml_all.py extdir nearest_all.tsv part_index out.tsv paml_src_dir core_kos.txt acc_part_index.tsv ribosomal_kos.txt
Of a mutually nearest pair only the smaller accession is run. Besides the sets "all" and "core" the ribosomal protein KOs are
run as set "ribo". A second file (out.tsv.aa) has per pair the counts of aligned amino acid pairs of set "all" (20 identical
and 190 different unordered pairs, alphabet ACDEFGHIKLMNPQRSTVWY).
Genes and codon alignments as in dnds_pairs.py. The codon alignments of all shared single-copy KO genes of a pair are concatenated
(set "all"), and those of the core KOs separately (set "core"). Output per pair and set: genes, codons, GC3 of both genomes, and
t, S, N, omega, dN, dS of codeml, kappa, omega, dN, dS of yn00. ASCII only."""
import re, subprocess, tempfile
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
PAML = os.path.abspath(sys.argv[5]); CORE = set(open(sys.argv[6]).read().split())
near = {}
for l in open(sys.argv[2]):
    p = l.split('\t')
    if p[0] != 'acc': near[p[0]] = p[1]
RIBO = set(open(sys.argv[8]).read().split()); where = {}
for l in open(sys.argv[7]):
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

CTL = "seqfile = aln.phy\noutfile = out\nnoisy = 0\nverbose = 0\nrunmode = -2\nseqtype = 1\nCodonFreq = 2\nmodel = 0\nNSsites = 0\nicode = 0\nfix_kappa = 0\nkappa = 2\nfix_omega = 0\nomega = 0.1\ncleandata = 1\n"
YCTL = "seqfile = aln.phy\noutfile = yout\nverbose = 0\nicode = 0\nweighting = 0\ncommonf3x4 = 0\n"
NUM = r'([-+0-9.eE]+|nan|inf)'
def run(sa, sb):
    with tempfile.TemporaryDirectory() as d:
        open(os.path.join(d, 'aln.phy'), 'w').write(' 2 %d\nA  %s\nB  %s\n' % (len(sa), sa, sb))
        open(os.path.join(d, 'codeml.ctl'), 'w').write(CTL); open(os.path.join(d, 'yn00.ctl'), 'w').write(YCTL)
        r = ['NA'] * 6; y = ['NA'] * 4
        try:
            subprocess.run([os.path.join(PAML, 'codeml'), 'codeml.ctl'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, timeout=1200)
            m = re.search(r't=\s*' + NUM + r'\s+S=\s*' + NUM + r'\s+N=\s*' + NUM + r'\s+dN/dS=\s*' + NUM + r'\s+dN\s*=\s*' + NUM + r'\s+dS\s*=\s*' + NUM, open(os.path.join(d, 'out')).read())
            if m: r = list(m.groups())
        except Exception as e: print('codeml failed', e, flush=True)
        try:
            subprocess.run([os.path.join(PAML, 'yn00'), 'yn00.ctl'], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL, timeout=600)
            t = open(os.path.join(d, 'yout')).read(); t = t[t.index('(B) Yang & Nielsen'):]
            m = re.search(r'\n\s*2\s+1\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s+' + NUM + r'\s*\+-\s*' + NUM + r'\s+' + NUM, t)
            if m: g = m.groups(); y = [g[3], g[4], g[5], g[7]]
        except Exception as e: print('yn00 failed', e, flush=True)
    return r, y
def gc3(s): return sum(s[i] in 'GC' for i in range(2, len(s), 3)) / max(1, len(s) // 3)
with open(sys.argv[4] + '.tmp', 'w') as f, open(sys.argv[4] + '.aa.tmp', 'w') as fa:
    f.write('acc\tnearest\tset\tgenes\tcodons\tgc3_a\tgc3_b\tt\tS\tN\tomega\tdN\tdS\tyn_kappa\tyn_omega\tyn_dN\tyn_dS\n')
    for a in mine:
        b = near[a]; A, Bg = GA.get(a, {}), GB.get(b, {}); P = {'all': [[], [], 0], 'core': [[], [], 0], 'ribo': [[], [], 0]}; M = np.zeros((20, 20), dtype=np.int64)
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
            for u, v in keep:
                i, j = AI[TR[u]], AI[TR[v]]; M[min(i, j), max(i, j)] += 1
            for key in ['all'] + (['core'] if ko in CORE else []) + (['ribo'] if ko in RIBO else []):
                P[key][0].append(''.join(u for u, v in keep)); P[key][1].append(''.join(v for u, v in keep)); P[key][2] += 1
        fa.write('\t'.join([a, b] + [str(M[i, i]) for i in range(20)] + [str(M[i, j]) for i in range(20) for j in range(i + 1, 20)]) + '\n')
        for key in ('all', 'core', 'ribo'):
            if P[key][2] < 10: continue
            sa, sb = ''.join(P[key][0]), ''.join(P[key][1]); r, y = run(sa, sb)
            f.write('\t'.join([a, b, key, str(P[key][2]), str(len(sa) // 3), '%.4f' % gc3(sa), '%.4f' % gc3(sb)] + r + y) + '\n'); f.flush()
        print(a, b, 'genes', P['all'][2], P['core'][2], P['ribo'][2], flush=True)
os.rename(sys.argv[4] + '.aa.tmp', sys.argv[4] + '.aa'); os.rename(sys.argv[4] + '.tmp', sys.argv[4])
