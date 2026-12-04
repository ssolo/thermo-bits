#!/usr/bin/env python3
"""Species tree against gene tree on the same samples (main RED design; the seed of a family is fixed by the draw and
the family name, as in axis.py, so seeds shared with axis.py --design RED give the same samples). Gene transfer
between thermophiles of different phyla would put shared residues on separate branches of the species tree, where the
model can only explain them by sharper profiles; on the family's own tree they are shared by descent. Fits per class:
  red     rf2 (LG, a rate per class, bank of 64 profiles) on the GTDB tree with RED branch lengths;
  gene    rf2 on the maximum likelihood tree of the class sample (IQ-TREE 2, LG+G4, -fast), its branch lengths
          (substitutions per site) used as the time axis;
  iqfree  IQ-TREE LG+BANK+G4, GTDB topology, free branch lengths;
  iqgene  IQ-TREE LG+BANK+G4, gene-tree topology, free branch lengths.
Also the share of the splits of the GTDB tree of the sample found in the gene tree.
usage: geneaxis.py <alndir> <cogs file> <out.tsv> <workdir> --seed s [--threads 2]     ASCII only."""
import sys, os, argparse, subprocess, re, zlib, gzip, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
from tree import newick, prune, parse
ap = argparse.ArgumentParser(); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out'); ap.add_argument('work')
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--threads', type=int, default=2)
a = ap.parse_args(); a.classes = 'tm'; a.nmax = 32; a.nmin = 10; a.exclude = ''; a.time = 'RED'
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
P = np.load(os.path.join(DATA, 'bank64.npy')); M = rf2.Model(P, 'LG', rf2.load_lg(os.path.join(DATA, 'lg.dat'))); NEX = os.path.join(DATA, 'bank64.nex')
def splits(T):
    tips = {}
    for v in T.order: tips[v] = {T.N[v]} if not T.ch[v] else set().union(*(tips[c] for c in T.ch[v]))
    allt = frozenset(tips[0]); ref = min(allt); out = set()
    for v, s_ in tips.items():
        if v == 0 or len(s_) < 2 or len(s_) > len(allt) - 2: continue
        s_ = frozenset(s_); out.add(s_ if ref not in s_ else allt - s_)
    return out
def write_tree(T, fn):
    Pp = np.full(len(T.B), -1)
    for v in range(len(T.B)):
        for c2 in T.ch[v]: Pp[c2] = v
    open(fn, 'w').write(newick(Pp, T.B, T.N))
def clean(pre):
    d = os.path.dirname(pre)
    for f_ in os.listdir(d):
        if f_.startswith(os.path.basename(pre) + '.'): os.remove(os.path.join(d, f_))
def iqmix(fa, nwk, pre):
    subprocess.run(['iqtree2', '-s', fa, '-te', nwk, '-m', 'LG+BANK+G4', '-mdef', NEX, '--prefix', pre, '-T', str(a.threads), '-redo', '-quiet'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    rep = open(pre + '.iqtree').read(); ll = float(re.search(r'Log-likelihood of the tree:\s*(-?[0-9.]+)', rep).group(1))
    tl = float(re.search(r'Total tree length \(sum of branch lengths\):\s*([0-9.eE+-]+)', rep).group(1))
    ck = gzip.open(pre + '.ckp.gz', 'rt').read(); w = np.array([float(x) for x in re.search(r'prop:\s*([^\n]+)', ck).group(1).split(',')])
    clean(pre); return tl, w / w.sum(), ll
def genetree(fa, pre):
    subprocess.run(['iqtree2', '-s', fa, '-m', 'LG+G4', '-fast', '--prefix', pre, '-T', str(a.threads), '-redo', '-quiet'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    s_ = open(pre + '.treefile').read(); clean(pre); return s_
os.makedirs(a.work, exist_ok=True); done = set()
if os.path.exists(a.out): done = {l.split('\t')[0] for l in open(a.out)}
f = open(a.out, 'a')
cols = ['cog', 'seed', 'n', 'L', 'split_gene_t', 'split_gene_m']
for x in ('red', 'gene'): cols += ['%s_%s' % (x, k) for k in ('mu_t', 'mu_m', 'll', 'D_t', 'D_m')]
for x in ('iqfree', 'iqgene'): cols += ['%s_%s' % (x, k) for k in ('len_t', 'len_m', 'D_t', 'D_m', 'll_t', 'll_m')]
if not done: f.write('\t'.join(cols) + '\n'); f.flush()
for cog in open(a.cogs).read().split():
    if cog in done: continue
    rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())])
    r = rf2.prepare(os.path.join(a.alndir, cog + '.aln'), tz, rng, a, None)
    if r is None: continue
    cls, A, n, nph = r; L = A.shape[1]
    phi = [np.bincount(A[c * n:(c + 1) * n][A[c * n:(c + 1) * n] < 20], minlength=20) + 1.0 for c in range(2)]; phi = [x / x.sum() for x in phi]
    kl = [(P * np.log2(P / phi[c][None, :])).sum(1) for c in range(2)]
    red = [cls[c][0] for c in range(2)]; Xs = [cls[c][1] for c in range(2)]; gene = []; sg = []; res = {'iqfree': [], 'iqgene': []}
    try:
        for c, tag in enumerate('tm'):
            pre = os.path.join(a.work, '%s_%s' % (cog, tag))
            with open(pre + '_aln.fa', 'w') as g:
                for k, x in Xs[c].items(): g.write('>%s\n%s\n' % (k, ''.join(rf2.AA[j] if j < 20 else '-' for j in x)))
            gs = genetree(pre + '_aln.fa', pre + '_G'); open(pre + '_gene.nwk', 'w').write(gs)
            pp, bb, nm = parse(gs); bb = np.maximum(bb, 1e-6); Tg = rf2.Tree(pp, bb, nm)
            assert {nm[v] for v in range(len(pp)) if not Tg.ch[v]} == set(Xs[c]), 'gene tree tips differ from the sample'
            gene.append(Tg); sr = splits(red[c]); sg.append(len(sr & splits(Tg)) / max(len(sr), 1))
            write_tree(red[c], pre + '_red.nwk')
            res['iqfree'].append(iqmix(pre + '_aln.fa', pre + '_red.nwk', pre + '_F')); res['iqgene'].append(iqmix(pre + '_aln.fa', pre + '_gene.nwk', pre + '_E'))
            for e in ('_aln.fa', '_red.nwk', '_gene.nwk'): os.remove(pre + e)
    except Exception as e:
        print('IQ-TREE step failed', cog, repr(e)[:200], flush=True); continue
    v = [cog, a.seed, n, L, '%.3f' % sg[0], '%.3f' % sg[1]]
    for trees in (red, gene):
        m1 = rf2.fit_family([(trees[c], Xs[c]) for c in range(2)], M)
        v += ['%.5g' % m1['mu'][0], '%.5g' % m1['mu'][1], '%.3f' % m1['ll']] + ['%.3f' % (L * (m1['w'][c] * kl[c]).sum()) for c in range(2)]
    for x in ('iqfree', 'iqgene'):
        q = res[x]; v += ['%.4f' % q[0][0], '%.4f' % q[1][0]] + ['%.3f' % (L * (q[c][1] * kl[c]).sum()) for c in range(2)] + ['%.3f' % q[0][2], '%.3f' % q[1][2]]
    f.write('\t'.join(map(str, v)) + '\n'); f.flush()
