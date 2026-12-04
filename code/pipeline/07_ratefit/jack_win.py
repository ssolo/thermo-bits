#!/usr/bin/env python3
"""Jackknife over phyla for the windows of growth temperature (fit with free branch lengths). As jack_iq.py, for the
samples of axis.py --design RED --classes tm --orders_per k --tlo lo --thi hi [--nmax n] (the seed of a family is fixed
by the draw and the family name, so the same seed gives the same sample as axis.py): IQ-TREE LG+BANK+G4 with free
branch lengths on the GTDB topology is fitted to each class, and again for every phylum of the sample with its genomes
removed from both classes (topology pruned, compositions recomputed, columns as in the whole sample; skipped if a
class would keep fewer than --minkeep genomes). Sequences and tree are written as in axis.py, so that the whole
sample gives the numbers of axis.py (columns iqfree_*).
Output per family and draw: cog seed n nphyla L, then for the whole sample D_t D_m (stationary information, bits per
domain) len_t len_m (tree lengths of the fit) red_t red_m (RED spanned by the pruned GTDB tree), and jack: for every
phylum removed phylum:D_t:D_m:len_t:len_m:red_t:red_m:n_t:n_m, joined by ';'.
usage: jack_win.py <alndir> <cogs file> <out.tsv> <workdir> --seed s --tlo lo --thi hi [--orders_per 4] [--nmax 32]
       [--iqtree iqtree3] [--threads 1] [--minkeep 6]     ASCII only."""
import sys, os, argparse, subprocess, re, zlib, gzip, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
from tree import newick, prune
ap = argparse.ArgumentParser(); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out'); ap.add_argument('work')
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--threads', type=int, default=1); ap.add_argument('--minkeep', type=int, default=6)
ap.add_argument('--tlo', type=float, default=60.0); ap.add_argument('--thi', type=float, default=1e9)
ap.add_argument('--mlo', type=float, default=20.0); ap.add_argument('--mhi', type=float, default=40.0)
ap.add_argument('--orders_per', type=int, default=None); ap.add_argument('--nmax', type=int, default=32); ap.add_argument('--nmin', type=int, default=10)
ap.add_argument('--iqtree', default='iqtree2')
a = ap.parse_args(); a.classes = 'tm'; a.exclude = ''; a.time = 'RED'
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
P = np.load(os.path.join(DATA, 'bank64.npy')); NEX = os.path.join(DATA, 'bank64.nex')
def iqfree(X, names, pre):
    """stationary information (bits per domain), tree length of the fit and RED of the pruned tree for the genomes in names"""
    with open(pre + '.fa', 'w') as g:
        for k in names: g.write('>%s\n%s\n' % (k, ''.join(rf2.AA[j] if j < 20 else '-' for j in X[k])))
    p, b, nm = prune(tz['parent'], tz['blen_red'], tz['names'], set(names)); T = rf2.Tree(p, b, nm); Pp = np.full(len(T.B), -1)
    for v in range(len(T.B)):
        for c2 in T.ch[v]: Pp[c2] = v
    open(pre + '.nwk', 'w').write(newick(Pp, T.B, T.N))                      # as write_tree of axis.py
    subprocess.run([a.iqtree, '-s', pre + '.fa', '-te', pre + '.nwk', '-m', 'LG+BANK+G4', '-mdef', NEX, '--prefix', pre, '-T', str(a.threads), '-redo', '-quiet'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    rep = open(pre + '.iqtree').read(); tl = float(re.search(r'Total tree length \(sum of branch lengths\):\s*([0-9.eE+-]+)', rep).group(1))
    ck = gzip.open(pre + '.ckp.gz', 'rt').read(); w = np.array([float(x) for x in re.search(r'prop:\s*([^\n]+)', ck).group(1).split(',')])
    assert len(w) == len(P)
    d = os.path.dirname(pre)
    for f_ in os.listdir(d):
        if f_.startswith(os.path.basename(pre) + '.'): os.remove(os.path.join(d, f_))
    B = np.array([X[k] for k in names]); x = np.bincount(B[B < 20], minlength=20) + 1.0; phi = x / x.sum()
    L = B.shape[1]; return L * ((w / w.sum()) * (P * np.log2(P / phi[None, :])).sum(1)).sum(), tl, float(T.B.sum())
os.makedirs(a.work, exist_ok=True); done = set()
if os.path.exists(a.out): done = {l.split('\t')[0] for l in open(a.out)}
f = open(a.out, 'a')
if not done: f.write('cog\tseed\tn\tnphyla\tL\tD_t\tD_m\tlen_t\tlen_m\tred_t\tred_m\tjack\n'); f.flush()
for cog in open(a.cogs).read().split():
    if cog in done: continue
    fn = os.path.join(a.alndir, cog + '.aln'); rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())])
    r = rf2.prepare(fn, tz, rng, a, None)
    if r is None: continue
    cls, A, n, nph = r; L = A.shape[1]; H, _ = rf2.read(fn); phylum = {h[0]: h[3] for h in H}; Xs = [cls[c][1] for c in range(2)]
    pre = os.path.join(a.work, cog)
    try:
        q = [iqfree(Xs[c], list(Xs[c]), pre + '_' + 'tm'[c]) for c in range(2)]; out = []     # order of axis.py
        for p in sorted({phylum[g] for X in Xs for g in X}):
            keep = [[g for g in X if phylum[g] != p] for X in Xs]
            if min(len(k) for k in keep) < a.minkeep: continue
            j = [iqfree(Xs[c], keep[c], pre + '_' + 'tm'[c]) for c in range(2)]
            out.append('%s:%.3f:%.3f:%.4f:%.4f:%.4f:%.4f:%d:%d' % (p, j[0][0], j[1][0], j[0][1], j[1][1], j[0][2], j[1][2], len(keep[0]), len(keep[1])))
    except Exception as e:
        print('IQ-TREE failed', cog, repr(e)[:150], flush=True); continue
    f.write('\t'.join(map(str, [cog, a.seed, n, nph, L, '%.3f' % q[0][0], '%.3f' % q[1][0], '%.4f' % q[0][1], '%.4f' % q[1][1], '%.4f' % q[0][2], '%.4f' % q[1][2], ';'.join(out)])) + '\n'); f.flush()
