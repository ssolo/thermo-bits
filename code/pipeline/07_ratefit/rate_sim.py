#!/usr/bin/env python3
"""Does IQ-TREE with free branch lengths recover a known rate difference between the classes? As simiq.py, with the
design of the windows (RED design, four orders per phylum, thermophiles >= 60 C): columns are simulated on the trees of
the sample with the thermophile rate 0.7 times the mesophile one (rate: mesophile profiles in both; both: profiles of
each class) or with one rate (profile), then fitted by rf2 (rate per class on RED) and by IQ-TREE LG+BANK+G4 with free
branch lengths on the same topology; the ratio of tree lengths and the rf2 rate ratio are written (SI Table S15).
usage: rate_sim.py <alndir> <cogs> <out.tsv> <workdir> --seed s    (iqtree2 on the PATH)    ASCII only."""Does IQ-TREE with free branch lengths recover a known rate difference between the classes? As simiq.py, with the
design of the band runs (RED design, four orders per phylum, thermophiles >= 60 C): columns are simulated on the trees of
the sample with the thermophile rate 0.7 times the mesophile one (rate: mesophile profiles in both; both: profiles of
each class) or with one rate (profile), then fitted by rf2 (rate per class on RED) and by IQ-TREE LG+BANK+G4 with free
branch lengths; the tree length ratio and the rf2 rate ratio are written. Run from ratefit/.
usage: rate_sim.py <cogs> <out.tsv> <workdir> --seed s    ASCII only."""
import sys, os, argparse, subprocess, re, zlib, numpy as np
from types import SimpleNamespace
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
from tree import newick
ap = argparse.ArgumentParser(); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out'); ap.add_argument('work'); ap.add_argument('--seed', type=int, default=81001)
a = ap.parse_args()
arg = SimpleNamespace(seed=a.seed, design='RED', time='RED', classes='tm', orders_per=4, tlo=60.0, thi=200.0, rr=None, nmax=32, nmin=10, exclude='', lean=True)
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
P = np.load(os.path.join(DATA, 'bank64.npy')); M = rf2.Model(P, 'LG', rf2.load_lg(os.path.join(DATA, 'lg.dat'))); NEX = os.path.join(DATA, 'bank64.nex')
def write_tree(T, fn):
    Pp = np.full(len(T.B), -1)
    for v in range(len(T.B)):
        for c2 in T.ch[v]: Pp[c2] = v
    open(fn, 'w').write(newick(Pp, T.B, T.N))
def iqlen(fa, nwk, pre):
    subprocess.run(['iqtree2', '-s', fa, '-te', nwk, '-m', 'LG+BANK+G4', '-mdef', NEX, '--prefix', pre, '-T', '1', '-redo', '-quiet'],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    t = open(pre + '.treefile').read(); s = sum(float(x) for x in re.findall(r':([0-9.eE+-]+)', t))
    d = os.path.dirname(pre)
    for f_ in os.listdir(d):
        if f_.startswith(os.path.basename(pre) + '.'): os.remove(os.path.join(d, f_))
    return s
os.makedirs(a.work, exist_ok=True); done = set()
if os.path.exists(a.out): done = {l.split('\t')[0] for l in open(a.out)}
f = open(a.out, 'a')
if not done: f.write('cog\tsetting\tn\tL\ttrue_ratio\trf2_ratio\tfree_len_t\tfree_len_m\ttrue_len_t\ttrue_len_m\n'); f.flush()
for cog in open(a.cogs).read().split():
    if cog in done: continue
    rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())])
    r = rf2.prepare(os.path.join(a.alndir, cog + '.aln'), tz, rng, arg, None)
    if r is None: continue
    cls, A, n, nph = r; L = A.shape[1]; data = [(T, X) for T, X, _, _ in cls]
    base = rf2.fit_family(data, M)
    for scen in ('rate', 'profile', 'both'):
        k = 1.0 if scen == 'profile' else 0.7
        mus = [k * base['mu'][1], base['mu'][1]]
        ws = [base['w'][1], base['w'][1]] if scen == 'rate' else [base['w'][0], base['w'][1]]
        sims = [rf2.simulate(T, M, ws[c], mus[c], base['alpha'], L, rng) for c, (T, X) in enumerate(data)]
        sd = [(T, sims[c][0]) for c, (T, X) in enumerate(data)]
        m1 = rf2.fit_family(sd, M); ln = []
        try:
            for c, tag in enumerate('tm'):
                pre = os.path.join(a.work, '%s_%s_%s' % (cog, scen, tag))
                with open(pre + '.fa', 'w') as g:
                    for kk, x in sd[c][1].items(): g.write('>%s\n%s\n' % (kk, ''.join(rf2.AA[j] if j < 20 else '-' for j in x)))
                write_tree(data[c][0], pre + '.nwk'); ln.append(iqlen(pre + '.fa', pre + '.nwk', pre + '_F'))
                os.remove(pre + '.fa'); os.remove(pre + '.nwk')
        except Exception as e:
            print('IQ-TREE failed', cog, scen, repr(e)[:150], flush=True); continue
        tl = [mus[c] * float(np.sum(data[c][0].B)) for c in range(2)]
        f.write('\t'.join(map(str, [cog, scen, n, L, k, '%.4f' % (m1['mu'][0] / m1['mu'][1]), '%.4f' % ln[0], '%.4f' % ln[1], '%.4f' % tl[0], '%.4f' % tl[1]])) + '\n'); f.flush()
