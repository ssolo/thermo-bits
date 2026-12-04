#!/usr/bin/env python3
"""The estimators on simulated alignments, including IQ-TREE with free branch lengths. For every family one RED-design
sample is drawn (seed fixed by the draw and the family name), rf2 is fitted to the real data, and columns are simulated
on the trees of the sample as in rf2.py sim (rate: thermophile rate 0.7 times the mesophile one, mesophile profiles in
both; profile: one rate, the profiles fitted to each class; both). The simulated alignments are fitted by rf2 (rate per
class, RED), by IQ-TREE LG+BANK+G4 with the RED tree scaled (-blscale) and with free branch lengths on the GTDB topology,
and counted; the truth is the stationary information realised in the simulated columns. All differences use the
composition of the real class samples, as in rf2.py sim. usage: simiq.py <alndir> <cogs> <out.tsv> <workdir> --seed s"""
import sys, os, argparse, subprocess, re, zlib, gzip, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
from tree import newick
ap = argparse.ArgumentParser(); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out'); ap.add_argument('work')
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--threads', type=int, default=2)
a = ap.parse_args(); a.classes = 'tm'; a.nmax = 32; a.nmin = 10; a.exclude = ''; a.time = 'RED'
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
P = np.load(os.path.join(DATA, 'bank64.npy')); M = rf2.Model(P, 'LG', rf2.load_lg(os.path.join(DATA, 'lg.dat'))); NEX = os.path.join(DATA, 'bank64.nex')
def write_tree(T, fn):
    Pp = np.full(len(T.B), -1)
    for v in range(len(T.B)):
        for c2 in T.ch[v]: Pp[c2] = v
    open(fn, 'w').write(newick(Pp, T.B, T.N))
def iq(fa, nwk, pre, scaled):
    subprocess.run(['iqtree2', '-s', fa, '-te', nwk, '-m', 'LG+BANK+G4', '-mdef', NEX, '--prefix', pre, '-T', str(a.threads), '-redo', '-quiet'] + (['-blscale'] if scaled else []),
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    ck = gzip.open(pre + '.ckp.gz', 'rt').read(); w = np.array([float(x) for x in re.search(r'prop:\s*([^\n]+)', ck).group(1).split(',')])
    d = os.path.dirname(pre)
    for f_ in os.listdir(d):
        if f_.startswith(os.path.basename(pre) + '.'): os.remove(os.path.join(d, f_))
    return w / w.sum()
def counts_D(B, ph):
    s = 0.0
    for j in range(B.shape[1]):
        x = B[:, j][B[:, j] < 20]; q = np.bincount(x, minlength=20) / max(len(x), 1); nz = q > 0; s += (q[nz] * np.log2(q[nz] / ph[nz])).sum()
    return s
os.makedirs(a.work, exist_ok=True); done = set()
if os.path.exists(a.out): done = {l.split('\t')[0] for l in open(a.out)}
f = open(a.out, 'a')
if not done: f.write('cog\tsetting\tn\tL\treal_dD\trf2_dD\tiqred_dD\tiqfree_dD\tcounts_dD\n'); f.flush()
for cog in open(a.cogs).read().split():
    if cog in done: continue
    rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())])
    r = rf2.prepare(os.path.join(a.alndir, cog + '.aln'), tz, rng, a, None)
    if r is None: continue
    cls, A, n, nph = r; L = A.shape[1]; data = [(T, X) for T, X, _, _ in cls]
    phi = [np.bincount(A[c * n:(c + 1) * n][A[c * n:(c + 1) * n] < 20], minlength=20) + 1.0 for c in range(2)]; phi = [x / x.sum() for x in phi]
    kl = [(P * np.log2(P / phi[c][None, :])).sum(1) for c in range(2)]
    base = rf2.fit_family(data, M)
    for scen in ('rate', 'profile', 'both'):
        mus = [0.7 * base['mu'][1] if scen != 'profile' else base['mu'][1], base['mu'][1]]
        ws = [base['w'][1], base['w'][1]] if scen == 'rate' else [base['w'][0], base['w'][1]]
        sims = [rf2.simulate(T, M, ws[c], mus[c], base['alpha'], L, rng) for c, (T, X) in enumerate(data)]
        sd = [(T, sims[c][0]) for c, (T, X) in enumerate(data)]
        real = [(sims[c][1] * np.log2(sims[c][1] / phi[c][None, :])).sum() for c in range(2)]
        m1 = rf2.fit_family(sd, M); rfD = [L * (m1['w'][c] * kl[c]).sum() for c in range(2)]
        iqD = {'R': [], 'F': []}
        try:
            for c, tag in enumerate('tm'):
                pre = os.path.join(a.work, '%s_%s_%s' % (cog, scen, tag))
                with open(pre + '.fa', 'w') as g:
                    for k, x in sd[c][1].items(): g.write('>%s\n%s\n' % (k, ''.join(rf2.AA[j] if j < 20 else '-' for j in x)))
                write_tree(data[c][0], pre + '.nwk')
                for t_, sc in (('R', True), ('F', False)): iqD[t_].append(L * (iq(pre + '.fa', pre + '.nwk', pre + '_' + t_, sc) * kl[c]).sum())
                os.remove(pre + '.fa'); os.remove(pre + '.nwk')
        except Exception as e:
            print('IQ-TREE failed', cog, scen, repr(e)[:150], flush=True); continue
        cD = [counts_D(np.array(list(sd[c][1].values())), phi[c]) for c in range(2)]
        f.write('\t'.join(map(str, [cog, scen, n, L, '%.3f' % (real[0] - real[1]), '%.3f' % (rfD[0] - rfD[1]), '%.3f' % (iqD['R'][0] - iqD['R'][1]),
                                    '%.3f' % (iqD['F'][0] - iqD['F'][1]), '%.3f' % (cD[0] - cD[1])])) + '\n'); f.flush()
