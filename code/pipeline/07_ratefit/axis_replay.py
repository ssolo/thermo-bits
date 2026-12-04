#!/usr/bin/env python3
"""Replays the samples of axis.py runs (one generator per family, seeded with [seed, crc32(cog)]) and records per family
the mean growth temperature and the mean relative marker rate (rate_phy of rate_cov.tsv) of the genomes drawn in each
class. usage: axis_replay.py <cogs> <out.tsv> --seed s [--rr lo,hi] [--orders_per k] [--design RED]     ASCII only."""
import sys, os, argparse, zlib, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
ap = argparse.ArgumentParser(); ap.add_argument('cogs'); ap.add_argument('out'); ap.add_argument('--seed', type=int, required=True)
ap.add_argument('--rr', default=None); ap.add_argument('--orders_per', type=int, default=None); ap.add_argument('--design', default='RED')
ap.add_argument('--classes', default='tm'); ap.add_argument('--ratefile', default=os.path.join(DATA, 'rate_cov.tsv'))
a = ap.parse_args(); a.nmax = 32; a.nmin = 10; a.exclude = ''; a.time = a.design
RATE = {}
L_ = open(a.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, ir = hd.index('acc'), hd.index('rate_phy')
for l in L_[1:]:
    x = l.split('\t')
    if x[ir] not in ('', 'NA', 'nan'): RATE[x[ia]] = float(x[ir])
if a.rr:
    a.rr = tuple(float(x) for x in a.rr.split(',')); rf2.RATE.update(RATE)
aln = os.path.join(os.environ['THERMO_WORK'], 'pred', 'fam_Bacteria', 'aln'); f = open(a.out, 'w'); f.write('cog\tn\togt_t\togt_m\trate_t\trate_m\tnrate_t\tnrate_m\n')
for cog in open(a.cogs).read().split():
    rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())]); fn = os.path.join(aln, cog + '.aln')
    # the random draws of rf2.prepare for the RED design, without the tree pruning (which uses no random numbers)
    H, S = rf2.read(fn)
    pick, nph = rf2.candidates(H, a.classes, rng, orders_per=a.orders_per or 2, genera_per=2, exclude=set(), tlo=60.0, thi=1e9, rr=a.rr)
    n = min(len(pick[0]), len(pick[1]), a.nmax)
    if n < a.nmin: continue
    idx = [list(rng.choice(pick[c], n, replace=False)) for c in range(2)]
    drawn = [[H[i][0] for i in idx[c]] for c in range(2)]; info = {h[0]: h for h in H}; row = [cog, n]
    for c in range(2): row.append('%.2f' % np.mean([float(info[g][1]) for g in drawn[c]]))
    rs = [[RATE[g] for g in drawn[c] if g in RATE] for c in range(2)]
    row += ['%.4f' % np.mean(x) if x else 'nan' for x in rs] + [len(x) for x in rs]
    f.write('\t'.join(map(str, row)) + '\n'); f.flush()
