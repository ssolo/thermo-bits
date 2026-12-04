#!/usr/bin/env python3
"""What the two sampling designs draw: replays the samples of a finished rf2.py fit run (fit mode draws its random
numbers only when sampling, one generator per chunk seeded with the chunk index + 1 unless --seed was given) and
records per family the mean growth temperature of each class, the number of phyla and orders, the bac120 tree length
per genome, and the phyla of the thermophile sample. usage: design_stats.py <run dir> RED|CHRONO <out.tsv> [--seed s]
ASCII only."""
import sys, os, glob, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
ap = argparse.ArgumentParser(); ap.add_argument('run'); ap.add_argument('time'); ap.add_argument('out'); ap.add_argument('--seed', type=int, default=None)
a = ap.parse_args(); a.classes = 'tm'; a.nmax = 32; a.nmin = 10; a.exclude = ''
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
ch = rf2.Chrono(tz, os.path.join(DATA, 'Figure3_timetree.nwk'), os.path.join(DATA, 'chrono_tips.tsv')) if a.time == 'CHRONO' else None
aln = os.path.join(os.environ['THERMO_WORK'], 'pred', 'fam_Bacteria', 'aln')
f = open(a.out, 'w'); f.write('cog\tn\tnphyla\togt_t\togt_m\torders_t\torders_m\tsubpg_t\tsubpg_m\tphyla_t\n')
chunks = sorted(glob.glob(os.path.join(a.run, 'chunks', 'c_*.txt')), key=lambda p: int(p.split('_')[-1].split('.')[0]))
for cf in chunks:
    k = int(cf.split('_')[-1].split('.')[0]); rng = np.random.default_rng(a.seed if a.seed is not None else k + 1)
    for cog in open(cf).read().split():
        fn = os.path.join(aln, cog + '.aln'); r = rf2.prepare(fn, tz, rng, a, ch)
        if r is None: continue
        cls, A, n, nph = r; H, _ = rf2.read(fn); info = {h[0]: h for h in H}
        row = [cog, n, nph]
        for c in range(2): row.append('%.2f' % np.mean([float(info[g][1]) for g in cls[c][1]]))
        for c in range(2): row.append(len({(info[g][3], info[g][4]) for g in cls[c][1]}))
        for c in range(2): row.append('%.4f' % (cls[c][3] / n))
        row.append(','.join(sorted(info[g][3] for g in cls[0][1])))
        f.write('\t'.join(map(str, row)) + '\n'); f.flush()
