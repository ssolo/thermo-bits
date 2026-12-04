#!/usr/bin/env python3
"""Replay the draws of genomes of axis.py and jack_win.py without fitting (same generator: seed and crc32 of the family
name; same options), to recover which genomes each family used. Design RED, classes tm, as run3.sbatch and run3p.sbatch.
usage (from anywhere): replay4.py <out.tsv> --seed S --tlo LO --thi HI [--mlo 20 --mhi 40] [--orders_per 4]
       [--nmax 32 --nmin 10] [--allow lo,hi[,free]]      Writes cog, class (t or m), accession, and to <out>.sum per family
cog, n, nphyla, tred_t, tred_m, tsub_t, tsub_m (genomes per class, candidate phyla, RED and bac120 branch length spanned
by the pruned GTDB tree of each class, as in the output of axis.py; a check that the replay drew the same genomes).
Reads only. ASCII only."""
import sys, os, zlib, argparse, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import rf2
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
ap = argparse.ArgumentParser(); ap.add_argument('out'); ap.add_argument('--seed', type=int, required=True)
ap.add_argument('--tlo', type=float, default=60.0); ap.add_argument('--thi', type=float, default=1e9)
ap.add_argument('--mlo', type=float, default=20.0); ap.add_argument('--mhi', type=float, default=40.0)
ap.add_argument('--orders_per', type=int, default=4); ap.add_argument('--nmax', type=int, default=32); ap.add_argument('--nmin', type=int, default=10)
ap.add_argument('--allow', default=None); ap.add_argument('--ratefile', default=os.path.join(DATA, 'rate_cov.tsv'))
ap.add_argument('--balance', action='store_true')
ap.add_argument('--match', type=int, default=0)
a = ap.parse_args(); a.design = 'RED'; a.time = 'RED'; a.classes = 'tm'; a.rr = None; a.exclude = ''; a.lean = True
if a.allow:                                                 # as axis.py
    q = a.allow.split(','); zlo, zhi = float(q[0]) * 1e6, float(q[1]) * 1e6; free = len(q) > 2
    L_ = open(a.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, iz, ih = hd.index('acc'), hd.index('genome_size'), hd.index('host_any')
    rf2.ALLOW = set()
    for l in L_[1:]:
        x = l.split('\t')
        if x[iz] in ('', 'NA') or not (zlo <= float(x[iz]) < zhi): continue
        if free and x[ih] != '0': continue
        rf2.ALLOW.add(x[ia])
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
aln = os.path.join(os.environ['THERMO_WORK'], 'pred', 'fam_Bacteria', 'aln')
with open(a.out + '.tmp', 'w') as f, open(a.out + '.sum.tmp', 'w') as fs:
    fs.write('cog\tn\tnphyla\ttred_t\ttred_m\ttsub_t\ttsub_m\n')
    for cog in open(os.path.join(DATA, 'cogs_all.txt')).read().split():
        rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())]); r = rf2.prepare(os.path.join(aln, cog + '.aln'), tz, rng, a, None)
        if r is None: continue
        fs.write('%s\t%d\t%d\t%.4f\t%.4f\t%.4f\t%.4f\n' % (cog, r[2], r[3], r[0][0][2], r[0][1][2], r[0][0][3], r[0][1][3]))
        for c in range(2):
            for acc in r[0][c][1]: f.write('%s\t%s\t%s\n' % (cog, 'tm'[c], acc))
os.replace(a.out + '.sum.tmp', a.out + '.sum'); os.replace(a.out + '.tmp', a.out)
