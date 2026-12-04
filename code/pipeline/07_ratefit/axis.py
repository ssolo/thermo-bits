#!/usr/bin/env python3
"""Which time tree: the same alignments fitted on every axis. For every family and draw one chronogram sample of
thermophiles and mesophiles is drawn as by rf2.py --time CHRONO (the seed of a family is fixed by the draw and the
family name, so every fit below sees identical sequences), then
  rf2 (LG, a rate per class, bank of 64 profiles) on three fixed trees of the same genomes:
      chr  the Figure 3 time tree of Davin et al. 2025 (Myr),
      red  the GTDB bac120 tree with relative evolutionary divergence as branch lengths,
      sub  the GTDB bac120 tree with its own branch lengths (substitutions in the 120 marker proteins, i.e. the
           lineage rates of the markers carried over to the family);
      each fit has the same parameters (two rates, one gamma shape, two weight vectors), so the log-likelihoods
      compare the trees directly;
  IQ-TREE 2 (LG+BANK+G4, -mdef bank64.nex) per class:
      iqred, iqchr  the RED tree and the chronogram, each scaled by one factor (-te -blscale),
      iqfree        free branch lengths on the GTDB topology (-te, no clock of any kind).
Plug-in counts as in rf2.py. Agreement of the two topologies: share of the splits of the GTDB tree of the sample
found in its chronogram tree.
With --design RED the sample is drawn as by rf2.py --time RED (up to two orders per phylum, any genome of the GTDB tree),
and only the RED and bac120 trees exist for it (chr and iqchr are left empty). IQ-TREE runs that fail are left empty.
usage: axis.py <alndir> <cogs file> <out.tsv> <workdir> --seed s [--design CHRONO|RED] [--classes tm|mm|sf] [--rr lo,hi] [--gc lo,hi] [--orders_per k] [--threads 2] [--nmax 32] [--nmin 10] [--mlo 20 --mhi 40] [--iqtree iqtree2]
ASCII only."""
import sys, os, argparse, subprocess, re, zlib, gzip, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
from tree import newick, prune
ap = argparse.ArgumentParser(); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out'); ap.add_argument('work')
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--threads', type=int, default=2); ap.add_argument('--design', default='CHRONO')
ap.add_argument('--classes', default='tm', help='tm, mm for two mesophile samples (the symmetric control), or sf for slow against fast mesophiles')
ap.add_argument('--ratefile', default=os.path.join(DATA, 'rate_cov.tsv')); ap.add_argument('--rq', type=float, default=0.25)
ap.add_argument('--rr', default=None, help='lo,hi: both classes only from genomes with lo <= relative marker rate < hi')
ap.add_argument('--orders_per', type=int, default=None)
ap.add_argument('--bank', default='bank64', help='profile bank: <name>.npy and <name>.nex in this directory')
ap.add_argument('--allow', default=None, help='lo,hi[,free]: only genomes with lo <= genome size (Mb) < hi, and host_any == 0 with free')
ap.add_argument('--tlo', type=float, default=60.0); ap.add_argument('--thi', type=float, default=1e9)
ap.add_argument('--lean', action='store_true', help='skip the rf2 fit on the bac120 branch lengths and the scaled IQ-TREE fits (columns left nan)')
ap.add_argument('--gc', default=None, help='lo,hi: both classes only from genomes with lo <= GC content of the genome (percent) < hi')
ap.add_argument('--nmax', type=int, default=32, help='genomes per class at most'); ap.add_argument('--nmin', type=int, default=10)
ap.add_argument('--mlo', type=float, default=20.0); ap.add_argument('--mhi', type=float, default=40.0, help='mesophile class: mlo <= t <= mhi')
ap.add_argument('--iqtree', default='iqtree2', help='IQ-TREE binary (iqtree2 for 2.3.6, iqtree3 for 3.0.1)')
ap.add_argument('--balance', action='store_true', help='same numbers of orders per phylum and of genomes per order in the two classes')
ap.add_argument('--match', type=int, default=0, help='of this many draws of a family keep the one in which the two classes span the most similar RED')
a = ap.parse_args(); a.exclude = ''; a.time = a.design
if a.rr: a.rr = tuple(float(x) for x in a.rr.split(','))
if a.classes == 'sf' or a.rr:
    L_ = open(a.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, ir = hd.index('acc'), hd.index('rate_phy')
    for l in L_[1:]:
        x = l.split('\t')
        if x[ir] not in ('', 'NA', 'nan'): rf2.RATE[x[ia]] = float(x[ir])
    v = np.array(list(rf2.RATE.values())); rf2.RATE['_lo'], rf2.RATE['_hi'] = np.quantile(v, a.rq), np.quantile(v, 1 - a.rq)
if a.allow:
    q = a.allow.split(','); zlo, zhi = float(q[0]) * 1e6, float(q[1]) * 1e6; free = len(q) > 2
    L_ = open(a.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, iz, ih = hd.index('acc'), hd.index('genome_size'), hd.index('host_any')
    rf2.ALLOW = set()
    for l in L_[1:]:
        x = l.split('\t')
        if x[iz] in ('', 'NA') or not (zlo <= float(x[iz]) < zhi): continue
        if free and x[ih] != '0': continue
        rf2.ALLOW.add(x[ia])
if a.gc:
    glo, ghi = (float(v) for v in a.gc.split(','))
    L_ = open(a.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, ig = hd.index('acc'), hd.index('gc_percentage'); ok = set()
    for l in L_[1:]:
        x = l.split('\t')
        if x[ig] not in ('', 'NA', 'nan') and glo <= float(x[ig]) < ghi: ok.add(x[ia])
    rf2.ALLOW = ok if rf2.ALLOW is None else rf2.ALLOW & ok
if a.classes == 'ls':
    L_ = open(a.ratefile).read().splitlines(); hd = L_[0].split('\t'); ia, iz = hd.index('acc'), hd.index('genome_size')
    for l in L_[1:]:
        x = l.split('\t')
        if x[iz] not in ('', 'NA', 'nan'): rf2.SIZE[x[ia]] = float(x[iz])
    v = np.array(list(rf2.SIZE.values())); rf2.SIZE['_lo'], rf2.SIZE['_hi'] = np.quantile(v, 0.25), np.quantile(v, 0.75)
    if a.rr: pass
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
ch = rf2.Chrono(tz, os.path.join(DATA, 'Figure3_timetree.nwk'), os.path.join(DATA, 'chrono_tips.tsv'))
P = np.load(os.path.join(DATA, a.bank + '.npy')); M = rf2.Model(P, 'LG', rf2.load_lg(os.path.join(DATA, 'lg.dat')))
NEX = os.path.join(DATA, a.bank + '.nex')
def splits(T):
    tips = {}
    for v in T.order:
        tips[v] = {T.N[v]} if not T.ch[v] else set().union(*(tips[c] for c in T.ch[v]))
    allt = frozenset(tips[0]); ref = min(allt); out = set()
    for v, s in tips.items():
        if v == 0 or len(s) < 2 or len(s) > len(allt) - 2: continue
        s = frozenset(s); out.add(s if ref not in s else allt - s)
    return out
def write_tree(T, fn):
    Pp = np.full(len(T.B), -1)
    for v in range(len(T.B)):
        for c2 in T.ch[v]: Pp[c2] = v
    open(fn, 'w').write(newick(Pp, T.B, T.N))
def iqtree(fa, nwk, pre, scaled):
    cmd = [a.iqtree, '-s', fa, '-te', nwk, '-m', 'LG+BANK+G4', '-mdef', NEX, '--prefix', pre, '-T', str(a.threads), '-redo', '-quiet']
    subprocess.run(cmd + (['-blscale'] if scaled else []), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    rep = open(pre + '.iqtree').read(); ll = float(re.search(r'Log-likelihood of the tree:\s*(-?[0-9.]+)', rep).group(1))
    tl = float(re.search(r'Total tree length \(sum of branch lengths\):\s*([0-9.eE+-]+)', rep).group(1))
    ck = gzip.open(pre + '.ckp.gz', 'rt').read()                                    # full precision, scaled and free alike
    w = np.array([float(x) for x in re.search(r'prop:\s*([^\n]+)', ck).group(1).split(',')])
    alpha = float(re.search(r'gamma_shape:\s*([0-9.eE+-]+)', ck).group(1)); assert len(w) == len(P)
    for f_ in os.listdir(os.path.dirname(pre)):
        if f_.startswith(os.path.basename(pre) + '.'): os.remove(os.path.join(os.path.dirname(pre), f_))
    return tl, alpha, w / w.sum(), ll
os.makedirs(a.work, exist_ok=True); done = set()
if os.path.exists(a.out): done = {l.split('\t')[0] for l in open(a.out)}
f = open(a.out, 'a')
AX = ('chr', 'red', 'sub'); IQ = ('iqred', 'iqchr', 'iqfree')
cols = ['cog', 'seed', 'n', 'nphyla', 'L', 'split_agree', 'counts_t', 'counts_m'] + ['t%s_%s' % (x, c) for x in AX for c in 'tm']
cols += ['%s_%s' % (x, k) for x in AX for k in ('mu_t', 'mu_m', 'alpha', 'll', 'D_t', 'D_m')]
cols += ['%s_%s' % (x, k) for x in IQ for k in ('len_t', 'len_m', 'alpha_t', 'alpha_m', 'D_t', 'D_m', 'll_t', 'll_m')]
if not done: f.write('\t'.join(cols) + '\n'); f.flush()
for cog in open(a.cogs).read().split():
    if cog in done: continue
    rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())])
    r = rf2.prepare(os.path.join(a.alndir, cog + '.aln'), tz, rng, a, ch)
    if r is None: continue
    cls, A, n, nph = r; L = A.shape[1]
    phi = [np.bincount(A[c * n:(c + 1) * n][A[c * n:(c + 1) * n] < 20], minlength=20) + 1.0 for c in range(2)]; phi = [x / x.sum() for x in phi]
    kl = [(P * np.log2(P / phi[c][None, :])).sum(1) for c in range(2)]
    def counts_D(B, ph):
        s = 0.0
        for j in range(B.shape[1]):
            x = B[:, j][B[:, j] < 20]; q = np.bincount(x, minlength=20) / max(len(x), 1); nz = q > 0; s += (q[nz] * np.log2(q[nz] / ph[nz])).sum()
        return s
    trees = {'chr': [], 'red': [], 'sub': []}; Xs = []
    for c in range(2):
        T, X, _, _ = cls[c]; Xs.append(X); names = set(X)
        if a.design == 'CHRONO': trees['chr'].append(T)
        for ax_, key in (('red', 'blen_red'), ('sub', 'blen')):
            p, b, nm = prune(tz['parent'], tz[key], tz['names'], names); trees[ax_].append(rf2.Tree(p, b, nm))
    sa = [len(splits(trees['red'][c]) & splits(trees['chr'][c])) / max(len(splits(trees['red'][c])), 1) for c in range(2)] if trees['chr'] else [np.nan]
    v = [cog, a.seed, n, nph, L, '%.3f' % np.mean(sa)] + ['%.3f' % counts_D(A[c * n:(c + 1) * n], phi[c]) for c in range(2)]
    v += ['%.4f' % trees[x][c].B.sum() if trees[x] else 'nan' for x in AX for c in range(2)]
    for x in AX:
        if not trees[x] or (a.lean and x == 'sub'): v += ['nan'] * 6; continue
        m1 = rf2.fit_family([(trees[x][c], Xs[c]) for c in range(2)], M)
        v += ['%.5g' % m1['mu'][0], '%.5g' % m1['mu'][1], '%.3f' % m1['alpha'], '%.3f' % m1['ll']] + ['%.3f' % (L * (m1['w'][c] * kl[c]).sum()) for c in range(2)]
    res = {x: [] for x in IQ}
    for c, tag in enumerate('tm'):
        pre = os.path.join(a.work, '%s_%s' % (cog, tag))
        with open(pre + '_aln.fa', 'w') as g:
            for k, x in Xs[c].items(): g.write('>%s\n%s\n' % (k, ''.join(rf2.AA[j] if j < 20 else '-' for j in x)))
        write_tree(trees['red'][c], pre + '_red.nwk')
        if trees['chr']: write_tree(trees['chr'][c], pre + '_chr.nwk')
        for key, nwk, tag, sc in (('iqred', '_red.nwk', '_R', True), ('iqchr', '_chr.nwk', '_C', True), ('iqfree', '_red.nwk', '_F', False)):
            if (key == 'iqchr' and not trees['chr']) or (a.lean and key == 'iqred'): res[key].append(None); continue
            try: res[key].append(iqtree(pre + '_aln.fa', pre + nwk, pre + tag, sc))
            except Exception as e: print('IQ-TREE failed', cog, c, key, repr(e)[:200], flush=True); res[key].append(None)
        for e in ('_aln.fa', '_red.nwk', '_chr.nwk'):
            if os.path.exists(pre + e): os.remove(pre + e)
        for f_ in os.listdir(a.work):
            if f_.startswith(os.path.basename(pre) + '_'): os.remove(os.path.join(a.work, f_))
    for x in IQ:
        q = res[x]
        if any(r_ is None for r_ in q): v += ['nan'] * 8; continue
        v += ['%.4f' % q[0][0], '%.4f' % q[1][0], '%.3f' % q[0][1], '%.3f' % q[1][1]] + ['%.3f' % (L * (q[c][2] * kl[c]).sum()) for c in range(2)] + ['%.3f' % q[0][3], '%.3f' % q[1][3]]
    f.write('\t'.join(map(str, v)) + '\n'); f.flush()
