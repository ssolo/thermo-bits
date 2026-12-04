#!/usr/bin/env python3
"""Simulations under mutation-selection dynamics with fixation probabilities (Halpern and Bruno), refitted with rf2.
For every family one RED-design sample is drawn (seed fixed by the draw and the family name) and rf2 is fitted to the
real data (mesophile weights, rates and gamma shape). Columns are then simulated on the trees of the sample:
mutation q0_ab = s_ab phi(b) / c0 (LG exchangeabilities, phi the mean composition of the bank, c0 the neutral rate),
fixation S/(1 - exp(-S)) with S = ln(psi(b)/phi(b)) - ln(psi(a)/phi(a)), i.e. psi ~ phi exp(2Nw) at stationarity,
so that a sharper profile lowers the substitution rate by itself. Mesophile columns: profile psi = P_k, k drawn with
the fitted mesophile weights. Thermophile columns: the same k, tilted by a steepening of selection by 1 + eps,
psi_t ~ phi (P_k/phi)^(1+eps). Settings: tilt (same mutation rate in both classes), rate (no tilt, thermophile
mutation rate 0.8 times the mesophile one), both. rf2 (rate per class, and one shared rate) and the counts are fitted
to the simulated alignments; the truth is the realised stationary information of the simulated columns against the
composition of each simulated class. usage: hbsim.py <alndir> <cogs> <out.tsv> --seed s --eps e     ASCII only."""
import sys, os, argparse, zlib, subprocess, re, gzip, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
DATA = os.environ.get('THERMO_BITS_DATA') or os.path.join(HERE, '..', '..', '..', 'data')   # small inputs: data/ of the repository
import rf2
ap = argparse.ArgumentParser(); ap.add_argument('alndir'); ap.add_argument('cogs'); ap.add_argument('out')
ap.add_argument('--seed', type=int, default=1); ap.add_argument('--eps', type=float, default=0.04)
ap.add_argument('--iq', default='', help='work dir: also fit IQ-TREE LG+BANK+G4 with free branch lengths on the GTDB topology')
a = ap.parse_args(); a.classes = 'tm'; a.nmax = 32; a.nmin = 10; a.exclude = ''; a.time = 'RED'
tz = dict(np.load(os.path.join(DATA, 'red_tree.npz'), allow_pickle=True)); tz['names'] = tz['names'].astype(object)
P = np.load(os.path.join(DATA, 'bank64.npy')); S = rf2.load_lg(os.path.join(DATA, 'lg.dat')); M = rf2.Model(P, 'LG', S)
wb = np.load(os.path.join(DATA, 'bank64_w.npy')); phi0 = (wb[:, None] * P).sum(0) / wb.sum()
c0 = (phi0[:, None] * S * phi0[None, :]).sum()
class HB:
    """same interface as rf2.Model for rf2.simulate: P (stationary profiles), exch 'LG', K, trans()"""
    def __init__(self, prof):
        self.P = prof; self.K = len(prof); self.exch = 'LG'; self.sp = np.sqrt(prof)
        self.lam = np.zeros((self.K, 20)); self.U = np.zeros((self.K, 20, 20))
        for k in range(self.K):
            x = prof[k] / phi0; Sab = np.log(x[None, :]) - np.log(x[:, None])
            with np.errstate(divide='ignore', invalid='ignore'): fix = np.where(np.abs(Sab) < 1e-8, 1.0, Sab / (1.0 - np.exp(-Sab)))
            Q = S * phi0[None, :] / c0 * fix; np.fill_diagonal(Q, 0); np.fill_diagonal(Q, -Q.sum(1))
            A = self.sp[k][:, None] * Q / self.sp[k][None, :]; A = (A + A.T) / 2; self.lam[k], self.U[k] = np.linalg.eigh(A)
    trans = rf2.Model.trans
def tilt(prof, eps):
    t = phi0[None, :] * (prof / phi0[None, :]) ** (1 + eps); return t / t.sum(1, keepdims=True)
HBm, HBt = HB(P), HB(tilt(P, a.eps))
def check(h, tag):
    # stationarity of psi and the mean substitution rate of the bank under the dynamics (weights of the bank)
    err, rate = 0.0, 0.0
    for k in range(h.K):
        Q = (h.U[k] * h.lam[k][None, :]) @ h.U[k].T * (h.sp[k][None, :] / h.sp[k][:, None]); err = max(err, np.abs(h.P[k] @ Q).max())
        rate += wb[k] / wb.sum() * -(h.P[k] * np.diag(Q)).sum()
    print('%s: max |psi Q| %.2e, mean substitution rate %.4f' % (tag, err, rate), flush=True)
check(HBm, 'mesophile profiles'); check(HBt, 'tilted profiles, eps %.3f' % a.eps)
def counts_D(B, ph):
    s = 0.0
    for j in range(B.shape[1]):
        x = B[:, j][B[:, j] < 20]; q = np.bincount(x, minlength=20) / max(len(x), 1); nz = q > 0; s += (q[nz] * np.log2(q[nz] / ph[nz])).sum()
    return s
done = set()
if os.path.exists(a.out): done = {l.split('\t')[0] + '|' + l.split('\t')[1] for l in open(a.out)}
f = open(a.out, 'a')
if not done: f.write('cog\tsetting\teps\tn\tL\treal_dD\tfit_dD\tone_dD\tcounts_dD\tfit_lr\ttrue_mu_ratio\tiqfree_dD\n'); f.flush()
for cog in open(a.cogs).read().split():
    if cog + '|tilt' in done: continue
    rng = np.random.default_rng([a.seed, zlib.crc32(cog.encode())])
    r = rf2.prepare(os.path.join(a.alndir, cog + '.aln'), tz, rng, a, None)
    if r is None: continue
    cls, A, n, nph = r; L = A.shape[1]; data = [(T, X) for T, X, _, _ in cls]
    base = rf2.fit_family(data, M); mu_m = base['mu'][1]
    for setting, models, mus in (('tilt', (HBt, HBm), (mu_m, mu_m)), ('rate', (HBm, HBm), (0.8 * mu_m, mu_m)), ('both', (HBt, HBm), (0.8 * mu_m, mu_m))):
        sims = [rf2.simulate(T, models[c], base['w'][1], mus[c], base['alpha'], L, rng) for c, (T, X) in enumerate(data)]
        sd = [(T, sims[c][0]) for c, (T, X) in enumerate(data)]
        phi = []
        for c in range(2):
            B = np.array(list(sd[c][1].values())); x = np.bincount(B.ravel(), minlength=20) + 1.0; phi.append(x / x.sum())
        kl = [(P * np.log2(P / phi[c][None, :])).sum(1) for c in range(2)]
        real = [(sims[c][1] * np.log2(sims[c][1] / phi[c][None, :])).sum() for c in range(2)]
        m1 = rf2.fit_family(sd, M); m0 = rf2.fit_family(sd, M, shared_mu=True)
        fD = L * (m1['w'][0] * kl[0]).sum() - L * (m1['w'][1] * kl[1]).sum(); oD = L * (m0['w'][0] * kl[0]).sum() - L * (m0['w'][1] * kl[1]).sum()
        cD = counts_D(np.array(list(sd[0][1].values())), phi[0]) - counts_D(np.array(list(sd[1][1].values())), phi[1])
        iqD = float('nan')
        if a.iq:
            from tree import newick
            os.makedirs(a.iq, exist_ok=True); dd = []
            try:
                for c, tag in enumerate('tm'):
                    pre = os.path.join(a.iq, '%s_%s_%s' % (cog, setting, tag)); T = data[c][0]
                    with open(pre + '.fa', 'w') as g:
                        for k_, x in sd[c][1].items(): g.write('>%s\n%s\n' % (k_, ''.join(rf2.AA[j] for j in x)))
                    Pp = np.full(len(T.B), -1)
                    for v in range(len(T.B)):
                        for c2 in T.ch[v]: Pp[c2] = v
                    open(pre + '.nwk', 'w').write(newick(Pp, T.B, T.N))
                    subprocess.run(['iqtree2', '-s', pre + '.fa', '-te', pre + '.nwk', '-m', 'LG+BANK+G4', '-mdef', os.path.join(DATA, 'bank64.nex'), '--prefix', pre + '_F', '-T', '2', '-redo', '-quiet'],
                                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
                    ck = gzip.open(pre + '_F.ckp.gz', 'rt').read(); w = np.array([float(x) for x in re.search(r'prop:\s*([^\n]+)', ck).group(1).split(',')]); w /= w.sum()
                    dd.append(L * (w * kl[c]).sum())
                    for f_ in os.listdir(a.iq):
                        if f_.startswith(os.path.basename(pre)): os.remove(os.path.join(a.iq, f_))
                iqD = dd[0] - dd[1]
            except Exception as e: print('IQ-TREE failed', cog, setting, repr(e)[:120], flush=True)
        f.write('\t'.join(map(str, [cog, setting, a.eps, n, L, '%.3f' % (real[0] - real[1]), '%.3f' % fD, '%.3f' % oD, '%.3f' % cD,
                '%.4f' % np.log2(m1['mu'][0] / m1['mu'][1]), '%.3f' % (mus[0] / mus[1]), '%.3f' % iqD])) + '\n'); f.flush()
