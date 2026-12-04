#!/usr/bin/env python3
"""Exact calibration of the tilt estimator under mutation-selection dynamics (Halpern-Bruno, as in ratefit/hbsim.py).
For every profile P_k of the bank (bank weights), mesophile columns have psi = P_k and thermophile columns
psi_t ~ phi (P_k/phi)^(1+eps). For two sequences separated by a path of length t, the pair (a, b) has probability
psi(a) E_ab(t). Accepted substitutions: pairs with a != b, scored s = ln P_k(b) - ln P_k(a) (the mesophile log-profile
standing in for the language-model score, the same score for both classes); possible: the 19 alternatives of a at
the same sites. The tilts k of the two classes (same estimator and score bins as accept_curves2.npz) and identity are
computed for a grid of t; eps_est = k_t / k_m - 1 at matched identity, i.e. comparing the classes at the t that gives
the same identity. usage: tilt_calib.py accept_curves2.npz [eps 0.04]     ASCII only (numpy)."""
import sys, os, re, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
Z = np.load(sys.argv[1]); EPS = float(sys.argv[2]) if len(sys.argv) > 2 else 0.04
E = Z['edges']; x = (E[1:] + E[:-1]) / 2
P = np.load(paths.BANK); wb = np.load(paths.BANK_W); wb = wb / wb.sum()
LG = None
AA = re.search(r"^AA\s*=\s*'([A-Z]{20})'", open(os.path.join(paths.PIPELINE_RATEFIT, 'rf2.py')).read(), re.M).group(1)
def load_lg(fn):                                                  # as rf2.load_lg: PAML order, permuted to the order of the bank
    order = 'ARNDCQEGHILKMFPSTWYV'; v = [float(x) for x in open(fn).read().split()[:190]]; S = np.zeros((20, 20)); k = 0
    for i in range(1, 20):
        for j in range(i): S[i, j] = S[j, i] = v[k]; k += 1
    perm = [order.index(a) for a in AA]; return S[np.ix_(perm, perm)]
S = load_lg(paths.LG); phi0 = (wb[:, None] * P).sum(0); c0 = (phi0[:, None] * S * phi0[None, :]).sum()
def hb(prof):
    out = []
    for k in range(len(prof)):
        xx = prof[k] / phi0; Sab = np.log(xx[None, :]) - np.log(xx[:, None])
        with np.errstate(divide='ignore', invalid='ignore'): fix = np.where(np.abs(Sab) < 1e-8, 1.0, Sab / (1.0 - np.exp(-Sab)))
        Q = S * phi0[None, :] / c0 * fix; np.fill_diagonal(Q, 0); np.fill_diagonal(Q, -Q.sum(1))
        sp = np.sqrt(prof[k]); A = sp[:, None] * Q / sp[None, :]; A = (A + A.T) / 2; lam, U = np.linalg.eigh(A); out.append((lam, U, sp))
    return out
def tiltp(prof, eps):
    t = phi0[None, :] * (prof / phi0[None, :]) ** (1 + eps); return t / t.sum(1, keepdims=True)
Pm, Pt = P, tiltp(P, EPS); Hm, Ht = hb(Pm), hb(Pt)
score = np.log(P[:, None, :]) - np.log(P[:, :, None])          # s[k, a, b] = ln P_k(b) - ln P_k(a), same for both classes
bins = np.clip(np.digitize(score, E) - 1, 0, len(x) - 1)
def hist(H, prof, t):
    seen = np.zeros(len(x)); prop = np.zeros(len(x)); ident = 0.0
    for k in range(len(prof)):
        lam, U, sp = H[k]; Et = (U * np.exp(lam * t)[None, :]) @ U.T * (sp[None, :] / sp[:, None]); Et = np.clip(Et, 0, None)
        J = prof[k][:, None] * Et; ident += wb[k] * np.trace(J)
        off = J.copy(); np.fill_diagonal(off, 0); pa = off.sum(1)          # probability that the site differs, by a
        np.add.at(seen, bins[k].ravel(), (wb[k] * off).ravel())
        alt = np.ones((20, 20)); np.fill_diagonal(alt, 0)
        np.add.at(prop, bins[k].ravel(), (wb[k] * pa[:, None] * alt).ravel())
    return seen, prop, ident
def tilt(s, p):
    t = (s * x).sum() / s.sum(); lo, hi = -2.0, 5.0
    for _ in range(80):
        k = (lo + hi) / 2; w = p * np.exp(k * (x - x.max())); m = (w * x).sum() / w.sum()
        if m < t: lo = k
        else: hi = k
    return k
T = np.exp(np.linspace(np.log(0.02), np.log(20), 60)); rows = []
for t in T:
    sm, pm, im = hist(Hm, Pm, t); st, pt, it = hist(Ht, Pt, t); rows.append((t, im, tilt(sm, pm), it, tilt(st, pt)))
rows = np.array(rows)
print('eps %.3f; mean substitution rates: meso %.4f, thermo %.4f' % (EPS, *[sum(wb[k] * -(P_[k] * np.diag((H[k][1] * H[k][0][None, :]) @ H[k][1].T * (H[k][2][None, :] / H[k][2][:, None]))).sum() for k in range(64)) for H, P_ in ((Hm, Pm), (Ht, Pt))]))
print('   t    identity meso  k meso | identity thermo  k thermo')
for r in rows[::6]: print('%6.3f   %.3f        %.4f |  %.3f          %.4f' % tuple(r))
# matched identity: interpolate k_t at the identity of each meso point
order = np.argsort(rows[:, 3]); print('identity   k meso   k thermo (same identity)   eps_est')
for idt in (0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80, 0.90):
    km = np.interp(idt, rows[np.argsort(rows[:, 1]), 1], rows[np.argsort(rows[:, 1]), 2]); kt = np.interp(idt, rows[order, 3], rows[order, 4])
    print('  %.2f     %.4f   %.4f                     %+.4f' % (idt, km, kt, kt / km - 1))
print('same t (unmatched in identity): eps_est at t = 0.5, 1, 2: ' + ', '.join('%+.4f' % (np.interp(tt, rows[:, 0], rows[:, 4]) / np.interp(tt, rows[:, 0], rows[:, 2]) - 1) for tt in (0.5, 1, 2)))
if len(sys.argv) > 3:                                    # curves for the figure: eps_est against identity for several eps
    grid_id = np.round(np.arange(0.36, 0.905, 0.01), 3); curves = {}
    for e in [float(v) for v in sys.argv[3].split(',')]:
        Ht_ = hb(tiltp(P, e)); Pt_ = tiltp(P, e); rr = []
        for t in T:
            sm, pm, im = hist(Hm, Pm, t); st, pt, it = hist(Ht_, Pt_, t); rr.append((t, im, tilt(sm, pm), it, tilt(st, pt)))
        rr = np.array(rr); om, ot = np.argsort(rr[:, 1]), np.argsort(rr[:, 3])
        curves['eps_%g' % e] = np.interp(grid_id, rr[ot, 3], rr[ot, 4]) / np.interp(grid_id, rr[om, 1], rr[om, 2]) - 1
        print('eps %.3f: eps_est %.4f at identity %.2f, %.4f at %.2f' % (e, curves['eps_%g' % e][0], grid_id[0], curves['eps_%g' % e][-1], grid_id[-1]))
    np.savez(sys.argv[4] if len(sys.argv) > 4 else 'tilt_calib.npz', identity=grid_id, **curves)
