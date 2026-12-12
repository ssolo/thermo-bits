#!/usr/bin/env python3
"""Tilt of accepted substitutions matched on divergence within families (from plm_tilt/accept_curves2.npz: per family,
class, identity bin of the pair and score bin, the numbers of accepted and possible substitutions). The tilt k of a
cell solves <s>_possible weighted by exp(k s) = <s>_accepted, with s the centre of the score bin. For every family and
identity bin in which both classes have at least MIN accepted substitutions, the relative difference
k_thermophiles / k_mesophiles - 1 is computed; these are averaged with weights min(accepted) over the cells, per identity
bin and overall, with a bootstrap over families; for comparison the same without matching (all pairs of a family
pooled). usage: tilt_matched.py accept_curves2.npz [MIN 30]     ASCII only (numpy)."""
import sys, numpy as np
Z = np.load(sys.argv[1]); MIN = int(sys.argv[2]) if len(sys.argv) > 2 else 30
E, IDE, S, P = Z['edges'], Z['idedges'], Z['seen'], Z['prop']; x = (E[1:] + E[:-1]) / 2; F = S.shape[0]
def tilt(s, p):
    if s.sum() < 1 or p.sum() < 1: return np.nan
    t = (s * x).sum() / s.sum(); lo, hi = 0.0, 5.0
    for _ in range(60):
        k = (lo + hi) / 2; w = p * np.exp(k * (x - x.max())); m = (w * x).sum() / w.sum()
        if m < t: lo = k
        else: hi = k
    return k
K = np.full((F, 2, len(IDE) - 1), np.nan); N = S.sum(axis=3)
for f in range(F):
    for c in range(2):
        for b in range(len(IDE) - 1):
            if N[f, c, b] >= MIN: K[f, c, b] = tilt(S[f, c, b], P[f, c, b])
R = K[:, 0, :] / K[:, 1, :] - 1; W = np.minimum(N[:, 0, :], N[:, 1, :]); ok = np.isfinite(R)
def wmean(idx):
    r, w, o = R[idx], W[idx], ok[idx]; return (r[o] * w[o]).sum() / w[o].sum()
rng = np.random.default_rng(1); allf = np.arange(F)
boot = [wmean(rng.integers(0, F, F)) for _ in range(2000)]
print('families %d; cells with both classes >= %d accepted: %d' % (F, MIN, ok.sum()))
print('matched within family and identity bin: relative tilt difference %+.4f (%+.4f to %+.4f)' % (wmean(allf), *np.percentile(boot, [2.5, 97.5])))
for b in range(len(IDE) - 1):
    o = ok[:, b]
    if o.sum() < 10: continue
    bb = [((R[i, b][ok[i, b]] * W[i, b][ok[i, b]]).sum() / W[i, b][ok[i, b]].sum()) for i in [rng.integers(0, F, F) for _ in range(500)] if ok[i, b].any()]
    print('  identity %.2f to %.2f: cells %4d  k thermophiles %.3f  k mesophiles %.3f  relative %+.4f (%+.4f to %+.4f)' % (
        IDE[b], min(IDE[b + 1], 1.0), o.sum(), np.nanmedian(K[o, 0, b]), np.nanmedian(K[o, 1, b]), (R[o, b] * W[o, b]).sum() / W[o, b].sum(), *np.percentile(bb, [2.5, 97.5])))
# unmatched: all identity bins of a family pooled
U = np.array([[tilt(S[f, c].sum(0), P[f, c].sum(0)) for c in range(2)] for f in range(F)])
d = U[:, 0] - U[:, 1]; okf = np.isfinite(d)
bu = [np.median(d[okf][rng.integers(0, okf.sum(), okf.sum())]) for _ in range(2000)]
print('unmatched (all pairs of a family): median k thermophiles %.3f, mesophiles %.3f, difference %+.4f (%+.4f to %+.4f)' % (np.nanmedian(U[:, 0]), np.nanmedian(U[:, 1]), np.median(d[okf]), *np.percentile(bu, [2.5, 97.5])))
idt = (S[:, 0].sum(axis=(0, 2)) * (IDE[1:] + IDE[:-1]) / 2).sum() / S[:, 0].sum(); idm = (S[:, 1].sum(axis=(0, 2)) * (IDE[1:] + IDE[:-1]) / 2).sum() / S[:, 1].sum()
print('mean identity of the accepted substitutions: thermophiles %.3f, mesophiles %.3f' % (idt, idm))
# all families pooled, per identity bin and class (the tilt rises with the identity of the pair in both classes)
Sp, Pp = S.sum(axis=0), P.sum(axis=0)
for b in range(len(IDE) - 1):
    print('  all families pooled, identity %.2f to %.2f: k thermophiles %.3f  k mesophiles %.3f' % (IDE[b], min(IDE[b + 1], 1.0), tilt(Sp[0, b], Pp[0, b]), tilt(Sp[1, b], Pp[1, b])))
