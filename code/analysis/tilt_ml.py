#!/usr/bin/env python3
"""Maximum-likelihood steepening of the tilt of accepted substitutions, matched on family and divergence.
Input plm_tilt/accept_curves2.npz: per family f, class c (0 thermophiles, 1 mesophiles), identity bin b of the pair and
score bin, the numbers of accepted (seen) and possible (prop) substitutions. Model: in cell (f, b) the accepted scores of
class c follow prop * exp(k_fb (1 + eps [c = 0]) s), with one tilt k_fb per family and identity bin shared by the two
classes and one steepening eps of the thermophiles. eps is estimated by profile likelihood (k_fb maximised for each
eps on a grid), with a bootstrap over families (per-family profile log-likelihoods resampled). Also per identity bin
(one eps per bin) and without matching on divergence (all identity bins of a family pooled into one cell).
usage: tilt_ml.py accept_curves2.npz [nboot 2000] [out.npz]     ASCII only (numpy)."""
import sys, numpy as np
Z = np.load(sys.argv[1]); NB = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
E, IDE, S, P = Z['edges'], Z['idedges'], Z['seen'].astype(float), Z['prop'].astype(float); x = (E[1:] + E[:-1]) / 2
F, _, B, _ = S.shape; GRID = np.round(np.arange(-0.10, 0.1501, 0.0025), 4)
def cell_ll(Sc, Pc, eps):
    """Sc, Pc: arrays (n, 2, K) for n cells; returns the log-likelihood of each cell maximised over k (Newton)."""
    n = Sc.shape[0]; a = np.array([1.0 + eps, 1.0]); N = Sc.sum(2); ok = (N > 0) & (Pc.sum(2) > 0)
    mseen = np.where(N > 0, (Sc * x).sum(2) / np.maximum(N, 1), 0.0); k = np.full(n, 0.25)
    for _ in range(40):
        kk = k[:, None] * a[None, :]; lw = kk[:, :, None] * x[None, None, :]; lw -= lw.max(2, keepdims=True)
        w = Pc * np.exp(lw); Zs = w.sum(2); m = (w * x).sum(2) / np.maximum(Zs, 1e-300); v = (w * x * x).sum(2) / np.maximum(Zs, 1e-300) - m * m
        g = (ok * N * a[None, :] * (mseen - m)).sum(1); h = -(ok * N * a[None, :] ** 2 * v).sum(1)
        step = np.where(h < 0, -g / np.minimum(h, -1e-12), 0.0); k = np.clip(k + np.clip(step, -0.2, 0.2), -2, 5)
    kk = k[:, None] * a[None, :]; lw = kk[:, :, None] * x[None, None, :]; mx = lw.max(2, keepdims=True)
    lZ = np.log(np.maximum((Pc * np.exp(lw - mx)).sum(2), 1e-300)) + mx[:, :, 0] - np.log(np.maximum(Pc.sum(2), 1e-300))
    return (ok * (kk * (Sc * x).sum(2) - N * lZ)).sum(1), k
def profile(cells_S, cells_P, fam_of_cell):
    """per-family profile log-likelihood over the grid: array (F, len(GRID))"""
    out = np.zeros((F, len(GRID)))
    for j, e in enumerate(GRID):
        ll, _ = cell_ll(cells_S, cells_P, e); np.add.at(out[:, j], fam_of_cell, ll)
    return out
def report(LL, label):
    tot = LL.sum(0); j = int(np.argmax(tot)); rng = np.random.default_rng(1)
    bs = [GRID[int(np.argmax(LL[rng.integers(0, F, F)].sum(0)))] for _ in range(NB)]
    # likelihood-ratio interval (chi2 1 df, 1.92 log units) for comparison
    inside = GRID[tot >= tot[j] - 1.92]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print('%-38s eps %+.4f  bootstrap 95%% %+.4f to %+.4f  (likelihood interval %+.4f to %+.4f)' % (label, GRID[j], lo, hi, inside.min(), inside.max()))
    return GRID[j], lo, hi
both = (S.sum(3) > 0).all(1)                                   # (F, B): cells with accepted substitutions in both classes
f_idx, b_idx = np.nonzero(both)
print('families %d, identity bins %d, cells with both classes %d; accepted substitutions in them: thermophiles %d, mesophiles %d'
      % (F, B, len(f_idx), S[f_idx, 0, b_idx].sum(), S[f_idx, 1, b_idx].sum()))
cS = np.stack([S[f_idx, 0, b_idx], S[f_idx, 1, b_idx]], 1); cP = np.stack([P[f_idx, 0, b_idx], P[f_idx, 1, b_idx]], 1)
LL = profile(cS, cP, f_idx); OUT = {'matched': report(LL, 'matched on family and identity bin')}; BINS = []
for b in range(B):
    sel = b_idx == b
    if sel.sum() < 20: continue
    LLb = np.zeros((F, len(GRID)))
    for j, e in enumerate(GRID):
        ll, _ = cell_ll(cS[sel], cP[sel], e); np.add.at(LLb[:, j], f_idx[sel], ll)
    BINS.append((IDE[b], min(IDE[b + 1], 1.0), sel.sum()) + tuple(report(LLb, '  identity %.2f to %.2f (%d families)' % (IDE[b], min(IDE[b + 1], 1.0), sel.sum()))))
# without matching on divergence: all identity bins of a family pooled
fu = np.nonzero((S.sum((2, 3)) > 0).all(1))[0]
uS = np.stack([S[fu, 0].sum(1), S[fu, 1].sum(1)], 1); uP = np.stack([P[fu, 0].sum(1), P[fu, 1].sum(1)], 1)
LLu = profile(uS, uP, fu); OUT['unmatched'] = report(LLu, 'all pairs of a family pooled (unmatched)')
if len(sys.argv) > 3:
    np.savez(sys.argv[3], bins=np.array(BINS), matched=np.array(OUT['matched']), unmatched=np.array(OUT['unmatched']))
    print('wrote', sys.argv[3], '(bins: identity lo, hi, families, eps, lo, hi)')
