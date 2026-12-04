"""SI figure (one column): steepening of the tilt of accepted substitutions in thermophiles, by identity of the pair of
sequences (Fig. 4 of the main text before 3 Dec 2026; the code below is unchanged).
PNAS Fig. 4 (17.8 x 6.2 cm): the excess against the stability model.
A) Steepening of the tilt of accepted substitutions in thermophiles, k_t/k_m - 1, by identity of the pair of sequences
(maximum likelihood with one tilt per family and identity bin shared by the classes; 95% bootstrap intervals over
families; analysis/tilt_ml.py -> analysis/tilt_ml.npz), with the estimate over all pairs matched on family and identity
(line and band), the estimate with all pairs of a family pooled (dashed), and the steepening of the tilt that a
steepening of selection by 3 to 7% produces under mutation-selection dynamics with exact site scores
(analysis/tilt_calib.py -> analysis/tilt_calib.npz; grey band).
B) Measured stationary excess (free branch lengths, two designs) against gamma*DDG over the measured ranges (Eq. 4; bar)
and against Eq. 5 with the matched steepening and the fitted mesophile profiles (band).
usage: fig4_pnas.py <stem>"""
import sys
from pstyle import *
stem = sys.argv[1]; HERE_ = os.path.dirname(os.path.abspath(__file__))
Z = np.load(os.path.join(paths.ANALYSIS, 'tilt_ml.npz')); C = np.load(os.path.join(paths.ANALYSIS, 'tilt_calib.npz'))
B = Z['bins']; B = B[B[:, 2] >= 100]                          # identity lo, hi, families, eps, lo, hi; bins of >= 100 families
em, elo, ehi = Z['matched']; eu, eulo, euhi = Z['unmatched']
fig = plt.figure(figsize=(W1, 6.2 / 2.54))
gs = fig.add_gridspec(1, 1, left=0.15, right=0.985, top=0.97, bottom=0.19)
a = fig.add_subplot(gs[0, 0])
idg = C['identity']; sel = (idg >= 0.40) & (idg <= 0.70)       # away from the saturation edge of the bank (identity 0.34)
a.fill_between(idg[sel], 100 * C['eps_0.03'][sel], 100 * C['eps_0.07'][sel], color=NULL, alpha=0.22, lw=0, zorder=0)
a.axhline(0, color=INK, lw=0.5, zorder=1)
a.axhspan(100 * elo, 100 * ehi, color=EXC, alpha=0.12, lw=0, zorder=0); a.axhline(100 * em, color=EXC, lw=0.8, zorder=1)
a.axhline(100 * eu, color=NULL, lw=0.8, ls='--', zorder=1)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
a.legend(handles=[Line2D([], [], marker='o', color=EXC, ms=3.6, mec='white', mew=0.5, lw=0.9, label='pairs binned by identity'),
                  Line2D([], [], color=EXC, lw=0.8, label='all pairs, matched on identity (%.1f%%)' % (100 * em)),
                  Line2D([], [], color=NULL, lw=0.8, ls='--', label='all pairs of a family pooled (%.1f%%)' % (100 * eu)),
                  Patch(color=NULL, alpha=0.22, lw=0, label='selection 3 to 7% steeper (simulated)')],
         loc='upper left', frameon=False, handlelength=1.8, borderaxespad=0.2, labelspacing=0.35)
for lo_, hi_, nf, e, l, h in B:
    x = (lo_ + hi_) / 2 if lo_ > 0 else 0.225
    a.plot([max(lo_, 0.15), hi_], [100 * e] * 2, color=EXC, lw=0.6, alpha=0.5, zorder=2, clip_on=True)
    a.plot([x, x], [100 * l, 100 * h], color=EXC, lw=0.9, zorder=3); a.plot([x], [100 * e], 'o', ms=3.6, color=EXC, mec='white', mew=0.5, zorder=4)
a.set_xlim(0.15, 0.72); a.set_ylim(-2.5, 11.5); a.set_xticks([0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
a.set_xlabel('identity of the pair of sequences'); a.set_ylabel('steeper tilt in thermophiles (%)'); grid(a)
fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=600); plt.close(fig)

