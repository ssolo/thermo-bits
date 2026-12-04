"""SI figure (one column): excess of thermophile domains from the counts, family by family, with the control of two
mesophile samples (200 families, measured growth temperatures, n = 8 lineages per class).  Panel B of the old Fig. 2.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): /usr/bin/python3 figS_strips.py ../.. figS_strips        ASCII only."""
import sys, os
import numpy as np
from pstyle import *
import matplotlib.pyplot as plt
R, stem = sys.argv[1], sys.argv[2]
D = load(R, 'time_matched/res_meas_bac_hot60_n8.tsv')
d = (D['KL_hot'] - D['KL_meso']) * D['L']; c0 = (D['KL_meso'] - D['KL_meso2']) * D['L']
fig, ab = plt.subplots(1, 1, figsize=(W1, 4.6 / 2.54))
rng = np.random.default_rng(3)
for yv, v, col in ((1.0, d, EXC), (0.0, c0, NULL)):
    ab.scatter(v, yv + rng.uniform(-0.28, 0.28, len(v)), s=4, color=col, alpha=0.6, lw=0, zorder=2)
    m = np.median(v); ab.plot([m, m], [yv - 0.38, yv + 0.38], color=INK, lw=1.0, zorder=3)
ab.text(np.median(d) + 1.0, 1.36, 'median %.1f' % np.median(d), ha='left', va='bottom', color=INK)
ab.vlines([0, 0], [-0.4, 0.6], [0.4, 1.4], color=INK, lw=0.5, zorder=1)
ab.set_yticks([]); ab.text(0.02, 1.47, 'thermophiles vs. mesophiles', transform=ab.get_yaxis_transform(), color=EXC, va='bottom')
ab.text(0.02, 0.45, 'mesophiles vs. mesophiles', transform=ab.get_yaxis_transform(), color=INK2, va='bottom')
ab.set_ylim(-0.5, 1.8); lo, hi = min(d.min(), c0.min()), max(d.max(), c0.max())
ab.set_xlim(np.floor(lo / 10) * 10, np.ceil(hi / 10) * 10); ab.set_xlabel('excess from the counts (bits per domain)'); grid(ab, 'x')
ab.spines['left'].set_visible(False)
fig.tight_layout(pad=0.4)
fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=600)
print('families %d; excess median %.2f, positive in %.1f%%; control median %.2f, range %.1f to %.1f, positive in %.1f%%' % (
    len(d), np.median(d), 100 * np.mean(d > 0), np.median(c0), c0.min(), c0.max(), 100 * np.mean(c0 > 0)))
