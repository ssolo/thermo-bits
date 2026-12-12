"""SI Fig. S7 (formerly Fig. 6): a) alignment columns by number of different residues, b) effect of thermophily on log2 dN/dS, c) excess at matched dN/dS.
usage: figS4.py out_stem
Numbers copied from ../dnds/summary_robust.txt (a; rb/all_tm_n8.tsv), ../dnds/summary_clean.txt (b; set A, all pairs, '60 up' of the
regression without and with order fixed effects, gene sets all, core and ribo) and ../dnds/summary_all_gtdb.txt (c; tm_any, tm_lo,
tm_hi at n=6)."""
import sys
from figstyle import *
fig, ax = plt.subplots(1, 3, figsize=(W2, 2.45), gridspec_kw={'width_ratios': [1.25, 1.2, 1]})
a = ax[0]; k = np.arange(1, 9)
A = [0.133, 0.173, 0.207, 0.203, 0.162, 0.091, 0.028, 0.004]; B = [0.110, 0.150, 0.196, 0.211, 0.182, 0.109, 0.037, 0.005]
a.bar(k - 0.2, A, 0.36, color=HOT, label='thermophiles'); a.bar(k + 0.2, B, 0.36, color=COLD, label='mesophiles')
a.set_xticks(k); a.set_xlabel('different residues in a column (of 8 sequences)'); a.set_ylabel('share of columns')
a.set_yticks([0, 0.05, 0.1, 0.15, 0.2]); a.legend(loc='upper right', handlelength=1.0)
a = ax[1]; zero(a)
sets = ['all shared\ngenes', '70 core\ngenes', 'ribosomal\nproteins']
raw = [(0.467, 0.332, 0.603), (0.316, 0.137, 0.453), (-0.003, -0.183, 0.148)]; fe = [(0.021, -0.119, 0.192), (-0.059, -0.199, 0.090), (-0.234, -0.370, -0.028)]
for off, V, lab, filled in ((-0.13, raw, 'all pairs', True), (0.13, fe, 'within orders', False)):
    v = np.array(V); pts(a, np.arange(3) + off, v[:, 0], v[:, 1], v[:, 2], filled=filled, label=lab)
a.set_xticks(range(3)); a.set_xticklabels(sets); a.set_xlim(-0.5, 2.5); a.set_ylim(-0.5, 0.75); a.set_yticks([-0.4, -0.2, 0, 0.2, 0.4, 0.6])
a.set_ylabel('$\\log_2\\,d_N/d_S$, thermophiles against others'); grid(a); a.legend(loc='upper right')
a = ax[2]; zero(a)
v = np.array([(9.1, 8.3, 10.3), (9.1, 8.0, 10.2), (11.7, 10.5, 12.9)])
pts(a, [0], v[:1, 0], v[:1, 1], v[:1, 2], label='samples as drawn'); pts(a, [1, 2], v[1:, 0], v[1:, 1], v[1:, 2], filled=False, label='matched')
a.set_xticks(range(3)); a.set_xticklabels(['not\nmatched', 'both\nlow', 'both\nhigh']); a.set_xlim(-0.5, 2.5); a.set_ylim(-1.5, 19); a.set_yticks([0, 5, 10, 15])
a.set_xlabel('$d_N/d_S$ of the two samples'); a.set_ylabel(DD); grid(a); a.legend(loc='upper left')
finish(fig, ax, sys.argv[1], w_pad=1.2)
