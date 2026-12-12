"""SI Fig. S10 (formerly Fig. 5): temperature crossed with genome properties, and the share of the variation between samples that each variable
accounts for (second regression, ../dnds/summary_regression4.txt). usage: figS3.py <counts dir> <out stem>"""
import sys
from figstyle import *
R, stem = sys.argv[1:3]
fig, ax = plt.subplots(1, 3, figsize=(W2, 2.6), gridspec_kw={'width_ratios': [1.45, 0.85, 1.25]})
a = ax[0]
rows = [('all genomes', 'cross/res_tm_all.tsv'), ('1.5 to 2.5 Mb', 'cross/res_tm_s15_25_n8.tsv'), ('2.5 to 3.5 Mb', 'cross/res_tm_s25_35_n8.tsv'),
        ('3.5 to 6 Mb', 'cross/res_tm_s35_60_n8.tsv'), ('600 to 1000 KEGG orthologs', 'cross/res_tm_k600_1000_n8.tsv'),
        ('1000 to 1400 KEGG orthologs', 'cross/res_tm_k1000_1400_n8.tsv'), ('repair genes present', 'cross/res_tm_repair_n8.tsv'),
        ('free living', 'cross/res_tm_free_n8.tsv'), ('predicted anaerobes', 'cross/res_tm_anaer_n8.tsv'), ('predicted aerobes', 'cross/res_tm_aer_n8.tsv')]
P = np.array([kl(R, f) for _, f in rows]); y = np.arange(len(rows))[::-1]
a.axvline(P[0, 0], color=NULL, lw=0.7, ls='--')
pts(a, y[:1], P[:1, 0], P[:1, 1], P[:1, 2], horiz=True); pts(a, y[1:], P[1:, 0], P[1:, 1], P[1:, 2], filled=False, horiz=True)
a.set_yticks(y); a.set_yticklabels([r[0] for r in rows], fontsize=6.6, color=INK); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)
a.set_xlim(0, 17); a.set_ylim(-0.7, len(rows) - 0.3); grid(a, 'x')
a.set_xlabel('excess information $\\Delta\\mathcal{D}$, thermophiles against\nmesophiles of the same class (bits per domain)')
for (lab, _), p in zip(rows, P): print('%-30s %+5.1f (%+5.1f, %+5.1f)' % (lab, *p))
a = ax[1]
S = np.array([kl(R, f) for f in ('covariates/x2/res_size_hi_lo.tsv', 'cross/res_size_t45_60_n8.tsv', 'cross/res_size_t60_n8.tsv')]); print(np.round(S, 1).tolist())
zero(a); pts(a, range(3), S[:, 0], S[:, 1], S[:, 2], col=OTHER, line=True)
a.set_xticks(range(3)); a.set_xticklabels(['20-40', '45-60', '60+']); a.set_xlim(-0.4, 2.4); a.set_ylim(-1, 11); grid(a)
a.set_xlabel('growth temperature ($^\\circ$C)'); a.set_ylabel('information, large against\nsmall genomes (bits per domain)')
a = ax[2]
B = [('temperature', 0.711, 0.012), ('genome size', 0.425, 0.006), ('$d_N/d_S$', 0.360, 0.001), ('GC', 0.138, 0.008),
     ('tree span', 0.152, 0.022), ('phylum mix', 0.814, 0.102)]  # reg_fit2.py: R2 of the variable alone, unique share with all others in
x = np.arange(len(B)); w = 0.36
a.bar(x - w / 2 - 0.02, [b[1] for b in B], w, color=INK2, label='variable alone')
a.bar(x + w / 2 + 0.02, [b[2] for b in B], w, color=PALE, label='unique to the variable')
a.axhline(0.938, color=NULL, lw=0.7, ls='--'); a.text(len(B) - 0.45, 0.955, 'all variables together', fontsize=6.5, color=INK2, ha='right')
a.set_xticks(x); a.set_xticklabels([b[0] for b in B], fontsize=6.5, rotation=40, ha='right', rotation_mode='anchor')
a.set_ylim(0, 1.3); a.set_yticks([0, 0.25, 0.5, 0.75, 1]); a.set_ylabel('share of variance between samples'); grid(a)
a.legend(loc='upper left', bbox_to_anchor=(0.03, 1.0), handlelength=1.0)
finish(fig, ax, stem, w_pad=1.0)
