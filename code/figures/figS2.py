"""SI Fig. S9 (formerly Fig. 4): information per domain among mesophiles. (a) genome size eighths against all mesophiles, (b) contrasts between
classes of mesophile genomes. usage: figS2.py <counts dir> <out stem>"""
import sys
from figstyle import *
R, stem = sys.argv[1:3]
XM = [1.0, 1.96, 2.66, 3.21, 3.71, 4.25, 5.01, 6.62]  # median genome size (Mb) of the eighths of mesophiles, printed by plot_size.py
fig, ax = plt.subplots(1, 2, figsize=(W2, 3.3), gridspec_kw={'width_ratios': [1, 1.55]})
a = ax[0]
P = np.array([kl(R, 'covariates/res_oct_genome_size_%d.tsv' % k) for k in range(8)]); print(XM, np.round(P[:, 0], 1).tolist())
zero(a); pts(a, XM, P[:, 0], P[:, 1], P[:, 2], col=OTHER, line=True)
a.set_xlabel('genome size (Mb)'); a.set_ylabel('information against all mesophiles (bits per domain)'); a.set_ylim(-4.6, 2.2); grid(a)
rows = [('KEGG orthologs, upper against lower quarter', 'lifestyle/res_nko.tsv'),
        ('genome size, upper against lower quarter', 'covariates/x2/res_size_hi_lo.tsv'),
        ('   same, Patescibacteriota left out', 'covariates/x2/res_size_noPates.tsv'),
        ('   same, free living only', 'lifestyle/res_size_free.tsv'),
        ('   same, isolates only', 'lifestyle/res_size_isolates.tsv'),
        ('   same, repair genes present', 'lifestyle/res_size_repair_intact.tsv'),
        ('   same, predicted aerobes only', 'lifestyle/res_size_aerobes.tsv'),
        ('core orthologs, upper against lower quarter', 'lifestyle/res_core.tsv'),
        ('GC content, upper against lower quarter', 'covariates/x2/res_gc_hi_lo.tsv'),
        ('doubling time, slow against fast quarter', 'covariates/x2/res_dtg_slow_fast.tsv'),
        ('repair genes, present against lost', 'lifestyle/res_repair.tsv'),
        ('tRNA genes, upper against lower quarter', 'covariates/res_trna_hi_lo.tsv'),
        ('engineered against other habitats', 'lifestyle/res_eng.tsv'),
        ('metagenome assembled against isolate', 'lifestyle/res_mag.tsv'),
        ('aquatic against soil and sediment', 'lifestyle/res_aqua_soil.tsv'),
        ('host associated against free living', 'lifestyle/res_host_any.tsv'),
        ('predicted aerobe against anaerobe', 'lifestyle/res_ox.tsv'),
        ('   same, genomes of 2 to 3 Mb', 'lifestyle/res_ox_size2_3.tsv'),
        ('coding density, upper against lower quarter', 'covariates/res_coding_hi_lo.tsv')]
a = ax[1]; zero(a, True)
for i, (lab, f) in enumerate(rows):
    m, lo, hi = kl(R, f); y = len(rows) - 1 - i; sub = lab.startswith('   ')
    pts(a, y, m, lo, hi, col=OTHER, filled=not sub, horiz=True)
    print('%-48s %+5.1f (%+5.1f, %+5.1f)' % (lab.strip(), m, lo, hi))
a.set_yticks(range(len(rows))); a.set_yticklabels([r[0] for r in rows][::-1], fontsize=6.6, color=INK); a.tick_params(axis='y', length=0)
for t, (lab, _) in zip(a.get_yticklabels(), rows[::-1]): t.set_color(INK2 if lab.startswith('   ') else INK)
a.set_ylim(-0.7, len(rows) - 0.3); a.set_xlim(-10.5, 15); a.set_xlabel('information, first against second class (bits per domain)')
grid(a, 'x'); a.spines['left'].set_visible(False)
finish(fig, ax, stem, top=0.955, w_pad=1.0)
