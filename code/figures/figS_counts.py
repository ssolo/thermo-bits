"""SI figure of the counts (PNAS SI Appendix, section S2, SI Fig. S1), a copy of ../fig3.py (PRX Fig. 3, left as it is) without the
dashed mean-cost line and the legend of c, the y axes named as the excess from the counts, and the legend of b at
6.5 pt: a) sample-size ladder, b) excess against the growth temperature difference: narrow temperature bins (line) and
Bacteria and Archaea, measured or predicted temperatures (points; open: same phyla in both samples), c) excess per
column against substitution cost, d) excess per column against burial, with its entropy part and background term
(../figdata/burial_split.tsv).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): figS_counts.py <thermophily dir> <out stem>, e.g. python3 figS_counts.py ../.. figS_counts"""
import sys, os, csv, collections
from figstyle import *
R, stem = sys.argv[1], sys.argv[2]
def rows(f): return list(csv.DictReader(open(R + '/' + f), delimiter='\t'))
fig, axs = plt.subplots(2, 2, figsize=(W2, 4.9)); ax = axs.ravel()
# a) ladder
T = rows('ladder/res_ladder_nmax64.tsv'); by = collections.defaultdict(dict)
for r in T: by[r['cog']][int(r['n'])] = r
ns = sorted({int(r['n']) for r in T}); fams = [c for c in by if len(by[c]) == len(ns)]
a = ax[0]; zero(a)
for lab, col, mk, fl, k1, k2 in (('corrected for missed residues', EXC, 'o', True, 'KLmm_hot', 'KLmm_meso'), ('uncorrected', EXC, 'o', False, 'KL_hot', 'KL_meso'),
                                 ('control (corrected)', NULL, 's', True, 'KLmm_meso', 'KLmm_meso2')):
    P = np.array([ci(np.array([(float(by[c][n][k1]) - float(by[c][n][k2])) * float(by[c][n]['L']) for c in fams])) for n in ns])
    pts(a, ns, P[:, 0], P[:, 1], P[:, 2], col=col, marker=mk, filled=fl, line=True, label=lab)
a.set_xscale('log'); a.set_xticks(ns); a.set_xticklabels([str(n) for n in ns]); a.minorticks_off()
a.set_xlabel('lineages sampled per class, $n$'); a.set_ylabel('excess from the counts (bits per domain)')
a.set_ylim(-1.5, 19); a.set_yticks([0, 5, 10, 15]); grid(a)
a.legend(loc='lower right', bbox_to_anchor=(1.0, 0.1))
# b) temperature: narrow bins (n = 8, predicted temperatures) and the designs (n = 6 to 8)
a = ax[1]; zero(a); a.axvline(0, color=GRID, lw=0.6)
P = []
for f in ('33-40.01_vs_20-28', '50-55_vs_20-40.01', '55-60_vs_20-40.01', '60-65_vs_20-40.01', '65-70_vs_20-40.01', '70-80_vs_20-40.01'):
    D = load(R, 'temp_bins/res_cog_n8_%s.tsv' % f); P.append(ci((D['KL_hot'] - D['KL_meso']) * D['L']) + (D['ogt_hot'].mean() - D['ogt_meso'].mean(),))
P = np.array(P); print('bins', np.round(P, 2).tolist())
a.plot(P[:, 3], P[:, 0], color=EXC, lw=1.0, alpha=0.5, zorder=2, label='Bacteria, narrow bins of temperature')
def med(D):
    m, lo, hi = ci((D['KL_hot'] - D['KL_meso']) * D['L']); return m, lo, hi, D['ogt_hot'].mean() - D['ogt_meso'].mean()
series = [('Bacteria, measured temperatures', 'o', True, ['measured/res_bac_cold.tsv', 'measured/res_bac_warm50.tsv', 'measured/res_bac_hot60.tsv']),
          (None, 'o', False, ['time_matched/res_meas_bac_warm50_n6.tsv', 'time_matched/res_meas_bac_hot60_n6.tsv']),
          ('Bacteria, predicted temperatures', 's', True, ['predicted/res_bac_warm50.tsv', 'predicted/res_bac_hot60.tsv']),
          (None, 's', False, ['time_matched/res_pred_bac_warm50_n8.tsv', 'time_matched/res_pred_bac_hot60_n8.tsv']),
          ('Archaea, predicted temperatures', '^', False, ['archaea_within_phylum/res_arc_wp_n8.tsv', 'archaea_within_phylum/res_arc_wp_n8_hyper75.tsv'])]
for lab, mk, filled, files in series:
    Q = np.array([med(load(R, f)) for f in files]); print(lab, np.round(Q, 2).tolist())
    pts(a, Q[:, 3], Q[:, 0], Q[:, 1], Q[:, 2], marker=mk, filled=filled, label=lab, ms=3.8)
a.set_xlabel('growth temperature difference (K)'); a.set_ylabel('excess from the counts (bits per domain)')
a.set_xlim(-20, 45); a.set_ylim(-3.5, 21); a.set_yticks([0, 5, 10, 15, 20]); grid(a)
a.plot([], [], marker='o', ms=3.8, mfc='white', mec=EXC, mew=1.1, ls='none', label='open: same phyla in both samples')
a.legend(loc='upper left', fontsize=6.5)
# c) per-column excess against substitution cost
S = rows('../plm/full.site.tsv'); g = lambda c: np.array([float(r[c]) for r in S])
a = ax[2]; zero(a)
x = g('cost')
pts(a, x, g('extra'), g('extra') - 1.96 * g('se'), g('extra') + 1.96 * g('se'), line=True)
a.set_xlabel('cost of a substitution at the site (score units)'); a.set_ylabel('excess from the counts (bits per column)')
a.set_ylim(-0.01, 0.2); grid(a)
# d) burial
Bq = rows('../analysis/burial_split.tsv'); cn = np.array([float(r['cn']) for r in Bq]); a = ax[3]; zero(a)
for k, lab, mk, fl in (('total', 'excess', 'o', True), ('entropy', 'entropy part', 'o', False), ('background', 'background term', 's', False)):
    v = np.array([[float(r[k]), float(r[k + '_lo']), float(r[k + '_hi'])] for r in Bq])
    pts(a, cn, v[:, 0], v[:, 1], v[:, 2], marker=mk, filled=fl, line=True, label=lab, ms=3.6)
a.set_xlabel('contact number of the column'); a.set_ylabel('excess from the counts (bits per column)'); a.set_ylim(-0.06, 0.2); grid(a); a.legend(loc='upper left')
fig.tight_layout(rect=(0, 0, 1, 0.97), w_pad=2.0, h_pad=1.6); fig.canvas.draw(); r = fig.canvas.get_renderer()
for a, t in zip(ax, 'abcd'):
    bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
    fig.text(max(bb.x0, 0.004), p.y1 + 0.012, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=300); plt.close(fig)
# exponent from the measured substitution effects (Tsuboyama bins): root of <exp(gamma delta)> = 1, delta = ddG (negative = destabilising)
B = rows('../plm/tsu/tsu.bins.tsv'); m = np.array([float(r['ddG']) for r in B]); s = np.array([float(r['sd']) for r in B]); w = np.array([float(r['n']) for r in B]); w = w / w.sum()
f = lambda gm: (w * np.exp(gm * m + gm * gm * s * s / 2)).sum() - 1
lo, hi = 0.1, 6.0
for _ in range(60):
    mid = (lo + hi) / 2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
mu = (w * m).sum(); var = (w * (s * s + m * m)).sum() - mu * mu
print('ddG mean %.3f sd %.3f; 2h/s2 %.2f; root of <exp(gamma delta)>=1 (Gaussian within 12 score bins): %.2f' % (mu, var ** 0.5, -2 * mu / var, lo))
