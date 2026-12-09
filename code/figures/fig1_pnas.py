"""PNAS Fig. 1 (17.8 x 6 cm): the model of Zeldovich et al. (2007) and what a higher growth temperature costs.
A) stability G(T) against temperature of a sequence of a mesophile (grows at 35 C) and of a thermophile (grows at 65 C):
each melts 14 K above its growth temperature, and with the same entropy of unfolding (140 residues,
16.8 + 62 ln(T / 385 K) J/(K mol) per residue) the two curves differ by ddG at every temperature.
B) the two walls of unfolding on the axis of stability at a common temperature: log2 density of sequences (dashed,
slope -gamma, gamma = 0.69 per kcal/mol), the populations above each wall (filled: rare mutations, exponential in the
margin; line: the steady state of Zeldovich et al., their Eq. 6, with no sequences 20 kcal/mol above the mesophile
wall), and the excess, the drop of the dashed line between the walls. usage: fig1_pnas.py <out stem>"""
import sys
from pstyle import *
LN2 = np.log(2); L, gam, off, h, Dv, W0 = 140.0, 0.69, 14.0, 1.0, 3.0, 20.0
def F(Tk): return (16.8 * Tk + 62 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0      # kcal/mol per residue
Tgm, Tgt = 35.0, 65.0; K = 273.15
def Gs(T, Tg): return L * (F(Tg + off + K) - F(T + K))
ddG = L * (F(Tgt + off + K) - F(Tgm + off + K)); bits = gam * ddG / LN2
fig, ax = plt.subplots(1, 2, figsize=(W2, 6.0 / 2.54), gridspec_kw={'width_ratios': [1, 1.12]})
# ---- A
a = ax[0]; T = np.linspace(0, 100, 801)
a.axhline(0, color=INK, lw=0.6); a.text(1.5, -0.45, 'unfolded', color=INK2, va='top')
for Tg, col in ((Tgm, COLD), (Tgt, HOT)):
    a.plot(T, Gs(T, Tg), color=col, lw=1.5, zorder=3)
    a.plot([Tg + off], [0], 'o', ms=4.5, color=col, zorder=5, clip_on=False)
    a.plot([Tg], [Gs(Tg, Tg)], 'o', ms=4.5, mfc='white', mec=col, mew=1.0, zorder=5)
Tp = 44.0
a.annotate('', xy=(Tp, Gs(Tp, Tgt) - 0.2), xytext=(Tp, Gs(Tp, Tgm) + 0.2), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.7, shrinkA=0, shrinkB=0))
a.text(Tp + 1.6, (Gs(Tp, Tgt) + Gs(Tp, Tgm)) / 2, r'$\Delta\Delta G$', color=INK, va='center')
a.text(1.5, 3.3, 'mesophile sequence', color=COLD, va='bottom'); a.text(1.5, 12.0, 'thermophile sequence', color=HOT, va='bottom')
a.text(Tgm - 1.6, Gs(Tgm, Tgm) - 0.5, 'grows', color=COLD, va='top', ha='right'); a.text(Tgm + off + 1.8, 0.3, 'melts', color=COLD, va='bottom')
a.text(Tgt + 2.0, Gs(Tgt, Tgt) + 0.1, 'grows', color=HOT, va='bottom'); a.text(Tgt + off + 1.8, 0.3, 'melts', color=HOT, va='bottom')
a.set_xlim(0, 100); a.set_ylim(-3, 13.5); a.set_xticks([0, 20, 35, 49, 65, 79, 100]); a.set_yticks([0, 5, 10])
a.set_xlabel('temperature (' + DEG + ')'); a.set_ylabel('stability $G(T)$ of a sequence (kcal/mol)')
# ---- B
b = ax[1]; x = np.linspace(-2.5, W0, 600); sl = -gam / LN2
b.plot(x, sl * x, color=NULL, lw=1.0, ls='--', zorder=2)
b.text(15.6, sl * 15.6 + 0.9, r'slope $-\gamma$', color=INK2, rotation=np.degrees(np.arctan(sl)), transform_rotates_text=True, rotation_mode='anchor', ha='center', va='bottom')
y0, hgt, top = -29.0, 8.6, 2.2                                               # baseline and height of the densities, top of the walls
for cl, col in ((0.0, COLD), (ddG, HOT)):
    xs = np.linspace(cl, W0, 500); pe = np.exp(-gam * (xs - cl)); pz = np.exp(-h * (xs - cl) / (h * h + Dv)) * np.sin(np.pi * (xs - cl) / (W0 - cl)); pz = pz / pz.max() * 0.62
    b.fill_between(xs, y0, y0 + hgt * pe, color=col, alpha=0.28, lw=0, zorder=3); b.plot(xs, y0 + hgt * pe, color=col, lw=0.6, zorder=3)
    b.plot(xs, y0 + hgt * pz, color=col, lw=1.2, zorder=4); b.plot([cl, cl], [y0, top], color=col, lw=1.0, zorder=4)
# key to the two populations (grey: applies to both classes)
kx0, kx1, kt, ky1, ky2, kh = 0.75, 1.75, 2.15, -18.6, -21.0, 0.75
b.fill_between([kx0, kx1], ky1 - kh, ky1 + kh, color=INK2, alpha=0.28, lw=0, zorder=3); b.plot([kx0, kx1], [ky1 + kh, ky1 + kh], color=INK2, lw=0.6, zorder=3)
b.plot([kx0, kx1], [ky2, ky2], color=INK2, lw=1.2, zorder=4)
b.text(kt, ky1, 'mutations rare', color=INK2, va='center', ha='left'); b.text(kt, ky2, 'Zeldovich et al.', color=INK2, va='center', ha='left')
b.plot([W0, W0], [y0, top], color=INK2, lw=1.0); b.plot([-2.5, W0 + 1.5], [y0, y0], color=INK2, lw=0.6)
b.text(0.0, top + 0.6, 'mesophile\nunfolds', color=COLD, va='bottom', ha='center'); b.text(ddG, top + 0.6, 'thermophile\nunfolds', color=HOT, va='bottom', ha='center')
b.text(W0 + 1.4, top + 0.6, 'no\nsequences', color=INK2, va='bottom', ha='right')
b.annotate('', xy=(ddG - 0.12, 0), xytext=(0.12, 0), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.7, shrinkA=0, shrinkB=0))
b.text(ddG / 2, 0.35, r'$\Delta\Delta G$', color=INK, ha='center', va='bottom')
xa = ddG + 0.55
b.annotate('', xy=(xa, -bits), xytext=(xa, 0), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.7, shrinkA=0, shrinkB=0))
b.text(xa + 0.45, -bits / 2 + 0.6, r'$\Delta\mathcal{D}=\gamma\,\Delta\Delta G$', color=INK, va='center')
b.set_xlim(-2.5, W0 + 1.5); b.set_ylim(y0, 8.2); b.set_yticks([0, -5, -10, -15]); b.set_xticks([0, 5, 10, 15, 20])
b.spines['left'].set_bounds(-17, top); b.spines['bottom'].set_visible(False); b.tick_params(axis='x', length=3)
b.set_xlabel('stability relative to the mesophile wall (kcal/mol)')
fy = lambda y: (y - y0) / (8.2 - y0)
b.set_ylabel('log$_2$ density\nof sequences (bits)', linespacing=1.15); b.yaxis.set_label_coords(-0.125, fy(-7.4))
b.text(-0.095, fy(y0 + hgt / 2), 'population', transform=b.transAxes, rotation=90, va='center', ha='center', color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=2.0); letters(fig, ax, sys.argv[1])
print('ddG %.2f kcal/mol, %.2f bits; mesophile at 35 C: %.2f kcal/mol; thermophile at 65 C: %.2f; peaks %.2f %.2f' % (ddG, bits, Gs(Tgm, Tgm), Gs(Tgt, Tgt), Gs(20.5, Tgm), Gs(20.5, Tgt)))
