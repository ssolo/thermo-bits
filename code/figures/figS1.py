"""SI Fig. S1 (schematic, panels b and c below; the first output holds panels a and d and is not used): the thermophile excess in the stability model of the text. a) stability G(T) of one mesophile and
one thermophile sequence against temperature: each needs the same margin at its own growth temperature, so that at one
reference temperature (37 C, the growth temperature of the mesophile) the thermophile sequence is more stable by ddG,
b) selection weight exp(2N w) against the stability G of a sequence at the reference temperature, for a mesophile and a
thermophile (requirement shifted by ddG), c) density of sequences phi(G) ~ exp(-gamma G) and what selection keeps of
it, phi(G) exp(2N w), d) free fitness 2N<w> - D of a population displaced along G, its cost term -D, and the
information D at the maximum.
Model: w(G) = -exp(-(G - G_T)/kT), x = 2N exp(-(G - G_T)/kT); stationary psi ~ phi exp(-x), <x> = gamma kT.
Panel a: G(T) = G(Tref) - c ((T - Ts)^2 - (Tref - Ts)^2), the thermophile curve is the mesophile curve plus ddG.
The first output holds panels a and d (not used in the paper), the second panels b and c (SI Fig. S1).
usage: figS1.py <stem of the unused figure> <stem of Fig. S1>"""
import sys
from figstyle import *
kT, gam, ddG, Gm = 0.6, 1.5, 3.7, 5.0             # kcal/mol, per kcal/mol, kcal/mol, mode of the mesophile population
Gt = Gm + ddG; LN2 = np.log(2); G = np.linspace(0, 16, 1601)
def x(G, Gs): return gam * kT * np.exp(-(G - Gs) / kT)      # 2N exp(-(G-G_T)/kT), written with the mode Gs of psi
CL = ((Gm, COLD, 'mesophile'), (Gt, HOT, 'thermophile'))
fig, axs = plt.subplots(1, 2, figsize=(W2, 2.6)); figS, axS = plt.subplots(1, 2, figsize=(W2, 2.6))
ax = [None, axS[0], axS[1], axs[1]]; a = axs[0]
Tref, Tg, Ts = 37.0, 65.0, 20.0; c = ddG / ((Tg - Ts) ** 2 - (Tref - Ts) ** 2); T = np.linspace(0, 100, 501)
def GT(T, G37): return G37 - c * ((T - Ts) ** 2 - (Tref - Ts) ** 2)
a.axhline(0, color=INK, lw=0.6); a.text(2, -0.45, 'unfolded below this line', color=INK2, va='top', fontsize=6.5)
a.axvline(Tref, color=NULL, lw=0.8, ls='--', zorder=1)
a.text(Tref - 1.5, 15.6, 'reference\ntemperature', color=INK2, ha='right', va='top', fontsize=6.5)
for G37, col in ((Gm, COLD), (Gt, HOT)): a.plot(T, GT(T, G37), color=col, lw=1.6)
a.plot([Tref], [Gm], 'o', ms=5, color=COLD, zorder=5); a.plot([Tg], [GT(Tg, Gt)], 'o', ms=5, color=HOT, zorder=5)
a.plot([Tref], [Gt], 'o', ms=5, mfc='white', mec=HOT, mew=1.1, zorder=5)
a.plot([Tref, Tg], [Gm, Gm], color=INK2, lw=0.5, ls=':')
a.text(52, Gm + 0.2, 'same margin', color=INK2, ha='center', va='bottom', fontsize=6.5)
a.annotate('', xy=(Tref, Gt - 0.35), xytext=(Tref, Gm + 0.35), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.8, shrinkA=0, shrinkB=0))
a.text(Tref + 1.8, (Gm + Gt) / 2, r'$\Delta\Delta G$', color=INK, va='center')
a.text(2, GT(12, Gm) + 0.45, 'mesophile sequence\n(grows at 37\u2009\u00b0C)', color=COLD, va='bottom', fontsize=6.5)
a.text(72, GT(72, Gt) + 0.5, 'thermophile sequence\n(grows at 65\u2009\u00b0C)', color=HOT, va='bottom', fontsize=6.5)
a.set_xlim(0, 100); a.set_ylim(-3, 16); a.set_xticks([0, 20, 37, 65, 100]); a.set_yticks([0, 5, 10, 15])
a.set_xlabel('temperature (\u00b0C)'); a.set_ylabel('stability $G(T)$ of a sequence (kcal/mol)')
XG = r'stability $G$ at the reference temperature (kcal/mol)'
a = ax[1]
for Gs, col, lab in CL: a.plot(G, np.exp(-x(G, Gs)), color=col, lw=1.6, label=lab)
hw = kT * np.log(gam * kT / LN2)                             # selection weight 1/2 at G = Gs + hw
a.annotate('', xy=(Gt + hw, 0.5), xytext=(Gm + hw, 0.5), arrowprops=dict(arrowstyle='->', color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
a.text((Gm + Gt) / 2 + hw, 0.54, r'$\Delta\Delta G$', color=INK2, ha='center')
a.set_xlim(0, 16); a.set_ylim(0, 1.3); a.set_yticks([0, 0.5, 1]); a.set_xticks([0, 5, 10, 15])
a.set_xlabel(XG); a.set_ylabel(r'selection weight $e^{2Nw(G)}$')
a.legend(loc='upper left', ncol=2, columnspacing=1.0)
a = ax[2]
phi = -gam * G / np.log(10)                                  # log10 density of sequences relative to G = 0
a.plot(G, phi, color=NULL, lw=1.2, label=r'all sequences, $\varphi\propto e^{-\gamma G}$')
for Gs, col, lab in CL:
    y = phi - x(G, Gs) / np.log(10); a.plot(G, y, color=col, lw=1.6, label='kept, ' + lab); a.fill_between(G, -14, y, color=col, alpha=0.13, lw=0)
a.set_xlim(0, 16); a.set_ylim(-14, 3.5); a.set_yticks([-12, -8, -4, 0]); a.set_xticks([0, 5, 10, 15])
a.set_xlabel(XG); a.set_ylabel(r'density of sequences ($\log_{10}$)')
a.legend(loc='upper right')
a = ax[3]
s = np.linspace(0, 16, 801)
a.plot(s, -gam * s / LN2, color=NULL, lw=1.2, ls='--', label=r'$-D$, cost of rare sequences')
for Gs, col, lab in CL:
    F = (-gam * kT * np.exp(-(s - Gs) / kT) - gam * s) / LN2; a.plot(s, F, color=col, lw=1.6, label='free fitness, ' + lab)
    a.plot([Gs, Gs], [-45, -gam * Gs / LN2], color=col, lw=0.6, ls=':')
    a.plot([Gs], [(-gam * kT - gam * Gs) / LN2], 'o', ms=4.4, mfc='white', mec=col, mew=1.1, zorder=5)
    a.plot([Gs], [-gam * Gs / LN2], 'o', ms=4.4, color=col, zorder=5)
y0, y1 = -gam * Gm / LN2, -gam * Gt / LN2
a.annotate('', xy=(14.2, y1), xytext=(14.2, y0), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.8, shrinkA=0, shrinkB=0))
a.plot([Gm, 14.2], [y0, y0], color=INK2, lw=0.5, ls=':'); a.plot([Gt, 14.2], [y1, y1], color=INK2, lw=0.5, ls=':')
a.text(13.9, (y0 + y1) / 2, r'$\Delta D=\gamma\,\Delta\Delta G$' + '\n' + r'$\approx$%.0f bits' % (gam * ddG / LN2), color=INK, ha='right', va='center', fontsize=7)
a.set_xlim(0, 16); a.set_ylim(-45, 8); a.set_yticks([-40, -30, -20, -10, 0]); a.set_xticks([0, 5, 10, 15])
a.set_xlabel('mean stability at the reference temperature (kcal/mol)'); a.set_ylabel(r'$2N\langle w\rangle-D$ (bits)')
a.legend(loc='upper right')
for f, A, stem in ((fig, axs, sys.argv[1]), (figS, axS, sys.argv[2])):
    f.tight_layout(rect=(0, 0, 1, 0.94), w_pad=1.6); f.canvas.draw(); r = f.canvas.get_renderer()
    for a, t in zip(A, __import__('os').environ.get('PANEL_LETTERS', 'ab')):
        bb = a.get_tightbbox(r).transformed(f.transFigure.inverted()); p = a.get_position()
        f.text(max(bb.x0, 0.004), p.y1 + 0.03, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
    f.savefig(stem + '.pdf'); f.savefig(stem + '.png', dpi=300); plt.close(f)
