"""SI Fig. S6 (schematic): the thermophile excess in the stability model of the text. a) selection weight exp(2N w)
against the stability G of a sequence at the reference temperature, for a mesophile and a thermophile (requirement
shifted by ddG), b) density of sequences phi(G) ~ exp(-gamma G) and what selection keeps of it, phi(G) exp(2N w).
Model: w(G) = -exp(-(G - G_T)/kT), x = 2N exp(-(G - G_T)/kT); stationary psi ~ phi exp(-x), <x> = gamma kT.
usage: figS1.py <out stem>"""
import sys
from figstyle import *
kT, gam, ddG, Gm = 0.6, 1.5, 3.7, 5.0             # kcal/mol, per kcal/mol, kcal/mol, mode of the mesophile population
Gt = Gm + ddG; LN2 = np.log(2); G = np.linspace(0, 16, 1601)
def x(G, Gs): return gam * kT * np.exp(-(G - Gs) / kT)      # 2N exp(-(G-G_T)/kT), written with the mode Gs of psi
CL = ((Gm, COLD, 'mesophile'), (Gt, HOT, 'thermophile'))
fig, ax = plt.subplots(1, 2, figsize=(W2, 2.6))
XG = r'stability $G$ at the reference temperature (kcal/mol)'
a = ax[0]
for Gs, col, lab in CL: a.plot(G, np.exp(-x(G, Gs)), color=col, lw=1.6, label=lab)
hw = kT * np.log(gam * kT / LN2)                             # selection weight 1/2 at G = Gs + hw
a.annotate('', xy=(Gt + hw, 0.5), xytext=(Gm + hw, 0.5), arrowprops=dict(arrowstyle='->', color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
a.text((Gm + Gt) / 2 + hw, 0.54, r'$\Delta\Delta G$', color=INK2, ha='center')
a.set_xlim(0, 16); a.set_ylim(0, 1.3); a.set_yticks([0, 0.5, 1]); a.set_xticks([0, 5, 10, 15])
a.set_xlabel(XG); a.set_ylabel(r'selection weight $e^{2Nw(G)}$')
a.legend(loc='upper left', ncol=2, columnspacing=1.0)
a = ax[1]
phi = -gam * G / np.log(10)                                  # log10 density of sequences relative to G = 0
a.plot(G, phi, color=NULL, lw=1.2, label=r'all sequences, $\varphi\propto e^{-\gamma G}$')
for Gs, col, lab in CL:
    y = phi - x(G, Gs) / np.log(10); a.plot(G, y, color=col, lw=1.6, label='kept, ' + lab); a.fill_between(G, -14, y, color=col, alpha=0.13, lw=0)
a.set_xlim(0, 16); a.set_ylim(-14, 3.5); a.set_yticks([-12, -8, -4, 0]); a.set_xticks([0, 5, 10, 15])
a.set_xlabel(XG); a.set_ylabel(r'density of sequences ($\log_{10}$)')
a.legend(loc='upper right')
fig.tight_layout(rect=(0, 0, 1, 0.94), w_pad=1.6); fig.canvas.draw(); r = fig.canvas.get_renderer()
for a, t in zip(ax, __import__('os').environ.get('PANEL_LETTERS', 'ab')):
    bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
    fig.text(max(bb.x0, 0.004), p.y1 + 0.03, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
fig.savefig(sys.argv[1] + '.pdf'); fig.savefig(sys.argv[1] + '.png', dpi=300); plt.close(fig)
