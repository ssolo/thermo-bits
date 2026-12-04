"""PNAS figure style. Figures are made at final size (one column 3.42 in = 8.7 cm, two columns 7.0 in = 17.8 cm) and
included unscaled; Arial at 7 pt throughout (6 pt only where stated), mathtext in Arial (STIX only for the calligraphic D and symbols Arial lacks), panel letters 9 pt regular,
degree and >= as Unicode text. Colours and helpers (pts, zero, grid) are those of figstyle.py, whose colour grammar
holds: orange thermophiles, blue mesophiles, purple thermophile-against-mesophile contrasts (counts included), aqua other
properties of genomes, grey controls and references. Marker shape codes the estimator."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..')); import paths
from figstyle import *
W1, W15, W2 = 3.42, 4.5, 7.0
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.labelsize': 7, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'legend.fontsize': 7, 'axes.titlesize': 7, 'mathtext.fontset': 'custom', 'mathtext.rm': 'Arial', 'mathtext.it': 'Arial:italic', 'mathtext.bf': 'Arial:bold',
    'mathtext.cal': 'STIXNonUnicode:italic', 'mathtext.fallback': 'stixsans', 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6})
DEG = '\u00b0C'; GE = '\u2265'
DDp = r'$\Delta\mathcal{D}$ (bits per domain)'
def letters(fig, axes, stem, labels='ABCDEF', dy=0.01, dx=0.0):
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(axes, labels):
        bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
        fig.text(max(bb.x0 + dx, 0.002), min(p.y1 + dy, 0.985), t, fontsize=9, color=INK, va='bottom', ha='left')
    fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=600); plt.close(fig)
