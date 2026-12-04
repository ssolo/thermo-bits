"""Shared style of the figures of the paper. Colour grammar, the same in every figure:
  HOT (orange)  a quantity of the thermophile class        COLD (blue)  a quantity of the mesophile class
  EXC (purple)  thermophiles against mesophiles (the excess, or any other contrast between the two temperature classes)
  OTHER (aqua)  a contrast along another property of genomes (genome size, habitat, GC, ...), temperature held fixed
  NULL (grey)   controls, nulls and reference lines
  filled marker: all samples, not matched; open marker: matched, restricted or within-group version of the same contrast."""
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
INK, INK2, GRID, GREY, PALE = '#0b0b0b', '#52514e', '#e4e2dc', '#8a8983', '#c9c7c0'
BLUE, ORANGE, AQUA, PURPLE = '#2a78d6', '#eb6834', '#1baf7a', '#7a3fa8'
HOT, COLD, EXC, OTHER, NULL = ORANGE, BLUE, PURPLE, AQUA, GREY
W2 = 7.1                                    # width of a two column figure (inches)
plt.rcParams.update({'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
    'ytick.color': INK2, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 3,
    'ytick.major.size': 3, 'pdf.fonttype': 42, 'legend.fontsize': 7, 'legend.frameon': False, 'legend.handlelength': 1.5,
    'legend.borderaxespad': 0.0, 'legend.labelspacing': 0.28})
DD = r'excess information $\Delta\mathcal{D}$ (bits per domain)'
DC = r'excess information (bits per column)'
def pts(a, x, y, lo, hi, col=EXC, filled=True, marker='o', line=False, horiz=False, label=None, ms=4.4, z=3):
    """points with intervals; lo and hi are the ends of the interval"""
    x, y, lo, hi = (np.atleast_1d(np.asarray(v, float)) for v in (x, y, lo, hi)); e = [y - lo, hi - y]
    kw = dict(color=col, marker=marker, ms=ms, mfc=col if filled else 'white', mec=col, mew=1.1, elinewidth=0.9, capsize=0,
              ls='-' if line else 'none', lw=1.2, label=label, zorder=z)
    return a.errorbar(y, x, xerr=e, **kw) if horiz else a.errorbar(x, y, yerr=e, **kw)
def zero(a, horiz=False): (a.axvline if horiz else a.axhline)(0, color=INK, lw=0.6, zorder=1)
def grid(a, axis='y'): a.grid(axis=axis, color=GRID, lw=0.5); a.set_axisbelow(True)
def finish(fig, axes, stem, top=0.945, **kw):
    """tight layout, bold panel letters at the left edge of each panel (axis labels included), pdf and png"""
    fig.tight_layout(rect=(0, 0, 1, top), **kw); fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(axes, 'abcdef'):
        x0 = a.get_tightbbox(r).transformed(fig.transFigure.inverted()).x0
        fig.text(max(x0, 0.004), top + 0.005, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
    fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=300); plt.close(fig)
def load(R, f):
    L = [l.rstrip('\n').split('\t') for l in open(R + '/' + f)]
    return {c: np.array([float(r[i]) for r in L[1:]]) for i, c in enumerate(L[0]) if c != 'cog'}
_rng = np.random.default_rng(1)
def ci(d):
    b = [np.median(_rng.choice(d, len(d))) for _ in range(2000)]; return np.median(d), np.percentile(b, 2.5), np.percentile(b, 97.5)
def kl(R, f): D = load(R, f); return ci((D['KL_hot'] - D['KL_meso']) * D['L'])
