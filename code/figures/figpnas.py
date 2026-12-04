"""Helpers for the PNAS figures: the style of figstyle.py, upper-case panel letters placed at each panel."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '..')); import paths
from figstyle import *
def letters(fig, axes, stem, labels='ABCDEF', dy=0.012):
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(axes, labels):
        bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
        fig.text(max(bb.x0, 0.004), p.y1 + dy, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
    fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=300); plt.close(fig)
