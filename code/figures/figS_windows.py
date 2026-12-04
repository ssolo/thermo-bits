"""SI figure: the windows of growth temperature with every estimator of the excess (A) and every measure of the rate (B).
Purple: thermophiles against mesophiles; grey: two samples of mesophiles; marker shape codes the estimator
(filled circle: free branch lengths, the estimate of the main text). Band and curves as in Fig. 2 of the main text.
Data: analysis/windows.json, analysis/windows_all.json, analysis/si_control.json (analysis/si_tables.py).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 figS_windows.py figS_windows      ASCII only."""
import sys, os, json
import numpy as np
from pstyle import *
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(paths.ANALYSIS, 'windows.json'))); A = json.load(open(os.path.join(paths.ANALYSIS, 'windows_all.json')))
C = json.load(open(os.path.join(paths.ANALYSIS, 'si_control.json')))
Wd = J['windows']; K = ['50_55', '55_60', '60_65', '65_70', '70_200']; LN2 = np.log(2); gam = J['gamma']; ctl = J['control']
Tt = np.array([w['Tt'] for w in Wd]); Tm0 = float(np.mean([w['Tm'] for w in Wd])); Lw = np.array([w['L'] for w in Wd])


def Fe(Tk): return (16.8 * Tk + 62 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0


T = np.linspace(Tm0, 75.5, 400); Li = np.interp(T, Tt, Lw)


def curve(off, name):
    b = np.array(J['fits'][name + '|drawn']['bits']); Af = lambda t, L: gam * L * (Fe(t + off + 273.15) - Fe(Tm0 + off + 273.15)) / LN2
    c = b / Af(Tt, Lw); return Af(T, Li) * np.interp(T, Tt, c)


def entry(a, x, y, mk, fill, txt, dx=1.3):
    a.plot([x], [y], marker=mk, ms=4.4, mfc=EXC if fill else 'white', mec=EXC, mew=1.1, ls='none', zorder=4)
    a.text(x + dx, y, txt, va='center', ha='left', color=INK)


c0, c14, c25 = curve(0.0, 'Tg'), curve(14.0, 'Tg+14'), curve(25.0, 'Tg+25')
fig, (aa, ab) = plt.subplots(1, 2, figsize=(W2, 6.6 / 2.54))
# A: excess by every estimator
aa.fill_between(T, c0, c25, color=PALE, alpha=0.5, lw=0, zorder=1); aa.plot(T, c14, color=INK2, lw=1.0, zorder=2)
SA = (('counts', 's', -0.7, False, np.array([w['counts'] for w in Wd]), C['counts'][:3]),
      ('red', 'D', 0.7, False, np.array([w['red'] for w in Wd]), C['red'][:3]),
      ('free', 'o', 0.0, True, np.array([w['free'] for w in Wd]), C['free'][:3]))
for nm, mk, off, fill, v, c in SA:
    pts(aa, [Tm0 + off], c[0], c[1], c[2], col=NULL, filled=fill, marker=mk)
    pts(aa, Tt + off, v[:, 0], v[:, 1], v[:, 2], col=EXC, filled=fill, marker=mk, z=4 if fill else 3)
zero(aa); grid(aa); aa.set_ylim(-4.2, 26.5); aa.set_ylabel('excess information ' + DDp)
for i, (mk, fill, txt) in enumerate((('s', False, 'counts'), ('D', False, 'rate per class on RED'), ('o', True, 'free branch lengths'))):
    entry(aa, 31.3, 24.3 - 2.3 * i, mk, fill, txt)
aa.text(Tm0 + 2.2, -2.9, 'mesophiles vs. mesophiles', color=INK2, va='center', ha='left')
aa.text(76.6, c0[-1] - 2.3, r'$\gamma\Delta\Delta G$', color=INK2, va='center', ha='right')
# B: rate per RED by every measure
acc = J['accepted']; eps = np.interp(T, Tt, np.array(acc['eps']) / np.array(J['fits']['Tg+14|drawn']['bits'])) * c14
ab.axhline(1, color=INK, lw=0.6, zorder=1); ab.plot(T, np.exp(-acc['a'] * eps), color=INK2, lw=1.0, zorder=2)
SB = (('l_markers', '^', -0.7, False, np.exp(np.array([A[k]['l_markers'][:3] for k in K])), np.exp(np.array(C['l_markers'][:3]))),
      ('l_red', 'D', 0.7, False, np.exp(np.array([A[k]['l_red'][:3] for k in K])), np.exp(np.array(C['l_red'][:3]))),
      ('l_free', 'o', 0.0, True, np.array([w['len_ratio_red'] for w in Wd]), np.exp(np.array(C['l_free'][:3]))))
for nm, mk, off, fill, v, c in SB:
    pts(ab, [Tm0 + off], c[0], c[1], c[2], col=NULL, filled=fill, marker=mk)
    pts(ab, Tt + off, v[:, 0], v[:, 1], v[:, 2], col=EXC, filled=fill, marker=mk, z=4 if fill else 3)
grid(ab); ab.set_ylim(0.66, 1.07); ab.set_ylabel('rate per RED,\nrelative to mesophiles', linespacing=1.15)
for i, (mk, fill, txt) in enumerate((('o', True, 'free tree length'), ('D', False, 'rate per class on RED'), ('^', False, 'marker proteins'))):
    entry(ab, 31.3, 0.775 - 0.036 * i, mk, fill, txt)
ab.text(Tm0 + 2.2, 1.045, 'mesophiles vs. mesophiles', color=INK2, va='center', ha='left')
ab.text(76.6, float(np.exp(-acc['a'] * eps[-1])) + 0.044, 'accepted fraction (model)', color=INK2, va='center', ha='right')
for a in (aa, ab): a.set_xlabel('growth temperature (' + DEG + ')'); a.set_xlim(29.5, 77); a.set_xticks([30, 40, 50, 60, 70])
fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=2.0); letters(fig, [aa, ab], sys.argv[1])
