"""SI figure: checks of the windows of growth temperature (excess with free branch lengths throughout).
A) draws of genomes and sample size: at most 32 genomes per class (filled; small dots: the single draws) and at most
14 (open, shifted to the right; small dots: its single draws). B) phyla: the estimate of panel A with its 95% interval
over families (thick) and +-1.96 standard errors over families and phyla (thin); open, shifted to the right: the two
draws of the jackknife, with the estimates without one phylum (ticks). C) mesophiles of 33 to 38 C against mesophiles
of 20 to 27 C, three ways of drawing the classes, against the RED spanned by the warm class relative to the cool one
(circles: free branch lengths, squares: counts); line and band: gamma*ddG for the genomes drawn (Tm = Tg + 14 K, and
Tm = Tg to Tg + 25 K). Data: analysis/windows.json, analysis/win4.json (environment WINDOWS_JSON, WIN4_JSON for tests).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 figS_checks.py figS_checks      ASCII only."""
import sys, os, json
import numpy as np
from pstyle import *
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.environ.get('WINDOWS_JSON', os.path.join(paths.ANALYSIS, 'windows.json'))))
Q = json.load(open(os.environ.get('WIN4_JSON', os.path.join(paths.ANALYSIS, 'win4.json'))))
Wd = J['windows']; K = ['50_55', '55_60', '60_65', '65_70', '70_200']; N14 = Q['n14']['windows']; JW = Q['jack']['windows']; M = Q['meso']
Tt = np.array([w['Tt'] for w in Wd]); free = np.array([w['free'] for w in Wd]); nd = len(J.get('seeds', (71001, 72001)))
NUM = {2: 'two', 4: 'four', 8: 'eight'}


def small(a, x, v, col=EXC):
    v = np.sort(np.asarray(v, float)); a.plot(np.full(len(v), x), v, 'o', ms=1.9, mfc=col, mec='none', alpha=0.55, zorder=2)


def entry(a, x, y, txt, mk='o', fill=True, ms=4.4, col=EXC, dx=0.05, mew=1.1, **kw):
    a.plot([x], [y], marker=mk, ms=ms, mfc=col if fill else 'white', mec=col, mew=mew, ls='none', transform=a.transAxes, clip_on=False, zorder=5, **kw)
    a.text(x + dx, y, txt, transform=a.transAxes, va='center', ha='left', color=INK)


fig, (aa, ab, ac) = plt.subplots(1, 3, figsize=(W2, 6.4 / 2.54), gridspec_kw=dict(width_ratios=[1, 1, 0.95]))
# A: draws and sample size
f14 = np.array([N14[k]['free'] for k in K]); n14d = len(N14[K[0]]['by_seed'])
for i, (w, k) in enumerate(zip(Wd, K)):
    small(aa, Tt[i] - 0.9, w['by_seed']); small(aa, Tt[i] + 2.2, N14[k]['by_seed'])
pts(aa, Tt + 1.3, f14[:, 0], f14[:, 1], f14[:, 2], col=EXC, filled=False, ms=3.6)
pts(aa, Tt, free[:, 0], free[:, 1], free[:, 2], col=EXC, z=4)
entry(aa, 0.06, 0.945, 'at most 32 genomes per class'); entry(aa, 0.06, 0.865, 'at most 14', fill=False, ms=3.6)
entry(aa, 0.06, 0.785, 'single draws', ms=1.9, mew=0, alpha=0.55)
aa.set_ylabel('excess information ' + DDp)
# B: phyla
for i, k in enumerate(K):
    r = JW[k]; p = r['paper']; x = Tt[i]
    ab.plot([x, x], [p['lo'], p['hi']], color=EXC, lw=0.9, zorder=3, solid_capstyle='butt')
    ab.plot([x, x], [free[i, 1], free[i, 2]], color=EXC, lw=2.6, zorder=3, solid_capstyle='butt')
    ab.plot([x], [free[i, 0]], 'o', ms=4.4, mfc=EXC, mec=EXC, mew=1.1, zorder=4)
    sh = np.array(list(r.get('shifts', dict(r['top'])).values()), float) + r['theta']
    ab.plot(np.full(len(sh), x + 1.5), sh, marker='_', ms=5.0, mew=0.6, color=EXC, alpha=0.6, ls='none', zorder=2)
    ab.plot([x + 1.5], [r['theta']], 'o', ms=3.6, mfc='white', mec=EXC, mew=1.1, zorder=4)
ax_, ay = 0.06, 0.945
ab.plot([ax_, ax_], [ay - 0.045, ay + 0.045], color=EXC, lw=2.6, transform=ab.transAxes, solid_capstyle='butt', clip_on=False)
ab.text(ax_ + 0.05, ay, 'interval over families', transform=ab.transAxes, va='center', color=INK)
ab.plot([ax_, ax_], [ay - 0.125, ay - 0.035], color=EXC, lw=0.9, transform=ab.transAxes, solid_capstyle='butt', clip_on=False)
ab.text(ax_ + 0.05, ay - 0.08, 'over families and phyla', transform=ab.transAxes, va='center', color=INK)
ab.plot([ax_], [ay - 0.16], marker='_', ms=5.0, mew=0.6, color=EXC, alpha=0.8, ls='none', transform=ab.transAxes, clip_on=False)
ab.text(ax_ + 0.05, ay - 0.16, 'without one phylum', transform=ab.transAxes, va='center', color=INK)
lo = min(-1.5, float(min(JW[k]['paper']['lo'] for k in K)) - 1.0); hi = max(float(max(JW[k]['paper']['hi'] for k in K)), float(free[:, 2].max()), float(f14[:, 2].max())) + 6.5
for a in (aa, ab):
    zero(a); grid(a); a.set_ylim(lo, hi); a.set_xlabel('growth temperature (' + DEG + ')'); a.set_xlim(47.5, 77); a.set_xticks([50, 55, 60, 65, 70, 75])
plt.setp(ab.get_yticklabels(), visible=False)
# C: warm against cool mesophiles
ARMS = (('meso', 'as in the\nwindows'), ('mesobal', 'balanced'), ('mesomatch', 'balanced\nand matched'))
r0 = M['mesomatch']; ac.axhspan(r0['pred_Tg'], r0['pred_Tg25'], color=PALE, alpha=0.5, lw=0, zorder=1); ac.axhline(r0['pred'], color=INK2, lw=1.0, zorder=2)
for a, nm in ARMS:
    r = M[a]; x = float(np.exp(r['class_differences']['lred'][0]))
    pts(ac, [x], r['counts'][0], r['counts'][1], r['counts'][2], col=EXC, filled=False, marker='s', ms=3.8)
    pts(ac, [x], r['free'][0], r['free'][1], r['free'][2], col=EXC, z=4)
    if a == 'mesomatch': ac.text(x, r['counts'][1] - 0.5, nm, ha='center', va='top', color=INK, linespacing=1.1)
    else: ac.text(x, r['free'][2] + 0.5, nm, ha='center', va='bottom', color=INK, linespacing=1.1)
    print('  %-10s RED warm/cool %.3f free %5.2f (%5.2f, %5.2f) counts %5.2f (%5.2f, %5.2f) model %.2f (%.2f, %.2f)' % (a, x, r['free'][0], r['free'][1], r['free'][2],
          r['counts'][0], r['counts'][1], r['counts'][2], r['pred'], r['pred_Tg'], r['pred_Tg25']))
zero(ac); grid(ac); ac.set_xlim(0.985, 1.185); ac.set_xticks([1.0, 1.05, 1.1, 1.15]); ac.set_xticklabels(['1.00', '1.05', '1.10', '1.15'])
ac.set_ylim(-8.6, 10.5); ac.set_yticks([-5, 0, 5, 10]); ac.set_xlabel('RED spanned, warm / cool class')
ac.set_ylabel('excess of mesophiles at 35 ' + DEG + '\nover mesophiles at 26 ' + DEG + ' (bits per domain)', linespacing=1.15)
entry(ac, 0.06, 0.945, 'free branch lengths'); entry(ac, 0.06, 0.865, 'counts', mk='s', fill=False, ms=3.8)
ac.text(1.183, r0['pred'] + 0.25, 'model', color=INK2, ha='right', va='bottom')
fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=1.6); letters(fig, [aa, ab, ac], sys.argv[1])
print('windows at', np.round(Tt, 1), '| %s draws, n <= 32:' % NUM[nd], np.round(free[:, 0], 2), '| %s draws, n <= 14:' % NUM[n14d], np.round(f14[:, 0], 2))
