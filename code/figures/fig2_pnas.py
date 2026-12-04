"""PNAS Fig. 2 (17.8 x 10 cm): the excess rises with growth temperature. A) one draw for one family (COG0290): the
GTDB tree pruned to the 16 genomes (one thermophile and one mesophile from each of 8 phyla), genus and growth
temperature, and the alignment in the same order (residues that differ from the most common residue of their class in
the column in the colour of the class, others grey, gaps white; vector cells), with the running sum of the difference
in column entropy (mesophiles minus thermophiles) along the domain below, on the same columns. B) excess with free
branch lengths in five windows of growth temperature (family means over the draws, mean over families, 95% intervals
over families) at the mean growth temperature of the thermophiles drawn: all families of a window (filled) and the
families present in every window (open); two mesophile samples (grey) at the mean temperature of the mesophiles drawn;
gamma*ddG(T) at gamma = 0.69 for the genomes drawn with Tm = Tg + 14 K (line) and Tm = Tg to Tg + 25 K (band);
mesophiles of 20 to 27 C against mesophiles of 33 to 38 C drawn to span the same RED (cool minus warm, at the mean
growth temperature of the cool class; analysis/win4.py -> analysis/win4.json, environment WIN4_JSON for tests).
C) tree length per RED spanned, thermophiles relative to mesophiles, same windows, control and cool mesophiles; line: fraction of
substitutions accepted with additive sites, relative to mesophiles. Numbers from analysis/windows.py ->
analysis/windows.json. usage: fig2_pnas.py <out stem>"""
import sys, collections, json
from pstyle import *
from Bio import Phylo
from matplotlib.colors import ListedColormap
stem = sys.argv[1]
F = paths.FIGDATA + '/'
smp = [l.split('\t') for l in open(F + 'fig2_sample.tsv').read().splitlines()[1:]]; info = {r[0]: r for r in smp}
S = {}; k = None
for l in open(F + 'fig2_aln.fa'):
    if l[0] == '>': k = l[1:].strip(); S[k] = ''
    else: S[k] += l.strip()
tr = Phylo.read(F + 'fig2_tree.nwk', 'newick'); tr.root.branch_length = 0
depth = tr.depths(); tips = tr.get_terminals(); order = [t.name for t in tips]; ypos = {t: i for i, t in enumerate(tips)}
fig = plt.figure(figsize=(W2, 10.0 / 2.54))
gs = fig.add_gridspec(2, 5, width_ratios=[0.47, 1.02, 1.86, 0.50, 1.72], height_ratios=[2.5, 0.95], wspace=0.04, hspace=0.12,
                      left=0.012, right=0.988, top=0.95, bottom=0.115)
at = fig.add_subplot(gs[0, 0]); al = fig.add_subplot(gs[0, 1], sharey=at); am = fig.add_subplot(gs[0, 2], sharey=at)
asum = fig.add_subplot(gs[1, 2], sharex=am); gr = gs[:, 4].subgridspec(2, 1, height_ratios=[1.75, 1.0], hspace=0.13)
ab = fig.add_subplot(gr[0]); ac = fig.add_subplot(gr[1], sharex=ab)
def y(c): return ypos[c] + 0.5 if c.is_terminal() else np.mean([y(ch) for ch in c.clades])
for c in tr.find_clades(order='preorder'):
    if c.is_terminal(): continue
    ys = [y(ch) for ch in c.clades]; at.plot([depth[c]] * 2, [min(ys), max(ys)], color=INK2, lw=0.6)
    for ch in c.clades: at.plot([depth[c], depth[ch]], [y(ch)] * 2, color=INK2, lw=0.6)
xmax = max(depth[t] for t in tips)
for t in tips:
    col = HOT if info[t.name][1] == 'thermophile' else COLD; at.plot([depth[t]], [ypos[t] + 0.5], 'o', ms=2.8, color=col, zorder=4, clip_on=False)
    at.plot([depth[t], xmax], [ypos[t] + 0.5] * 2, color=GRID, lw=0.5, ls=':', zorder=1)
at.plot([0.02, 0.22], [17.3, 17.3], color=INK2, lw=0.7); at.text(0.02, 17.7, '0.2 substitutions per site', ha='left', va='top', fontsize=6, color=INK2)
at.set_xlim(-0.03, xmax + 0.02); at.axis('off')
for t in tips:
    r = info[t.name]; col = HOT if r[1] == 'thermophile' else COLD
    al.text(0.02, ypos[t] + 0.5, r[4].split('_')[0], style='italic', va='center', fontsize=6, color=INK)
    al.text(0.98, ypos[t] + 0.5, '%.0f\u2009%s' % (float(r[5]), DEG), va='center', ha='right', fontsize=6, color=col)
al.set_xlim(0, 1); al.axis('off')
accs = order; A = np.array([list(S[x]) for x in accs]); keep = (A == '-').mean(0) < 0.2; A = A[:, keep]; L = A.shape[1]
cls = np.array([info[x][1] for x in accs]); V = np.zeros(A.shape)
mode = {c: [collections.Counter(A[cls == c][:, j]).most_common(1)[0][0] for j in range(L)] for c in ('thermophile', 'mesophile')}
for i in range(len(accs)):
    for j in range(L):
        if A[i, j] == '-': V[i, j] = 0
        elif A[i, j] == mode[cls[i]][j]: V[i, j] = 1
        else: V[i, j] = 2 if cls[i] == 'thermophile' else 3
cm = ListedColormap(['#ffffff', '#e4e2dc', HOT, COLD])
am.pcolormesh(np.arange(L + 1), np.arange(len(accs) + 1), V, cmap=cm, vmin=-0.5, vmax=3.5, edgecolors='none', rasterized=False)
am.set_ylim(len(accs) + 2.4, 0); am.set_xlim(0, L); am.axis('off')
for c, col, yy in (('thermophile', HOT, -0.2), ('mesophile', COLD, -0.2)): pass
def ent(col):
    cnt = collections.Counter(x for x in col if x != '-'); n = sum(cnt.values()); p = np.array(list(cnt.values())) / n; return -(p * np.log2(p)).sum()
Hm = np.array([ent(A[cls == 'mesophile'][:, j]) for j in range(L)]); Ht = np.array([ent(A[cls == 'thermophile'][:, j]) for j in range(L)])
cs = np.cumsum(Hm - Ht)
lg = fig.add_subplot(gs[1, 0:2]); lg.axis('off'); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
lg.add_patch(plt.Rectangle((0.03, 0.66), 0.045, 0.12, color=HOT, lw=0)); lg.add_patch(plt.Rectangle((0.085, 0.66), 0.045, 0.12, color=COLD, lw=0))
lg.text(0.15, 0.72, 'differs from the most common\nresidue of its class in the column', va='center', fontsize=6, color=INK)
lg.add_patch(plt.Rectangle((0.03, 0.30), 0.045, 0.12, color='#e4e2dc', lw=0)); lg.text(0.15, 0.36, 'agrees with it', va='center', fontsize=6, color=INK)
lg.add_patch(plt.Rectangle((0.03, 0.02), 0.045, 0.12, fc='white', ec=INK2, lw=0.4)); lg.text(0.15, 0.08, 'gap', va='center', fontsize=6, color=INK)
asum.plot(np.arange(L) + 0.5, cs, color=EXC, lw=1.3); asum.axhline(0, color=INK, lw=0.5)
asum.set_xlim(0, L); asum.set_ylim(min(0, cs.min()) - 1, cs.max() * 1.45); asum.set_xlabel('alignment column')
asum.set_ylabel('bits'); asum.text(2, cs.max() * 1.42, 'running sum of the entropy difference,\n%.0f bits over %d columns' % (cs[-1], L), va='top', color=INK2)
grid(asum)
J = json.load(open(os.path.join(paths.ANALYSIS, 'windows.json'))); Wd = J['windows']; LN2 = np.log(2); gam = J['gamma']
Q = json.load(open(os.environ.get('WIN4_JSON', os.path.join(paths.ANALYSIS, 'win4.json'))))['meso']['mesomatch']    # warm against cool mesophiles, same RED
Tt = np.array([w['Tt'] for w in Wd]); Tm0 = float(np.mean([w['Tm'] for w in Wd])); Lw = np.array([w['L'] for w in Wd])
free = np.array([w['free'] for w in Wd]); com = np.array([w['common'] for w in Wd]); lrr = np.array([w['len_ratio_red'] for w in Wd])
def Fe(Tk): return (16.8 * Tk + 62 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0
T = np.linspace(24.0, 75.5, 520); Li = np.interp(T, Tt, Lw)
def curve(off, key):
    """gamma*ddG(T) in bits through the values for the genomes drawn: the analytic form for a domain of the mean length of
    the window, times a factor (close to one) interpolated between the windows"""
    b = np.array(J['fits'][key + '|drawn']['bits']); A = lambda t, L: gam * L * (Fe(t + off + 273.15) - Fe(Tm0 + off + 273.15)) / LN2
    c = b / A(Tt, Lw); print('  curve %-6s factor %s' % (key, np.round(c, 3))); return A(T, Li) * np.interp(T, Tt, c)
c0, c14, c25 = curve(0.0, 'Tg'), curve(14.0, 'Tg+14'), curve(25.0, 'Tg+25')
ab.fill_between(T, c0, c25, color=PALE, alpha=0.5, lw=0, zorder=1); ab.plot(T, c14, color=INK2, lw=1.0, zorder=2)
ab.text(76.4, 3.0, 'model:\n' + r'$\gamma\,\Delta\Delta G(T)$', color=INK2, ha='right', va='center', linespacing=1.25)
ctl = J['control']; pts(ab, [Tm0], ctl['free'][0], ctl['free'][1], ctl['free'][2], col=NULL)
ab.text(Tm0 + 1.7, -0.75, 'two mesophile samples', color=INK2, va='top', ha='left')
Tc, Tw, fm, lc = Q['Tm'], Q['Tt'], Q['free'], Q['lrr_ci']; pts(ab, [Tc], -fm[0], -fm[2], -fm[1], col=EXC)
ab.text(22.4, -fm[2] - 0.55, 'mesophiles at %.0f vs. %.0f %s' % (Tc, Tw, DEG), color=INK2, va='top', ha='left')
print('  cool against warm mesophiles at %.2f (warm %.2f): %.2f (%.2f, %.2f); curve there %.2f, model for the genomes drawn %.2f' % (Tc, Tw, -fm[0], -fm[2], -fm[1], float(np.interp(Tc, T, c14)), -Q['pred']))
nc = J['n_common']; k4 = np.arange(len(Wd) - 1)                         # in the hottest window the common families are all its families
pts(ab, Tt[k4] + 1.1, com[k4, 0], com[k4, 1], com[k4, 2], col=EXC, filled=False, ms=3.6)
pts(ab, Tt, free[:, 0], free[:, 1], free[:, 2], col=EXC)
for yy, fl, tx in ((0.945, True, 'all families of a window'), (0.865, False, 'the %d families in every window' % nc)):
    ab.plot([0.055], [yy], 'o', ms=4.4 if fl else 3.6, mfc=EXC if fl else 'white', mec=EXC, mew=1.1, transform=ab.transAxes, clip_on=False, zorder=5)
    ab.text(0.105, yy, tx, transform=ab.transAxes, va='center', color=INK)
zero(ab); grid(ab); ab.set_ylim(-5.4, 21.5); ab.set_yticks([0, 5, 10, 15, 20]); ab.set_ylabel('excess information ' + DDp)
plt.setp(ab.get_xticklabels(), visible=False)
acc = J['accepted']; eps = np.interp(T, Tt, np.array(acc['eps']) / np.array(J['fits']['Tg+14|drawn']['bits'])) * c14
print('  accepted fraction at the windows:', np.round(np.exp(-acc['a'] * np.array(acc['eps'])), 3), 'json', np.round(acc['ratio'], 3))
ac.axhline(1, color=INK, lw=0.6, zorder=1); ac.plot(T, np.exp(-acc['a'] * eps), color=INK2, lw=1.0, zorder=2)
ac.text(28.4, 0.968, 'model: fraction of\nchanges accepted', color=INK2, ha='left', va='top', linespacing=1.2)
pts(ac, [Tm0], ctl['len_ratio_red'][0], ctl['len_ratio_red'][1], ctl['len_ratio_red'][2], col=NULL)
pts(ac, Tt, lrr[:, 0], lrr[:, 1], lrr[:, 2], col=EXC); pts(ac, [Tc], 1 / lc[0], 1 / lc[2], 1 / lc[1], col=EXC)
print('  tree length per RED, cool / warm mesophiles: %.3f (%.3f, %.3f); model %.3f' % (1 / lc[0], 1 / lc[2], 1 / lc[1], float(np.interp(Tc, T, np.exp(-acc['a'] * eps)))))
grid(ac); ac.set_ylim(0.795, 1.045); ac.set_yticks([0.8, 0.85, 0.9, 0.95, 1.0]); ac.set_yticklabels(['0.80', '0.85', '0.90', '0.95', '1.00'])
ac.set_ylabel('tree length per RED,\nrelative to mesophiles', linespacing=1.15); ac.set_xlabel('growth temperature (' + DEG + ')')
ac.set_xlim(21.5, 77); ac.set_xticks([30, 40, 50, 60, 70]); fig.align_ylabels([ab, ac])
fig.canvas.draw(); r = fig.canvas.get_renderer()
xb = min(a_.get_tightbbox(r).transformed(fig.transFigure.inverted()).x0 for a_ in (ab, ac)) - 0.004
for a_, t, xx in ((at, 'A', None), (ab, 'B', xb), (ac, 'C', xb)):
    bb = a_.get_tightbbox(r).transformed(fig.transFigure.inverted()); yy = 0.955 if t != 'C' else a_.get_position().y1 + 0.004
    fig.text(max(bb.x0 - 0.005, 0.002) if xx is None else xx, yy, t, fontsize=9, color=INK, va='bottom', ha='left')
fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=600); plt.close(fig)
print('windows at', np.round(Tt, 1), 'mesophiles at %.1f' % Tm0, '| excess', np.round(free[:, 0], 2), '| per RED', np.round(lrr[:, 0], 3))
