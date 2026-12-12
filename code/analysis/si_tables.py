"""Tables and numbers of the SI Appendix (3 Dec 2026):
  tables/tab_windows.tex    samples of the windows of growth temperature
  tables/tab_winexcess.tex  excess with free branch lengths per window, with the prediction
  tables/tab_winrates.tex   every estimator of the excess and every measure of the rate per window
  tables/tab_tmrel.tex      stability differences and fitted exponent for five melting temperature relations
  tables/tab_wall.tex       the model with a hard wall and an upper limit of stability, two regimes
  analysis/si_control.json  two samples of mesophiles by every estimator (same recipe as windows_all.py)
and, on stdout, the stability differences for 140 residues at 35 and 65 C and the numbers quoted in the SI text.
Sources: analysis/windows.json (windows.py), analysis/windows_all.json (windows_all.py), ratefit/out2_pooled,
committee_20261203/physics/window.py.
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/si_tables.py > analysis/si_tables.txt      ASCII only."""
import sys, os, json, math, glob
import numpy as np
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
sys.path.insert(0, os.path.join(HERE, 'physics'))
from window import detZ, rare, zeld_eq7
LN2 = math.log(2.0); OUT = paths.TABLES
J = json.load(open(os.path.join(paths.ANALYSIS, 'windows.json'))); A = json.load(open(os.path.join(paths.ANALYSIS, 'windows_all.json')))
W = J['windows']; K = ['50_55', '55_60', '60_65', '65_70', '70_200']
NM = ['50 to 55', '55 to 60', '60 to 65', '65 to 70', r'$\ge70$']
WIDE = '\\footnotesize\\setlength{\\tabcolsep}{4pt}'


def fz(x, f):
    s = f % x
    return (f % 0.0) if float(s) == 0 else s          # no negative zero
def num(x, f): s = fz(x, f); return ('$' + s + '$') if s[0] in '+-' and float(s) < 0 else s
def iv(v, f='%.1f'): return '$' + fz(v[0], f) + '$ (' + num(v[1], f) + ', ' + num(v[2], f) + ')'
def ex(v): return [math.exp(v[0]), math.exp(v[1]), math.exp(v[2])]


def table(name, cols, head, rows, caption, label, size=''):
    hd = [head] if isinstance(head, str) else list(head)
    t = ['\\begin{table}[t]', '\\caption{' + caption + '}', '\\label{' + label + '}', '\\begin{ruledtabular}' + size,
         '\\begin{tabular}{' + cols + '}'] + [h + '\\\\' for h in hd] + ['\\hline'] + [r + '\\\\' for r in rows] + \
        ['\\end{tabular}', '\\end{ruledtabular}', '\\end{table}']
    open(os.path.join(OUT, name), 'w').write('\n'.join(t) + '\n')


def boot(v, B=4000, seed=1):
    v = np.asarray(v, float); v = v[np.isfinite(v)]; rng = np.random.default_rng(seed)
    m = v[rng.integers(0, len(v), (B, len(v)))].mean(axis=1)
    return [float(v.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5)), int(len(v))]


# ---- control: two samples of mesophiles (pooled design), every estimator; family means over the draws.
# Every fit on all the families that have it (674 with our model, 672 with free branch lengths), with the bootstrap of Fig. 3
# (figdata/ratefit_pool.mci, B = 2000, seed 1), so that the intervals are those printed in Fig. 3, in the main text and in section S3.
fs = [f for s in ('7201_mm', '8201_mm') for f in glob.glob(paths.OUT2_POOLED + '/axisR_s' + s + '/part_*.tsv') if os.path.getsize(f) > 0]
d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); d = d[d.cog.notna()]
def mci(x, B=2000, seed=1):
    r = np.random.default_rng(seed); x = np.asarray(x, float); x = x[np.isfinite(x)]
    b = [r.choice(x, len(x)).mean() for _ in range(B)]; return [float(x.mean()), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)), int(len(x))]
def fam(v): s = pd.Series(np.asarray(v, float), index=d.cog.values); return s[np.isfinite(s)].groupby(level=0).mean().values
q = {'counts': d.counts_t - d.counts_m, 'red': d.red_D_t - d.red_D_m, 'free': d.iqfree_D_t - d.iqfree_D_m,
     'l_markers': np.log((d.tsub_t / d.tred_t) / (d.tsub_m / d.tred_m)), 'l_red': np.log(d.red_mu_t / d.red_mu_m),
     'l_free': np.log(d.iqfree_len_t / d.iqfree_len_m) - np.log(d.tred_t / d.tred_m)}
C = {k: mci(fam(v)) for k, v in q.items()}
json.dump(C, open(os.path.join(paths.ANALYSIS, 'si_control.json'), 'w'), indent=1)
print('control, two samples of mesophiles (mean, lo, hi, families):')
for k, v in C.items(): print('   %-10s %8.3f (%.3f to %.3f) n %d%s' % (k, v[0], v[1], v[2], v[3], '   ratio %.3f (%.3f to %.3f)' % tuple(ex(v)) if k[:2] == 'l_' else ''))
print('   windows.json control: free', J['control']['free'], 'per RED', J['control']['len_ratio_red'])
print('   log2 of the rate ratio of the two samples (rate per class on RED): mean over families %.3f, mean over family-draws %.3f, median over families %.3f'
      % (C['l_red'][0] / LN2, float(np.nanmean(np.log2(d.red_mu_t / d.red_mu_m))), float(np.median(fam(np.log2(d.red_mu_t / d.red_mu_m))))))

# ---- Table: samples of the windows
NDW = {2: 'two', 8: 'eight'}[len(J.get('seeds', (71001, 72001)))]      # number of draws of the windows, in words
rows = ['%s & %s & %d & %d & %.0f & %.1f & %.1f & %.1f / %.1f & %.1f & %.1f' % (NM[i], format(w['pool_n'], ','), w['pool_phyla'], w['fam'], w['L'], w['n'],
        w['nphyla'], w['nph_t'], w['nph_m'], w['Tt'], w['Tm']) for i, w in enumerate(W)]
table('tab_windows.tex', 'lccccccccc',
      [' & \\multicolumn{2}{c}{thermophile pool} & & & genomes & \\multicolumn{2}{c}{phyla per family} & \\multicolumn{2}{c}{growth temperature ($^\\circ$C)}',
       'window ($^\\circ$C) & genomes & phyla & families & $L$ & per class & shared & drawn & thermophiles & mesophiles'], rows,
      'The samples of the windows of growth temperature. Thermophile pool: the bacterial genomes of the set with a predicted growth '
      'temperature in the window, and the phyla they come from. For the families fitted in a window, means over families (and over the ' + NDW + ' '
      'draws) of the number of aligned columns $L$, the genomes per class, the phyla that contain both classes (shared), the phyla '
      'represented in the thermophile and in the mesophile sample (drawn), and the mean predicted growth temperatures of the genomes drawn. '
      'Mesophiles (20 to 40\\,$^\\circ$C, ' + '{:,}'.format(J['meso_pool']['n']) + ' genomes) are drawn anew for every window from the phyla shared with its thermophiles.',
      'tab:windows')

# ---- Table: excess with free branch lengths per window, with the prediction
b0, b14, b25 = (J['fits'][k + '|drawn']['bits'] for k in ('Tg', 'Tg+14', 'Tg+25'))
rows = []
for i, w in enumerate(W):
    four = '%.2f' % w['four'] if np.isfinite(w['four']) else '--'
    rows.append('%s & %s & %.2f & %.2f to %.2f & %s & %s & %.1f (%.1f, %.1f)' % (NM[i], iv(w['free'], '%.2f'), w['median'], min(w['by_seed']), max(w['by_seed']),
                iv(w['common'], '%.2f'), four, b14[i], b0[i], b25[i]))
table('tab_winexcess.tex', 'lcccccc',
      'window ($^\\circ$C) & mean & median & draws & %d families & %d families & model' % (J['n_common'], J['n_four']), rows,
      'Excess of thermophile domains in the windows of growth temperature with free branch lengths, $\\Delta\\D$ in bits per domain. Mean over '
      'families (95\\% bootstrap interval over families), median, the smallest and the largest of the means of the ' + NDW + ' independent draws, the ' + str(J['n_common']) + ' families fitted in all '
      'five windows (mean and interval) and the ' + str(J['n_four']) + ' families fitted in the four windows below 70\\,$^\\circ$C (mean). Model: $\\gamma\\Delta\\Delta G$ '
      'for $\\gamma=0.69$ per kcal/mol with the growth temperatures and lengths of Table~\\ref{tab:windows}, for melting 14\\,K above the growth '
      'temperature (in parentheses: domains equally stable at the growth temperatures, and melting 25\\,K above).',
      'tab:winexcess')
print('\nwindows: nphyla', [round(w['nphyla'], 1) for w in W], 'nph_t', [round(w['nph_t'], 1) for w in W], 'nph_m', [round(w['nph_m'], 1) for w in W])
print('medians', [round(w['median'], 2) for w in W], 'se', [round(w['se'], 2) for w in W])

# ---- Table: every estimator and every rate measure per window (windows.json where it has the interval, windows_all.json else)
rows = []
for i, k in enumerate(K):
    w = W[i]
    rows.append('%s & %s & %s & %s & %s & %s & %s' % (NM[i], iv(w['counts']), iv(w['red']), iv(w['free']), iv(ex(A[k]['l_markers']), '%.2f'),
                iv(ex(A[k]['l_red']), '%.2f'), iv(w['len_ratio_red'], '%.2f')))
ctl = J['control']
rows.append('two samples of mesophiles & %s & %s & %s & %s & %s & %s' % (iv(C['counts']), iv(C['red']), iv(C['free']), iv(ex(C['l_markers']), '%.2f'),
            iv(ex(C['l_red']), '%.2f'), iv(ex(C['l_free']), '%.2f')))
table('tab_winrates.tex', 'lcccccc',
      [' & \\multicolumn{3}{c}{$\\Delta\\D$ (bits per domain)} & \\multicolumn{3}{c}{rate per RED, thermophiles relative to mesophiles}',
       ' & counts & rate per class & free branch & marker & rate per class & free tree',
       'window ($^\\circ$C) & & on RED & lengths & proteins & on RED & length'], rows,
      'Every estimator in the windows of growth temperature. Left: excess of thermophile domains from the counts (Eq.~5 with the '
      'composition of each class), from our model with a rate per class on RED, and from the fits with free branch lengths. Right: rate of '
      'thermophiles relative to mesophiles per unit of RED spanned by the sampled lineages, from the branch lengths of the marker '
      'proteins in the GTDB tree, from the rate per class of our model on RED, and from the tree lengths fitted with free branch lengths '
      '(geometric means over families). Means over families with 95\\% bootstrap intervals over families; every family is averaged over '
      'its ' + NDW + ' draws. Last row: two samples of mesophiles (674 families, 672 with free branch lengths; the control of Fig.~3).',
      'tab:winrates', WIDE)

# ---- Table: melting temperature relations
REL = (('Tg', '$T_m=T_g$'), ('Tg+14', '$T_m=T_g+14$\\,K'), ('Tg+25', '$T_m=T_g+25$\\,K'), ('0.84Tg+22', '$T_m=0.84\\,T_g+22\\,^\\circ$C'),
       ('0.62Tg+42.9', '$T_m=0.62\\,T_g+42.9\\,^\\circ$C'))
rows = []
for key, lab in REL:
    for suf, sl in (('drawn', 'genomes drawn'), ('drawn+icpt', 'with intercepts'), ('pool', 'pools')):
        f = J['fits'][key + '|' + suf]; gc = f['gamma_ci']
        rows.append('%s & %s & %s & %.2f (%.2f, %.2f) & %.1f & %.1f' % (lab if suf == 'drawn' else '', sl, ', '.join('%.1f' % x for x in f['ddG']),
                    f['gamma'], gc[0], gc[1], f['chi2_fit'], f['chi2_069']))
table('tab_tmrel.tex', 'llcccc',
      'melting temperature & temperatures & $\\Delta\\Delta G$ in the five windows (kcal/mol) & fitted $\\gamma$ (per kcal/mol) & $\\chi^2$ & $\\chi^2$ at 0.69', rows,
      'Stability difference between thermophile and mesophile domains in the five windows (Eq.~4 with the entropy of unfolding of '
      '\\cite{ghosh2009,ghosh2010}), for five relations between the melting temperature $T_m$ and the growth temperature $T_g$. For each '
      'relation: with the mean growth temperatures of the genomes drawn and the mean length of the families of each window '
      '(Table~\\ref{tab:windows}), the same with the intercepts of the fits against chain length of \\cite{ghosh2010}, and with the mean '
      'growth temperatures of the pools of thermophile and mesophile genomes. Fitted $\\gamma$: generalized least squares of the measured '
      'excess (Table~\\ref{tab:winexcess}) on $\\Delta\\Delta G$ through the origin, with the covariance of the five window means from a joint '
      'bootstrap over families (95\\% interval; $\\chi^2$ on 4 degrees of freedom). Last column: $\\chi^2$ of the prediction with $\\gamma=0.69$ '
      'per kcal/mol (5 degrees of freedom), for which the predicted excess in bits is 0.995 times $\\Delta\\Delta G$ in kcal/mol.',
      'tab:tmrel')

# ---- Table: wall model (h = 1, sigma = 1.7 kcal/mol)
h, sig = 1.0, 1.7; gam = 2 * h / sig ** 2; dd = [float(x) for x in J['fits']['Tg+14|drawn']['ddG']]; rows = []
print('\nwall model, h %.1f sigma %.1f gamma %.4f' % (h, sig, gam))
for Wm in (20.0, 40.0):
    dx = 0.05 if Wm <= 20 else 0.1; zm = detZ(Wm, h, sig, dx); rm = rare(Wm, h, sig)
    print('  upper limit %g: mesophile rho %.4f, their Eq. 7 %.4f, mean margin Z %.2f R %.2f, accepted R %.4f' % (Wm, zm['rho'], zeld_eq7(Wm, h, sig ** 2), zm['mean'], rm['mean'], rm['acc']))
    for i, x in enumerate(dd):
        zt = detZ(Wm - x, h, sig, dx); rt = rare(Wm - x, h, sig)
        v = (x, gam * x / LN2, (gam * x + zt['c'] - zm['c']) / LN2, (gam * x + rm['lnq_corr'] - rt['lnq_corr']) / LN2, zt['rho'] / zm['rho'], rt['acc'] / rm['acc'],
             zeld_eq7(Wm - x, h, sig ** 2) / zeld_eq7(Wm, h, sig ** 2), zt['mean'])
        print('    %-8s ddG %.2f full %.2f Z %.2f R %.3f rateZ %.3f rateR %.4f eq7 %.3f marginZ %.2f' % ((K[i],) + v))
        rows.append('%s & %s & %.1f & %.2f & %.2f & %.2f & %.3f & %.3f & %.3f' % ('%g' % Wm if i == 0 else '', NM[i], v[0], v[1], v[2], v[3], v[4], v[5], v[6]))
table('tab_wall.tex', 'llccccccc',
      [' & & & & \\multicolumn{2}{c}{excess (bits)} & \\multicolumn{3}{c}{rate, thermophiles relative to mesophiles}',
       'upper limit & window & $\\Delta\\Delta G$ & $\\gamma\\Delta\\Delta G$ & many & rare & many & rare & Eq.~7 of',
       '(kcal/mol) & ($^\\circ$C) & (kcal/mol) & (bits) & mutations & mutations & mutations & mutations & \\cite{zeldovich2007}'], rows,
      'The model with a hard wall and an upper limit of stability, for the stability differences of the five windows (melting 14\\,K above '
      'the growth temperature; $h=1$\\kcal, $\\sigma=1.7$\\kcal, $\\gamma=0.69$ per kcal/mol). The upper limit is given above the mesophile wall, '
      'and the thermophile wall lies $\\Delta\\Delta G$ higher, below the same limit. Excess: difference in $\\D$ between the two walls, in the '
      'deterministic limit of many segregating mutations (the setting of \\cite{zeldovich2007}) and for rare mutations. Rate: substitutions '
      'along a line of descent per mutation, thermophiles relative to mesophiles, in the two regimes, and the ratio of the growth rates '
      'of Eq.~7 of \\cite{zeldovich2007} for comparison.',
      'tab:wall', WIDE)


# ---- stability differences for the text
def F(Tk): return (16.8 * Tk + 62 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0          # kcal/mol per residue, slopes only
def G(Tk, L, icpt): return ((16.8 * L + 85.0 * icpt) * Tk + (62.0 * L - 530.0 * icpt) * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0
def ds(Tc): return 16.8 + 62 * math.log((Tc + 273.15) / 385.0)                     # J/(K mol) per residue


print('\nstability difference, 140 residues, growth at 35 and 65 C (kcal/mol; bits at gamma 0.69; with the intercepts of ghosh2010):')
for nm, f in (('Tm = Tg', lambda t: t), ('Tm = Tg + 14', lambda t: t + 14.0), ('Tm = Tg + 25', lambda t: t + 25.0), ('Tm = 0.84 Tg + 22', lambda t: 0.84 * t + 22.0),
              ('Tm = 0.62 Tg + 42.9', lambda t: 0.62 * t + 42.9), ('Tm = 1.03 Tg + 12', lambda t: 1.03 * t + 12.0)):
    v = 140 * (F(f(65.0) + 273.15) - F(f(35.0) + 273.15)); vi = G(f(65.0) + 273.15, 140, 1) - G(f(35.0) + 273.15, 140, 1)
    print('   %-20s Tm %.1f and %.1f C: ddG %.2f kcal/mol, %.2f bits | with intercepts %.2f' % (nm, f(35.0), f(65.0), v, 0.69 * v / LN2, vi))
print('entropy of unfolding per residue, J/(K mol): ' + ', '.join('%g C %.2f' % (t, ds(t)) for t in (25, 35, 49, 65, 79)))
print('entropy of unfolding of 140 residues, kcal/(mol K): ' + ', '.join('%g C %.3f' % (t, 140 * ds(t) / 4184.0) for t in (49, 79)))
print('zero of the entropy: %.1f C' % (385.0 * math.exp(-16.8 / 62.0) - 273.15))
v = 140 * (F(63.0 + 14 + 273.15) - F(34.5 + 14 + 273.15)); print('tilt sample (63.0 and 34.5 C, L 140, Tm = Tg + 14): ddG %.2f kcal/mol, eps = ddG/(hL) = %.4f; returned 73 to 85%%: %.4f to %.4f' % (v, v / 140, 0.73 * v / 140, 0.85 * v / 140))
kT = lambda Tc: 0.0019872 * (Tc + 273.15)
print('kT (kcal/mol): 35 C %.3f, 37 C %.3f, 65 C %.3f; k (65 - 35) ln(2Nc) for 2Nc 1e4 and 1e8: %.2f and %.2f kcal/mol' % (kT(35), kT(37), kT(65), 0.0019872 * 30 * math.log(1e4), 0.0019872 * 30 * math.log(1e8)))

# ---- numerical checks behind statements of the SI text (sections S5 and S6)
def Phi(z): return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))
def pdf(z): return math.exp(-0.5 * z * z) / math.sqrt(2.0 * math.pi)
def trap(y, x): return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))
print()
print('rigid shift between the melting temperatures of the fits of Sawle and Ghosh (55.9 and 81.7 C), L 140: %.2f kcal/mol'
      % (140 * (F(81.7 + 273.15) - F(55.9 + 273.15))))
print('two-state form, constant of D at 65 C minus that at 35 C (D = gamma (dG_T + kT ln 2Nc) + const):')
for g in (0.69, 1.0):
    a35, a65 = g * kT(35.0), g * kT(65.0); dc = -(a65 - a35) - (math.lgamma(a65 + 1.0) - math.lgamma(a35 + 1.0))
    print('   gamma %.2f: gamma kT %.3f and %.3f, difference %.4f nats = %.3f bits' % (g, a35, a65, dc, dc / LN2))
# accepted fraction of amino acid changes, K/m, for rare mutations
xh, wh = np.polynomial.hermite_e.hermegauss(120); wh = wh / math.sqrt(2.0 * math.pi)
def fix(S):                       # fixation probability relative to a neutral change, S / (1 - exp(-S))
    S = np.asarray(S, float)
    with np.errstate(over='ignore', invalid='ignore', divide='ignore'):
        return np.where(np.abs(S) < 1e-9, 1.0 + 0.5 * S, S / (-np.expm1(-S)))
def hard(h, sd): z = h / sd; return 2.0 * (1.0 - Phi(z)), -z * pdf(z) / (1.0 - Phi(z))     # hard wall: K/m and d ln(K/m) / d eps
def hb(h, sd, e=0.0): z = h * (1.0 + e) / sd; return float(np.sum(wh * fix(-2.0 * z * z + 2.0 * z * xh)))   # site-wise, S = gamma delta
def two(h, sd, g, Tc, n=20001):   # two-state fitness: u = 2N|w| is Gamma(gamma kT, 1), S = u (1 - exp(-delta / kT))
    a = g * kT(Tc); t = np.linspace(0.0, 60.0 ** a, n); u = t ** (1.0 / a); d = -h + sd * xh
    f = (wh[None, :] * fix(u[:, None] * (1.0 - np.exp(-d / kT(Tc)))[None, :])).sum(axis=1); w_ = np.exp(-u)
    return trap(w_ * f, t) / trap(w_, t)
print('accepted fraction K/m for rare mutations, and d ln(K/m) / d eps for h -> h (1 + eps) at fixed sigma:')
for h, sd in ((1.0, 1.7), (1.0, math.sqrt(3.0)), (0.73, 1.0)):
    k0, a0 = hard(h, sd); k1 = hb(h, sd); a1 = (math.log(hb(h, sd, 1e-4)) - math.log(hb(h, sd, -1e-4))) / 2e-4; g = 2.0 * h / sd ** 2
    print('   h %.2f sigma %.2f gamma %.3f: hard wall %.4f, %.3f | site-wise fixation %.4f, %.3f | two-state at 35, 37, 65 C %.4f %.4f %.4f, 65 C over 35 C %.4f'
          % (h, sd, g, k0, a0, k1, a1, two(h, sd, g, 35.0), two(h, sd, g, 37.0), two(h, sd, g, 65.0), two(h, sd, g, 65.0) / two(h, sd, g, 35.0)))

# ---- stability kept at the growth temperature in the two-state form (section S8): <s> = kT (ln 2Nc - digamma(gamma kT))
def dig(a, e=1e-5): return (math.lgamma(a + e) - math.lgamma(a - e)) / (2.0 * e)
sm = 140 * (F(49.0 + 273.15) - F(35.0 + 273.15)); st = 140 * (F(79.0 + 273.15) - F(65.0 + 273.15))
print()
print('stability kept at the growth temperature, L 140, melting 14 K above: %.3f at 35 C, %.3f at 65 C, difference %.3f kcal/mol' % (sm, st, st - sm))
print('exact values: dehouck %.4f, meltome fit %.4f, without psychrophile %.4f, Tg %.4f, Tg+14 %.4f, Tg+25 %.4f kcal/mol'
      % tuple(140 * (F(b + 273.15) - F(a + 273.15)) for a, b in ((0.62 * 35 + 42.9, 0.62 * 65 + 42.9), (0.84 * 35 + 22, 0.84 * 65 + 22), (1.03 * 35 + 12, 1.03 * 65 + 12), (35, 65), (49, 79), (60, 90))))
for g in (0.69, 1.0):
    p35, p65 = dig(g * kT(35.0)), dig(g * kT(65.0))
    print('gamma %.2f: digamma(gamma kT) %.3f at 35 C, %.3f at 65 C; kT(65)/kT(35) - 1 = %.4f' % (g, p35, p65, kT(65.0) / kT(35.0) - 1.0))
    print('   Fig. 1A sequences: ln(Nc_t / Nc_m) = %.3f, i.e. %.1f-fold' % (st / kT(65.0) - sm / kT(35.0) + p65 - p35, math.exp(st / kT(65.0) - sm / kT(35.0) + p65 - p35)))
    for s in (sm, 5.0, 7.0, 10.0):
        r = s / kT(65.0) - s / kT(35.0) + p65 - p35
        print('   equally stable at the growth temperatures, %.2f kcal/mol: Nc_t / Nc_m = %.2f; at equal Nc the thermophile keeps %.2f kcal/mol more' % (s, math.exp(r), kT(65.0) * (s / kT(35.0) + p35 - p65) - s))
    for n2 in (1e4, 1e8):
        print('   2Nc %.0e: required stability kT ln 2Nc %.2f at 35 C, %.2f at 65 C; mean stability kept %.2f and %.2f kcal/mol'
              % (n2, kT(35.0) * math.log(n2), kT(65.0) * math.log(n2), kT(35.0) * (math.log(n2) - p35), kT(65.0) * (math.log(n2) - p65)))
