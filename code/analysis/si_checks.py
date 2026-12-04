"""Tables of the checks of the windows of growth temperature (SI Appendix, section S4; 4 Dec 2026):
  tables/tab_draws.tex  draws of genomes and sample size (at most 32 against at most 14 genomes per class)
  tables/tab_jack.tex   jackknife over phyla in the windows
  tables/tab_meso.tex   mesophiles of 33 to 38 C against mesophiles of 20 to 27 C, four ways of drawing the classes
Sources: analysis/win4.json (win4.py) and analysis/windows.json (windows.py); nothing is fitted here.
Environment: WIN4_JSON, WINDOWS_JSON, SI_OUT (for tests).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/si_checks.py > analysis/si_checks.txt      ASCII only."""
import os, json, math
import numpy as np
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
OUT = os.environ.get('SI_OUT', paths.TABLES)
J = json.load(open(os.environ.get('WINDOWS_JSON', os.path.join(paths.ANALYSIS, 'windows.json'))))
Q = json.load(open(os.environ.get('WIN4_JSON', os.path.join(paths.ANALYSIS, 'win4.json'))))
W = J['windows']; K = ['50_55', '55_60', '60_65', '65_70', '70_200']
NM = ['50 to 55', '55 to 60', '60 to 65', '65 to 70', r'$\ge70$']
WIDE = '\\footnotesize\\setlength{\\tabcolsep}{4pt}'
ND = len(J.get('seeds', (71001, 72001))); NDW = {2: 'two', 8: 'eight'}[ND]


def fz(x, f):
    s = f % x
    return (f % 0.0) if float(s) == 0 else s          # no negative zero
def num(x, f): s = fz(x, f); return ('$' + s + '$') if s[0] in '+-' and float(s) < 0 else s
def iv(v, f='%.1f'): return '$' + fz(v[0], f) + '$ (' + num(v[1], f) + ', ' + num(v[2], f) + ')'
def sg(x, f='%+.1f'): return '$' + fz(x, f) + '$'


def table(name, cols, head, rows, caption, label, size=''):
    hd = [head] if isinstance(head, str) else list(head)
    t = ['\\begin{table}[t]', '\\caption{' + caption + '}', '\\label{' + label + '}', '\\begin{ruledtabular}' + size,
         '\\begin{tabular}{' + cols + '}'] + [h + '\\\\' for h in hd] + ['\\hline'] + [r + '\\\\' for r in rows] + \
        ['\\end{tabular}', '\\end{ruledtabular}', '\\end{table}']
    open(os.path.join(OUT, name), 'w').write('\n'.join(t) + '\n'); print('wrote', name)


# ---- draws and sample size
N14 = Q['n14']['windows']; rows = []
print('window | families n/class excess (95%%) draws min max sd [%s draws, n <= 32] | families n/class excess (95%%) [n <= 14] | same draws, n <= 14 minus n <= 32' % NDW)
for w, k, nm in zip(W, K, NM):
    r = N14[k]; bs = np.array(w['by_seed'], float); sd = float(bs.std(ddof=1)); d = r['paired']['diff']
    assert abs(r['n32'][0] - w['free'][0]) < 1e-6, (k, r['n32'][0], w['free'][0])
    rows.append(' & '.join([nm, '%d' % w['fam'], '%.1f' % w['n'], iv(w['free'], '%.1f'), '%s to %s' % (num(bs.min(), '%.1f'), num(bs.max(), '%.1f')), '%.1f' % sd,
                            '%d' % r['fam'], '%.1f' % r['n'], iv(r['free'], '%.1f'), iv(d, '%.1f')]))
    print('%-7s | %4d %5.1f %6.2f (%5.2f, %5.2f) %5.2f %5.2f sd %.2f | %4d %5.1f %6.2f (%5.2f, %5.2f) | %d pairs, %d families: %+.2f (%+.2f, %+.2f)' % (
        k, w['fam'], w['n'], w['free'][0], w['free'][1], w['free'][2], bs.min(), bs.max(), sd, r['fam'], r['n'], r['free'][0], r['free'][1], r['free'][2],
        r['paired']['pairs'], r['paired']['fam'], d[0], d[1], d[2]))
nd14 = int(round(N14[K[0]]['draws']))
table('tab_draws.tex', 'lccccccccc',
      [' & \\multicolumn{5}{c}{at most 32 genomes per class, %s draws} & \\multicolumn{3}{c}{at most 14, %s draws} & at most 14 minus' % (NDW, {4: 'four'}[nd14]),
       ' & & genomes & & single draws & s.d.\\ of & & genomes & & at most 32,',
       'window ($^\\circ$C) & families & per class & $\\Delta\\D$ & (range) & draws & families & per class & $\\Delta\\D$ & same draws'], rows,
      'Draws of genomes and sample size in the windows of growth temperature (excess with free branch lengths, $\\Delta\\D$ in bits per domain). '
      'Left: the samples of Table~\\ref{tab:windows}, with the mean over families of the family means over the %s draws (95\\%% bootstrap interval over families), '
      'the smallest and the largest mean of a single draw, and the standard deviation of the single-draw means. Middle: samples of at most 14 genomes per class. '
      'Right: difference between the two in the draws and families fitted with both (mean over families, 95\\%% bootstrap interval).' % NDW,
      'tab:draws', WIDE)

# ---- jackknife over phyla
JW = Q['jack']['windows']; rows = []
print('\nwindow | families phyla | two draws: excess, se families, se phyla | without one phylum | largest shifts | %s draws: excess, se both, interval' % NDW)
for k, nm in zip(K, NM):
    r = JW[k]; p = r['paper']; top = r['top'][:2]
    rows.append(' & '.join([nm, '%d' % r['fam'], '%d' % r['phyla'], '%.1f' % r['theta'], '%.1f' % r['se_fam'], '%.1f' % r['se_phyla'],
                            '%s to %s' % (num(r['min'], '%.1f'), num(r['max'], '%.1f')), ', '.join('%s %s' % (a, sg(b)) for a, b in top),
                            '$%.1f$ (%s, %s)' % (p['excess'], num(p['lo'], '%.1f'), num(p['hi'], '%.1f'))]))
    print('%-7s | %4d %3d | %6.2f %5.2f %5.2f | %5.2f %5.2f | %s | %6.2f %5.2f (%5.2f, %5.2f)' % (k, r['fam'], r['phyla'], r['theta'], r['se_fam'], r['se_phyla'], r['min'], r['max'],
          '; '.join('%s %+.2f' % (a, b) for a, b in r['top']), p['excess'], p['se_both'], p['lo'], p['hi']))
table('tab_jack.tex', 'lcccccclc',
      [' & & & \\multicolumn{5}{c}{two draws, each phylum left out in turn} & %s draws\\\\' % NDW +
       'window & & & & \\multicolumn{2}{c}{standard error over} & without one phylum & & $\\Delta\\D$ ($\\pm1.96$ s.e.,',
       '($^\\circ$C) & families & phyla & $\\Delta\\D$ & families & phyla & (range) & largest shifts & families and phyla)'], rows,
      'Jackknife over phyla in the windows of growth temperature (excess with free branch lengths, $\\Delta\\D$ in bits per domain). In the first two draws of every window '
      'each phylum in turn is left out of both classes and both are fitted again. Standard error of the excess over families (bootstrap) and over phyla (delete-one jackknife), '
      'the smallest and the largest estimate without one phylum, and the two phyla whose removal moves the estimate most (estimate without the phylum minus the estimate with all phyla). '
      'Last column: the estimate from %s draws (Table~\\ref{tab:winexcess}) with an interval of $\\pm1.96$ standard errors, the errors over families and over phyla added in quadrature.' % NDW,
      'tab:jack', '\\footnotesize\\setlength{\\tabcolsep}{3pt}')

# ---- mesophiles of 33 to 38 C against mesophiles of 20 to 27 C (arms as columns)
M = Q['meso']
ARMS = (('meso', 'as in the windows'), ('mesofree', 'not host-associated'), ('mesobal', 'balanced'), ('mesomatch', 'balanced and matched'))
print('\narm | families n/class T_warm T_cool | RED warm/cool | excess (95%) | counts | rate per class on RED | model Tg+14 (Tg, Tg+25) | excess minus model | tree length | per RED')
col = {}
for a, nm in ARMS:
    r = M[a]; e = [math.exp(x) for x in r['class_differences']['lred']]; mm = r['minus_model']
    col[a] = ['%d' % r['fam'], '%.1f' % r['n'], '%.1f / %.1f' % (r['Tt'], r['Tm']), '$%.3f$ (%.3f, %.3f)' % tuple(e), iv(r['free'], '%.1f'), iv(r['counts'], '%.1f'), iv(r['red'], '%.1f'),
              '$%.1f$ (%.1f, %.1f)' % (r['pred'], r['pred_Tg'], r['pred_Tg25']), iv(mm, '%.1f'), '$%.3f$ (%.3f, %.3f)' % tuple(r['lr_ci']), '$%.3f$ (%.3f, %.3f)' % tuple(r['lrr_ci'])]
    print('%-10s | %4d %5.1f %6.2f %6.2f | %.3f (%.3f, %.3f) | %5.2f (%5.2f, %5.2f) | %5.2f (%5.2f, %5.2f) | %5.2f (%5.2f, %5.2f) | %.2f (%.2f, %.2f) | %5.2f (%5.2f, %5.2f) | %.3f (%.3f, %.3f) | %.3f (%.3f, %.3f) | draws %d' % (
        a, r['fam'], r['n'], r['Tt'], r['Tm'], e[0], e[1], e[2], r['free'][0], r['free'][1], r['free'][2], r['counts'][0], r['counts'][1], r['counts'][2],
        r['red'][0], r['red'][1], r['red'][2], r['pred'], r['pred_Tg'], r['pred_Tg25'], mm[0], mm[1], mm[2], r['lr_ci'][0], r['lr_ci'][1], r['lr_ci'][2],
        r['lrr_ci'][0], r['lrr_ci'][1], r['lrr_ci'][2], round(r['draws'])))
LAB = ['families', 'genomes per class', 'growth temperature, warm / cool ($^\\circ$C)', 'RED spanned, warm / cool', '$\\Delta\\D$, free branch lengths', '$\\Delta\\D$, counts',
       '$\\Delta\\D$, rate per class on RED', 'model, $\\gamma\\Delta\\Delta G$', '$\\Delta\\D$ with free branch lengths minus model', 'tree length, warm / cool', 'tree length per RED, warm / cool']
rows = [' & '.join([lab] + [col[a][i] for a, _ in ARMS]) for i, lab in enumerate(LAB)]
table('tab_meso.tex', 'lcccc',
      [' & as in the & not host- & & balanced', ' & windows & associated & balanced & and matched'], rows,
      'Mesophiles of 33 to 38\\,$^\\circ$C (warm class) against mesophiles of 20 to 27\\,$^\\circ$C (cool class): eight draws of genomes, four orders per phylum, '
      'means over families with 95\\% bootstrap intervals, $\\Delta\\D$ in bits per domain (warm minus cool). As in the windows: the two classes drawn as the thermophiles and mesophiles of a window. '
      'Not host-associated: the same from the genomes whose isolation source is annotated and is not a host (Sec.~\\ref{si:cov}). Balanced: per phylum the same number of orders in the two classes, and per pair of '
      'orders the same number of genomes. Balanced and matched: of 256 balanced draws of a family, the one in which the trees of the two classes span the most similar RED. RED spanned and tree lengths: '
      'the tree of the warm class relative to that of the cool class (geometric mean over families). Model: $\\gamma\\Delta\\Delta G$ (Sec.~\\ref{si:model}) for the growth temperatures of the genomes drawn '
      'and the mean length of the families, with $\\gamma=0.69$ per kcal/mol and melting 14\\,K above the growth temperature (in parentheses: equal stability at the growth temperatures, and melting 25\\,K above them).',
      'tab:meso', '\\footnotesize\\setlength{\\tabcolsep}{6pt}')
A = M['arms']; print('\nfamilies fitted in the arms %s: %d' % (', '.join(A['arms']), A['n']))
for a in A['arms']: print('  %-10s RED warm/cool %.3f | excess %5.2f (%5.2f, %5.2f) | counts %5.2f | rate per class on RED %5.2f' % (a, math.exp(A['lred'][a][0]), A['free'][a][0], A['free'][a][1], A['free'][a][2], A['cnt'][a][0], A['red'][a][0]))
