md(r"""
### SI section S6. The rate of evolution of thermophiles

*SI Appendix: section S6, "The rate of evolution of thermophiles" (SI Table S14, SI Eq. S7), and section S6.1,
"Substitution rates and dN/dS" (SI Fig. S7). Main text: Results, "The excess at equal lineage rate", and Fig. 2C.*

The fits that give the excess information also say how fast thermophile lineages evolve relative to mesophile ones.
This section rebuilds the rows of SI Table S14 for the windows of growth temperature, evaluates what the stability
model predicts for the rate, and draws SI Fig. S7.

**Three estimates of the relative rate.** A family and a draw of genomes give two samples, thermophiles (t) and
mesophiles (m), and for each a tree of the sampled genomes. The two samples span nearly the same relative
evolutionary divergence (RED), so that a ratio of tree lengths is close to a ratio of rates.

1. *Markers*: the branch lengths of the GTDB tree, i.e. substitutions in the 120 marker proteins, summed over the
   tree of each sample, $T^{\mathrm{markers}}_{\mathrm{t}}/T^{\mathrm{markers}}_{\mathrm{m}}$. This is the rate of the
   lineages in other proteins, not that of the family.
2. *Rate per class*: the ratio $\mu_{\mathrm{t}}/\mu_{\mathrm{m}}$ of the two rates of our model on RED (SI Eq. S1).
   The family is used, but all branches of a class share one rate per unit of RED.
3. *Free*: the ratio of the tree lengths fitted by IQ-TREE with free branch lengths on the GTDB topology, each class
   separately. This is the estimate that the paper uses: it comes from the fit from which the stationary excess is
   taken (Eq. 6) and assumes no clock.

For each of these the table gives the geometric mean over families: the log ratio of every family and draw, its mean
over the draws of the family, the mean over families, and the exponential of that.

#### SI Table S14 (rows of the windows)

**What it shows.** For each window of growth temperature of the thermophiles (eight draws of genomes, up to four
orders per phylum): the number of families, the ratio of the RED spanned by the two sample trees, and the three
estimates above with 95% bootstrap intervals over families. The first rows of the table in the SI (main and
dated-tree design) are typed by hand; the rows of the windows are generated.

**How to read it.** Thermophiles are slower by every measure in every window. Markers and free are ratios of tree
lengths, to be divided by the column RED for a rate per RED; the rate per class is already a rate per RED.

**Script and inputs.** `code/analysis/tab_rates.py` reads the fits of the windows through `code/analysis/win_src.py`
(`results/ratefit/out3/cat/`: one table per window and draw, written on the cluster by
`code/pipeline/07_ratefit/axis.py`; stored) and writes `tables/tab_rates_windows.tex` and
`results/analysis/tab_rates.json`.
""")

code(r"""
provenance('tab:rates')
""")

md(r"""
**Step 1. Load the fits of the windows: one row per window, family and draw.** The tables have the columns of
`axis.py` (see SI Fig. S3 above): here we need the lengths of the two sample trees in RED (`tred_t`, `tred_m`), in
marker branch lengths (`tsub_t`, `tsub_m`) and with free branch lengths (`iqfree_len_t`, `iqfree_len_m`), and the
rates of the model on RED (`red_mu_t`, `red_mu_m`). The concatenated files of the cluster contain repeated header
lines and, for jobs that were run again, repeated rows; as in `win_src.py` we drop the former and keep the last of
the latter.
""")

code(r"""
s6_windows = ['50_55', '55_60', '60_65', '65_70', '70_200']
s6_names = ['50 to 55', '55 to 60', '60 to 65', '65 to 70', '70 and above']
s6_seeds = [71001 + 1000 * i for i in range(8)]                       # the eight draws of genomes

def s6_load(w):
    # all draws of one window (the hottest window has its own file names)
    parts = []
    for s in s6_seeds:
        name = 'hot_o4_v3_s%d.tsv' % s if w == '70_200' else 'w32_s%d_t%s.tsv' % (s, w)
        t = pd.read_csv('results/ratefit/out3/cat/' + name, sep='\t', dtype=str, keep_default_na=False)
        t = t[(t.cog != 'cog') & (t.cog != '')]                      # repeated header lines
        num = [c for c in t.columns if c != 'cog']
        t[num] = t[num].apply(pd.to_numeric, errors='coerce')
        parts.append(t)
    d = pd.concat(parts, ignore_index=True)
    d['seed'] = d.seed.astype(int)
    return d.drop_duplicates(['cog', 'seed'], keep='last')           # a job run twice: the last result counts

s6_raw = pd.concat([s6_load(w).assign(window=w) for w in s6_windows], ignore_index=True)
print('rows (window x family x draw): %d' % len(s6_raw))
display(s6_raw[['window', 'cog', 'seed', 'n', 'L', 'tred_t', 'tred_m', 'tsub_t', 'tsub_m', 'red_mu_t', 'red_mu_m', 'iqfree_len_t', 'iqfree_len_m', 'iqfree_D_t', 'iqfree_D_m']].head(4))
""")

md(r"""
**Step 2. Keep the family-draws with a fit with free branch lengths, and take the log ratios.** The same rows as in
the tables of the excess in the windows are used: those in which IQ-TREE returned the stationary information and the
tree length of both classes.
""")

code(r"""
s6_ok = np.isfinite(s6_raw.iqfree_D_t - s6_raw.iqfree_D_m) & np.isfinite(np.log(s6_raw.iqfree_len_t / s6_raw.iqfree_len_m))
s6_fit = s6_raw[s6_ok].copy()
s6_fit['l_red'] = np.log(s6_fit.tred_t / s6_fit.tred_m)                    # RED spanned by the two sample trees
s6_fit['l_markers'] = np.log(s6_fit.tsub_t / s6_fit.tsub_m)                # tree length in the marker proteins
s6_fit['l_rate'] = np.log(s6_fit.red_mu_t / s6_fit.red_mu_m)               # rates of the model on RED
s6_fit['l_free'] = np.log(s6_fit.iqfree_len_t / s6_fit.iqfree_len_m)       # tree length with free branch lengths
s6_cols = ['l_red', 'l_markers', 'l_rate', 'l_free']
print('family-draws kept: %d of %d' % (len(s6_fit), len(s6_raw)))
display(s6_fit[['window', 'cog', 'seed'] + s6_cols].head(4).round(3))
""")

md(r"""
**Step 3. Every family averaged over its draws** (one row per window and family; values that are not finite are left
out of the mean).
""")

code(r"""
s6_fam = s6_fit.replace([np.inf, -np.inf], np.nan).groupby(['window', 'cog'])[s6_cols].mean().reset_index()
print('rows (window x family): %d' % len(s6_fam))
display(s6_fam.groupby('window').agg(families=('cog', 'size')).T)
""")

md(r"""
**Step 4. Geometric mean over families with a bootstrap interval.** The families are resampled 4,000 times; the
script uses one random generator (seed 5) for all windows and quantities in turn, and we do the same, in the same
order, so that the intervals can be compared digit by digit. `s6_tab` has one row per window and quantity.
""")

code(r"""
s6_rng = np.random.default_rng(5)

def s6_ci(x, B=4000):
    # exp of the mean log ratio over families, and of the 2.5th and 97.5th percentile of the resampled means
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    boot = [np.mean(x[s6_rng.integers(0, len(x), len(x))]) for _ in range(B)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return np.exp(np.mean(x)), np.exp(lo), np.exp(hi), len(x)

s6_rows = []
for w, name in zip(s6_windows, s6_names):
    fam = s6_fam[s6_fam.window == w]
    for col in s6_cols:
        m, lo, hi, n = s6_ci(fam[col].values)
        s6_rows.append(dict(window=w, sample=name, quantity=col[2:], ratio=m, lo=lo, hi=hi, families=n))
s6_tab = pd.DataFrame(s6_rows)
display(s6_tab.pivot_table(index='sample', columns='quantity', values='ratio', sort=False)[['red', 'markers', 'rate', 'free']].round(3))
""")

md(r"""
**Step 5. Check against the stored table.** `results/analysis/tab_rates.json` holds the numbers of the table. For the
RED and the markers they are the output of the steps above, and we expect them to the last digit. For the rate per
class and the free tree length the script replaces its own interval by the one that `code/analysis/windows_all.py`
and `code/analysis/windows.py` computed for the other tables of the SI (SI Tables S7 and S8), so that one quantity
has one interval in the paper. These are bootstraps of the same family means with other random numbers: the point
estimates must agree exactly, the ends of the intervals only to about the Monte Carlo error of a bootstrap. We do
not fudge this: the cell prints both and asserts what can be asserted.
""")

code(r"""
s6_stored = json.load(open('results/analysis/tab_rates.json'))
s6_tab['ratio_stored'] = [s6_stored[r.window][r.quantity][0] for r in s6_tab.itertuples()]
s6_tab['lo_stored'] = [s6_stored[r.window][r.quantity][1] for r in s6_tab.itertuples()]
s6_tab['hi_stored'] = [s6_stored[r.window][r.quantity][2] for r in s6_tab.itertuples()]
s6_tab['families_stored'] = [s6_stored[r.window][r.quantity][3] for r in s6_tab.itertuples()]
display(s6_tab.drop(columns=['window']).style.hide(axis='index').format(precision=4))

s6_same = s6_tab.quantity.isin(['red', 'markers'])                     # computed by tab_rates.py itself
assert np.allclose(s6_tab[['ratio', 'lo', 'hi']][s6_same].values, s6_tab[['ratio_stored', 'lo_stored', 'hi_stored']][s6_same].values, atol=1e-9)
assert np.allclose(s6_tab.ratio.values, s6_tab.ratio_stored.values, atol=1e-9)                 # all point estimates
assert (s6_tab.families == s6_tab.families_stored).all()
s6_gap = np.abs(s6_tab[['lo', 'hi']][~s6_same].values - s6_tab[['lo_stored', 'hi_stored']][~s6_same].values).max()
print('RED and markers: means and intervals identical to results/analysis/tab_rates.json (within 1e-9)')
print('rate per class and free: means identical; ends of the intervals differ by at most %.4f (another bootstrap)' % s6_gap)
assert s6_gap < 0.005
""")

md(r"""
**Step 6. The rows of the table.** As the script does, we take the intervals of the rate per class and of the free
tree length from the stored products of `windows_all.py` (`results/analysis/windows_all.json`, key `l_red`: mean log
ratio and its interval) and `windows.py` (`results/analysis/windows.json`, key `len_ratio`), format the rows, and
compare them character by character with `tables/tab_rates_windows.tex`, the file that the SI reads.
""")

code(r"""
s6_J = json.load(open('results/analysis/windows.json')); s6_A = json.load(open('results/analysis/windows_all.json'))
s6_tex = [re.sub(r'\\,\$\^\\circ\$C', '', l).rstrip('\\') for l in open('tables/tab_rates_windows.tex').read().splitlines() if l.strip()]

def s6_iv(v): return '%.2f (%.2f to %.2f)' % tuple(v[:3])
s6_lines = []
for i, (w, name) in enumerate(zip(s6_windows, s6_names)):
    t = s6_tab[s6_tab.window == w].set_index('quantity')
    rate = np.exp(s6_A[w]['l_red'][:3])                              # stored interval of the rate per class
    free = s6_J['windows'][i]['len_ratio']                           # stored interval of the free tree length
    fam = s6_fit[s6_fit.window == w].cog.nunique()
    s6_lines.append('%s & %d & %.2f & %s & %s & %s' % (name, fam, t.ratio['red'], s6_iv(t.loc['markers', ['ratio', 'lo', 'hi']]), s6_iv(rate), s6_iv(free)))
for ours, theirs in zip(s6_lines, s6_tex):
    print(ours, '  |  identical to the stored row' if ours == theirs else '  |  STORED: ' + theirs)
assert s6_lines == s6_tex
s6_table = pd.DataFrame([l.split(' & ') for l in s6_lines], columns=['thermophiles drawn from (' + DEG + ')', 'families', 'RED', 'markers', 'rate per class', 'free'])
display(s6_table.style.hide(axis='index'))
""")

md(r"""
The first three rows of SI Table S14 (main design, 614 families: RED 1.00, markers 0.82, rate per class 0.77, free
0.91; dated-tree design, 609 families: 1.03, 0.84, 0.82, 0.94) are typed by hand in the SI; the free tree lengths of
these designs are in `results/analysis/pooled_designs.json`.

#### What the stability model gives for the rate (SI Eq. S7)

A tree length per RED is the product of the mutations per RED and of the fraction of amino acid changes that are
accepted, $K/m$ (substitutions along a line of descent per mutation). The first factor is outside the model. For the
second, with rare mutations and a hard wall, a line of descent at stability margin $x$ above the wall accepts the
mutations that keep it above the wall. With the stationary distribution of margins $p(x)=\gamma e^{-\gamma x}$ and
Gaussian effects $\delta$ of mutations (mean $-h$, standard deviation $\sigma$),

$$\frac{K}{m}=\int_0^\infty\gamma e^{-\gamma x}\,P(\delta\ge-x)\,dx=P(\delta\ge0)+\langle e^{\gamma\delta};\,\delta<0\rangle
=2\,[1-\Phi(h/\sigma)],$$

with $\Phi$ the normal distribution function: 0.556 for $h=1$ kcal/mol and $\sigma=1.7$ kcal/mol, wherever the wall
is. A higher requirement of stability by itself thus leaves the rate where it is. If, however, all $L$ sites
contribute additively to stability, a requirement higher by $\Delta\Delta G$ steepens selection at every site by the
fraction $\varepsilon=\Delta\Delta G/(hL)$, and with it the mean destabilization of a random substitution,
$h\to h(1+\varepsilon)$ at fixed $\sigma$. The accepted fraction then changes as

$$\frac{d\ln(K/m)}{d\varepsilon}=-zH(z),\qquad z=\frac{h}{\sigma},\quad H(z)=\frac{\phi(z)}{1-\Phi(z)},$$

i.e. $-0.71$ for these parameters. The next cell evaluates this for the five windows. The values of $\varepsilon$
(from the stability difference and the mean length of the domains of each window) are taken as stored in
`results/analysis/windows.json` (written by `code/analysis/windows.py`); the same file holds the free tree lengths
per RED of the windows, to which the SI compares the prediction.
""")

code(r"""
from math import erf, sqrt, pi, exp
def s6_Phi(v): return 0.5 * (1 + erf(v / sqrt(2)))                    # normal distribution function

s6_h, s6_sd = 1.0, 1.7; s6_z = s6_h / s6_sd
s6_Km = 2 * (1 - s6_Phi(s6_z))                                        # accepted fraction, hard wall (SI Eq. S7)
s6_slope = -s6_z * exp(-s6_z ** 2 / 2) / sqrt(2 * pi) / (1 - s6_Phi(s6_z))        # d ln(K/m) / d epsilon = -z H(z)
print('K/m = %.3f;  d ln(K/m) / d epsilon = %.2f' % (s6_Km, s6_slope))

s6_acc = s6_J['accepted']
s6_model = pd.DataFrame({'sample': s6_names, 'epsilon': s6_acc['eps']})
# accepted fraction with h -> h (1 + epsilon), relative to that of mesophiles
s6_model['accepted fraction, t/m (model)'] = [(1 - s6_Phi(s6_z * (1 + e))) / (1 - s6_Phi(s6_z)) for e in s6_model.epsilon]
s6_model['free tree length per RED, t/m (data)'] = [w['len_ratio_red'][0] for w in s6_J['windows']]
s6_model['share of the reduction'] = (1 - s6_model['accepted fraction, t/m (model)']) / (1 - s6_model['free tree length per RED, t/m (data)'])
display(s6_model.round(3).style.hide(axis='index').format(precision=3))
assert np.allclose(s6_Km, s6_acc['base'], atol=1e-12) and np.allclose(-s6_slope, s6_acc['a'], atol=1e-12)
assert np.allclose(s6_model['accepted fraction, t/m (model)'].values, s6_acc['ratio'], atol=1e-12)
print('identical to the values stored in results/analysis/windows.json (within 1e-12)')
""")

md(r"""
The accepted fraction is lower by 2.3, 3.0, 3.8, 4.8 and 5.8% in the five windows, against the 7, 10, 11, 7 and 14%
by which the free trees of thermophiles are shorter per RED: the model with additive sites gives the sign of the
difference and between a third and two thirds of its size (last column). The rest may come with the mutations per
RED, which the data do not separate from the accepted fraction. This curve is the one drawn in Fig. 2C and in panel B
of SI Fig. S4.

**Data frames in memory:** `s6_raw` (one row per window, family and draw, all columns of the fits), `s6_fit` (the
family-draws with a fit with free branch lengths, with the four log ratios), `s6_fam` (one row per window and family),
`s6_tab` (one row per window and quantity, recomputed and stored), `s6_model` (one row per window: model and data).
A question one can now ask: is a family whose thermophile tree is shorter also one with a larger excess? The next
cell correlates, across the families of each window, the log ratio of the free tree lengths with the excess
information of the same fits.
""")

code(r"""
s6_fit['excess'] = s6_fit.iqfree_D_t - s6_fit.iqfree_D_m                     # bits per domain, free branch lengths
s6_q = s6_fit.groupby(['window', 'cog'])[['l_free', 'excess']].mean().reset_index()
s6_corr = pd.DataFrame([dict(sample=name, families=int((s6_q.window == w).sum()),
                             spearman=s6_q[s6_q.window == w][['l_free', 'excess']].corr(method='spearman').iloc[0, 1])
                        for w, name in zip(s6_windows, s6_names)])
display(s6_corr.round(2).style.hide(axis='index').format(precision=2))
""")

md(r"""
The correlation is positive in every window: families in which the thermophile tree is relatively shorter have, if
anything, a smaller excess. Single families are noisy and both quantities come from the same fit, so this is a
description of the fits and not a test.
""")

md(r"""
#### SI Fig. S7. Substitutions in thermophiles and mesophiles (SI section S6.1, "Substitution rates and dN/dS")

**What it shows.** (a) The share of alignment columns by the number of different residues among the eight sequences
of a sample, in thermophile and mesophile samples (732 families). (b) The difference in $\log_2 d_N/d_S$ between
thermophiles (at least 60 °C) and other genomes, for three sets of genes, without (filled) and with (open) a fixed
effect for each order. (c) The excess information of thermophile over mesophile samples (counts, $n=6$) with no
matching, and when both samples are drawn from genomes with $d_N/d_S$ below, or above, 0.06.

**How to read it.** (a) is the excess seen in the columns directly: thermophile samples have more invariant columns
(0.133 against 0.110) and fewer columns with many residues. (b) asks whether thermophiles have a lower ratio of
nonsynonymous to synonymous substitutions, as reported earlier and taken as a sign of stronger constraint. They do
not: across all pairs they are higher, and within orders the difference is not separated from zero, except for
ribosomal proteins. (c) shows that $d_N/d_S$ is no alternative explanation of the excess: it remains when both
samples have low, or both have high, $d_N/d_S$.

**What is estimated.** $d_N/d_S$ is estimated for every species representative of GTDB against its nearest genome in
the reference tree (132,130 pairs, codeml of PAML, codon alignments of the shared genes), for all shared genes, 70
core genes and the ribosomal proteins. Panel b is the coefficient of the class "60 °C and above" in a regression of
$\log_2 d_N/d_S$ on GC content, genome size and the divergence of the pair, with 95% bootstrap intervals. In the
stability model $d_N/d_S$ is expected to differ little: for a steepening of selection by 4% the SI gives a rate of
substitution lower by 2.5%, i.e. 0.04 in $\log_2 d_N/d_S$, well below what these estimates resolve.

**Script and inputs.** `code/figures/figS4.py` reads no file: its numbers are typed from three printouts of cluster
runs of `code/pipeline/09_dnds` (codeml on 132,130 pairs of genomes cannot be rerun here). The notebook goes one step
further upstream than the script and reads the numbers from the printouts themselves:
`results/dnds/summary_robust.txt` (a), `summary_clean.txt` (b) and `summary_all_gtdb.txt` (c).
""")

code(r"""
provenance('fig:dnds')
""")

md(r"""
**Panel a: columns by the number of different residues.** The printout has one block per sample size; we take the
block of eight sequences per class, where A is the thermophile and B the mesophile sample.
""")

code(r"""
s7f_txt = open('results/dnds/summary_robust.txt').read()
s7f_block = s7f_txt.split('== rb/all_tm_n8.tsv')[1].split('\n== ')[0]              # the block of n = 8
s7f_families = int(re.match(r' families (\d+)', s7f_block).group(1))
s7f_line = [l for l in s7f_block.splitlines() if 'share of columns by k' in l][0]
print(s7f_line.strip())
s7f_a = pd.DataFrame([(int(k), float(t), float(m)) for k, t, m in re.findall(r'(\d):([\d.]+)\|([\d.]+)', s7f_line)],
                     columns=['residues', 'thermophiles', 'mesophiles'])
print('families: %d' % s7f_families)
display(s7f_a.style.hide(axis='index').format(precision=3))
""")

md(r"""
**Panel b: the regressions of dN/dS.** The printout has one section per set of genes and, in each, several ways of
choosing the pairs; the figure uses the first (A: all pairs, codeml). Of its two regression lines, without and with
a fixed effect for each order, we read the coefficient "60 up" and its interval.
""")

code(r"""
s7f_rows = []; s7f_set = None; s7f_sub = None
for l in open('results/dnds/summary_clean.txt'):
    if l.startswith('==== gene set'): s7f_set = l.split()[-1]
    m = re.match(r'  ([A-E])\) .*\| pairs (\d+)', l)
    if m: s7f_sub, s7f_pairs = m.group(1), int(m.group(2))
    if s7f_set and s7f_sub == 'A' and ('regression:' in l or 'with order fixed effects' in l):
        est, lo, hi = (float(v) for v in re.search(r'60 up ([-+.\d]+) \(([-+.\d]+) to ([-+.\d]+)\)', l).groups())
        orders = re.search(r'other pairs (\d+)', l)
        s7f_rows.append(dict(genes=s7f_set, model='within orders' if orders else 'all pairs', est=est, lo=lo, hi=hi, pairs=s7f_pairs,
                             orders_with_both=int(orders.group(1)) if orders else np.nan))
s7f_b = pd.DataFrame(s7f_rows)
s7f_b['genes'] = pd.Categorical(s7f_b.genes, ['all', 'core', 'ribo'])              # the order of the figure
s7f_b = s7f_b.sort_values(['genes', 'model']).reset_index(drop=True)
display(s7f_b.style.hide(axis='index').format(precision=3, na_rep=''))
""")

md(r"""
**Panel c: the excess in samples matched by dN/dS.** One line of the printout per design: `tm_any_n6` (samples as
drawn), `tm_lo_n6` and `tm_hi_n6` (both samples from genomes with $d_N/d_S$ below, or above, 0.06); `KL` is the
excess information from the counts in bits per domain (mean over families, bootstrap interval).
""")

code(r"""
s7f_rows = []
for key, lab in (('tm_any_n6', 'not matched'), ('tm_lo_n6', 'both low'), ('tm_hi_n6', 'both high')):
    l = [x for x in open('results/dnds/summary_all_gtdb.txt') if x.startswith(key + ' ')][0]
    m = re.search(r'fam\s+(\d+) L\s+(\d+) \| KL\s+([-+.\d]+) \(\s*([-+.\d]+) to\s+([-+.\d]+)\)', l)
    s7f_rows.append(dict(design=key, sample=lab, est=float(m.group(3)), lo=float(m.group(4)), hi=float(m.group(5)), families=int(m.group(1)), L=int(m.group(2))))
s7f_c = pd.DataFrame(s7f_rows)
display(s7f_c.style.hide(axis='index').format(precision=1))
""")

md(r"""
**The figure**, drawn from `s7f_a`, `s7f_b` and `s7f_c` at the size of the paper (18 by 6.2 cm). Orange:
thermophiles; blue: mesophiles; purple: thermophiles minus others.
""")

code(r"""
s7f_rc = {'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
          'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2, 'xtick.major.size': 3, 'ytick.major.size': 3,
          'legend.fontsize': 7, 'legend.frameon': False, 'legend.handlelength': 1.5, 'legend.borderaxespad': 0.0, 'legend.labelspacing': 0.28}
with plt.rc_context(s7f_rc):
    fig, ax = plt.subplots(1, 3, figsize=(7.1, 2.45), gridspec_kw={'width_ratios': [1.25, 1.2, 1]})
    # (a) share of columns by the number of different residues
    a = ax[0]
    a.bar(s7f_a.residues - 0.2, s7f_a.thermophiles, 0.36, color=HOT, label='thermophiles')
    a.bar(s7f_a.residues + 0.2, s7f_a.mesophiles, 0.36, color=COLD, label='mesophiles')
    a.set_xticks(s7f_a.residues); a.set_xlabel('different residues in a column (of 8 sequences)'); a.set_ylabel('share of columns')
    a.set_yticks([0, 0.05, 0.1, 0.15, 0.2]); a.legend(loc='upper right', handlelength=1.0)
    # (b) log2 dN/dS, thermophiles against others
    a = ax[1]; zero(a)
    for model, off, filled in (('all pairs', -0.13, True), ('within orders', 0.13, False)):
        v = s7f_b[s7f_b.model == model]
        pts(a, np.arange(3) + off, v.est, v.lo, v.hi, filled=filled, label=model)
    a.set_xticks(range(3)); a.set_xticklabels(['all shared\ngenes', '70 core\ngenes', 'ribosomal\nproteins']); a.set_xlim(-0.5, 2.5)
    a.set_ylim(-0.5, 0.75); a.set_yticks([-0.4, -0.2, 0, 0.2, 0.4, 0.6]); a.set_ylabel('$\\log_2\\,d_N/d_S$, thermophiles against others')
    grid(a); a.legend(loc='upper right')
    # (c) excess information in samples matched by dN/dS
    a = ax[2]; zero(a)
    pts(a, [0], s7f_c.est[:1], s7f_c.lo[:1], s7f_c.hi[:1], label='samples as drawn')
    pts(a, [1, 2], s7f_c.est[1:], s7f_c.lo[1:], s7f_c.hi[1:], filled=False, label='matched')
    a.set_xticks(range(3)); a.set_xticklabels(['not\nmatched', 'both\nlow', 'both\nhigh']); a.set_xlim(-0.5, 2.5)
    a.set_ylim(-1.5, 19); a.set_yticks([0, 5, 10, 15]); a.set_xlabel('$d_N/d_S$ of the two samples')
    a.set_ylabel(r'excess information $\Delta\mathcal{D}$ (bits per domain)'); grid(a); a.legend(loc='upper left')
    fig.tight_layout(rect=(0, 0, 1, 0.945), w_pad=1.2)
    fig.canvas.draw()
    for a, letter in zip(ax, 'abc'):                                # panel letters at the left edge of the labels
        bb = a.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
        fig.text(max(bb.x0 - 0.012, 0.004), a.get_position().y1 + 0.03, letter, fontsize=10, color=INK, va='bottom', ha='left')
    plt.show()
""")

md(r"""
**Check against the numbers of the paper figure.** The script `code/figures/figS4.py` holds the plotted numbers as
typed lists. We read these lists from the text of the script (without running it) and compare them with what we
parsed from the printouts; both have the same number of decimals, so that they must be equal.
""")

code(r"""
import ast
s7f_src = open('code/figures/figS4.py').read()
def s7f_typed(pattern):
    # a list typed in the script, as python values
    return np.array(ast.literal_eval(re.search(pattern, s7f_src, re.M).group(1)))

s7f_A = s7f_typed(r'^A = (\[[^\]]*\])'); s7f_B = s7f_typed(r'; B = (\[[^\]]*\])')
s7f_raw = s7f_typed(r'^raw = (\[.*?\)\])'); s7f_fe = s7f_typed(r'; fe = (\[.*?\)\])')
s7f_v = s7f_typed(r'^v = np.array\((\[.*?\)\])\)')
assert np.allclose(s7f_a.thermophiles.values, s7f_A, atol=1e-9) and np.allclose(s7f_a.mesophiles.values, s7f_B, atol=1e-9)
assert np.allclose(s7f_b[s7f_b.model == 'all pairs'][['est', 'lo', 'hi']].values, s7f_raw, atol=1e-9)
assert np.allclose(s7f_b[s7f_b.model == 'within orders'][['est', 'lo', 'hi']].values, s7f_fe, atol=1e-9)
assert np.allclose(s7f_c[['est', 'lo', 'hi']].values, s7f_v, atol=1e-9)
assert s7f_families == 732 and s7f_c.families.tolist() == [627, 472, 401]
print('panel a: 16 shares, panel b: 6 coefficients with intervals, panel c: 3 means with intervals')
print('all equal to the numbers typed in code/figures/figS4.py; families 732 (a) and 627, 472, 401 (c) as in the SI')
""")

md(r"""
**Data frames in memory:** `s7f_a` (one row per number of different residues: share of columns in the two classes),
`s7f_b` (one row per set of genes and regression: coefficient of thermophiles with interval, number of pairs and of
orders that contain both kinds of pairs), `s7f_c` (one row per design of panel c). The numbers behind them are
products of the cluster, so that the questions one can ask here are about the printouts: for instance, which share of
columns has at most three different residues (the SI quotes 0.513 against 0.456)?
""")

code(r"""
print('share of columns with at most three different residues: thermophiles %.3f, mesophiles %.3f'
      % tuple(s7f_a[s7f_a.residues <= 3][['thermophiles', 'mesophiles']].sum()))
""")
