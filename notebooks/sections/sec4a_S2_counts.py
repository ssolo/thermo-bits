# Section file: SI section S2 (SI Fig. S1 and SI Fig. S2), computed in the kernel. Globals: s1f_*, s2f_*. ASCII only in code cells.
md(r"""
### SI section S2. Stationary information from the counts

*Main text: "Stationary information in windows of growth temperature" (Eq. 5) and Methods, "Counts". SI Appendix:
section S2.*

**The estimator.** For one family and one class of genomes we take $n$ aligned sequences, treat them as $n$
independent draws from the stationary distribution $\psi$, and count the residues of every column (Eq. 5 of the main
text):

$$\mathcal{D}_{\mathrm{sites}}=\sum_{i=1}^{L}\sum_a\hat\psi_i(a)\log_2\frac{\hat\psi_i(a)}{\varphi(a)}
=\sum_{i=1}^{L}\Big[\underbrace{-\sum_a\hat\psi_i(a)\log_2\varphi(a)}_{\text{background term}}-\underbrace{H(\hat\psi_i)}_{\text{column entropy}}\Big].$$

$\hat\psi_i(a)$ is the frequency of amino acid $a$ in column $i$ among the $n$ sequences, $L$ the number of columns,
and $\varphi(a)$ the amino acid composition of the class (one vector per class, pooled over all families). The
quantity that is reported is the difference between two classes,
$\Delta\mathcal{D}=\mathcal{D}_{\mathrm{sites}}^{\mathrm{thermo}}-\mathcal{D}_{\mathrm{sites}}^{\mathrm{meso}}$, in bits
per domain. SI section S2 lists four properties of this estimator that have to be kept in mind.

1. Sites are treated as independent, so $\mathcal{D}_{\mathrm{sites}}\le\mathcal{D}$.
2. $\varphi$ is the composition of proteins that are themselves under selection, not the mutational $\varphi$ of
   Eq. 1. With one $\varphi$ per class the shift in amino acid usage of thermophiles is not counted as information.
3. With $n$ sequences the rare residues of a column are often missed, so that a column looks less variable than it is
   and its information is overestimated, more so for the more variable class. The difference between the classes is
   therefore underestimated at small $n$. Classes are compared only at the same $n$. Along a series in $n$ every column
   is also corrected to first order (Miller-Madow): $(K-1)/(2n\ln 2)$ bits are subtracted from a column in which $K$
   different residues are seen.
4. The draws are not independent. Lineages share history, and a slowly evolving lineage keeps more of its ancestral
   sequence. Part of the excess from the counts is therefore a slower clock and not stationary information (SI
   section S3).

**What the cluster wrote, and what a row of the tables is.** The counting itself needs the alignments of all
families, which are not in the repository. It was done on the cluster by the scripts of `code/pipeline/05_counts`
(`analyze.py` and its variants, see the README there), and the repository holds their output in `results/counts/`:
one table per comparison, **one row per family**. For every family the script draws 200 times $n$ genomes per class
(each from a different order, with the same number of orders per phylum in both classes, so that the two samples
have the same taxonomic profile), and in every draw also a second, independent sample of the reference class with
the same profile. It keeps the columns of the alignment with less than 20% gaps and at most one gap in each of the
three samples, evaluates Eq. 5 for the three samples, and writes the **mean over the draws**. The 200 draws
themselves were not kept, so a family is the smallest unit that we can look at here. (The worked example of
section 2 does the counting for one family from its alignment.)

| column | meaning |
|---|---|
| `cog` | the family (root-level group of eggNOG) |
| `L` | number of alignment columns used (mean over draws, rounded) |
| `reps` | number of draws that entered the mean |
| `KL_hot`, `KL_meso`, `KL_meso2` | Eq. 5 divided by $L$ (bits per column) for the first class, the second class, and the second sample of the second class. In the comparisons of temperature the first class ("hot") is the thermophiles and the second ("meso") the mesophiles |
| `H_hot`, `H_meso`, `H_meso2` | mean column entropy (bits per column) of the same three samples |
| `id_*` | mean pairwise identity of the sampled sequences |
| `ogt_hot`, `ogt_meso` | mean growth temperature (°C) of the sampled genomes |
| `KLmm_*` (series in $n$ only) | `KL_*` with the Miller-Madow correction of each column |

From a row, the excess of the family is `(KL_hot - KL_meso) * L` bits per domain, and the control is
`(KL_meso - KL_meso2) * L`: two samples of the same class, which should differ by nothing. Over families the paper
reports the **median**, with a 95% bootstrap interval over families (2000 resamples of the families).

#### SI Fig. S1. Counts: dependence of the excess on the number of lineages, on temperature and on the site

*Supports: main text, "Stationary information in windows of growth temperature" (the counts, Eq. 5) and Methods,
"Counts". SI Table S1 (hand-typed) lists the designs.*

**What it shows.** Four properties of the counts. (a) The median excess against the number of lineages sampled per
class, uncorrected and corrected for missed residues, with the control of mesophiles against mesophiles. (b) The
median excess against the difference in mean growth temperature of the two samples, for narrow bins of growth
temperature and for other sets of genomes (Bacteria and Archaea, measured or predicted temperatures). (c) The excess
per alignment column against the mean cost of a substitution at that position in a structure-conditioned language
model. (d) The excess per column against burial, with its two parts, the difference in column entropy and the
difference in the background term.

**How to read it.** Panel a shows that the excess of the counts depends on the number of lineages (property 3
above), which is one reason why every comparison of the paper uses the same number of genomes in both classes.
Panel b shows the rise of the counts with the temperature difference. Panels c and d ask where in the protein the
excess lies.

**Script and inputs.** `code/figures/figS_counts.py` reads the tables of `results/counts` (written on the cluster by
the scripts of `code/pipeline/05_counts`), for panel c `results/plm/full.site.tsv`, and for panel d
`results/analysis/burial_split.tsv`. Below we compute the plotted values of panels a, b and d in the kernel. Panel c
is loaded as stored.

**Step 1. Two helpers.** `s1f_read` reads one table of counts into a data frame, keeps the family column, and adds
the excess and the control of every family. `s1f_median_ci` is the bootstrap of the figure scripts
(`ci` in `code/figures/figstyle.py`): the median over families, and the 2.5 and 97.5 percentiles of the medians of
2000 resamples of the families.
""")

code(r"""
provenance('fig:counts')

def s1f_read(path):
    # one table of counts: one row per family; excess and control in bits per domain
    t = pd.read_csv(path, sep='\t')
    t['excess'] = (t.KL_hot - t.KL_meso) * t.L          # first class against second class
    t['control'] = (t.KL_meso - t.KL_meso2) * t.L       # second class against a second sample of itself
    t['dT'] = t.ogt_hot - t.ogt_meso                    # difference in mean growth temperature of the two samples (K)
    return t

def s1f_median_ci(x, rng, B=2000):
    # median over families, 95% interval from B resamples of the families (with replacement)
    x = np.asarray(x, float)
    boot = [np.median(rng.choice(x, len(x))) for _ in range(B)]
    return np.median(x), np.percentile(boot, 2.5), np.percentile(boot, 97.5)

# The figure script uses ONE random generator (seed 1) for all intervals of the figure, in the order panel a, panel b.
# We do the same, so the cells of panels a and b have to be run once and in this order to reproduce the intervals.
s1f_rng = np.random.default_rng(1)
""")

md(r"""
**Step 2 (panel a). The series in the number of lineages.** `results/counts/ladder/res_ladder_nmax64.tsv` has one
row per family and $n$ (`code/pipeline/05_counts/analyze_n.py`, thermophiles of at least 60 °C against mesophiles,
predicted temperatures, 100 draws per family and $n$). Only families that have enough orders for $n=64$ in both
classes are in it, and each of them is measured at every $n$, so that the values at different $n$ come from the same
families.
""")

code(r"""
s1f_lad = pd.read_csv('results/counts/ladder/res_ladder_nmax64.tsv', sep='\t')
display(s1f_lad.head(4))
s1f_ns = sorted(int(n) for n in s1f_lad.n.unique())
print('families: %d, numbers of lineages n: %s, rows: %d' % (s1f_lad.cog.nunique(), s1f_ns, len(s1f_lad)))
print('every family at every n:', bool((s1f_lad.groupby('cog').n.nunique() == len(s1f_ns)).all()))
""")

md(r"""
Per family and $n$ we form the three differences that the panel shows: the excess with the corrected estimate, the
excess with the uncorrected estimate, and the control with the corrected estimate.
""")

code(r"""
s1f_lad['excess_corrected'] = (s1f_lad.KLmm_hot - s1f_lad.KLmm_meso) * s1f_lad.L
s1f_lad['excess_uncorrected'] = (s1f_lad.KL_hot - s1f_lad.KL_meso) * s1f_lad.L
s1f_lad['control_corrected'] = (s1f_lad.KLmm_meso - s1f_lad.KLmm_meso2) * s1f_lad.L
s1f_lad['control_uncorrected'] = (s1f_lad.KL_meso - s1f_lad.KL_meso2) * s1f_lad.L       # not plotted
# one family as an example: its excess grows with n, and the correction matters most at small n
display(s1f_lad[s1f_lad.cog == s1f_lad.cog.iloc[0]][['cog', 'n', 'L', 'excess_uncorrected', 'excess_corrected', 'control_corrected']].round(2))
""")

md(r"""
Then the median over the families at each $n$, with its bootstrap interval. The result, `s1f_a`, has one row per
plotted point of panel a.
""")

code(r"""
s1f_series_a = [('corrected for missed residues', 'excess_corrected'), ('uncorrected', 'excess_uncorrected'), ('control (corrected)', 'control_corrected')]
rows = []
for label, col in s1f_series_a:                 # order of the script: series, then n
    for n in s1f_ns:
        x = s1f_lad[s1f_lad.n == n][col].values            # families in the order of the file
        m, lo, hi = s1f_median_ci(x, s1f_rng)
        rows.append(dict(series=label, n=n, families=len(x), median=m, lo=lo, hi=hi))
s1f_a = pd.DataFrame(rows)
display(s1f_a.pivot(index='n', columns='series', values='median').round(2))
""")

md(r"""
**Step 3 (panel b). The comparisons of temperature.** Seventeen tables enter panel b, in six series. Each table is
one comparison of a "hot" class with a reference class on one set of genomes. We read them all into one long data
frame, `s1f_fam`, with one row per family and comparison.

| series | tables | design |
|---|---|---|
| Bacteria, narrow bins of temperature (line) | `temp_bins/res_cog_n8_*` | predicted temperatures, $n=8$: the upper against the lower part of the mesophile range, and five bins from 50 to 80 °C against mesophiles (`analyze_tb.py`) |
| Bacteria, measured temperatures (filled circles) | `measured/res_bac_{cold,warm50,hot60}` | below 20, 50 to 60 and at least 60 °C against mesophiles, phyla not matched (`analyze.py`) |
| same phyla (open circles) | `time_matched/res_meas_bac_*_n6` | one genome from each of the same $n=6$ phyla in both classes (`analyze_sp.py`) |
| Bacteria, predicted temperatures (filled squares) | `predicted/res_bac_{warm50,hot60}` | as the measured ones, on the genomes with predicted temperatures |
| same phyla (open squares) | `time_matched/res_pred_bac_*_n8` | the same $n=8$ phyla in both classes |
| Archaea, predicted temperatures (open triangles) | `archaea_within_phylum/res_arc_wp_n8*` | at least 60 and at least 75 °C against mesophiles, lineages matched within phyla (`analyze_wp.py`) |
""")

code(r"""
# series, marker, filled, tables (in the order of the script)
s1f_series_b = [
    ('Bacteria, narrow bins of temperature', 'line', None, ['temp_bins/res_cog_n8_%s.tsv' % b for b in
        ('33-40.01_vs_20-28', '50-55_vs_20-40.01', '55-60_vs_20-40.01', '60-65_vs_20-40.01', '65-70_vs_20-40.01', '70-80_vs_20-40.01')]),
    ('Bacteria, measured temperatures', 'o', True, ['measured/res_bac_cold.tsv', 'measured/res_bac_warm50.tsv', 'measured/res_bac_hot60.tsv']),
    ('Bacteria, measured temperatures, same phyla', 'o', False, ['time_matched/res_meas_bac_warm50_n6.tsv', 'time_matched/res_meas_bac_hot60_n6.tsv']),
    ('Bacteria, predicted temperatures', 's', True, ['predicted/res_bac_warm50.tsv', 'predicted/res_bac_hot60.tsv']),
    ('Bacteria, predicted temperatures, same phyla', 's', False, ['time_matched/res_pred_bac_warm50_n8.tsv', 'time_matched/res_pred_bac_hot60_n8.tsv']),
    ('Archaea, predicted temperatures', '^', False, ['archaea_within_phylum/res_arc_wp_n8.tsv', 'archaea_within_phylum/res_arc_wp_n8_hyper75.tsv'])]

parts = []
for series, marker, filled, files in s1f_series_b:
    for f in files:
        t = s1f_read('results/counts/' + f)
        t.insert(0, 'table', f); t.insert(0, 'series', series)
        parts.append(t)
s1f_fam = pd.concat(parts, ignore_index=True)
print('rows (family x comparison): %d, comparisons: %d, different families: %d' % (len(s1f_fam), s1f_fam.table.nunique(), s1f_fam.cog.nunique()))
display(s1f_fam[['series', 'table', 'cog', 'L', 'reps', 'KL_hot', 'KL_meso', 'KL_meso2', 'ogt_hot', 'ogt_meso', 'excess', 'control', 'dT']].head(4))
""")

md(r"""
For every comparison: the median excess over its families with the bootstrap interval, and the x coordinate of the
panel, the difference in mean growth temperature of the two samples (mean over families). `s1f_b` has one row per
plotted point of panel b. We add two columns that the figure does not show, the share of families with a positive
excess and the median of the control.
""")

code(r"""
rows = []
for series, marker, filled, files in s1f_series_b:          # order of the script
    for f in files:
        t = s1f_fam[s1f_fam.table == f]
        m, lo, hi = s1f_median_ci(t.excess.values, s1f_rng)
        rows.append(dict(series=series, table=f, marker=marker, filled=filled, families=len(t), ogt_hot=t.ogt_hot.mean(), ogt_meso=t.ogt_meso.mean(),
                         dT=t.dT.mean(), median=m, lo=lo, hi=hi, positive=(t.excess > 0).mean(), control_median=t.control.median()))
s1f_b = pd.DataFrame(rows)
display(s1f_b.drop(columns=['marker', 'filled']).round(2))
""")

md(r"""
**Step 4 (panel c). Excess per column against the cost of a substitution: a stored product.** For 121,907
alignment columns of 756 families the cluster step `code/pipeline/08_plm_structure/site_test.py` computed the excess
of the column (Eq. 5 for one column, thermophiles minus mesophiles) and the mean cost of the 19 substitutions at
that position in a structure-conditioned language model (ProSST), and wrote the means per decile of cost to
`results/plm/full.site.tsv`. The columns and the scores are not in the repository, so we load the ten rows. The bars
of the panel are 1.96 standard errors.
""")

code(r"""
s1f_c = pd.read_csv('results/plm/full.site.tsv', sep='\t')        # one row per decile of substitution cost
s1f_c['lo'] = s1f_c.extra - 1.96 * s1f_c.se; s1f_c['hi'] = s1f_c.extra + 1.96 * s1f_c.se
display(s1f_c)
""")

md(r"""
**Step 5 (panel d). Excess per column against burial, and its two parts.** Here the columns are in the repository.
`data/structure/percol_hot60_n16.cols.tsv.gz` has one row per alignment column with the information and the entropy
of the column in both classes ($n=16$, thermophiles of at least 60 °C, mean of 200 draws; written by
`analyze_x.py` of `05_counts` with the option that keeps the columns), and `data/structure/burial.tsv.gz` has the
contact number of the column in AlphaFold models (`code/pipeline/08_plm_structure/struct_burial.py`). The identity
at the top of this section splits the excess of a column into two parts,

$$\underbrace{D_{\mathrm{KL}}^{\mathrm{thermo}}-D_{\mathrm{KL}}^{\mathrm{meso}}}_{\text{total}}
=\underbrace{H^{\mathrm{meso}}-H^{\mathrm{thermo}}}_{\text{entropy part}}+\text{background term},$$

where the background term is the difference of $-\sum_a\hat\psi_i(a)\log_2\varphi(a)$ between the classes. We
compute it as `code/analysis/burial_split.py` does: join the two tables on family and column, split the columns into
fifths of the contact number, and take the mean of each part per fifth.
""")

code(r"""
s1f_burial = pd.read_csv('data/structure/burial.tsv.gz', sep='\t')                  # one row per family and column: contact number cn
s1f_percol = pd.read_csv('data/structure/percol_hot60_n16.cols.tsv.gz', sep='\t')   # one row per family and column: KL and H of both classes
s1f_cols = s1f_percol.merge(s1f_burial, on=['cog', 'col'])
s1f_cols = s1f_cols[np.isfinite(s1f_cols.cn)].copy()
s1f_cols['total'] = s1f_cols.KL_hot - s1f_cols.KL_meso
s1f_cols['entropy'] = s1f_cols.H_meso - s1f_cols.H_hot
s1f_cols['background'] = s1f_cols.total - s1f_cols.entropy
s1f_cols['quintile'] = pd.qcut(s1f_cols.cn, 5, labels=False)      # 0 = most exposed fifth, 4 = most buried fifth
print('columns %d, families %d' % (len(s1f_cols), s1f_cols.cog.nunique()))
display(s1f_cols.head(4))
""")

md(r"""
The intervals of panel d are bootstrap intervals over **families** (1000 resamples, seed 1): a resample draws
families with replacement and takes all columns of the families drawn. To do this quickly we first add up, per
family and fifth, the three parts and the number of columns. The mean of a resample is then a sum of these family
totals divided by the sum of the family column numbers.
""")

code(r"""
s1f_parts = ['total', 'entropy', 'background']
fam_code, fam_names = pd.factorize(s1f_cols.cog, sort=True)       # families in sorted order, as in the script
q = s1f_cols.quintile.values
S = np.zeros((len(fam_names), 5, 3)); N = np.zeros((len(fam_names), 5))
np.add.at(S, (fam_code, q), s1f_cols[s1f_parts].values)           # sum of each part per family and fifth
np.add.at(N, (fam_code, q), 1)                                    # number of columns per family and fifth

rng = np.random.default_rng(1); boots = []
for _ in range(1000):
    pick = rng.choice(len(fam_names), len(fam_names))             # families drawn with replacement
    boots.append(S[pick].sum(0) / N[pick].sum(0)[:, None])        # mean per fifth over the columns of the families drawn
boots = np.array(boots); lo = np.percentile(boots, 2.5, axis=0); hi = np.percentile(boots, 97.5, axis=0)

# s1f_d: one row per fifth of burial, with the three parts and their intervals
point = s1f_cols.groupby('quintile')[s1f_parts + ['cn']].mean()
s1f_d = pd.DataFrame({'quintile': np.arange(1, 6), 'cn': point.cn.values})
for j, k in enumerate(s1f_parts):
    s1f_d[k] = point[k].values; s1f_d[k + '_lo'] = lo[:, j]; s1f_d[k + '_hi'] = hi[:, j]
s1f_d['columns'] = s1f_cols.groupby('quintile').size().values
display(s1f_d.round(4))
""")

md(r"""
**Step 6. The figure**, drawn from `s1f_a`, `s1f_b`, `s1f_c` and `s1f_d`, with the size, axes and colours of
`figS_counts.py`. Purple is the contrast of thermophiles against mesophiles and grey the control (colour grammar of
`code/figures/figstyle.py`); open symbols in panel b are comparisons with the same phyla in both samples.
""")

code(r"""
# figS_counts.py is drawn with the style of figstyle.py (Helvetica Neue 7.5 pt, two columns = 7.1 in)
s1f_rc = {'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
          'legend.fontsize': 7, 'mathtext.fontset': 'dejavusans'}
with plt.rc_context(s1f_rc):
    fig, axs = plt.subplots(2, 2, figsize=(7.1, 4.9)); ax = axs.ravel()
    # a) series in n
    a = ax[0]; zero(a)
    for (label, col), colour, mk, fl in zip(s1f_series_a, (EXC, EXC, NULL), 'oos', (True, False, True)):
        d = s1f_a[s1f_a.series == label]
        pts(a, d.n, d['median'], d.lo, d.hi, col=colour, marker=mk, filled=fl, line=True, label=label)
    a.set_xscale('log'); a.set_xticks(s1f_ns); a.set_xticklabels([str(n) for n in s1f_ns]); a.minorticks_off()
    a.set_xlabel('lineages sampled per class, $n$'); a.set_ylabel('excess from the counts (bits per domain)')
    a.set_ylim(-1.5, 19); a.set_yticks([0, 5, 10, 15]); grid(a); a.legend(loc='lower right', bbox_to_anchor=(1.0, 0.1))
    # b) temperature difference
    a = ax[1]; zero(a); a.axvline(0, color=GRID, lw=0.6)
    for series, marker, filled, files in s1f_series_b:
        d = s1f_b[s1f_b.series == series]
        if marker == 'line': a.plot(d.dT, d['median'], color=EXC, lw=1.0, alpha=0.5, zorder=2, label=series)
        else: pts(a, d.dT, d['median'], d.lo, d.hi, marker=marker, filled=filled, label=None if series.endswith('same phyla') else series, ms=3.8)
    a.set_xlabel('growth temperature difference (K)'); a.set_ylabel('excess from the counts (bits per domain)')
    a.set_xlim(-20, 45); a.set_ylim(-3.5, 21); a.set_yticks([0, 5, 10, 15, 20]); grid(a)
    a.plot([], [], marker='o', ms=3.8, mfc='white', mec=EXC, mew=1.1, ls='none', label='open: same phyla in both samples')
    a.legend(loc='upper left', fontsize=6.5)
    # c) excess per column against the cost of a substitution
    a = ax[2]; zero(a); pts(a, s1f_c.cost, s1f_c.extra, s1f_c.lo, s1f_c.hi, line=True)
    a.set_xlabel('cost of a substitution at the site (score units)'); a.set_ylabel('excess from the counts (bits per column)')
    a.set_ylim(-0.01, 0.2); grid(a)
    # d) burial
    a = ax[3]; zero(a)
    for k, label, mk, fl in (('total', 'excess', 'o', True), ('entropy', 'entropy part', 'o', False), ('background', 'background term', 's', False)):
        pts(a, s1f_d.cn, s1f_d[k], s1f_d[k + '_lo'], s1f_d[k + '_hi'], marker=mk, filled=fl, line=True, label=label, ms=3.6)
    a.set_xlabel('contact number of the column'); a.set_ylabel('excess from the counts (bits per column)')
    a.set_ylim(-0.06, 0.2); grid(a); a.legend(loc='upper left')
    # panel letters
    fig.tight_layout(rect=(0, 0, 1, 0.97), w_pad=2.0, h_pad=1.6); fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(ax, 'abcd'):
        bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
        fig.text(max(bb.x0, 0.004), p.y1 + 0.012, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
    plt.show()
""")

md(r"""
**Step 7. Check against the stored numbers.** `results/analysis/figS_counts.txt` is what the script printed when
`run_all.sh` ran it: for every point of panel b the median, the two ends of the interval and the temperature
difference, to two decimals. Panel d is compared with `results/analysis/burial_split.tsv` (four decimals), and panel
a, for which the script prints nothing, with the numbers quoted in the text of SI section S2.
""")

code(r"""
# ---- panel b against the stored printout (values rounded to two decimals there)
stored = [json.loads(l[l.index(' [['):]) for l in open('results/analysis/figS_counts.txt') if ' [[' in l]
for (series, marker, filled, files), st in zip(s1f_series_b, stored):
    mine = s1f_b[s1f_b.series == series][['median', 'lo', 'hi', 'dT']].values
    ok = np.allclose(np.round(mine, 2), np.array(st), atol=1e-9)
    print('%-46s %d points, equal to the printout at two decimals: %s' % (series, len(mine), ok))
    assert ok

# ---- panel d against results/analysis/burial_split.tsv (written with four decimals; contact number with two)
st = pd.read_csv('results/analysis/burial_split.tsv', sep='\t')
cols = [c for c in st.columns if c not in ('quintile', 'cn', 'columns')]
print('panel d: largest difference to burial_split.tsv %.1e (tolerance 1e-4); columns per fifth equal: %s'
      % (np.abs(s1f_d[cols].values - st[cols].values).max(), (s1f_d['columns'].values == st['columns'].values).all()))
assert np.allclose(s1f_d[cols].values, st[cols].values, atol=1e-4) and np.allclose(s1f_d.cn, st.cn, atol=0.006)

# ---- panel a against the text of SI section S2: "the corrected median rises from 11.4 bits at n = 8 to 15.3 bits at
# n = 64 ... the uncorrected values are 9.3, 14.5 ..." and "The control stays within 0.15 bits of zero at every n."
med = s1f_a.pivot(index='n', columns='series', values='median')
quoted = {('corrected for missed residues', 8): 11.4, ('corrected for missed residues', 64): 15.3, ('uncorrected', 8): 9.3, ('uncorrected', 64): 14.5}
for (series, n), v in quoted.items():
    print('panel a: %-30s n = %2d: recomputed %.2f, SI text %.1f' % (series, n, med.loc[n, series], v))
    assert abs(med.loc[n, series] - v) < 0.05 + 1e-9
print('panel a: largest |median control| over n: %.2f bits (SI text: within 0.15)' % med['control (corrected)'].abs().max())
assert med['control (corrected)'].abs().max() < 0.15
""")

md(r"""
The stored printout ends with one more line, which does not belong to a panel of the figure: from the binned table
of measured stability changes of substitutions against the language model score
(`results/plm/tsu/tsu.bins.tsv`, from the data of Tsuboyama et al., `code/pipeline/08_plm_structure/tsu_calib.py`)
the script computes the mean and the standard deviation of $\Delta\Delta G$ of a substitution and the root
$\gamma$ of $\langle e^{\gamma\delta}\rangle=1$, with $\delta$ Gaussian within each of the 12 bins. We recompute the
line and compare the text.
""")

code(r"""
s1f_tsu = pd.read_csv('results/plm/tsu/tsu.bins.tsv', sep='\t'); display(s1f_tsu.head(3))   # one row per bin of score: mean ddG, sd, number of substitutions
m, s, w = s1f_tsu.ddG.values, s1f_tsu.sd.values, s1f_tsu.n.values / s1f_tsu.n.sum()
f = lambda g: (w * np.exp(g * m + g * g * s * s / 2)).sum() - 1      # <exp(gamma delta)> - 1 for a mixture of Gaussians
lo, hi = 0.1, 6.0
for _ in range(60):                                                  # bisection
    mid = (lo + hi) / 2; lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
mu = (w * m).sum(); var = (w * (s * s + m * m)).sum() - mu * mu
line = 'ddG mean %.3f sd %.3f; 2h/s2 %.2f; root of <exp(gamma delta)>=1 (Gaussian within 12 score bins): %.2f' % (mu, var ** 0.5, -2 * mu / var, lo)
print(line); stored_line = open('results/analysis/figS_counts.txt').read().splitlines()[-1]
print('identical to the last line of figS_counts.txt:', line == stored_line); assert line == stored_line
""")

md(r"""
**Step 8. The limit of many lineages.** SI section S2 and SI Table S1 also quote the excess extrapolated to
$n=\infty$: "for each family a line in $1/n$ fitted to the three largest $n$, and the median of its intercept over
families". This is `code/pipeline/05_counts/ladder_summ.py`, and it needs only `s1f_lad`.
""")

code(r"""
x = 1 / np.array(s1f_ns[-3:], float)                         # 1/n for n = 32, 48, 64
rng = np.random.default_rng(1); rows = []
for label, col in (('uncorrected', 'excess_uncorrected'), ('corrected', 'excess_corrected')):    # order of ladder_summ.py
    Y = s1f_lad[s1f_lad.n.isin(s1f_ns[-3:])].pivot(index='n', columns='cog', values=col)[s1f_lad.cog.unique()]   # rows n, columns families (file order)
    intercept = np.polyfit(x, Y.values, 1)[1]                # per family: value of the fitted line at 1/n = 0
    boot = [np.median(rng.choice(intercept, len(intercept))) for _ in range(2000)]
    rows.append(dict(estimate=label, families=len(intercept), n8=med.loc[8, 'uncorrected' if label == 'uncorrected' else 'corrected for missed residues'],
                     n64=med.loc[64, 'uncorrected' if label == 'uncorrected' else 'corrected for missed residues'],
                     extrapolated=np.median(intercept), lo=np.percentile(boot, 2.5), hi=np.percentile(boot, 97.5)))
s1f_extrap = pd.DataFrame(rows); display(s1f_extrap.round(2))
print('SI text and SI Table S1: corrected 15.6 bits (14.3 to 17.8), uncorrected 15.5')
# the paper gives one decimal, and two of the values (15.45 and 14.25) sit on the edge of rounding: tolerance 0.06
assert np.allclose(s1f_extrap.set_index('estimate').loc['corrected', ['extrapolated', 'lo', 'hi']].astype(float), [15.6, 14.3, 17.8], atol=0.06)
assert abs(s1f_extrap.set_index('estimate').loc['uncorrected', 'extrapolated'] - 15.5) < 0.06

# "This is 0.12 bits per residue, on 2.1 bits per residue held by the mesophile sample, i.e. 5.5%" (corrected, n = 64)
t = s1f_lad[s1f_lad.n == 64]
print('n = 64, corrected: median excess per residue %.3f bits, median information per residue of the mesophile sample %.2f bits, ratio %.1f%%; median L %.0f, dT %.1f K'
      % ((t.excess_corrected / t.L).median(), t.KLmm_meso.median(), 100 * (t.excess_corrected / t.L).median() / t.KLmm_meso.median(), t.L.median(), (t.ogt_hot - t.ogt_meso).mean()))
""")

md(r"""
**Data frames in memory:** `s1f_lad` (a row is a family at one $n$ of the series), `s1f_fam` (a family in one of
the 17 comparisons of panel b), `s1f_cols` (an alignment column with its contact number), and the plotted values
`s1f_a` (series and $n$), `s1f_b` (comparison), `s1f_c` (decile of substitution cost, stored), `s1f_d` (fifth of
burial). Because the family column is kept, comparisons can be joined. For example: is the excess of a family in the
bin of 50 to 55 °C related to its excess in the bin of 65 to 70 °C?
""")

code(r"""
cool = s1f_fam[s1f_fam.table == 'temp_bins/res_cog_n8_50-55_vs_20-40.01.tsv'][['cog', 'excess']]
hot = s1f_fam[s1f_fam.table == 'temp_bins/res_cog_n8_65-70_vs_20-40.01.tsv'][['cog', 'excess']]
both = cool.merge(hot, on='cog', suffixes=('_50_55', '_65_70'))
print('families in both bins: %d; correlation of the excess over families r = %.2f; the hotter bin is higher in %.0f%% of them'
      % (len(both), np.corrcoef(both.excess_50_55, both.excess_65_70)[0, 1], 100 * (both.excess_65_70 > both.excess_50_55).mean()))
display(both.sort_values('excess_65_70', ascending=False).head(5).round(1))
""")

md(r"""
#### SI Fig. S2. The excess from the counts, family by family

*Supports: Methods, "Counts" (the permutation control uses the same samples), and SI section S2, "One family, and
all families".*

**What it shows.** One point per family: the excess of thermophiles of at least 60 °C over mesophiles from the
counts (purple) and the control of two samples of mesophiles (grey), for families with measured growth temperatures
and $n=8$ lineages per class from 8 phyla. Lines mark the medians.

**How to read it.** The figure shows the distribution behind a median. A single family is noisy, and the excess is
negative in some families, but the cloud of the comparison is shifted against that of the control, which sits on
zero. The caption quotes the median excess, the share of families in which the excess is positive, and the median of
the control.

**Theory.** Nothing beyond Eq. 5: for a family, `excess` $=L\,(\overline{D}^{\mathrm{thermo}}-\overline{D}^{\mathrm{meso}})$
and `control` $=L\,(\overline{D}^{\mathrm{meso}}-\overline{D}^{\mathrm{meso,2}})$, where $\overline{D}$ is Eq. 5 per
column, averaged over 200 draws. In this design (`code/pipeline/05_counts/analyze_sp.py`) a draw takes one
thermophile and one mesophile from each of the same 8 phyla, and a second mesophile from each of them for the
control.

**Script and inputs.** `code/figures/figS_strips.py` reads `results/counts/time_matched/res_meas_bac_hot60_n8.tsv`
(`code/pipeline/05_counts`). This is the same table format as in the worked example of section 2.

**Step 1. The table: one row per family.**
""")

code(r"""
provenance('fig:strips')
s2f_fam = pd.read_csv('results/counts/time_matched/res_meas_bac_hot60_n8.tsv', sep='\t')
s2f_fam['excess'] = (s2f_fam.KL_hot - s2f_fam.KL_meso) * s2f_fam.L          # thermophiles against mesophiles (bits per domain)
s2f_fam['control'] = (s2f_fam.KL_meso - s2f_fam.KL_meso2) * s2f_fam.L       # mesophiles against mesophiles
display(s2f_fam.head(4))
print('families %d, median length %.0f columns, mean growth temperature of the samples %.1f and %.1f %s'
      % (len(s2f_fam), s2f_fam.L.median(), s2f_fam.ogt_hot.mean(), s2f_fam.ogt_meso.mean(), DEG))
""")

md(r"""
**Step 2. The plotted points.** The figure spreads the points of each row vertically by a random offset, which has
no meaning (uniform in $\pm0.28$, generator with seed 3, first the excess and then the control, as in the script).
`s2f_points` has one row per plotted point, and `s2f_summary` the two medians.
""")

code(r"""
rng = np.random.default_rng(3); parts = []
for y0, col, label in ((1.0, 'excess', 'thermophiles vs. mesophiles'), (0.0, 'control', 'mesophiles vs. mesophiles')):
    parts.append(pd.DataFrame({'cog': s2f_fam.cog, 'contrast': label, 'bits': s2f_fam[col], 'y': y0 + rng.uniform(-0.28, 0.28, len(s2f_fam))}))
s2f_points = pd.concat(parts, ignore_index=True)
s2f_summary = s2f_points.groupby('contrast', sort=False).bits.agg(families='size', median='median', minimum='min', maximum='max', positive=lambda v: (v > 0).mean()).reset_index()
display(s2f_points.head(3)); display(s2f_summary.round(3))
""")

md(r"""
**Step 3. The figure** (one column wide, style of `pstyle.py`).
""")

code(r"""
with plt.rc_context({'font.size': 7}):          # text size of the paper figure (pstyle.py)
    fig, a = plt.subplots(1, 1, figsize=(W1, 4.6 / 2.54))
    for label, y0, colour in (('thermophiles vs. mesophiles', 1.0, EXC), ('mesophiles vs. mesophiles', 0.0, NULL)):
        d = s2f_points[s2f_points.contrast == label]
        a.scatter(d.bits, d.y, s=4, color=colour, alpha=0.6, lw=0, zorder=2)
        m = d.bits.median(); a.plot([m, m], [y0 - 0.38, y0 + 0.38], color=INK, lw=1.0, zorder=3)        # median
    m = s2f_fam.excess.median(); a.text(m + 1.0, 1.36, 'median %.1f' % m, ha='left', va='bottom', color=INK)
    a.vlines([0, 0], [-0.4, 0.6], [0.4, 1.4], color=INK, lw=0.5, zorder=1)                              # zero
    a.set_yticks([]); a.text(0.02, 1.47, 'thermophiles vs. mesophiles', transform=a.get_yaxis_transform(), color=EXC, va='bottom')
    a.text(0.02, 0.45, 'mesophiles vs. mesophiles', transform=a.get_yaxis_transform(), color=INK2, va='bottom')
    a.set_ylim(-0.5, 1.8); a.set_xlim(np.floor(s2f_points.bits.min() / 10) * 10, np.ceil(s2f_points.bits.max() / 10) * 10)
    a.set_xlabel('excess from the counts (bits per domain)'); grid(a, 'x'); a.spines['left'].set_visible(False)
    fig.tight_layout(pad=0.4); plt.show()
""")

md(r"""
**Step 4. Check.** `run_all.sh` does not store what `figS_strips.py` prints, so we compare with the paper: the
caption of SI Fig. S2 ("median 10.7 bits, positive in 93% of families", control "median 0.02 bits") and the first
row of SI Table S1 ("same 8 phyla, $T$ m, 200 families, $n=8$: 10.7 (9.4, 11.9)"). The interval of the table is the
bootstrap of `code/pipeline/05_counts/summ_res.py` (2000 resamples of the families, seed 1).
""")

code(r"""
s = s2f_summary.set_index('contrast')
rng = np.random.default_rng(1); x = s2f_fam.excess.values
boot = [np.median(rng.choice(x, len(x))) for _ in range(2000)]          # medians of 2000 resamples of the families
m, lo, hi = np.median(x), np.percentile(boot, 2.5), np.percentile(boot, 97.5)
print('families %d; median excess %.2f bits (%.2f to %.2f), positive in %.1f%% of families; median control %.2f bits (range %.1f to %.1f)'
      % (len(s2f_fam), m, lo, hi, 100 * s.positive.iloc[0], s['median'].iloc[1], s.minimum.iloc[1], s.maximum.iloc[1]))
print('paper:        median excess 10.7 bits (9.4 to 11.9), positive in 93%; median control 0.02 bits')
assert len(s2f_fam) == 200 and np.allclose([m, lo, hi], [10.7, 9.4, 11.9], atol=0.05)        # one decimal in the paper
assert round(100 * s.positive.iloc[0]) == 93 and abs(s['median'].iloc[1] - 0.02) < 0.005
""")

md(r"""
**Data frames in memory:** `s2f_fam` (a row is a family, with the entropies, identities and growth temperatures of
its samples), `s2f_points` (a plotted point), `s2f_summary`. The table holds more than the figure shows, and the
paragraph "One family, and all families" of SI section S2 can be read off it. Two examples.

*Is the excess one of column entropies?* By the identity at the top of this section the excess is the difference in
column entropy plus the difference in the background term. The SI states: "thermophile columns have 13.1 bits less
entropy per domain, of which the class-specific composition $\varphi$ accounts for 2.5 bits".
""")

code(r"""
s2f_fam['entropy_part'] = (s2f_fam.H_meso - s2f_fam.H_hot) * s2f_fam.L          # bits per domain
s2f_fam['background_part'] = s2f_fam.excess - s2f_fam.entropy_part              # negative: the background term removes the shift in composition
print('median over families: entropy part %.1f bits, of which the background term takes %.1f bits, excess %.1f bits'
      % (s2f_fam.entropy_part.median(), -s2f_fam.background_part.median(), s2f_fam.excess.median()))
print('column entropy of thermophiles lower in %.1f%% of families (SI text: 96%%)' % (100 * (s2f_fam.H_hot < s2f_fam.H_meso).mean()))
assert abs(s2f_fam.entropy_part.median() - 13.1) < 0.05 and abs(s2f_fam.background_part.median() + 2.5) < 0.05
""")

md(r"""
*Are the thermophile sequences of a sample also more alike, and does the excess follow this?* The SI states: mean
pairwise identity "3.5 percentage points higher (higher in 96% of families, 0.0 in the control), and across families
the excess follows the excess identity ($r=0.74$, 3.1 bits per point; in the control $r=0.88$, 3.5 bits per
point)". Identity and column entropy are computed from the same frequencies, so this is not a separate confounder,
but it is the reason why the rate of evolution has to be separated from the stationary information (SI section S3).
""")

code(r"""
s2f_fam['d_identity'] = 100 * (s2f_fam.id_hot - s2f_fam.id_meso)                # percentage points, thermophiles minus mesophiles
s2f_fam['d_identity_control'] = 100 * (s2f_fam.id_meso - s2f_fam.id_meso2)
for label, dx, dy in (('thermophiles vs. mesophiles', 'd_identity', 'excess'), ('mesophiles vs. mesophiles', 'd_identity_control', 'control')):
    slope = np.polyfit(s2f_fam[dx], s2f_fam[dy], 1)[0]
    print('%-28s median difference in identity %+.1f points (positive in %.0f%% of families); r = %.2f, slope %.1f bits per point'
          % (label, s2f_fam[dx].median(), 100 * (s2f_fam[dx] > 0).mean(), np.corrcoef(s2f_fam[dx], s2f_fam[dy])[0, 1], slope))
display(s2f_fam.sort_values('excess', ascending=False)[['cog', 'L', 'excess', 'control', 'entropy_part', 'd_identity', 'ogt_hot', 'ogt_meso']].head(5).round(2))
""")
