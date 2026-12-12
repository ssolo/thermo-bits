# Section file: SI section S8 (SI Fig. S9 and SI Fig. S10), computed in the kernel. Globals: s9f_*, s10f_*. ASCII only in code cells.
md(r"""
### SI section S8. Other properties of genomes and the remaining variance

*SI Appendix: section S8. Main text: the comparison of large and small genomes with the fit with free branch
lengths (Fig. 3).*

**The question.** Thermophile genomes differ from mesophile genomes in more than growth temperature: they are
smaller, they hold fewer orthologs, and they differ in GC content, in lifestyle and in oxygen use. SI section S8
asks two things with the counts. First, how much information per domain differs between classes of **mesophile**
genomes that differ in one of these properties (SI Fig. S9): this is the background against which the excess of
thermophiles has to be seen. Second, whether the excess of thermophiles is still there when thermophiles and
mesophiles are drawn from the same class of another property (SI Fig. S10).

**The estimator** is the one of SI section S2 (Eq. 5 of the main text), applied to any two classes A and B of
genomes instead of thermophiles and mesophiles:

$$\mathcal{D}_{\mathrm{sites}}=\sum_{i=1}^{L}\sum_a\hat\psi_i(a)\log_2\frac{\hat\psi_i(a)}{\varphi(a)},\qquad
\Delta\mathcal{D}=\mathcal{D}_{\mathrm{sites}}^{A}-\mathcal{D}_{\mathrm{sites}}^{B},$$

with $\hat\psi_i(a)$ the frequency of amino acid $a$ in column $i$ among the $n$ sampled sequences of the class,
$\varphi$ the amino acid composition of the class and $L$ the number of columns. As everywhere in the counts,
$n=8$ sequences per class, each from a different order, the same phyla in both samples, and a second sample of the
reference class B as control. These are counts and not the fit with free branch lengths: they include differences
in the rate of evolution between the classes (property 4 of the estimator in SI section S2).

**What the cluster wrote.** The counting was done on the cluster by `code/pipeline/05_counts/analyze_x.py` and
`analyze_x2.py`, on classes defined from the table of properties of the genomes (`code/pipeline/06_covariates`; the
properties are columns of `data/genomes/master_genomes.tsv.gz`). The repository holds one table per comparison in
`results/counts/covariates`, `results/counts/lifestyle` and `results/counts/cross`, with **one row per family**: the
mean over 200 draws. The scripts write class A into the columns called `hot` and class B into the columns called
`meso`, whatever the classes are.

| column | meaning |
|---|---|
| `cog`, `L`, `reps` | family, number of alignment columns used, number of draws |
| `KL_hot`, `KL_meso`, `KL_meso2` | Eq. 5 per column (bits) for class A, class B, and a second sample of class B |
| `H_hot`, `H_meso`, `H_meso2` | mean column entropy (bits) of the three samples |
| `id_*` | mean pairwise identity of the sampled sequences |
| `ogt_hot`, `ogt_meso` | mean growth temperature (°C) of the sampled genomes of A and B |
| `nphy` | mean number of phyla in a sample |
| `Hs_hot`, `Hs_meso` (`analyze_x2.py` only) | column entropy after the residues of every sampled sequence are permuted among its own aligned positions: what is left of the entropy difference when only composition distinguishes the classes |
| `size_*`, `gc_*` (`analyze_x2.py` only) | mean genome size (bp) and GC content (%) of the sampled genomes |

The difference of a family is `(KL_hot - KL_meso) * L` bits per domain, class A against class B, and the control is
`(KL_meso - KL_meso2) * L`. Over families we report the median with a 95% bootstrap interval over families
(2000 resamples).

#### SI Fig. S9. Counts: information per domain among mesophiles

*Supports: SI section S8. The main text compares large and small genomes with the fit with free branch lengths
(Fig. 3).*

**What it shows.** Differences in information per domain among mesophile genomes (20 to 40 °C, predicted
temperatures), from the counts with $n=8$. (a) Median difference of each eighth of genome size against samples of
all mesophiles. (b) Median difference between two classes of mesophile genomes, the first named against the second.
Open symbols are the comparison of large against small genomes (or of aerobes against anaerobes) repeated on a
subset of the genomes.

**How to read it.** This is the background against which the thermophile excess has to be seen: properties other
than temperature, above all genome size and the number of orthologs, go with differences in information per domain
of the same size as the excess of thermophiles (about 10 bits). In panel a the difference lies in the smallest
genomes: the two smallest eighths carry about 3 bits less than the average mesophile, and above 3 Mb little changes.

**Script and inputs.** `code/figures/figS2.py` reads `results/counts/covariates` and `results/counts/lifestyle`
(`code/pipeline/05_counts` on classes defined in `code/pipeline/06_covariates`).

**Step 1. Two helpers**: one reads a table of counts into a data frame and adds the difference and the control of
each family, the other is the bootstrap of the figure scripts (`ci` in `code/figures/figstyle.py`).
""")

code(r"""
provenance('fig:meso')

def s9f_read(path):
    # one table of counts: one row per family; difference of class A against class B, and control, in bits per domain
    t = pd.read_csv(path, sep='\t')
    t['diff'] = (t.KL_hot - t.KL_meso) * t.L            # class A (columns 'hot') against class B (columns 'meso')
    t['control'] = (t.KL_meso - t.KL_meso2) * t.L       # class B against a second sample of class B
    return t

def s9f_median_ci(x, rng, B=2000):
    # median over families, 95% interval from B resamples of the families (with replacement)
    x = np.asarray(x, float)
    boot = [np.median(rng.choice(x, len(x))) for _ in range(B)]
    return np.median(x), np.percentile(boot, 2.5), np.percentile(boot, 97.5)

# as in the figure script, one generator (seed 1) serves all intervals of the figure, panel a first and then panel b
s9f_rng = np.random.default_rng(1)
""")

md(r"""
**Step 2 (panel a). Eighths of genome size against all mesophiles.** Class A is one eighth of the mesophile genomes
ordered by genome size, class B all mesophiles (launcher `analyze_size.sbatch`). There are eight tables, which we
stack into `s9f_eighths` with one row per family and eighth.
""")

code(r"""
parts = []
for k in range(8):
    t = s9f_read('results/counts/covariates/res_oct_genome_size_%d.tsv' % k)
    t.insert(0, 'eighth', k + 1); parts.append(t)
s9f_eighths = pd.concat(parts, ignore_index=True)
display(s9f_eighths.head(3))
print('rows %d; families per eighth: %s' % (len(s9f_eighths), s9f_eighths.groupby('eighth').size().tolist()))
""")

md(r"""
The x coordinate of panel a is the median genome size of each eighth. In `figS2.py` these eight numbers are typed
in. They can be recomputed from the table of genomes: the classes were formed among the bacterial genomes with
properties (`has_covariates`) and a predicted growth temperature of 20 to 40 °C, cut at the octiles of genome size.
""")

code(r"""
s9f_genomes = pd.read_csv('data/genomes/master_genomes.tsv.gz', sep='\t', na_values='NA', low_memory=False,
                          usecols=['acc', 'domain', 'phylum', 'ogt_pred', 'genome_size', 'has_covariates'])
s9f_meso = s9f_genomes[(s9f_genomes.has_covariates == 1) & (s9f_genomes.domain == 'Bacteria') & (s9f_genomes.ogt_pred >= 20) & (s9f_genomes.ogt_pred < 40.01)].copy()
edges = np.percentile(s9f_meso.genome_size, np.arange(9) / 8 * 100)                  # octiles of genome size
s9f_meso['eighth'] = np.clip(np.searchsorted(edges, s9f_meso.genome_size, side='right'), 1, 8)
s9f_size = s9f_meso.groupby('eighth').genome_size.agg(genomes='size', median_Mb=lambda v: v.median() / 1e6).reset_index()
print('mesophile genomes: %d' % len(s9f_meso)); display(s9f_size.round(2).T)
s9f_typed = [1.0, 1.96, 2.66, 3.21, 3.71, 4.25, 5.01, 6.62]                          # the values typed into figS2.py
assert np.allclose(s9f_size.median_Mb.round(2), s9f_typed, atol=1e-9); print('equal to the values typed into figS2.py (two decimals)')
""")

md(r"""
The median over families per eighth, with its interval: `s9f_a` holds the eight plotted points.
""")

code(r"""
rows = []
for k in range(1, 9):
    t = s9f_eighths[s9f_eighths.eighth == k]
    m, lo, hi = s9f_median_ci(t['diff'].values, s9f_rng)
    rows.append(dict(eighth=k, genome_size_Mb=s9f_size.median_Mb.iloc[k - 1], families=len(t), median=m, lo=lo, hi=hi, control_median=t.control.median()))
s9f_a = pd.DataFrame(rows); display(s9f_a.round(2))
""")

md(r"""
**Step 3 (panel b). Two classes of mesophiles.** Nineteen comparisons. In each, class A (named first) and class B
are subsets of the mesophile genomes. Quarters are the upper and the lower quarter of the property among mesophiles;
the other classes are labels of the genomes (habitat, isolate or metagenome assembled, predicted oxygen use, presence
of DNA repair genes). The sources of the properties are given in SI section S8. Rows marked `sub` repeat the
comparison above them on a subset of genomes.
""")

code(r"""
# label, table, sub (True: the comparison above, repeated on a subset)
s9f_rows = [
    ('KEGG orthologs, upper against lower quarter', 'lifestyle/res_nko.tsv', False),
    ('genome size, upper against lower quarter', 'covariates/x2/res_size_hi_lo.tsv', False),
    ('same, Patescibacteriota left out', 'covariates/x2/res_size_noPates.tsv', True),
    ('same, free living only', 'lifestyle/res_size_free.tsv', True),
    ('same, isolates only', 'lifestyle/res_size_isolates.tsv', True),
    ('same, repair genes present', 'lifestyle/res_size_repair_intact.tsv', True),
    ('same, predicted aerobes only', 'lifestyle/res_size_aerobes.tsv', True),
    ('core orthologs, upper against lower quarter', 'lifestyle/res_core.tsv', False),
    ('GC content, upper against lower quarter', 'covariates/x2/res_gc_hi_lo.tsv', False),
    ('doubling time, slow against fast quarter', 'covariates/x2/res_dtg_slow_fast.tsv', False),
    ('repair genes, present against lost', 'lifestyle/res_repair.tsv', False),
    ('tRNA genes, upper against lower quarter', 'covariates/res_trna_hi_lo.tsv', False),
    ('engineered against other habitats', 'lifestyle/res_eng.tsv', False),
    ('metagenome assembled against isolate', 'lifestyle/res_mag.tsv', False),
    ('aquatic against soil and sediment', 'lifestyle/res_aqua_soil.tsv', False),
    ('host associated against free living', 'lifestyle/res_host_any.tsv', False),
    ('predicted aerobe against anaerobe', 'lifestyle/res_ox.tsv', False),
    ('same, genomes of 2 to 3 Mb', 'lifestyle/res_ox_size2_3.tsv', True),
    ('coding density, upper against lower quarter', 'covariates/res_coding_hi_lo.tsv', False)]

parts = []
for label, f, sub in s9f_rows:
    t = s9f_read('results/counts/' + f); t.insert(0, 'table', f); t.insert(0, 'contrast', label); parts.append(t)
s9f_fam = pd.concat(parts, ignore_index=True)          # one row per family and comparison; columns that a table lacks are NaN
print('rows (family x comparison): %d, different families: %d' % (len(s9f_fam), s9f_fam.cog.nunique()))
display(s9f_fam[['contrast', 'cog', 'L', 'reps', 'KL_hot', 'KL_meso', 'KL_meso2', 'ogt_hot', 'ogt_meso', 'size_hot', 'size_meso', 'diff', 'control']].head(3))
""")

md(r"""
The median over families of each comparison with its interval. `s9f_b` holds the nineteen plotted points. The
columns to the right of the interval are not in the figure: the share of families with a positive difference, the
median of the control, and the difference in mean growth temperature between the two samples.
""")

code(r"""
rows = []
for label, f, sub in s9f_rows:                         # order of the script
    t = s9f_fam[s9f_fam.table == f]
    m, lo, hi = s9f_median_ci(t['diff'].values, s9f_rng)
    rows.append(dict(contrast=label, sub=sub, table=f, families=len(t), median=m, lo=lo, hi=hi, positive=(t['diff'] > 0).mean(),
                     control_median=t.control.median(), dT=(t.ogt_hot - t.ogt_meso).mean()))
s9f_b = pd.DataFrame(rows); display(s9f_b.drop(columns='table').round(2))
""")

md(r"""
**Step 4. The figure**, from `s9f_a` and `s9f_b`. Green is the colour of contrasts in properties other than
temperature (colour grammar of `code/figures/figstyle.py`).
""")

code(r"""
s9f_rc = {'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
          'legend.fontsize': 7, 'mathtext.fontset': 'dejavusans'}          # style of figstyle.py, with which figS2.py is drawn
def s9f_letters(fig, axes, top):
    # layout and bold panel letters, as finish() of figstyle.py
    fig.tight_layout(rect=(0, 0, 1, top), w_pad=1.0); fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(axes, 'abcdef'):
        bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
        fig.text(max(bb.x0, 0.004), p.y1 + 0.012, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')

with plt.rc_context(s9f_rc):
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.3), gridspec_kw={'width_ratios': [1, 1.55]})
    # a) eighths of genome size
    a = ax[0]; zero(a); pts(a, s9f_a.genome_size_Mb, s9f_a['median'], s9f_a.lo, s9f_a.hi, col=OTHER, line=True)
    a.set_xlabel('genome size (Mb)'); a.set_ylabel('information against all mesophiles (bits per domain)'); a.set_ylim(-4.6, 2.2); grid(a)
    # b) two classes of mesophiles, first row at the top
    a = ax[1]; n = len(s9f_b); y = n - 1 - np.arange(n)
    for yy, (_, r) in zip(y, s9f_b.iterrows()):
        pts(a, yy, r['median'], r.lo, r.hi, col=OTHER, filled=not r['sub'], horiz=True)
    zero(a, True); a.set_yticks(y); a.set_yticklabels([('   ' if s else '') + c for c, s in zip(s9f_b.contrast, s9f_b['sub'])], fontsize=6.6)
    a.tick_params(axis='y', length=0)
    for lab, s in zip(a.get_yticklabels(), s9f_b['sub']):
        lab.set_color(INK2 if s else INK)
    a.set_ylim(-0.7, n - 0.3); a.set_xlim(-10.5, 15); a.set_xlabel('information, first against second class (bits per domain)')
    grid(a, 'x'); a.spines['left'].set_visible(False)
    s9f_letters(fig, ax, 0.955); plt.show()
""")

md(r"""
**Step 5. Check against the stored printout.** `results/analysis/figS2.txt` is what `figS2.py` printed: the typed
genome sizes and the medians of panel a in the first line, then one line per row of panel b with the median and the
interval. The printout has one decimal, so agreement means a difference of at most 0.05 bits.
""")

code(r"""
lines = open('results/analysis/figS2.txt').read().splitlines()
sizes, medians = [json.loads('[' + p.rstrip('] ') + ']') for p in lines[0].split('[')[1:]]
print('panel a  sizes  recomputed', s9f_a.genome_size_Mb.round(2).tolist(), '\n         sizes  stored    ', sizes)
print('         median recomputed', s9f_a['median'].round(1).tolist(), '\n         median stored    ', medians)
assert np.allclose(s9f_a.genome_size_Mb, sizes, atol=0.005) and np.allclose(s9f_a['median'], medians, atol=0.0501)

num = re.compile(r'([+-]\d+\.\d) \( *([+-]\d+\.\d), *([+-]\d+\.\d)\)$')
s9f_stored_b = pd.DataFrame([[float(v) for v in num.search(l).groups()] for l in lines[1:] if num.search(l)], columns=['median', 'lo', 'hi'])
cmp = pd.DataFrame({'contrast': s9f_b.contrast, 'recomputed': ['%+.1f (%+.1f, %+.1f)' % tuple(r) for r in s9f_b[['median', 'lo', 'hi']].values],
                    'stored': ['%+.1f (%+.1f, %+.1f)' % tuple(r) for r in s9f_stored_b.values]})
display(cmp)
dev = np.abs(s9f_b[['median', 'lo', 'hi']].values - s9f_stored_b.values).max()
print('panel b: %d rows, largest difference to the printout %.3f bits (tolerance 0.05, the rounding of the printout)' % (len(s9f_stored_b), dev))
assert len(s9f_stored_b) == len(s9f_b) and dev <= 0.0501
""")

md(r"""
**Data frames in memory:** `s9f_eighths` (a row is a family in one eighth of genome size), `s9f_genomes` and
`s9f_meso` (a genome), `s9f_fam` (a family in one of the 19 comparisons), and the plotted values `s9f_a` (eighth)
and `s9f_b` (comparison). Two questions that they answer.

*Is the difference between large and small genomes one of column entropies, or of composition?* For GC content the
SI notes that the difference in entropy is much larger than the difference in information (18.1 against 5.5 bits):
most of it is the composition, which the class-specific $\varphi$ removes. The same split for a few comparisons:
""")

code(r"""
s9f_fam['entropy_part'] = (s9f_fam.H_meso - s9f_fam.H_hot) * s9f_fam.L       # bits per domain less column entropy in class A
s9f_fam['dT'] = s9f_fam.ogt_hot - s9f_fam.ogt_meso
pick = ['KEGG orthologs, upper against lower quarter', 'genome size, upper against lower quarter', 'GC content, upper against lower quarter',
        'predicted aerobe against anaerobe']
s9f_split = s9f_fam[s9f_fam.contrast.isin(pick)].groupby('contrast', sort=False).agg(families=('cog', 'size'), information=('diff', 'median'),
            entropy_part=('entropy_part', 'median'), positive=('diff', lambda v: (v > 0).mean()), dT=('dT', 'mean'),
            size_A_Mb=('size_hot', lambda v: v.mean() / 1e6), size_B_Mb=('size_meso', lambda v: v.mean() / 1e6))
display(s9f_split.round(2))
g = s9f_split.loc['GC content, upper against lower quarter']
print('GC content: entropy difference %.1f bits, information %.1f bits (SI text: 18.1 and 5.5)' % (g.entropy_part, g.information))
assert abs(g.entropy_part - 18.1) < 0.05
""")

md(r"""
*Are the families that differ most between large and small genomes also those in which the smallest eighth falls
furthest below the average mesophile?* The family column lets us join the comparison of large against small
mesophile genomes with any other table of counts, here with the smallest eighth of panel a (a negative correlation
is expected, because the smallest eighth is on the small side of the comparison).
""")

code(r"""
big_small = s9f_fam[s9f_fam.table == 'covariates/x2/res_size_hi_lo.tsv'][['cog', 'diff']].rename(columns={'diff': 'large_vs_small'})
smallest = s9f_eighths[s9f_eighths.eighth == 1][['cog', 'diff']].rename(columns={'diff': 'smallest_eighth_vs_all'})
both = big_small.merge(smallest, on='cog')
print('families in both tables: %d; correlation over families r = %.2f' % (len(both), np.corrcoef(both.large_vs_small, both.smallest_eighth_vs_all)[0, 1]))
display(both.sort_values('large_vs_small', ascending=False).head(5).round(1))
""")

md(r"""
#### SI Fig. S10. Counts: temperature crossed with other properties of genomes

*Supports: SI section S8.*

**What it shows.** (a) Median excess of thermophiles of at least 60 °C over mesophiles when both are drawn from the
same class of another property: a band of genome size, a band of the number of KEGG orthologs, genomes with the DNA
repair genes, free-living genomes, predicted anaerobes or aerobes. (b) Median difference of large against small
genomes inside three ranges of growth temperature. (c) Share of the variance of mean information per domain over
random samples of genomes that each block of variables accounts for, alone and in addition to all others.

**How to read it.** Panel a holds another property fixed and repeats the comparison of temperature. If the excess
came from that property it would shrink. The black symbol and the dashed line are the comparison on all genomes.
Inside a band of genome size or of the number of orthologs the excess is larger than without matching, and the SI
gives the reason: "thermophile genomes are smaller, small genomes carry less, and the comparison without matching
subtracts the one from the other". Panel b is the reverse design, genome size inside ranges of temperature: the
difference between large and small genomes shrinks with temperature (the thirds of genome size also lie closer
together in the hot ranges). Panel c: once the phylum composition of the sample and its divergence are in the
model, no single property accounts for more than about 1% of the variance on its own.

**Theory.** Panels a and b are again Eq. 5 with classes A and B as defined in the tables below. Panel c is a
linear regression over random samples of genomes (SI section S8): for each of 2000 samples of 8 genomes per family
the information per domain of a family is centred on the mean of that family over samples and averaged over the
families of the sample; this mean is regressed on the means over the sample of growth temperature, $\log_2$ genome
size, GC content (linear and quadratic), $\log_2 d_N/d_S$, the tree span of the sample (divergence), and the phylum
composition of the sample. For each block of variables the panel shows $R^2$ of the block alone, and the $R^2$ that
is lost when the block is left out of the model with all blocks (its unique share).

**Script and inputs.** `code/figures/figS3.py` reads `results/counts/cross` (panels a, b) and
`results/counts/covariates/x2/res_size_hi_lo.tsv` (first point of panel b, the same table as in SI Fig. S9b). The
values of panel c are typed into the script from `results/dnds/summary_regression4.txt` (the regression of
`code/pipeline/09_dnds`). We read them from that file.

**Step 1 (panel a). Thermophiles against mesophiles inside a class.** Class A is the genomes of at least 60 °C and
class B those of 20 to 40 °C (predicted temperatures), both restricted to the class given in the row
(launcher `analyze_cross.sbatch`, `analyze_x2.py`, $n=8$).
""")

code(r"""
provenance('fig:cross')

def s10f_read(path):
    # one table of counts: one row per family; class A (columns 'hot') against class B (columns 'meso'), bits per domain
    t = pd.read_csv(path, sep='\t')
    t['diff'] = (t.KL_hot - t.KL_meso) * t.L
    t['control'] = (t.KL_meso - t.KL_meso2) * t.L
    return t

def s10f_median_ci(x, rng, B=2000):
    # median over families and 95% bootstrap interval over families
    x = np.asarray(x, float)
    boot = [np.median(rng.choice(x, len(x))) for _ in range(B)]
    return np.median(x), np.percentile(boot, 2.5), np.percentile(boot, 97.5)

s10f_rng = np.random.default_rng(1)        # one generator for the figure: panel a, then panel b (as in figS3.py)

# label, table: both classes restricted to ...
s10f_rows_a = [('all genomes', 'res_tm_all.tsv'), ('1.5 to 2.5 Mb', 'res_tm_s15_25_n8.tsv'), ('2.5 to 3.5 Mb', 'res_tm_s25_35_n8.tsv'),
               ('3.5 to 6 Mb', 'res_tm_s35_60_n8.tsv'), ('600 to 1000 KEGG orthologs', 'res_tm_k600_1000_n8.tsv'),
               ('1000 to 1400 KEGG orthologs', 'res_tm_k1000_1400_n8.tsv'), ('repair genes present', 'res_tm_repair_n8.tsv'),
               ('free living', 'res_tm_free_n8.tsv'), ('predicted anaerobes', 'res_tm_anaer_n8.tsv'), ('predicted aerobes', 'res_tm_aer_n8.tsv')]
# range of growth temperature, table: upper against lower third (quarter among mesophiles) of genome size
s10f_rows_b = [('20-40', 'covariates/x2/res_size_hi_lo.tsv'), ('45-60', 'cross/res_size_t45_60_n8.tsv'), ('60+', 'cross/res_size_t60_n8.tsv')]

parts = []
for label, f in s10f_rows_a:
    t = s10f_read('results/counts/cross/' + f); t.insert(0, 'row', label); t.insert(0, 'panel', 'a'); parts.append(t)
for label, f in s10f_rows_b:
    t = s10f_read('results/counts/' + f); t.insert(0, 'row', label); t.insert(0, 'panel', 'b'); parts.append(t)
s10f_fam = pd.concat(parts, ignore_index=True)          # one row per family and comparison
print('rows (family x comparison): %d' % len(s10f_fam))
display(s10f_fam[['panel', 'row', 'cog', 'L', 'reps', 'KL_hot', 'KL_meso', 'KL_meso2', 'ogt_hot', 'ogt_meso', 'size_hot', 'size_meso', 'diff', 'control']].head(3))
""")

md(r"""
The medians over families with their intervals. `s10f_a` holds the ten plotted points of panel a; the mean growth
temperature and the mean genome size of the two samples are added, because they show what the matching does.
""")

code(r"""
def s10f_summary(panel, rows):
    out = []
    for label, f in rows:
        t = s10f_fam[(s10f_fam.panel == panel) & (s10f_fam.row == label)]
        m, lo, hi = s10f_median_ci(t['diff'].values, s10f_rng)
        out.append(dict(row=label, families=len(t), median=m, lo=lo, hi=hi, positive=(t['diff'] > 0).mean(), control_median=t.control.median(),
                        ogt_A=t.ogt_hot.mean(), ogt_B=t.ogt_meso.mean(), size_A_Mb=t.size_hot.mean() / 1e6, size_B_Mb=t.size_meso.mean() / 1e6))
    return pd.DataFrame(out)

s10f_a = s10f_summary('a', s10f_rows_a); display(s10f_a.round(2))
""")

md(r"""
**Step 2 (panel b). Large against small genomes inside ranges of temperature.** Class A is the upper and class B
the lower part of the distribution of genome size among the genomes of the temperature range (quarters among
mesophiles, thirds at 45 to 60 °C and at 60 °C and above, where there are fewer genomes). `s10f_b` holds the three
plotted points.
""")

code(r"""
s10f_b = s10f_summary('b', s10f_rows_b); display(s10f_b.round(2))
""")

md(r"""
**Step 3 (panel c). Shares of variance: a stored product.** The regression needs the information of every family
in each of 2000 random samples of genomes (1.65 million rows), which were computed on the cluster
(`code/pipeline/09_dnds/analyze_reg2.py`) and are not in the repository. The fit (`reg_fit2.py` there) wrote
`results/dnds/summary_regression4.txt`. We read the table of the blocks from it.
""")

code(r"""
s10f_reg_lines = open('results/dnds/summary_regression4.txt').read().splitlines()
print('\n'.join(s10f_reg_lines[:2]))
i0 = [i for i, l in enumerate(s10f_reg_lines) if l.startswith('block')][0]
rows = []
for l in s10f_reg_lines[i0 + 1:i0 + 7]:                  # six blocks: name, R2 alone, unique among the four properties, unique among all blocks
    name, vals = l[:15].strip(), l[15:].split()
    rows.append(dict(block=name, alone=float(vals[0]), unique_in_four=float(vals[1]), unique_in_all=float(vals[2])))
s10f_c = pd.DataFrame(rows)
s10f_r2_all = float(re.search(r'all blocks R2 ([0-9.]+)', '\n'.join(s10f_reg_lines)).group(1))
s10f_c = s10f_c.set_index('block').loc[['temperature', 'genome size', 'dN/dS', 'GC', 'tree span', 'phylum mix']].reset_index()    # order of the panel
display(s10f_c); print('R2 of all blocks together: %.3f' % s10f_r2_all)
""")

md(r"""
**Step 4. The figure**, from `s10f_a`, `s10f_b` and `s10f_c`. Purple: thermophiles against mesophiles; green: a
contrast in another property; grey bars: variance explained by a block alone (dark) and uniquely (pale).
""")

code(r"""
s10f_rc = {'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
           'legend.fontsize': 7, 'mathtext.fontset': 'dejavusans'}         # style of figstyle.py, with which figS3.py is drawn
with plt.rc_context(s10f_rc):
    fig, ax = plt.subplots(1, 3, figsize=(7.1, 2.6), gridspec_kw={'width_ratios': [1.45, 0.85, 1.25]})
    # a) excess of thermophiles inside a class; first row at the top
    a = ax[0]; n = len(s10f_a); y = np.arange(n)[::-1]
    a.axvline(s10f_a['median'].iloc[0], color=NULL, lw=0.7, ls='--')
    for i, r in s10f_a.iterrows():
        pts(a, y[i], r['median'], r.lo, r.hi, col=EXC, filled=(i == 0), horiz=True)
    a.set_yticks(y); a.set_yticklabels(s10f_a.row, fontsize=6.6); a.tick_params(axis='y', length=0); a.spines['left'].set_visible(False)
    a.set_xlim(0, 17); a.set_ylim(-0.7, n - 0.3); grid(a, 'x')
    a.set_xlabel('excess information $\\Delta\\mathcal{D}$, thermophiles against\nmesophiles of the same class (bits per domain)')
    # b) large against small genomes inside ranges of temperature
    a = ax[1]; zero(a); pts(a, np.arange(3), s10f_b['median'], s10f_b.lo, s10f_b.hi, col=OTHER, line=True)
    a.set_xticks(range(3)); a.set_xticklabels(s10f_b.row); a.set_xlim(-0.4, 2.4); a.set_ylim(-1, 11); grid(a)
    a.set_xlabel('growth temperature ($^\\circ$C)'); a.set_ylabel('information, large against\nsmall genomes (bits per domain)')
    # c) shares of variance
    a = ax[2]; x = np.arange(len(s10f_c)); w = 0.36
    a.bar(x - w / 2 - 0.02, s10f_c.alone, w, color=INK2, label='variable alone')
    a.bar(x + w / 2 + 0.02, s10f_c.unique_in_all, w, color=PALE, label='unique to the variable')
    a.axhline(s10f_r2_all, color=NULL, lw=0.7, ls='--'); a.text(len(s10f_c) - 0.45, s10f_r2_all + 0.017, 'all variables together', fontsize=6.5, color=INK2, ha='right')
    a.set_xticks(x); a.set_xticklabels(['$d_N/d_S$' if b == 'dN/dS' else b for b in s10f_c.block], fontsize=6.5, rotation=40, ha='right', rotation_mode='anchor')
    a.set_ylim(0, 1.3); a.set_yticks([0, 0.25, 0.5, 0.75, 1]); a.set_ylabel('share of variance between samples'); grid(a)
    a.legend(loc='upper left', bbox_to_anchor=(0.03, 1.0), handlelength=1.0)
    # layout and panel letters
    fig.tight_layout(rect=(0, 0, 1, 0.945), w_pad=1.0); fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(ax, 'abc'):
        bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
        fig.text(max(bb.x0, 0.004), p.y1 + 0.012, t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
    plt.show()
""")

md(r"""
**Step 5. Checks.** Panels a and b against `results/analysis/figS3.txt`, the stored printout of `figS3.py` (one
decimal, so the tolerance is 0.05 bits). Panel c: the values read from the regression summary against the values
typed into `figS3.py`.
""")

code(r"""
lines = open('results/analysis/figS3.txt').read().splitlines()
num = re.compile(r'([+-]\d+\.\d) \( *([+-]\d+\.\d), *([+-]\d+\.\d)\)$')
stored_a = np.array([[float(v) for v in num.search(l).groups()] for l in lines if num.search(l)])
stored_b = np.array(json.loads(lines[-1]))
cmp = pd.DataFrame({'row': list(s10f_a.row) + ['size, ' + r for r in s10f_b.row],
                    'recomputed': ['%+.1f (%+.1f, %+.1f)' % tuple(r) for r in pd.concat([s10f_a, s10f_b])[['median', 'lo', 'hi']].values],
                    'stored': ['%+.1f (%+.1f, %+.1f)' % tuple(r) for r in np.vstack([stored_a, stored_b])]})
display(cmp)
dev_a = np.abs(s10f_a[['median', 'lo', 'hi']].values - stored_a).max(); dev_b = np.abs(s10f_b[['median', 'lo', 'hi']].values - stored_b).max()
print('largest difference to the printout: panel a %.3f, panel b %.3f bits (tolerance 0.05, the rounding of the printout)' % (dev_a, dev_b))
assert dev_a <= 0.0501 and dev_b <= 0.0501

# panel c: the values typed into code/figures/figS3.py (block, alone, unique in all)
typed = [('temperature', 0.711, 0.012), ('genome size', 0.425, 0.006), ('dN/dS', 0.360, 0.001), ('GC', 0.138, 0.008), ('tree span', 0.152, 0.022), ('phylum mix', 0.814, 0.102)]
same = [b for b, _, _ in typed] == list(s10f_c.block) and np.allclose(s10f_c[['alone', 'unique_in_all']].values, [t[1:] for t in typed], atol=1e-9) and s10f_r2_all == 0.938
print('panel c: the values typed into figS3.py are those of summary_regression4.txt:', bool(same)); assert same
""")

md(r"""
**Data frames in memory:** `s10f_fam` (a row is a family in one of the 13 comparisons), the plotted values `s10f_a`
and `s10f_b` (a comparison) and `s10f_c` (a block of variables of the regression, stored). Two questions.

*Why is the excess larger inside a band of genome size?* Without matching, the thermophile samples come from
smaller genomes than the mesophile samples. From SI Fig. S9 small genomes carry less information per domain, so the
comparison on all genomes subtracts this from the excess of temperature. The columns `size_A_Mb` and `size_B_Mb` of
`s10f_a` show how far apart the samples are in each row.
""")

code(r"""
display(s10f_a[['row', 'families', 'median', 'ogt_A', 'ogt_B', 'size_A_Mb', 'size_B_Mb']].round(2).head(4))
r = s10f_a.iloc[0]
print('all genomes: thermophile samples %.2f Mb, mesophile samples %.2f Mb on average; mean growth temperatures %.1f and %.1f %s (SI text: 63 and 35)'
      % (r.size_A_Mb, r.size_B_Mb, r.ogt_A, r.ogt_B, DEG))
""")

md(r"""
*How much of the lower column entropy of thermophiles is composition?* The tables of `analyze_x2.py` hold the
permutation control of Methods, "Counts": the residues of every sampled sequence are permuted among its own aligned
positions, which keeps the composition of each sequence and destroys the columns. What is left of the difference in
column entropy is due to composition. SI section S2 ("Composition") quotes for predicted temperatures and the same
phyla at $n=8$: thermophile columns have 11.1 bits less entropy (10.1 to 12.2, 729 families), and after the
permutation 0.6 bits (0.5 to 0.8). We did not find a table with 729 families in `results/counts`. The nearest one is the first row of panel a,
`cross/res_tm_all.tsv` (732 families, thermophiles against mesophiles on all genomes). It reproduces the entropy
difference but gives a somewhat larger value after the permutation, so we print its numbers next to those of the SI
and do not assert equality.
""")

code(r"""
t = s10f_fam[(s10f_fam.panel == 'a') & (s10f_fam.row == 'all genomes')].copy()
t['entropy_diff'] = (t.H_meso - t.H_hot) * t.L                    # bits per domain less column entropy in thermophiles
t['entropy_diff_permuted'] = (t.Hs_meso - t.Hs_hot) * t.L         # the same after the permutation
rng = np.random.default_rng(1)
for label, col, si in (('columns as they are', 'entropy_diff', '11.1 (10.1 to 12.2)'), ('residues permuted', 'entropy_diff_permuted', '0.6 (0.5 to 0.8)')):
    m, lo, hi = s10f_median_ci(t[col].values, rng)
    print('%-20s median entropy difference %.2f bits (%.2f to %.2f), %d families   | SI text, 729 families: %s' % (label, m, lo, hi, len(t), si))
print('share of the entropy difference that survives the permutation: %.0f%%' % (100 * t.entropy_diff_permuted.median() / t.entropy_diff.median()))
""")
