md(r"""
### Fig. 3. The excess and the rate of lineages

*Main text: Results, "The excess at equal lineage rate"; Materials and Methods, "Rate and stationary profiles".
SI Appendix: section S3, "Rate of evolution and stationary information" (SI Tables S3 and S4), and section S6, "The
rate of evolution of thermophiles".*

**What it shows.** Every row compares two classes of genomes on the same alignments, by the counts (Eq. 5, squares)
and by the fit with free branch lengths (Eq. 6, circles). The upper rows compare thermophiles of at least 60 °C with
mesophiles: drawn from the same phyla, drawn along the dated tree, and drawn from the same band of the rate of
marker proteins. The lower rows compare classes that do not differ in growth temperature: two samples of mesophiles,
slow against fast mesophiles, and large against small genomes.

**How to read it.** The question is how much of the excess comes with the slow evolution of thermophile lineages.
Among mesophiles the slow quarter of lineages carries more information than the fast quarter also by the fit with
free branch lengths, while large and small genomes do not differ. When thermophiles and mesophiles are drawn from the
same band of the marker rate, the excess is smaller than in the pooled design and stays above zero. The text
concludes from these rows that up to about half of the excess of the pooled class may come with the slow evolution
of thermophile lineages.

**The two estimators.** Both measure the stationary information of one class of genomes in one family, i.e. how far
the distribution of residues at the sites, $\psi_i(a)$, is from the amino acid composition of the class.

*Counts (Eq. 5).* The $n$ sequences of the class are treated as $n$ independent draws from $\psi$, and the residues
of each of the $L$ columns are counted:

$$\mathcal{D}_{\mathrm{sites}}=\sum_{i=1}^{L}\sum_a\hat\psi_i(a)\log_2\frac{\hat\psi_i(a)}{\varphi(a)},$$

with $\hat\psi_i(a)$ the frequency of residue $a$ in column $i$ and $\varphi$ the composition of the class. Sequences
are not independent draws, however: they share ancestors. Sequences of a class can be more alike either because fewer
sequences are allowed (a larger $\mathcal{D}$) or because fewer substitutions separate them, so that the counts
overestimate the excess if thermophile lineages evolve slowly.

*Free branch lengths (Eq. 6).* To separate the two, a substitution model with its own stationary site profiles is
fitted to every family and class. A column draws one of 64 amino acid profiles $P_k$ (the bank, fitted once to all
alignments) with weights $w_{ck}$ that are free in each class $c$, and evolves along the tree of the sampled genomes.
The topology is that of GTDB and every branch length of each class is free, so that no clock is assumed. The
stationary information of the class is

$$\mathcal{D}_c=L\sum_k w_{ck}\,D_{\mathrm{KL}}(P_k\,\|\,\varphi_c),$$

in bits, with $\varphi_c$ the composition of the class sample of the family. A slower rate shortens the branches and
leaves $\psi$ unchanged, while a profile that allows few residues makes them recur on separate branches of the tree.
The fits are IQ-TREE runs (LG+BANK+G4) on the cluster; they are stored, and the notebook starts from their output.

**Why the rate of lineages matters.** Slowly evolving lineages could carry more site-wise information whatever their
growth temperature, and a fit without a clock could attribute part of a difference in rate to the profiles. The rows
of the figure test this. The relative rate of a lineage is $\log_2$ of the path length in the GTDB marker tree from
its genome to the last common ancestor of its phylum, over the median of the phylum. Slow and fast mesophiles are the
lower and upper quarter of this rate, and in the rows "same rate" both classes are drawn from one band of it (middle,
$-0.1$ to 0.15; fast, at least 0.15).

**Script and inputs.** `code/figures/fig3_pnas.py` (with `ratefit_pool.py` for the bootstrap) reads
`results/ratefit/out2_deigo/`: one directory per design and draw of genomes, with tables written by
`code/pipeline/07_ratefit/axis.py` with IQ-TREE 2.3.6 on the cluster. We do here what the script does, step by step.
The first cell lists the seven rows of the figure and the run directories behind each.
""")

code(r"""
provenance('fig:rate')

# the seven comparisons of Fig. 3: tag, label of the row, group, prefix of the run directories, draws (seeds of the
# sampling of genomes), colour, and whether the marker is filled (filled: as drawn; open: matched by rate)
f3_design = pd.DataFrame([
    ('main',       'same phyla',              'thermophiles vs. mesophiles', 'axisR_s', ['7101', '8101', '9101'],             EXC,   True),
    ('dated',      'same phyla, dated tree',  'thermophiles vs. mesophiles', 'axis_s',  ['7001', '8001', '9001'],             EXC,   True),
    ('mid',        'same rate, middle band',  'thermophiles vs. mesophiles', 'axisR_s', ['7401_rmid_o4', '8401_rmid_o4'],     EXC,   False),
    ('fast',       'same rate, fast band',    'thermophiles vs. mesophiles', 'axisR_s', ['7401_rfast_o4', '8401_rfast_o4'],   EXC,   False),
    ('mm',         'two samples',             'mesophiles vs. mesophiles',   'axisR_s', ['7201_mm', '8201_mm'],               NULL,  True),
    ('slowfast',   'slow vs. fast lineages',  'mesophiles vs. mesophiles',   'axisR_s', ['7301_sf', '8301_sf'],               OTHER, True),
    ('largesmall', 'large vs. small genomes', 'mesophiles vs. mesophiles',   'axisR_s', ['7601_ls', '8601_ls'],               OTHER, True)],
    columns=['row', 'label', 'group', 'prefix', 'draws', 'colour', 'filled'])
display(f3_design.style.hide(axis='index'))
""")

md(r"""
**Step 1. Load the fits: one row per comparison, family and draw.** Every run directory holds files `part_*.tsv`,
written by the array jobs of the cluster. In each row of these tables the suffix `_t` is the first class of the
comparison and `_m` the second (thermophiles and mesophiles in the upper rows of the figure; in the controls sample 1
and sample 2, slow and fast, large and small). The columns we need are `counts_t`, `counts_m` (Eq. 5, bits per
domain), `iqfree_D_t`, `iqfree_D_m` (Eq. 6 from the IQ-TREE fit with free branch lengths) and `iqfree_len_t`,
`iqfree_len_m` (the sum of the fitted branch lengths, substitutions per site). `n` is the number of genomes per class,
`nphyla` the number of phyla, `L` the number of columns, and `tsub_*` the length of the same tree in the branch
lengths of the GTDB marker proteins.
""")

code(r"""
def f3_load(prefix, draws):
    # all part files of the draws of one comparison (empty files are jobs without a family)
    files = [f for s in draws for f in sorted(glob.glob('results/ratefit/out2_deigo/%s%s/part_*.tsv' % (prefix, s))) if os.path.getsize(f) > 0]
    return pd.concat([pd.read_csv(f, sep='\t') for f in files], ignore_index=True)

f3_raw = pd.concat([f3_load(r.prefix, r.draws).assign(row=r.row) for r in f3_design.itertuples()], ignore_index=True)
print('rows (comparison x family x draw): %d' % len(f3_raw))
display(f3_raw.groupby('row', sort=False).agg(family_draws=('cog', 'size'), families=('cog', 'nunique'), draws=('seed', 'nunique'),
                                              genomes_per_class=('n', 'mean'), columns=('L', 'mean')).round(1))
display(f3_raw[['row', 'cog', 'seed', 'n', 'nphyla', 'L', 'counts_t', 'counts_m', 'iqfree_D_t', 'iqfree_D_m', 'iqfree_len_t', 'iqfree_len_m']].head(4))
""")

md(r"""
**Step 2. The difference between the two classes, per family and draw.** For both estimators we take the first class
minus the second, in bits per domain. Single families are poorly determined: between two draws of genomes the
difference of a family changes with a standard deviation of 23 to 25 bits with free branch lengths (SI section S3,
"Draws"). The cell shows this for one family.
""")

code(r"""
f3_raw['d_counts'] = f3_raw.counts_t - f3_raw.counts_m            # Eq. 5, class 1 minus class 2
f3_raw['d_free'] = f3_raw.iqfree_D_t - f3_raw.iqfree_D_m          # Eq. 6, class 1 minus class 2
print('one family in the three draws of the row "same phyla":')
display(f3_raw[(f3_raw.row == 'main') & (f3_raw.cog == 'COG0081')][['cog', 'seed', 'n', 'L', 'd_counts', 'd_free']])
""")

md(r"""
**Step 3. Every family averaged over its draws.** This gives one row per comparison and family. A family need not be
present in every draw, and a draw in which the IQ-TREE fit is missing (not finite) is left out of the mean of
`d_free`.
""")

code(r"""
f3_fam = f3_raw.groupby(['row', 'cog'])[['d_counts', 'd_free']].mean()                  # mean over draws, missing values skipped
f3_fam['draws'] = f3_raw.groupby(['row', 'cog']).size()
f3_fam = f3_fam.reset_index()
print('rows (comparison x family): %d' % len(f3_fam))
display(f3_fam.head(4))
""")

md(r"""
**Step 4. Mean over families with a bootstrap interval over families.** The families of a comparison are resampled
with replacement 2,000 times, and the interval is the 2.5th to 97.5th percentile of the resampled means (`mean_ci` of
the setup cell, which is `mci` of `ratefit_pool.py`; the same seed as the script, so that the numbers agree to the
last digit). The result, `f3_tidy`, has one row per plotted point.
""")

code(r"""
f3_rows = []
for r in f3_design.itertuples():
    fam = f3_fam[f3_fam.row == r.row]
    for estimator, col in (('counts', 'd_counts'), ('free branch lengths', 'd_free')):
        m, lo, hi = mean_ci(fam[col], B=2000, seed=1)
        f3_rows.append(dict(row=r.row, label=r.label, group=r.group, estimator=estimator, mean=m, lo=lo, hi=hi,
                            families=len(fam), families_with_fit=int(np.isfinite(fam[col]).sum()), colour=r.colour, filled=r.filled))
f3_tidy = pd.DataFrame(f3_rows)
display(f3_tidy.drop(columns=['colour']).round(2).style.hide(axis='index').format(precision=2))
""")

md(r"""
**Step 5. The figure**, drawn from `f3_tidy` at the size of the paper (one column, 8.7 by 6.9 cm). Purple:
thermophiles against mesophiles (open markers: matched by rate). Grey: the control of two samples of mesophiles. Aqua:
contrasts along another property of genomes. Squares, pale: counts. Circles: free branch lengths.
""")

code(r"""
with plt.rc_context({'font.size': 7}):            # text of the paper figures is 7 pt
    fig, a = plt.subplots(figsize=(W1, 6.9 / 2.54))
    fig.subplots_adjust(left=0.375, right=0.985, top=0.985, bottom=0.135)
    f3_y = {}; y = 0.0
    for group, G_ in f3_tidy.groupby('group', sort=False):
        # heading of the group, then one line per comparison
        y += 0.25
        a.text(-0.60, y, group, transform=a.get_yaxis_transform(), color=EXC if group.startswith('thermo') else INK2, va='center', ha='left')
        y += 1.0
        for row, R in G_.groupby('row', sort=False):
            for p in R.itertuples():
                is_counts = p.estimator == 'counts'
                e = pts(a, y, p.mean, p.lo, p.hi, col=p.colour, marker='s' if is_counts else 'o', horiz=True,
                        ms=3.4 if is_counts else 4.4, filled=p.filled, z=3 if is_counts else 4)
                if is_counts:                                      # the counts are drawn pale
                    for art in [e.lines[0]] + list(e.lines[2]): art.set_alpha(0.42)
            f3_y[row] = (y, R.label.iloc[0]); y += 1.0
    f3_top = f3_tidy[f3_tidy.row == 'main'].set_index('estimator')['mean']
    a.text(f3_top['free branch lengths'], f3_y['main'][0] - 0.42, 'free branch lengths', color=EXC, ha='center', va='bottom')
    a.text(f3_top['counts'], f3_y['main'][0] - 0.42, 'counts', color=EXC, alpha=0.6, ha='center', va='bottom')
    a.set_yticks([v[0] for v in f3_y.values()]); a.set_yticklabels([v[1] for v in f3_y.values()]); a.tick_params(axis='y', length=0, pad=2)
    for t in a.get_yticklabels(): t.set_color(INK)
    a.set_ylim(y - 0.45, -0.2); zero(a, True); grid(a, 'x'); a.spines['left'].set_visible(False)
    a.set_xlim(-3.6, 17.6); a.set_xticks([0, 5, 10, 15]); a.set_xlabel('excess information ' + DDp)
plt.show()
""")

md(r"""
**Step 6. Check against the stored printout.** `results/analysis/fig3_pnas.txt` is what the script printed when the
figure of the paper was made: mean, interval and number of families of every point. The numbers are printed with two
decimals, so we ask for agreement within 0.005 bits. The number of families that the script prints is the number of
families of the comparison; for the control of two samples, two of the 674 families have no fit with free branch
lengths in any draw (column `families_with_fit` above), which is why the caption of the figure says "674 families,
672 with free branch lengths".
""")

code(r"""
f3_stored = pd.DataFrame([(m.group(1), m.group(2), float(m.group(3)), float(m.group(4)), float(m.group(5)), int(m.group(6)))
                          for m in re.finditer(r'(\w+)\s+(counts|iqfree)\s+([-+.\d]+) \(\s*([-+.\d]+) to\s+([-+.\d]+)\)\s+(\d+) families', open('results/analysis/fig3_pnas.txt').read())],
                         columns=['row', 'key', 'mean_stored', 'lo_stored', 'hi_stored', 'families_stored'])
f3_stored['estimator'] = f3_stored.key.map({'counts': 'counts', 'iqfree': 'free branch lengths'})
f3_cmp = f3_tidy.merge(f3_stored, on=['row', 'estimator'])
assert len(f3_cmp) == len(f3_tidy) == len(f3_stored) == 14
display(f3_cmp[['row', 'estimator', 'mean', 'mean_stored', 'lo', 'lo_stored', 'hi', 'hi_stored', 'families', 'families_stored']]
        .style.hide(axis='index').format(precision=2))
assert np.allclose(f3_cmp[['mean', 'lo', 'hi']].values, f3_cmp[['mean_stored', 'lo_stored', 'hi_stored']].values, atol=0.00501)
assert (f3_cmp.families == f3_cmp.families_stored).all()
print('all 14 points agree with results/analysis/fig3_pnas.txt within 0.005 bits; numbers of families identical')
""")

md(r"""
These are the numbers of the paragraph "The excess at equal lineage rate": 7.9 bits (6.3 to 9.6) in the pooled
design, 8.6 bits with genomes drawn along the dated tree, 4.6 and 5.7 bits in the two bands of rate, 6.7 bits for
slow against fast mesophiles and $-0.05$ bits for large against small genomes.

**Data frames in memory:** `f3_raw` (one row per comparison, family and draw, with every column of the fits),
`f3_fam` (one row per comparison and family: the two differences averaged over draws), `f3_tidy` (one row per plotted
point). A question one can now ask: by how much do the two classes of each row differ in rate? The next cell takes,
for every row of the figure, the ratio of the tree lengths of the two classes, for the free branch lengths of the
family itself and for the marker proteins on the same tree of genomes (geometric mean over families, each family
averaged over its draws). The slow and fast mesophiles differ most in the marker proteins (the trees of the slow
lineages are about 0.68 times as long), while their free trees are almost equally long (0.97; SI section S3, "Slow
and fast mesophiles"). In the rows "same rate" the two classes are closer in the marker rate than in the row "same
phyla", as intended.
""")

code(r"""
# log ratio of the tree lengths of the two classes, per family and draw; then mean over draws, then over families
f3_raw['l_free'] = np.log(f3_raw.iqfree_len_t / f3_raw.iqfree_len_m)       # free branch lengths of the family
f3_raw['l_markers'] = np.log(f3_raw.tsub_t / f3_raw.tsub_m)               # GTDB marker proteins, same genomes
f3_len = np.exp(f3_raw.groupby(['row', 'cog'])[['l_free', 'l_markers']].mean().groupby('row').mean())
f3_len = f3_len.loc[f3_design.row].rename(columns={'l_free': 'tree length ratio, free', 'l_markers': 'tree length ratio, markers'})
f3_len['excess, free (bits)'] = f3_tidy[f3_tidy.estimator == 'free branch lengths'].set_index('row')['mean']
display(f3_len.round(2))
""")
