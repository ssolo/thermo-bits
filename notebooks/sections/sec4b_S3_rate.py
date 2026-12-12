md(r"""
### SI section S3. Rate of evolution and stationary information

#### SI Fig. S3. All estimators

*SI Appendix: section S3, "Rate of evolution and stationary information", with SI Tables S2 (simulations) and S4
(estimators on the three designs). Main text: Results, "The excess at equal lineage rate"; Materials and Methods,
"Rate and stationary profiles".*

**What it shows.** Panel A: simulations in which the truth is known. Alignments are simulated along the trees of the
sampled genomes with a rate difference between the classes alone (thermophiles at 0.7 times the mesophile rate, the
same profiles), with a difference in profiles alone, and with both; the panel shows, for three estimators, the fitted
difference between the classes minus the difference realized in the simulated columns. Panel B: every estimator of
the paper on the samples of genomes of the main design, of the dated-tree design and of the control with two samples
of mesophiles.

**How to read it.** In panel A an estimator that separates rate from stationary information stays at zero in every
row. The counts and the model with one shared rate attribute a rate difference to the stationary information (by 10
to 20 bits), the model with one rate per class does not (within a few bits). In panel B the estimators that allow
for a rate difference (a rate per class, marker branch lengths, free branch lengths) give 5 to 11 bits where the
counts give 15, and all of them give zero for two samples of mesophiles.

**The model (SI Eqs. S1 and S2).** A column of the alignment draws one of 64 amino acid profiles $P_k$ (the bank,
fitted once) with a weight $w_{ck}$ that is free in each class $c$, and one of four gamma rate categories $r_g$ with
shape $\alpha$ shared by the classes. It then evolves along the tree of the sampled genomes with the rate matrix

$$q_{ab}=\mu_c\,r_g\,s_{ab}\,P_k(b)/c_0\qquad(a\neq b),$$

where $s_{ab}$ are the LG exchangeabilities, $\mu_c$ is the rate of the class and
$c_0=\sum_{a\neq b}\bar P(a)\,s_{ab}\,\bar P(b)$ is one constant for all profiles ($\bar P$ the mean profile), so that
the rate matrix is not normalized per profile. The stationary distribution of the column is $P_k$, whatever the rate.
The stationary information of the class is read from the fitted weights,

$$\mathcal{D}_c=L\sum_k w_{ck}\,D_{\mathrm{KL}}(P_k\,\|\,\varphi_c),$$

with $L$ the number of columns and $\varphi_c$ the amino acid composition of the class sample of the family (one
pseudocount per amino acid). The fit alternates six rounds of EM for the weights with one-dimensional searches for
$\log\mu_c$ and $\log\alpha$.

**The estimators of the figure.**

- *counts* (Eq. 5): the residues of each column are counted as if the sequences were independent draws from the
  stationary distribution; no tree.
- *one shared rate*: the model above with $\mu_{\mathrm{t}}=\mu_{\mathrm{m}}$.
- *rate per class*: the model above with $\mu_{\mathrm{t}}$ and $\mu_{\mathrm{m}}$ free, on a tree whose branch
  lengths are fixed: the GTDB tree in relative evolutionary divergence (RED), the dated tree, or (*marker branch
  lengths*) the branch lengths of the GTDB marker proteins.
- *IQ-TREE* (2.3.6, LG+BANK+G4): the same profiles in an independent implementation, fitted to each class on the RED
  tree or the dated tree scaled by one factor, and with *free branch lengths* on the GTDB topology (Eq. 6, the
  estimator of the main text). IQ-TREE normalizes the rate matrix of each profile.

How can rate and profiles be told apart at all? With a lower rate the residues of a column are shared by descent,
inside clades, while with a sharper profile the few residues that are allowed recur on separate branches of the tree.

**Script and inputs.** `code/figures/figS_rate.py` reads the fits of the simulated alignments
(`results/ratefit/out2_sims_fits/sim_*`, written by `code/pipeline/07_ratefit/rf2.py`) and the fits of the real
samples (`results/ratefit/out2_pooled/`, written by `axis.py`). All of these are pipeline runs and are stored; the
notebook starts from their per-family tables and redoes everything after them.
""")

code(r"""
provenance('fig:allest')
""")

md(r"""
##### Panel A: simulations

**Step A1. Load the fits of the simulated alignments: one row per setting, family and scenario.** There are four
settings (the tree and what the simulation violates) and three scenarios (`mode`: what differs between the classes).
The columns: `real_D_t`, `real_D_m` are the stationary information realized in the simulated columns of each class
(the truth, from the profiles that the columns were in fact drawn from); `D_t`, `D_m` the fit with a rate per class;
`D0_t`, `D0_m` the fit with one shared rate; `counts_t`, `counts_m` the counts; `mu_t`, `mu_m` the fitted rates and
`true_mu_t`, `true_mu_m` the simulated ones. All informations are in bits per domain.
""")

code(r"""
def s3_parts(directory):
    # the tables of one run: one file per array job of the pipeline; empty files are skipped
    files = [f for f in sorted(glob.glob(os.path.join(directory, 'part_*.tsv'))) if os.path.getsize(f) > 0]
    return pd.concat([pd.read_csv(f, sep='\t') for f in files], ignore_index=True)

s3_settings = [('sim_LG_RED', 'RED'), ('sim_LG_RED_clock03', 'RED, relaxed clock'),
               ('sim_LG_RED_offbank50', 'RED, profiles off the bank'), ('sim_LG_CHRONO', 'dated tree')]
s3_scenarios = [('sim_rate', 'rate'), ('sim_profile', 'profiles'), ('sim_both', 'both')]
s3_sim = pd.concat([s3_parts('results/ratefit/out2_sims_fits/' + run).assign(run=run, setting=lab) for run, lab in s3_settings], ignore_index=True)
s3_sim['scenario'] = s3_sim['mode'].map(dict(s3_scenarios))
print('rows (setting x family x scenario): %d' % len(s3_sim))
s3_sim['true_ratio'] = s3_sim.true_mu_t / s3_sim.true_mu_m           # simulated rate of thermophiles over that of mesophiles
display(s3_sim.groupby(['setting', 'scenario'], sort=False).agg(families=('cog', 'nunique'), simulated_rate_ratio=('true_ratio', 'mean')).round(2))
display(s3_sim[['setting', 'scenario', 'cog', 'n', 'L', 'true_mu_t', 'true_mu_m', 'mu_t', 'mu_m', 'real_D_t', 'real_D_m', 'D_t', 'D_m', 'D0_t', 'D0_m', 'counts_t', 'counts_m']].head(4))
""")

md(r"""
In the relaxed-clock setting every branch has its own rate (lognormal, standard deviation 0.3), and in the setting
"profiles off the bank" the columns are simulated with profiles drawn around those of the bank (Dirichlet with
concentration 50), so that the fitted model is misspecified in both.

**Step A2. Per family: the difference between the classes, and its error.** For the truth and for each estimator we
take thermophiles minus mesophiles; the error of an estimator in a family is its difference minus the realized one.
""")

code(r"""
s3_sim['d_real'] = s3_sim.real_D_t - s3_sim.real_D_m                 # realized in the simulated columns
s3_sim['d_rate'] = s3_sim.D_t - s3_sim.D_m                           # rate per class
s3_sim['d_one'] = s3_sim.D0_t - s3_sim.D0_m                          # one shared rate
s3_sim['d_counts'] = s3_sim.counts_t - s3_sim.counts_m               # counts
for k in ('rate', 'one', 'counts'):
    s3_sim['err_' + k] = s3_sim['d_' + k] - s3_sim.d_real
display(s3_sim[['setting', 'scenario', 'cog', 'd_real', 'd_rate', 'd_one', 'd_counts', 'err_rate', 'err_one', 'err_counts']].head(4).round(2))
""")

md(r"""
**Step A3. Mean over families with a bootstrap interval** (families resampled 2,000 times, seed 1, as in the script).
`s3_A` has one row per plotted point: 4 settings x 3 scenarios x 3 estimators.
""")

code(r"""
s3_est = [('counts', 'err_counts', 's', NULL), ('one shared rate', 'err_one', 'D', NULL), ('rate per class', 'err_rate', 'o', EXC)]
s3_rows = []
for run, setting in s3_settings:
    for mode, scenario in s3_scenarios:
        q = s3_sim[(s3_sim.run == run) & (s3_sim['mode'] == mode)]
        for est, col, marker, colour in s3_est:
            m, lo, hi = mean_ci(q[col], B=2000, seed=1)
            s3_rows.append(dict(setting=setting, scenario=scenario, estimator=est, mean=m, lo=lo, hi=hi, families=len(q), marker=marker, colour=colour))
s3_A = pd.DataFrame(s3_rows)
display(s3_A.pivot_table(index=['setting', 'scenario'], columns='estimator', values='mean', sort=False).round(2))
""")

md(r"""
##### Panel B: the estimators on the three designs

**Step B1. Load the fits of the real samples: one row per design, family and draw.** The three designs are the main
design (thermophiles of at least 60 °C and mesophiles from the same phyla, three draws), the dated-tree design (the
same, with genomes that are in the dated tree, three draws) and the control (two samples of mesophiles, two draws).
The tables of `axis.py` hold every estimator for the same samples. The prefix of a column says which: `counts`;
`red`, `chr`, `sub` for our model with a rate per class on RED, on the dated tree and on the marker branch lengths;
`iqred`, `iqchr`, `iqfree` for IQ-TREE on RED, on the dated tree and with free branch lengths. `<prefix>_D_t` and
`<prefix>_D_m` are the stationary informations of the two classes, `<prefix>_mu_t`, `<prefix>_mu_m` the rates.
The dated tree is used only in the dated-tree design.
""")

code(r"""
s3_designs = [('main', 'Main design', 'axisR_s', ['7101', '8101', '9101']),
              ('dated', 'Dated-tree design', 'axis_s', ['7001', '8001', '9001']),
              ('mm', 'Mesophiles against mesophiles', 'axisR_s', ['7201_mm', '8201_mm'])]
s3_data = pd.concat([s3_parts('results/ratefit/out2_pooled/%s%s' % (prefix, s)).assign(design=tag)
                     for tag, title, prefix, draws in s3_designs for s in draws], ignore_index=True)
print('rows (design x family x draw): %d' % len(s3_data))
display(s3_data[['design', 'cog', 'seed', 'n', 'L', 'counts_t', 'counts_m', 'red_mu_t', 'red_mu_m', 'red_D_t', 'red_D_m', 'iqfree_D_t', 'iqfree_D_m']].head(4))
""")

md(r"""
**Step B2. The difference between the classes per family and draw, for every estimator; then the mean over the draws
of a family.**
""")

code(r"""
s3_keys = ['counts', 'chr', 'red', 'sub', 'iqchr', 'iqred', 'iqfree']
for k in s3_keys:
    s3_data['d_' + k] = (s3_data.counts_t - s3_data.counts_m) if k == 'counts' else (s3_data[k + '_D_t'] - s3_data[k + '_D_m'])
s3_fam = s3_data.groupby(['design', 'cog'])[['d_' + k for k in s3_keys]].mean().reset_index()      # mean over draws
print('rows (design x family): %d' % len(s3_fam))
display(s3_fam.head(4).round(2))
""")

md(r"""
The last row of the panel is a second control, for the dated tree: our model with a rate per class on the dated tree,
fitted to two samples of mesophiles drawn as in the dated-tree design (three draws; runs `fit_LG_CHRONO_mm_sym*` of
`rf2.py`, where the columns are `D_t`, `D_m` as in the simulations).
""")

code(r"""
s3_ctrl = pd.concat([s3_parts('results/ratefit/out2_sims_fits/' + run).assign(draw=i) for i, run in enumerate(rp.RUNS['chr_ctrl'])], ignore_index=True)
s3_ctrl['d_chr'] = s3_ctrl.D_t - s3_ctrl.D_m
s3_ctrl_fam = s3_ctrl.groupby('cog')['d_chr'].mean().reset_index()                                   # mean over draws
print('runs: %s' % ', '.join(rp.RUNS['chr_ctrl']))
print('rows (family x draw): %d; families: %d' % (len(s3_ctrl), len(s3_ctrl_fam)))
""")

md(r"""
**Step B3. Mean over families with a bootstrap interval** (2,000 resamples of the families, seed 1). `s3_B` has one
row per plotted point, in the order of the panel.
""")

code(r"""
s3_names = {'counts': 'counts', 'red': 'rate per class, RED', 'iqred': 'rate per class, RED (IQ-TREE)',
            'chr': 'rate per class, dated tree', 'iqchr': 'rate per class, dated tree (IQ-TREE)',
            'sub': 'marker branch lengths', 'iqfree': 'free branch lengths (IQ-TREE)'}
s3_order = {'main': ['counts', 'red', 'iqred', 'sub', 'iqfree'],
            'dated': ['counts', 'chr', 'iqchr', 'red', 'iqred', 'sub', 'iqfree'],
            'mm': ['counts', 'red', 'iqred', 'sub', 'iqfree']}
s3_rows = []
for tag, title, prefix, draws in s3_designs:
    fam = s3_fam[s3_fam.design == tag]
    for k in s3_order[tag]:
        m, lo, hi = mean_ci(fam['d_' + k], B=2000, seed=1)
        s3_rows.append(dict(design=tag, title=title, key=k, estimator=s3_names[k], mean=m, lo=lo, hi=hi,
                            families=int(np.isfinite(fam['d_' + k]).sum()), marker='s' if k == 'counts' else '^' if k.startswith('iq') else 'o',
                            colour=NULL if tag == 'mm' else EXC))
m, lo, hi = mean_ci(s3_ctrl_fam.d_chr, B=2000, seed=1)
s3_rows.append(dict(design='mm', title='Mesophiles against mesophiles', key='chr_ctrl', estimator='rate per class, dated tree (dated-tree design)',
                    mean=m, lo=lo, hi=hi, families=len(s3_ctrl_fam), marker='o', colour=NULL))
s3_B = pd.DataFrame(s3_rows)
display(s3_B.drop(columns=['title', 'marker', 'colour']).style.hide(axis='index').format(precision=2))
""")

md(r"""
**The figure**, drawn from `s3_A` and `s3_B` at the size of the paper (18 by 10.2 cm). Panel A: grey squares, counts;
grey diamonds, one shared rate; purple circles, a rate per class. Panel B: squares, counts; circles, our model;
triangles, IQ-TREE; purple, thermophiles against mesophiles; grey, mesophiles against mesophiles.
""")

code(r"""
# the SI figures use the style of code/figures/figstyle.py
s3_rc = {'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
         'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2, 'xtick.major.size': 3, 'ytick.major.size': 3,
         'legend.fontsize': 7, 'legend.frameon': False, 'legend.handlelength': 1.5, 'legend.borderaxespad': 0.0, 'legend.labelspacing': 0.28}

def s3_panel_A(a):
    y = 0.0; ticks = []
    for setting, S_ in s3_A.groupby('setting', sort=False):
        for scenario, R in S_.groupby('scenario', sort=False):
            for k, p in enumerate(R.itertuples()):               # the three estimators, one above the other
                pts(a, y + 0.24 * (k - 1), p.mean, p.lo, p.hi, col=p.colour, marker=p.marker, horiz=True, ms=2.8 if p.marker == 'D' else 3.2)
            ticks.append((y, '%s: %s' % (setting, scenario))); y += 1
        y += 0.35
    a.set_yticks([t[0] for t in ticks]); a.set_yticklabels([t[1] for t in ticks], fontsize=6.5); a.tick_params(axis='y', length=0)
    a.set_ylim(y - 0.5, -0.8); zero(a, True); grid(a, 'x')
    a.set_xlabel(r'fitted minus realized $\Delta\mathcal{D}$ (bits per domain)')
    handles = [plt.Line2D([], [], marker=mk, ls='', color=c, ms=ms, label=lab)
               for mk, c, ms, lab in (('s', NULL, 3.2, 'counts'), ('D', NULL, 2.8, 'one shared rate'), ('o', EXC, 3.2, 'rate per class'))]
    a.legend(handles=handles, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=6.5, handletextpad=0.2, columnspacing=0.7)

def s3_panel_B(a):
    y = 0.0; ticks = []
    for title, R in s3_B.groupby('title', sort=False):
        a.text(-0.02, y, title, fontsize=6.5, fontweight='bold', color=INK, va='center', ha='right', transform=a.get_yaxis_transform()); y += 1
        for p in R.itertuples():
            pts(a, y, p.mean, p.lo, p.hi, col=p.colour, marker=p.marker, horiz=True, ms=3.4)
            ticks.append((y, p.estimator)); y += 1
        y += 0.4
    y -= 0.4
    a.set_yticks([t[0] for t in ticks]); a.set_yticklabels([t[1] for t in ticks], fontsize=6.5); a.tick_params(axis='y', length=0)
    a.set_ylim(y - 0.6, -0.8); a.set_xlim(-3, 18); a.set_xticks([0, 4, 8, 12, 16]); zero(a, True); grid(a, 'x')
    a.set_xlabel(r'$\Delta\mathcal{D}$, thermophiles minus mesophiles' + '\n' + '(bits per domain)', fontsize=6.8)
""")

code(r"""
with plt.rc_context(s3_rc):
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 4.0), gridspec_kw={'width_ratios': [1, 1.25]})
    s3_panel_A(ax[0]); s3_panel_B(ax[1])
    fig.tight_layout(rect=(0, 0, 1, 0.95), w_pad=2.2)
    fig.canvas.draw()
    for a, letter in zip(ax, 'AB'):                                 # panel letters at the left edge of the labels
        bb = a.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
        fig.text(max(bb.x0, 0.004), a.get_position().y1 + 0.012, letter, fontsize=10, color=INK, va='bottom', ha='left')
    plt.show()
""")

md(r"""
**Check of panel A against SI Table S2.** The script of the figure prints nothing (`results/analysis/figS_rate.txt`
is empty), so there is no stored printout of the plotted values. What is stored is in the paper: SI Table S2 gives,
for the same twelve rows, the mean over families of the realized difference and of the three fitted differences, with
one decimal, and the slope of the fitted on the realized difference across families for the fit with a rate per
class. We recompute these from `s3_sim` and compare with the table of the SI (values copied below). A mean
printed with one decimal can be off by 0.05, hence the tolerance; the slopes have two decimals.
""")

code(r"""
# SI Table S2 of the paper: realized, rate per class, one rate, counts, slope
s3_S2 = pd.DataFrame([
    ('RED', 'rate', 2.8, 4.1, 14.1, 20.5, 0.91), ('RED', 'profiles', -1.6, -3.8, -3.9, 1.0, 0.92), ('RED', 'both', 2.5, 5.5, 16.1, 23.6, 0.89),
    ('RED, relaxed clock', 'rate', 1.4, 2.4, 13.1, 21.2, 0.97), ('RED, relaxed clock', 'profiles', 1.5, 1.1, 0.6, 0.6, 0.94),
    ('RED, relaxed clock', 'both', 0.7, 3.1, 13.3, 21.2, 0.92),
    ('RED, profiles off the bank', 'rate', 2.3, 1.7, 12.7, 20.3, 0.81), ('RED, profiles off the bank', 'profiles', 1.2, 2.2, 1.6, 2.8, 0.88),
    ('RED, profiles off the bank', 'both', -0.5, 3.0, 13.1, 18.6, 0.93),
    ('dated tree', 'rate', 1.1, 5.0, 13.6, 16.5, 0.94), ('dated tree', 'profiles', 8.5, 6.6, 7.5, 5.4, 0.91), ('dated tree', 'both', 10.9, 11.5, 20.0, 20.1, 0.91)],
    columns=['setting', 'scenario', 'realized', 'rate per class', 'one rate', 'counts', 'slope']).set_index(['setting', 'scenario'])

s3_g = s3_sim.groupby(['setting', 'scenario'], sort=False)
s3_means = s3_g[['d_real', 'd_rate', 'd_one', 'd_counts']].mean()
s3_means.columns = ['realized', 'rate per class', 'one rate', 'counts']
s3_means['slope'] = [np.polyfit(q.d_real, q.d_rate, 1)[0] for _, q in s3_g]        # fitted on realized, across families
s3_means['families'] = s3_g.size()
display(pd.concat({'recomputed': s3_means.drop(columns='families').round(2), 'SI Table S2': s3_S2}, axis=1))
assert np.allclose(s3_means[['realized', 'rate per class', 'one rate', 'counts']].values, s3_S2[['realized', 'rate per class', 'one rate', 'counts']].values, atol=0.0501)
assert np.allclose(s3_means['slope'].values, s3_S2['slope'].values, atol=0.00501)
assert (s3_means.families.values == np.array([108] * 9 + [114] * 3)).all()
# the plotted means are the mean errors, i.e. fitted minus realized of the table
s3_wide = s3_A.pivot_table(index=['setting', 'scenario'], columns='estimator', values='mean', sort=False)
assert np.allclose(s3_wide['rate per class'].values, (s3_means['rate per class'] - s3_means['realized']).values, atol=1e-9)
print('means agree with SI Table S2 within 0.05 bits, slopes within 0.005; 108 families on RED, 114 on the dated tree')
""")

md(r"""
These are the numbers behind the sentence of the SI that the counts exceed the realized difference by 15 to 20 bits
and the model with one rate by 10 to 13 bits when the classes differ in rate, while the model with a rate per class
stays within a few bits.

**Check of panel B.** Three stored sources: (i) the printout of Fig. 3, `results/analysis/fig3_pnas.txt`, which has
the counts and the free branch lengths of the same three designs, computed by the same steps (agreement within the
two printed decimals); (ii) `results/analysis/pooled_designs.json`, written by `code/analysis/windows.py`, with the
free branch lengths of the three designs (the same means; its intervals are from another bootstrap, with another seed
and number of resamples, and differ in the second decimal); (iii) SI Table S4, given in the paper with one decimal,
which has all rows of the panel.
""")

code(r"""
# (i) the printout of Fig. 3
s3_f3 = pd.DataFrame([(m.group(1), m.group(2), float(m.group(3)), float(m.group(4)), float(m.group(5)))
                      for m in re.finditer(r'(\w+)\s+(counts|iqfree)\s+([-+.\d]+) \(\s*([-+.\d]+) to\s+([-+.\d]+)\)', open('results/analysis/fig3_pnas.txt').read())],
                     columns=['design', 'key', 'mean_fig3', 'lo_fig3', 'hi_fig3'])
s3_c1 = s3_B.merge(s3_f3, on=['design', 'key'])
assert len(s3_c1) == 6
assert np.allclose(s3_c1[['mean', 'lo', 'hi']].values, s3_c1[['mean_fig3', 'lo_fig3', 'hi_fig3']].values, atol=0.00501)
print('(i) counts and free branch lengths of the three designs agree with results/analysis/fig3_pnas.txt within 0.005 bits')

# (ii) the pooled designs of windows.py: free branch lengths
s3_pd = json.load(open('results/analysis/pooled_designs.json'))
s3_c2 = pd.DataFrame([dict(design=tag, recomputed=s3_B[(s3_B.design == tag) & (s3_B.key == 'iqfree')].iloc[0][['mean', 'lo', 'hi']].round(3).tolist(),
                           stored=np.round(s3_pd[name]['free'], 3).tolist(), families=s3_B[(s3_B.design == tag) & (s3_B.key == 'iqfree')].families.iloc[0],
                           families_stored=s3_pd[name]['fam']) for tag, name in (('main', 'main'), ('dated', 'dated'), ('mm', 'control'))])
display(s3_c2.style.hide(axis='index'))
assert np.allclose([r[0] for r in s3_c2.recomputed], [r[0] for r in s3_c2.stored], atol=0.001)             # the means
assert np.allclose(np.array(s3_c2.recomputed.tolist()), np.array(s3_c2.stored.tolist()), atol=0.08)        # intervals: another bootstrap
assert (s3_c2.families == s3_c2.families_stored).all()
print('(ii) means agree with results/analysis/pooled_designs.json within 0.001 bits; intervals within 0.08 bits (another bootstrap)')
""")

code(r"""
# (iii) SI Table S4 of the paper: mean (interval), bits per domain
s3_S4 = pd.DataFrame([
    ('main', 'counts', 15.0, 13.8, 16.3), ('main', 'red', 6.7, 4.8, 8.7), ('main', 'sub', 9.0, 7.0, 10.9), ('main', 'iqred', 4.6, 2.8, 6.4), ('main', 'iqfree', 7.9, 6.3, 9.6),
    ('dated', 'counts', 14.6, 13.4, 16.0), ('dated', 'chr', 10.8, 9.2, 12.4), ('dated', 'red', 10.1, 8.5, 11.8), ('dated', 'sub', 11.1, 9.3, 12.9),
    ('dated', 'iqchr', 10.0, 8.2, 11.8), ('dated', 'iqred', 8.4, 6.8, 10.0), ('dated', 'iqfree', 8.6, 6.9, 10.3),
    ('mm', 'counts', 0.1, -0.6, 0.8), ('mm', 'red', -0.6, -2.1, 0.8), ('mm', 'sub', -0.2, -1.5, 1.1), ('mm', 'iqred', -0.8, -2.1, 0.6), ('mm', 'iqfree', 0.6, -0.6, 1.8),
    ('mm', 'chr_ctrl', -0.1, -1.1, 0.9)], columns=['design', 'key', 'mean_S4', 'lo_S4', 'hi_S4'])
s3_c3 = s3_B.merge(s3_S4, on=['design', 'key'])
assert len(s3_c3) == len(s3_B) == 18
s3_c3['largest difference'] = np.abs(s3_c3[['mean', 'lo', 'hi']].values - s3_c3[['mean_S4', 'lo_S4', 'hi_S4']].values).max(axis=1)
display(s3_c3[['design', 'estimator', 'mean', 'mean_S4', 'lo', 'lo_S4', 'hi', 'hi_S4', 'families', 'largest difference']].style.hide(axis='index').format(precision=2))
print('largest difference of a mean: %.3f; of an interval end: %.3f' % (np.abs(s3_c3['mean'] - s3_c3.mean_S4).max(), s3_c3['largest difference'].max()))
assert np.allclose(s3_c3['mean'].values, s3_c3.mean_S4.values, atol=0.0501)
""")

md(r"""
The means agree with SI Table S4 within its one decimal. The intervals of the table are those printed by
`code/pipeline/07_ratefit/axis_summ.py` (`results/analysis/axis_summ_main.txt` and `axis_summ_dated.txt`, written by
`run_all.sh`), which resamples families with its own random numbers, so that the ends can differ from the ones of
this cell by slightly more than the rounding (by up to 0.09 bits); the cell prints the largest difference and asserts
only the means.

**Data frames in memory:** `s3_sim` (one row per simulation setting, family and scenario, with the truth and the three
fits), `s3_A` (one row per point of panel A), `s3_data` (one row per design, family and draw, all estimators),
`s3_fam` (one row per design and family, the differences averaged over draws), `s3_ctrl`, `s3_ctrl_fam` (the control
on the dated tree) and `s3_B` (one row per point of panel B). A question one can now ask: does the fit recover the
rate that was simulated? In the scenario "rate" the thermophile rate is 0.7 times that of mesophiles; the next cell
takes the geometric mean over families of the fitted ratio $\mu_{\mathrm{t}}/\mu_{\mathrm{m}}$ in every setting and
scenario (SI Table S15 gives the same comparison for another set of simulated alignments, 158 families).
""")

code(r"""
s3_sim['log_ratio_fit'] = np.log(s3_sim.mu_t / s3_sim.mu_m)
s3_sim['log_ratio_true'] = np.log(s3_sim.true_mu_t / s3_sim.true_mu_m)
s3_mu = np.exp(s3_sim.groupby(['setting', 'scenario'], sort=False)[['log_ratio_true', 'log_ratio_fit']].mean())
s3_mu.columns = ['simulated rate ratio t/m', 'fitted rate ratio t/m (geometric mean)']
display(s3_mu.round(2))
""")

md(r"""
**SI Tables S5 and S15, and the simulations fitted with free branch lengths.** Three more sets of simulated
alignments are in `results/ratefit/out2_sims_extra`, one row per family and scenario: simulations under
mutation-selection dynamics (`hbsim_*`, `hbsimiq_*`, written by `hbsim.py`; SI Table S5), simulations under the fitted
model that were also fitted by IQ-TREE with free branch lengths (`simiq_s33001`, written by `simiq.py`; quoted in SI
section S3), and simulations with a known ratio of the rates (`ratesim_s81001`, written by `rate_sim.py`; SI Table
S15). `run_all.sh` writes their summaries, with bootstrap intervals, to `results/analysis/hb_summ.txt`,
`simiq_summ.txt` and `rate_sim_summ.txt`. Here we recompute the cells of the two tables from the rows.
""")

code(r"""
s3_x = 'results/ratefit/out2_sims_extra/'
# SI Table S5: epsilon, simulated, realized, and fitted minus realized for a rate per class, one rate and the counts; log2 rate ratio
s3_S5 = pd.DataFrame([('hbsim_e0.04_s31001', 'rate', 1.6, -1.8, 6.8, 13.3, -0.32), ('hbsim_e0.04_s31001', 'tilt', 11.2, -5.2, -2.8, -4.3, -0.06),
                      ('hbsim_e0.04_s31001', 'both', 11.3, -6.1, 5.1, 9.5, -0.38), ('hbsim_e0.15_s32001', 'tilt', 33.4, -21.6, -15.4, -13.4, -0.29)],
                     columns=['run', 'setting', 'realized', 'rate per class', 'one rate', 'counts', 'log2 rate ratio']).set_index(['run', 'setting'])
s3_hb = pd.concat([s3_parts(s3_x + run).assign(run=run) for run in ('hbsim_e0.04_s31001', 'hbsim_e0.15_s32001')], ignore_index=True)
s3_hb = s3_hb.assign(**{'realized': s3_hb.real_dD, 'rate per class': s3_hb.fit_dD - s3_hb.real_dD, 'one rate': s3_hb.one_dD - s3_hb.real_dD,
                        'counts': s3_hb.counts_dD - s3_hb.real_dD, 'log2 rate ratio': s3_hb.fit_lr})
s3_hbm = s3_hb.groupby(['run', 'setting'])[list(s3_S5.columns)].mean().loc[s3_S5.index]
display(pd.concat({'recomputed': s3_hbm.round(2), 'SI Table S5': s3_S5}, axis=1))
assert np.allclose(s3_hbm.values, s3_S5.values, atol=0.0501)
print('SI Table S5: the means agree within its rounding (%d families)' % s3_hb.cog.nunique())
""")

code(r"""
# SI Table S15: geometric mean over families of the fitted rate ratio and of the ratio of the tree lengths fitted with free branch lengths
s3_S15 = pd.DataFrame([('rate', 0.70, 0.70, 0.72), ('both', 0.70, 0.71, 0.75), ('profile', 1.00, 0.94, 1.04)],
                      columns=['setting', 'true', 'rate per class on RED', 'free tree length']).set_index('setting')
s3_rs = s3_parts(s3_x + 'ratesim_s81001')
s3_rs = s3_rs.assign(**{'true': s3_rs.true_ratio, 'rate per class on RED': s3_rs.rf2_ratio, 'free tree length': s3_rs.free_len_t / s3_rs.free_len_m})
s3_rsm = np.exp(np.log(s3_rs.set_index('setting')[list(s3_S15.columns)]).groupby(level=0).mean()).loc[s3_S15.index]
display(pd.concat({'recomputed': s3_rsm.round(3), 'SI Table S15': s3_S15}, axis=1))
assert np.allclose(s3_rsm.values, s3_S15.values, atol=0.00501)
print('SI Table S15: the geometric means agree within 0.005 (%d families)' % s3_rs.cog.nunique())
print(open('results/analysis/rate_sim_summ.txt').read())
""")
