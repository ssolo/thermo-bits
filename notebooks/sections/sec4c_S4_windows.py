md(r"""
### SI section S4. Windows of growth temperature

This section of the SI holds the design of the main analysis and its checks. We follow its paragraphs, and compute
every number of its two figures (SI Figs. S4 and S5) and six generated tables (SI Tables S6 to S11) in the kernel,
from the fits and the lists of genomes that the cluster runs returned (`results/ratefit/out3`).

**The design (SI paragraph "Design").** The thermophiles are divided into five windows of predicted growth
temperature (50 to 55, 55 to 60, 60 to 65, 65 to 70, and 70 °C or above), and the genomes of each window are compared
with mesophiles (20 to 40 °C) drawn anew for it. For every family the two classes are drawn from the phyla that
contain both, from up to four orders per phylum and two genera per order and class, with the same number of genomes
in both classes (at most 32, at least 10), in eight independent draws (seeds 71001 to 78001).

**What is measured.** For a family $f$, a draw $d$ and a class $c$ (thermophiles $t$, mesophiles $m$) each estimator
returns a stationary information $\mathcal{D}_{c}$ in bits per domain, and the excess is the difference between the
classes,

$$\Delta\mathcal{D}_{f,d}=\mathcal{D}_{t}-\mathcal{D}_{m},\qquad
\Delta\mathcal{D}_f=\frac{1}{n_f}\sum_{d}\Delta\mathcal{D}_{f,d},\qquad
\Delta\mathcal{D}=\frac{1}{F}\sum_f\Delta\mathcal{D}_f .$$

The excess of a family in a window is the mean over its draws, and the estimate of a window is the mean over families
with a 95% bootstrap interval over families (families are drawn with replacement, 4000 times). Three estimators are
evaluated on the same alignments:

* **counts**: the $n$ sequences of a class are treated as independent draws, and the residues of each column are
  counted (main text Eq. 5), $\mathcal{D}_{\mathrm{sites}}=\sum_{i=1}^{L}\sum_a\hat\psi_i(a)\log_2[\hat\psi_i(a)/\varphi(a)]$.
  Lineages that have diverged less share more residues by descent, so the counts confound information with rate.
* **rate per class on RED**: our substitution model on the reference tree with branch lengths in relative
  evolutionary divergence (RED). A column draws one of 64 profiles $P_k$ with weights $w_{ck}$ that are free in each
  class, and evolves with the rates $q_{ab}=\mu_c\,r_g\,s_{ab}\,P_k(b)/c_0$ (SI Eq. S1), with one rate $\mu_c$ per
  class. The stationary information of the class is (main text Eq. 6, SI Eq. S2)
  $$\mathcal{D}_c=L\sum_k w_{ck}\,D_{\mathrm{KL}}(P_k\,\|\,\varphi_c).$$
* **free branch lengths**: each class is fitted on its own on the GTDB topology with IQ-TREE 3.0.1 (LG+BANK+G4), all
  branch lengths free, and $\mathcal{D}_c$ is again Eq. 6 with the fitted weights. This is the estimate of the main
  text. The fitted tree length of a class is a measure of how much it has changed.

**What the model predicts.** Two classes whose domains differ in stability by $\Delta\Delta G$ at a common
temperature differ by $\Delta\mathcal{D}=\gamma\,\Delta\Delta G$ (main text Eq. 3), with
$\Delta\Delta G=\int_{T_1}^{T_2}\Delta S(T)\,dT$ (Eq. 4) and $\gamma=0.69$ per kcal/mol. The limits of the integral
are the melting temperatures of the two classes: the growth temperatures themselves if domains are equally stable at
the growth temperatures, or the growth temperatures plus 14 K (the curve of the figures) or plus 25 K (upper edge
of the band).

All fits were computed on the cluster (`code/pipeline/07_ratefit`); they are loaded here as stored. Everything
downstream of the fits (differences, means over draws and families, bootstrap intervals, the model for the genomes
drawn, the jackknife over phyla) is computed in the cells below.
""")

md(r"""
#### Step 1. The fits: one row per window, family and draw

`results/ratefit/out3/cat` holds one collected file per run: `w32_s<draw>_t<window>.tsv` for the four cooler windows
and `hot_o4_v3_s<draw>.tsv` for 70 °C or above. A row is one family in one draw, with the three estimators for both
classes. The columns that we use:

| column | meaning |
|---|---|
| `cog`, `seed` | family (root-level group of eggNOG) and draw of genomes |
| `n`, `nphyla`, `L` | genomes per class, phyla that contain both classes, aligned columns |
| `counts_t`, `counts_m` | stationary information from the counts, thermophiles and mesophiles (bits per domain) |
| `red_D_t`, `red_D_m`, `red_mu_t`, `red_mu_m` | our model on RED: stationary information and the rate $\mu_c$ of each class |
| `iqfree_D_t`, `iqfree_D_m`, `iqfree_len_t`, `iqfree_len_m` | free branch lengths (IQ-TREE): stationary information and fitted tree length of each class |
| `tred_t`, `tred_m` | RED spanned by the reference tree of the genomes drawn (sum of its branch lengths in RED) |
| `tsub_t`, `tsub_m` | the same sum in substitutions per site of the marker proteins (branch lengths of the GTDB tree) |
""")

code(r"""
provenance('tab:windows')
s4_WN = ['50_55', '55_60', '60_65', '65_70', '70_200']               # the five windows (deg C; 70_200: 70 or above)
s4_LAB = ['50 to 55', '55 to 60', '60 to 65', '65 to 70', '>=70']    # their names in the tables
s4_SEEDS = list(range(71001, 78002, 1000))                           # the eight draws
s4_CAT = 'results/ratefit/out3/cat/'; s4_DRW = 'results/ratefit/out3/draws/'

def s4_read_cat(name, strcols=('cog',)):
    # one collected file of fits; the files repeat their header line, which we drop
    d = pd.read_csv(s4_CAT + name + '.tsv', sep='\t', dtype=str, keep_default_na=False)
    d = d[(d.cog != 'cog') & (d.cog != '')]
    for c in d.columns:
        if c not in strcols: d[c] = pd.to_numeric(d[c], errors='coerce')
    return d

def s4_runs(names, strcols=('cog',)):
    # several runs (draws) of one design, one row per family and draw
    d = pd.concat([s4_read_cat(n, strcols) for n in names], ignore_index=True); d['seed'] = d.seed.astype(int)
    return d.drop_duplicates(['cog', 'seed'], keep='last').reset_index(drop=True)

s4_raw = pd.concat([s4_runs([('hot_o4_v3_s%d' % s) if w == '70_200' else ('w32_s%d_t%s' % (s, w)) for s in s4_SEEDS]).assign(w=w)
                    for w in s4_WN], ignore_index=True)
s4_COLS = ['w', 'cog', 'seed', 'n', 'nphyla', 'L', 'counts_t', 'counts_m', 'red_D_t', 'red_D_m', 'red_mu_t', 'red_mu_m',
           'iqfree_D_t', 'iqfree_D_m', 'iqfree_len_t', 'iqfree_len_m', 'tred_t', 'tred_m', 'tsub_t', 'tsub_m']
s4_raw = s4_raw[s4_COLS]
print('rows (window x family x draw): %d' % len(s4_raw)); display(s4_raw.head())
""")

md(r"""
#### Step 2. Differences between the classes, per family and draw

For every row we take the difference thermophiles minus mesophiles of each estimator, and the logarithm of the ratio
of each measure of rate. The rate of a class per unit of RED is measured in three ways: the branch lengths of the
marker proteins in the GTDB tree per RED spanned (`tsub / tred`), the rate $\mu_c$ of our model on RED, and the tree
length fitted with free branch lengths per RED spanned (`iqfree_len / tred`). Rows in which IQ-TREE returned no fit
for one of the classes are dropped, as in `code/analysis/windows.py`.
""")

code(r"""
def s4_derive(d):
    d = d.copy()
    d['free'] = d.iqfree_D_t - d.iqfree_D_m                  # excess with free branch lengths (bits per domain)
    d['cnt'] = d.counts_t - d.counts_m                       # excess from the counts
    d['red'] = d.red_D_t - d.red_D_m                         # excess with a rate per class on RED
    d['lr'] = np.log(d.iqfree_len_t / d.iqfree_len_m)        # log ratio of the free tree lengths
    d['lred'] = np.log(d.tred_t / d.tred_m)                  # log ratio of the RED spanned by the two samples
    d['lrr'] = d.lr - d.lred                                 # log ratio of the free tree length per RED
    d['l_markers'] = np.log((d.tsub_t / d.tred_t) / (d.tsub_m / d.tred_m))    # marker proteins per RED
    d['l_red'] = np.log(d.red_mu_t / d.red_mu_m)             # rate per class of our model on RED
    return d[np.isfinite(d.free) & np.isfinite(d.lr)].reset_index(drop=True)

s4_fd = s4_derive(s4_raw)
print('family-draws fitted per window:', s4_fd.groupby('w').size().to_dict(), '| total', len(s4_fd))
display(s4_fd[['w', 'cog', 'seed', 'n', 'L', 'free', 'cnt', 'red', 'lrr', 'l_red', 'l_markers']].head())
""")

md(r"""
#### Step 3. The genomes of every draw, their growth temperatures, and the model for the genomes drawn

`results/ratefit/out3/draws` lists the genomes of every draw (written by `replay4.py` of the pipeline, which repeats
the sampler without fitting): family, class, genome. We join the predicted growth temperature and the phylum of each
genome from `data/streamlined/genomes.tsv`.

The model needs $\Delta\Delta G$ between the two samples. With the entropy of unfolding of Ghosh and Dill per residue,
$\Delta S(T)=16.8+62\,\ln(T/385\,\mathrm{K})$ J/(K mol), the integral of Eq. 4 from 0 to $T$ is, for one residue,

$$g(T)=\big[\,16.8\,T+62\,(T\ln(T/385)-T)\,\big]/4184\quad\text{kcal/mol},$$

and for a family with $L$ columns
$\Delta\Delta G=L\,\big[\langle g(T_{\mathrm{melt}})\rangle_{t}-\langle g(T_{\mathrm{melt}})\rangle_{m}\big]$, the
averages being over the genomes drawn in each class, with $T_{\mathrm{melt}}=T_{\mathrm{growth}}+\Delta$ and
$\Delta=0$, 14 or 25 K. The predicted excess in bits is $\gamma\,\Delta\Delta G/\ln 2$.
""")

code(r"""
# growth temperature and phylum of every bacterial genome
s4_genomes = pd.read_csv('data/streamlined/genomes.tsv', sep='\t'); s4_genomes = s4_genomes[s4_genomes.domain == 'Bacteria']
s4_TG = dict(zip(s4_genomes.acc, s4_genomes.ogt)); s4_PH = dict(zip(s4_genomes.acc, s4_genomes.phylum))

def s4_read_draws(name, **key):
    # genomes of one draw: family, class (t or m), genome; with growth temperature T and phylum ph
    x = pd.read_csv(s4_DRW + name + '.tsv', sep='\t', header=None, names=['cog', 'cls', 'acc'])
    x['T'] = x.acc.map(s4_TG); x['ph'] = x.acc.map(s4_PH); assert x['T'].notna().all() and x.ph.notna().all()
    return x.assign(**key)

s4_draws = pd.concat([s4_read_draws(('hot_o4_s%d' % s) if w == '70_200' else ('win_s%d_t%s' % (s, w)), w=w, seed=s)
                      for w in s4_WN for s in s4_SEEDS], ignore_index=True)
print('genomes drawn (window x draw x family x class x genome): %d rows' % len(s4_draws)); display(s4_draws.head())
""")

code(r"""
s4_GAM = 0.69; s4_LN2 = np.log(2)
s4_TMREL = {'Tg': 0.0, 'Tg+14': 14.0, 'Tg+25': 25.0}       # melting temperature = growth temperature + this many K

def s4_with_model(fd, draws, key):
    # per family-draw: mean growth temperature and number of phyla of each class, ddG and the predicted excess
    x = draws.copy(); cols = ['T']
    for nm, dt in s4_TMREL.items():
        tk = x['T'].values + dt + 273.15                    # melting temperature in K
        x['A' + nm] = tk; x['B' + nm] = tk * np.log(tk / 385.0) - tk; cols += ['A' + nm, 'B' + nm]
    gb = x.groupby([key, 'seed', 'cog', 'cls'])
    a = gb[cols].mean().join(gb.ph.nunique().rename('nph')).unstack('cls')   # class means, classes side by side
    a.columns = [c + '_' + cls for c, cls in a.columns]
    out = fd.merge(a.reset_index(), on=[key, 'seed', 'cog'], how='left')
    for nm in s4_TMREL:
        dA = out['A' + nm + '_t'] - out['A' + nm + '_m']; dB = out['B' + nm + '_t'] - out['B' + nm + '_m']
        out['ddG_' + nm] = out.L * (16.8 * dA + 62.0 * dB) / 4184.0            # kcal/mol
        out['pred_' + nm] = s4_GAM * out['ddG_' + nm] / s4_LN2                 # bits per domain
    return out.drop(columns=[c for c in out if c[0] in 'AB' and c[-2:] in ('_t', '_m')])

s4_fd = s4_with_model(s4_fd, s4_draws, 'w')
assert s4_fd.T_t.notna().all()                              # every fitted family-draw has its list of genomes
display(s4_fd[['w', 'cog', 'seed', 'n', 'L', 'T_t', 'T_m', 'nph_t', 'nph_m', 'ddG_Tg+14', 'pred_Tg+14', 'free']].head())
""")

md(r"""
#### Step 4. Mean over the draws of a family

`s4_fam` has one row per window and family: the mean over the (up to eight) draws of every column of `s4_fd`, and
the number of draws `nd`.
""")

code(r"""
s4_fam = s4_fd.drop(columns='seed').groupby(['w', 'cog']).mean(numeric_only=True)
s4_fam['nd'] = s4_fd.groupby(['w', 'cog']).size()
s4_P = {w: s4_fam.loc[w] for w in s4_WN}                               # one frame of family means per window
s4_all5 = set.intersection(*[set(s4_P[w].index) for w in s4_WN])       # families fitted in all five windows
s4_cool4 = set.intersection(*[set(s4_P[w].index) for w in s4_WN[:4]])  # ... in the four windows below 70 deg C
s4_any = set.union(*[set(s4_P[w].index) for w in s4_WN])
print('families fitted in at least one window: %d, in all five: %d, in the four below 70 deg C: %d' % (len(s4_any), len(s4_all5), len(s4_cool4)))
display(s4_fam[['nd', 'n', 'nphyla', 'L', 'T_t', 'T_m', 'free', 'cnt', 'red', 'lrr', 'pred_Tg+14']].head())
""")

md(r"""
#### SI Tables S6 and S7. Samples and excess in the windows

*Supports: main text, "The excess rises with growth temperature", and Fig. 2B. SI paragraphs "Samples" and "The
excess in the windows".*

Table S6 lists the samples of the five windows and Table S7 the excess with free branch lengths next to the
prediction of the model. In the repository both are written by `code/analysis/si_tables.py` from
`results/analysis/windows.json`, which `code/analysis/windows.py` computes from the fits. We rebuild both from
`s4_fam`.

**The bootstrap.** `windows.py` draws all its bootstrap samples from one random number generator (seed 1), in a fixed
order of calls. An interval therefore depends on the calls made before it. To obtain the same intervals to the last
digit, the next cell makes the same calls in the same order: per window the interval of the excess with free branch
lengths, its standard error, the interval for the families fitted in all five windows, and the intervals of the two
other estimators.
""")

code(r"""
def s4_ci(x, rng, B=4000):
    # mean and 95% bootstrap interval over families, as ci() of code/analysis/windows.py
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    bs = [np.mean(x[rng.integers(0, len(x), len(x))]) for _ in range(B)]
    return [float(np.mean(x))] + [float(v) for v in np.percentile(bs, [2.5, 97.5])]

# the thermophile pool of each window and the mesophile pool; classes are defined on the temperature with one decimal
s4_t1 = s4_genomes.ogt.map(lambda x: float('%.1f' % x))
s4_meso_pool = s4_genomes[(s4_t1 >= 20) & (s4_t1 <= 40)]
s4_pool = {w: s4_genomes[(s4_t1 >= float(w.split('_')[0])) & (s4_t1 < float(w.split('_')[1]))] for w in s4_WN}

s4_rng = np.random.default_rng(1); rows = []
for w in s4_WN:
    p = s4_P[w]
    free = s4_ci(p.free, s4_rng)                                                        # 1. excess, free branch lengths
    se = float(np.std([p.free.values[s4_rng.integers(0, len(p), len(p))].mean() for _ in range(2000)]))   # 2. its standard error
    common = s4_ci(p.free[p.index.isin(s4_all5)], s4_rng)                               # 3. families fitted in all five windows
    counts = s4_ci(p.cnt, s4_rng); red = s4_ci(p.red, s4_rng)                           # 4., 5. the two other estimators
    by_seed = [s4_fd[(s4_fd.w == w) & (s4_fd.seed == s)].groupby('cog').free.mean().mean() for s in s4_SEEDS]
    rows.append(dict(w=w, fam=len(p), draws=p.nd.mean(), L=p.L.mean(), n=p.n.mean(), nphyla=p.nphyla.mean(), nph_t=p.nph_t.mean(), nph_m=p.nph_m.mean(),
                     pool_n=len(s4_pool[w]), pool_phyla=s4_pool[w].phylum.nunique(), Tt=p.T_t.mean(), Tm=p.T_m.mean(),
                     free=free[0], free_lo=free[1], free_hi=free[2], se=se, median=p.free.median(), by_seed=by_seed, sd_draws=np.std(by_seed, ddof=1),
                     common=common[0], common_lo=common[1], common_hi=common[2],
                     four=p.free[p.index.isin(s4_cool4)].mean() if w != '70_200' else np.nan,
                     counts=counts[0], counts_lo=counts[1], counts_hi=counts[2], red=red[0], red_lo=red[1], red_hi=red[2],
                     ddG_Tg14=p['ddG_Tg+14'].mean(), model_Tg=p.pred_Tg.mean(), model_Tg14=p['pred_Tg+14'].mean(), model_Tg25=p['pred_Tg+25'].mean()))
s4_windows = pd.DataFrame(rows).set_index('w')
display(s4_windows[['fam', 'L', 'n', 'Tt', 'Tm', 'free', 'free_lo', 'free_hi', 'median', 'common', 'four', 'counts', 'red', 'model_Tg', 'model_Tg14', 'model_Tg25']].round(2))
""")

md(r"""
`s4_windows` has one row per window. `model_Tg14` is the mean over families of the predicted excess of step 3 (a
family is first averaged over its draws), so the prediction uses the growth temperatures of the genomes actually
drawn and the lengths of the families actually fitted in the window.

The two tables follow, formatted as `si_tables.py` formats them, and compared cell by cell with the stored
`tables/tab_windows.tex` and `tables/tab_winexcess.tex` (`show_table` displays the stored table and returns it as a
data frame of strings).
""")

code(r"""
def s4_num(x, f='%.1f'):
    s = f % x; return (f % 0.0) if float(s) == 0 else s             # no negative zero
def s4_iv(v, f='%.1f'): return '%s (%s, %s)' % tuple(s4_num(x, f) for x in v)       # mean (lower, upper)

def s4_compare(mine, stored, name):
    # cell-by-cell comparison of a table built here with the stored table
    a = np.asarray(mine.values, str); b = np.asarray(stored.values, str); assert a.shape == b.shape, (a.shape, b.shape)
    bad = np.argwhere(a != b)
    for i, j in bad: print('   differs, row %d column %d: here %r, stored %r' % (i, j, a[i, j], b[i, j]))
    print('%s: %d of %d cells agree with tables/%s.tex' % (name, (a == b).sum(), a.size, name)); assert len(bad) == 0

W_ = s4_windows
s4_tab_windows = pd.DataFrame({
    'window (deg C)': s4_LAB, 'pool genomes': [format(v, ',') for v in W_.pool_n], 'pool phyla': ['%d' % v for v in W_.pool_phyla],
    'families': ['%d' % v for v in W_.fam], 'L': ['%.0f' % v for v in W_.L], 'genomes per class': ['%.1f' % v for v in W_.n],
    'phyla shared': ['%.1f' % v for v in W_.nphyla], 'phyla drawn': ['%.1f / %.1f' % v for v in zip(W_.nph_t, W_.nph_m)],
    'T thermophiles': ['%.1f' % v for v in W_.Tt], 'T mesophiles': ['%.1f' % v for v in W_.Tm]})
s4_tab_winexcess = pd.DataFrame({
    'window (deg C)': s4_LAB, 'mean': [s4_iv(v, '%.2f') for v in zip(W_.free, W_.free_lo, W_.free_hi)], 'median': ['%.2f' % v for v in W_['median']],
    'draws': ['%.2f to %.2f' % (min(v), max(v)) for v in W_.by_seed], '%d families' % len(s4_all5): [s4_iv(v, '%.2f') for v in zip(W_.common, W_.common_lo, W_.common_hi)],
    '%d families' % len(s4_cool4): ['%.2f' % v if np.isfinite(v) else '-' for v in W_.four],
    'model': ['%.1f (%.1f, %.1f)' % v for v in zip(W_.model_Tg14, W_.model_Tg, W_.model_Tg25)]})

s4_stored_windows = show_table('tab_windows'); s4_compare(s4_tab_windows, s4_stored_windows, 'tab_windows')
s4_stored_winexcess = show_table('tab_winexcess'); s4_compare(s4_tab_winexcess, s4_stored_winexcess, 'tab_winexcess')
print('mesophile pool: %s genomes (caption of Table S6: 20,395)' % format(len(s4_meso_pool), ','))
""")

md(r"""
The numbers behind the tables are also stored with full precision in `results/analysis/windows.json`. The next cell
compares them with `s4_windows` (tolerance $10^{-9}$).
""")

code(r"""
s4_J = json.load(open('results/analysis/windows.json')); s4_JW = pd.DataFrame(s4_J['windows']).set_index('w')
for c in ('fam', 'draws', 'L', 'n', 'nphyla', 'nph_t', 'nph_m', 'pool_n', 'pool_phyla', 'Tt', 'Tm', 'se', 'median', 'sd_draws'):
    assert np.allclose(s4_windows[c].astype(float), s4_JW[c].astype(float), rtol=0, atol=1e-9), c
for c in ('free', 'common', 'counts', 'red'):
    assert np.allclose(s4_windows[[c, c + '_lo', c + '_hi']].values, np.array(s4_JW[c].tolist()), rtol=0, atol=1e-9), c
assert np.allclose(np.array(s4_windows.by_seed.tolist()), np.array(s4_JW.by_seed.tolist()), rtol=0, atol=1e-9)
assert np.allclose(s4_windows.four[:4], s4_JW.four[:4].astype(float), rtol=0, atol=1e-9)
for nm, c in (('Tg', 'model_Tg'), ('Tg+14', 'model_Tg14'), ('Tg+25', 'model_Tg25')):
    assert np.allclose(s4_windows[c], s4_J['fits'][nm + '|drawn']['bits'], rtol=0, atol=1e-9), c
assert (s4_J['n_any'], s4_J['n_common'], s4_J['n_four']) == (len(s4_any), len(s4_all5), len(s4_cool4))
print('samples, excess (means, intervals, medians, single draws) and model of the five windows agree with windows.json to 1e-9')
print('excess, free branch lengths: ' + '; '.join('%s %.2f (%.2f to %.2f)' % (l, r.free, r.free_lo, r.free_hi) for l, r in zip(s4_LAB, s4_windows.itertuples())))
""")

md(r"""
#### SI Fig. S4. The windows of growth temperature with every estimator

*Supports: main text, "The excess rises with growth temperature" and "Thermophile trees are shorter". SI paragraph
"Every estimator". Table S8, built after the figure, holds its numbers.*

**What it shows.** (A) The excess of thermophile domains in the five windows from the counts (squares), with a rate
per class on RED (diamonds) and with free branch lengths (filled circles, the estimate of the main text), against
the mean growth temperature of the thermophiles drawn, with the curve and band of Fig. 2B. (B) The rate per RED of
thermophiles relative to mesophiles from the marker proteins (triangles), the rate per class on RED (diamonds) and
the free tree length (filled circles), with the curve of Fig. 2C. Grey points are two samples of mesophiles.

**How to read it.** The three estimators of A order as expected if part of what the counts see is rate: the counts
are highest, and the two fits on trees lie below them. In B every measure of rate puts the thermophiles below one.

**Theory behind panel B.** A tree length per RED is the product of the mutations per RED and of the fraction of
amino acid changes that are accepted (SI section S6, "What the model gives for the rate"). The first factor is
outside the model. For the second, if all sites contribute additively to stability, a requirement higher by
$\Delta\Delta G$ steepens selection at every site by the fraction $\varepsilon=\Delta\Delta G/(hL)$, and the mean
destabilization of a random substitution becomes $h(1+\varepsilon)$ at fixed $\sigma$. For a hard wall the accepted
fraction is $K/m=2\,[1-\Phi(h/\sigma)]$ (SI Eq. S7), so that relative to mesophiles

$$\frac{(K/m)_t}{(K/m)_m}=\frac{1-\Phi\big(z(1+\varepsilon)\big)}{1-\Phi(z)}\simeq e^{-a\varepsilon},\qquad
z=\frac{h}{\sigma},\qquad a=z\,H(z),\qquad H(z)=\frac{\phi(z)}{1-\Phi(z)},$$

with $h=1$ kcal/mol and $\sigma=1.7$ kcal/mol, i.e. $a=0.71$. The curve of panel B is $e^{-a\varepsilon(T)}$.

**Script and inputs.** `code/figures/figS_windows.py` reads `results/analysis/windows.json` (excess by the three
estimators, free tree length per RED, model), `windows_all.json` (`code/analysis/windows_all.py`: the two other
measures of rate) and `si_control.json` (`si_tables.py`: two samples of mesophiles). We compute the content of all
three.

**The measures of rate.** `windows_all.py` takes the mean over families (each averaged over its draws) of the
logarithm of each ratio, with a bootstrap interval over families from its own generator (seed 2), again in a fixed
order of calls: counts, free branch lengths, rate per class on RED, marker proteins, rate on RED, free tree length.
The next cell repeats them. The ratios shown are geometric means over families, $\exp\langle\ln(\cdot)\rangle$.
""")

code(r"""
provenance('fig:windows')
s4_rng2 = np.random.default_rng(2); rows = []
for w in s4_WN:
    p = s4_P[w]
    for k, c in (('counts', 'cnt'), ('free', 'free'), ('red', 'red'), ('l_markers', 'l_markers'), ('l_red', 'l_red'), ('l_free', 'lrr')):
        m, lo, hi = s4_ci(p[c], s4_rng2); rows.append(dict(w=w, quantity=k, mean=m, lo=lo, hi=hi, families=int(np.isfinite(p[c]).sum())))
s4_all = pd.DataFrame(rows)
s4_rates = s4_all[s4_all.quantity.str.startswith('l_')].copy()
for c in ('mean', 'lo', 'hi'): s4_rates['ratio_' + c] = np.exp(s4_rates[c])       # geometric mean over families and its interval
display(s4_rates.pivot(index='w', columns='quantity', values='ratio_mean').round(3))

# check against the stored product of windows_all.py
s4_JA = json.load(open('results/analysis/windows_all.json'))
for r in s4_all.itertuples(): assert np.allclose([r.mean, r.lo, r.hi, r.families], s4_JA[r.w][r.quantity], rtol=0, atol=1e-9), (r.w, r.quantity)
print('every estimator and every measure of rate per window agree with windows_all.json to 1e-9 (%d values)' % (4 * len(s4_all)))
""")

md(r"""
The free tree length per RED of the figure and of Table S8 carries the interval that `windows.py` computed (the
same quantity as `l_free` above, with another stream of random numbers, so the limits differ in the third decimal).
To reproduce it we continue the generator of `windows.py` (`s4_rng`, seed 1) where the cell of Table S7 left it. Between
the two the script makes two more sets of calls, which we make as well and use:

* a joint bootstrap of the five window means (families drawn with replacement, all five means computed from the
  same draw), which gives the standard errors and the covariance of the window means used for the fits of
  SI paragraph "Form of the rise";
* the interval of the slope of the excess of a family against the growth temperature of its thermophiles, over the
  families fitted in all five windows (SI paragraph "The excess in the windows").
""")

code(r"""
# joint bootstrap over families of the five window means (4000 draws)
s4_Wfree = pd.concat([s4_P[w].free.rename(w) for w in s4_WN], axis=1)             # families x windows, NaN where not fitted
s4_bs = np.array([s4_Wfree.iloc[s4_rng.integers(0, len(s4_Wfree), len(s4_Wfree))].mean().values for _ in range(4000)])
s4_windows['se_joint'] = np.sqrt(np.diag(np.cov(s4_bs.T)))
assert np.allclose(s4_windows.se_joint, s4_J['se_window'], rtol=0, atol=1e-9)
print('standard error of the window means (joint bootstrap): %s bits' % ' '.join('%.2f' % v for v in s4_windows.se_joint))

# slope within families: least squares of the excess of a family on the growth temperature of the thermophiles, five windows
s4_Tt = s4_windows.Tt.values
s4_slopes = pd.Series([np.polyfit(s4_Tt, v, 1)[0] for v in s4_Wfree.loc[sorted(s4_all5)].values], index=sorted(s4_all5), name='slope')
s4_within = s4_ci(s4_slopes, s4_rng); assert np.allclose(s4_within, s4_J['within_slope'], rtol=0, atol=1e-9)
print('slope within the %d families fitted in all five windows: %.2f bits per K (%.2f to %.2f)' % (len(s4_slopes), *s4_within))

# tree lengths: free tree length of thermophiles relative to mesophiles, raw and per RED (geometric means over families)
for w in s4_WN:
    p = s4_P[w]; r = np.exp(s4_ci(p.lr, s4_rng)); rr = np.exp(s4_ci(p.lrr, s4_rng))
    for k, v in (('len_ratio', r), ('len_ratio_red', rr)): s4_windows.loc[w, [k, k + '_lo', k + '_hi']] = v
    assert np.allclose(r, s4_JW.len_ratio[w], rtol=0, atol=1e-9) and np.allclose(rr, s4_JW.len_ratio_red[w], rtol=0, atol=1e-9)
display(s4_windows[['len_ratio', 'len_ratio_lo', 'len_ratio_hi', 'len_ratio_red', 'len_ratio_red_lo', 'len_ratio_red_hi']].round(3))
print('free tree length ratio, raw and per RED, agree with windows.json to 1e-9')
""")

md(r"""
**Two samples of mesophiles (grey points).** As a control, two samples of mesophiles were drawn from the same phyla
and fitted by every estimator (the pooled design of Fig. 3 and SI section S3, runs `axisR_s7201_mm` and
`axisR_s8201_mm` of `results/ratefit/out2_deigo`). `si_tables.py` uses for them the bootstrap of Fig. 3 (2000
samples, seed 1 for every quantity), which is the helper `mean_ci` of the setup.
""")

code(r"""
s4_ctl_raw = pd.concat([pd.read_csv(f, sep='\t') for s in ('7201_mm', '8201_mm')
                        for f in sorted(glob.glob('results/ratefit/out2_deigo/axisR_s%s/part_*.tsv' % s)) if os.path.getsize(f) > 0], ignore_index=True)
s4_ctl_raw = s4_ctl_raw[s4_ctl_raw.cog.notna()]
d = s4_ctl_raw
s4_ctl_fd = pd.DataFrame({'cog': d.cog, 'counts': d.counts_t - d.counts_m, 'red': d.red_D_t - d.red_D_m, 'free': d.iqfree_D_t - d.iqfree_D_m,
                          'l_markers': np.log((d.tsub_t / d.tred_t) / (d.tsub_m / d.tred_m)), 'l_red': np.log(d.red_mu_t / d.red_mu_m),
                          'l_free': np.log(d.iqfree_len_t / d.iqfree_len_m) - np.log(d.tred_t / d.tred_m)})
s4_ctl_fam = s4_ctl_fd.replace([np.inf, -np.inf], np.nan).groupby('cog').mean()       # mean over the two draws of a family
s4_ctl = pd.DataFrame({k: list(mean_ci(s4_ctl_fam[k], B=2000, seed=1)) + [s4_ctl_fam[k].notna().sum()] for k in s4_ctl_fam},
                      index=['mean', 'lo', 'hi', 'families']).T
display(s4_ctl.round(3))
s4_JC = json.load(open('results/analysis/si_control.json'))
for k in s4_ctl.index: assert np.allclose(s4_ctl.loc[k].values.astype(float), s4_JC[k], rtol=0, atol=1e-9), k
print('two samples of mesophiles agree with si_control.json to 1e-9')
""")

md(r"""
**The curves.** The model was evaluated in step 3 for the genomes drawn in the five windows. To draw it as a curve
against temperature, the script evaluates the same expression for a single temperature $T$ of the thermophiles
against the mean temperature of the mesophiles, with the length $L$ interpolated between the windows, and multiplies
it by the (interpolated) ratio between the value for the genomes drawn and this expression at the five windows, so
that the curve passes through the five model values of Table S7. The curve of panel B is $e^{-a\varepsilon}$ with
$\varepsilon=\Delta\Delta G/(hL)$ for melting 14 K above the growth temperature, interpolated in the same way.
""")

code(r"""
from math import erf, sqrt, pi, exp
def s4_g(Tk): return (16.8 * Tk + 62 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0       # entropy integral per residue (kcal/mol)

s4_Tm0 = float(s4_windows.Tm.mean()); s4_Lw = s4_windows.L.values
s4_curves = pd.DataFrame({'T': np.linspace(s4_Tm0, 75.5, 400)}); s4_Li = np.interp(s4_curves['T'], s4_Tt, s4_Lw)
for off, col in ((0.0, 'model_Tg'), (14.0, 'model_Tg14'), (25.0, 'model_Tg25')):
    single = lambda t, L: s4_GAM * L * (s4_g(t + off + 273.15) - s4_g(s4_Tm0 + off + 273.15)) / s4_LN2    # one temperature per class
    scale = s4_windows[col].values / single(s4_Tt, s4_Lw)                                                # genomes drawn / single temperature
    s4_curves[col] = single(s4_curves['T'].values, s4_Li) * np.interp(s4_curves['T'], s4_Tt, scale)

# accepted fraction with additive sites: eps = ddG / (h L), ratio = exp(-a eps), a = z H(z)
s4_h, s4_sd = 1.0, 1.7; z = s4_h / s4_sd; Phi = lambda v: 0.5 * (1 + erf(v / sqrt(2)))
s4_a = z * exp(-z * z / 2) / sqrt(2 * pi) / (1 - Phi(z))
s4_windows['eps'] = s4_windows.ddG_Tg14 / (s4_h * s4_windows.L)
s4_windows['accepted_ratio'] = [(1 - Phi(z * (1 + e))) / (1 - Phi(z)) for e in s4_windows.eps]
s4_curves['eps'] = np.interp(s4_curves['T'], s4_Tt, s4_windows.eps / s4_windows.model_Tg14) * s4_curves.model_Tg14
s4_curves['accepted'] = np.exp(-s4_a * s4_curves.eps)
assert np.allclose(s4_windows.eps, s4_J['accepted']['eps'], rtol=0, atol=1e-9) and np.allclose(s4_windows.accepted_ratio, s4_J['accepted']['ratio'], rtol=0, atol=1e-9)
assert abs(s4_a - s4_J['accepted']['a']) < 1e-9
print('a = z H(z) = %.2f; eps per window %s; accepted fraction relative to mesophiles %s (agree with windows.json)'
      % (s4_a, ' '.join('%.3f' % v for v in s4_windows.eps), ' '.join('%.3f' % v for v in s4_windows.accepted_ratio)))
""")

md(r"""
**The plotted values.** `s4_figS4` has one row per plotted point: panel, estimator, window (or the control), the
position on the temperature axis (points of one window are offset horizontally), the value and its interval.
""")

code(r"""
rows = []
EST_A = (('counts', 'counts', 's', -0.7), ('red', 'rate per class on RED', 'D', 0.7), ('free', 'free branch lengths', 'o', 0.0))
EST_B = (('l_markers', 'marker proteins', '^', -0.7), ('l_red', 'rate per class on RED', 'D', 0.7), ('l_free', 'free tree length', 'o', 0.0))
for k, name, mk, off in EST_A:                       # panel A: excess, intervals of windows.py
    for w in s4_WN:
        r = s4_windows.loc[w]; rows.append(dict(panel='A', estimator=name, marker=mk, sample=w, x=r.Tt + off, value=r[k], lo=r[k + '_lo'], hi=r[k + '_hi']))
    rows.append(dict(panel='A', estimator=name, marker=mk, sample='mesophiles', x=s4_Tm0 + off, value=s4_ctl.loc[k, 'mean'], lo=s4_ctl.loc[k, 'lo'], hi=s4_ctl.loc[k, 'hi']))
for k, name, mk, off in EST_B:                       # panel B: ratios of rates (exponential of the mean log ratio)
    for w in s4_WN:
        if k == 'l_free': v = s4_windows.loc[w, ['len_ratio_red', 'len_ratio_red_lo', 'len_ratio_red_hi']].values       # interval of windows.py
        else: v = s4_rates[(s4_rates.w == w) & (s4_rates.quantity == k)][['ratio_mean', 'ratio_lo', 'ratio_hi']].values[0]   # windows_all.py
        rows.append(dict(panel='B', estimator=name, marker=mk, sample=w, x=s4_windows.Tt[w] + off, value=v[0], lo=v[1], hi=v[2]))
    v = np.exp(s4_ctl.loc[k, ['mean', 'lo', 'hi']].values.astype(float))
    rows.append(dict(panel='B', estimator=name, marker=mk, sample='mesophiles', x=s4_Tm0 + off, value=v[0], lo=v[1], hi=v[2]))
s4_figS4 = pd.DataFrame(rows)
display(s4_figS4.drop(columns='marker').round(3))
""")

code(r"""
def s4_letters(fig, axes, labels='ABCDEF'):
    # panel letters above the left edge of each panel, as letters() of code/figures/pstyle.py (without saving)
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, t in zip(axes, labels):
        bb = a.get_tightbbox(r).transformed(fig.transFigure.inverted()); p = a.get_position()
        fig.text(max(bb.x0, 0.002), min(p.y1 + 0.01, 0.985), t, fontsize=9, color=INK, va='bottom', ha='left')

def s4_entry(a, x, y, mk, fill, txt, dx=1.3):
    a.plot([x], [y], marker=mk, ms=4.4, mfc=EXC if fill else 'white', mec=EXC, mew=1.1, ls='none', zorder=4)
    a.text(x + dx, y, txt, va='center', ha='left', color=INK)

plt.rcParams['font.size'] = 7          # text size of the paper figures (pstyle)
fig, (aa, ab) = plt.subplots(1, 2, figsize=(W2, 6.6 / 2.54)); C_ = s4_curves
# A: excess by every estimator; band from Tm = Tg to Tm = Tg + 25 K, curve Tm = Tg + 14 K
aa.fill_between(C_['T'], C_.model_Tg, C_.model_Tg25, color=PALE, alpha=0.5, lw=0, zorder=1); aa.plot(C_['T'], C_.model_Tg14, color=INK2, lw=1.0, zorder=2)
# B: rate per RED by every measure; curve: accepted fraction of the model with additive sites
ab.axhline(1, color=INK, lw=0.6, zorder=1); ab.plot(C_['T'], C_.accepted, color=INK2, lw=1.0, zorder=2)
for (panel, est), q in s4_figS4.groupby(['panel', 'estimator'], sort=False):
    a = aa if panel == 'A' else ab; mk = q.marker.iloc[0]; fill = mk == 'o'; c = q[q['sample'] == 'mesophiles']; v = q[q['sample'] != 'mesophiles']
    pts(a, c.x.values, c.value.values, c.lo.values, c.hi.values, col=NULL, filled=fill, marker=mk)
    pts(a, v.x.values, v.value.values, v.lo.values, v.hi.values, col=EXC, filled=fill, marker=mk, z=4 if fill else 3)
zero(aa); grid(aa); aa.set_ylim(-4.2, 26.5); aa.set_ylabel('excess information ' + DDp)
for i, (mk, fill, txt) in enumerate((('s', False, 'counts'), ('D', False, 'rate per class on RED'), ('o', True, 'free branch lengths'))):
    s4_entry(aa, 31.3, 24.3 - 2.3 * i, mk, fill, txt)
aa.text(s4_Tm0 + 2.2, -2.9, 'mesophiles vs. mesophiles', color=INK2, va='center', ha='left')
aa.text(76.6, C_.model_Tg.iloc[-1] - 2.3, r'$\gamma\Delta\Delta G$', color=INK2, va='center', ha='right')
grid(ab); ab.set_ylim(0.66, 1.07); ab.set_ylabel('rate per RED,\nrelative to mesophiles', linespacing=1.15)
for i, (mk, fill, txt) in enumerate((('o', True, 'free tree length'), ('D', False, 'rate per class on RED'), ('^', False, 'marker proteins'))):
    s4_entry(ab, 31.3, 0.775 - 0.036 * i, mk, fill, txt)
ab.text(s4_Tm0 + 2.2, 1.045, 'mesophiles vs. mesophiles', color=INK2, va='center', ha='left')
ab.text(76.6, C_.accepted.iloc[-1] + 0.044, 'accepted fraction (model)', color=INK2, va='center', ha='right')
for a in (aa, ab): a.set_xlabel('growth temperature (' + DEG + ')'); a.set_xlim(29.5, 77); a.set_xticks([30, 40, 50, 60, 70])
fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=2.0); s4_letters(fig, [aa, ab]); plt.show()
""")

md(r"""
#### SI Table S8. Every estimator in the windows

*Supports: Fig. 2B and C and SI Fig. S4.* The table holds the values of `s4_figS4`: the excess by the three
estimators and the rate of thermophiles relative to mesophiles by the three measures of rate, with the two samples
of mesophiles in the last row. We format `s4_figS4` and compare with the stored `tables/tab_winrates.tex`.
""")

code(r"""
q = s4_figS4.assign(cell=[s4_iv((r.value, r.lo, r.hi), '%.1f' if r.panel == 'A' else '%.2f') for r in s4_figS4.itertuples()])
s4_tab_winrates = q.pivot(index='sample', columns=['panel', 'estimator'], values='cell').loc[s4_WN + ['mesophiles']]
s4_tab_winrates = s4_tab_winrates[[('A', 'counts'), ('A', 'rate per class on RED'), ('A', 'free branch lengths'),
                                   ('B', 'marker proteins'), ('B', 'rate per class on RED'), ('B', 'free tree length')]]
s4_tab_winrates.insert(0, 'window (deg C)', s4_LAB + ['two samples of mesophiles'])
s4_stored_winrates = show_table('tab_winrates'); s4_compare(s4_tab_winrates, s4_stored_winrates, 'tab_winrates')
""")

md(r"""
Data frames in memory: `s4_fd` (one row per window, family and draw: the three estimators, the measures of rate, the
temperatures drawn, the model), `s4_fam` (one row per window and family: means over draws), `s4_draws` (one row per
genome drawn), `s4_windows` (one row per window), `s4_figS4` (one row per plotted point), `s4_curves` (the model
curves), `s4_ctl_fam` (the two samples of mesophiles, one row per family). One can now ask, for example, by how much
the counts exceed the fit with free branch lengths family by family, and whether the difference goes with the rate.
""")

code(r"""
# counts minus free branch lengths per family, against the free tree length per RED of thermophiles relative to mesophiles
q = s4_fam.assign(counts_minus_free=s4_fam.cnt - s4_fam.free).groupby(level='w')
print(pd.DataFrame({'counts minus free (bits, mean over families)': q.counts_minus_free.mean(),
                    'correlation with log tree length ratio per RED': q.apply(lambda d: d.counts_minus_free.corr(d.lrr))}).round(2))
""")

md(r"""
#### SI Table S9 and SI Fig. S5. Draws of genomes, genomes per class, phyla, and mesophiles of 35 against 26 °C

*Supports: main text, "The excess rises with growth temperature" (the comparison among mesophiles, the form of the
rise) and Methods, "Rate and stationary profiles". SI paragraphs "Draws of genomes and genomes per class", "Phyla"
and "Mesophiles of 35 against 26 °C".*

Table S9 gives the excess of each window for the single draws of genomes. Fig. S5 shows three checks.

**What the figure shows.** (A) The estimate of the main text (at most 32 genomes per class, eight draws, filled)
and the same with at most 14 genomes per class (four draws, open), with the means of the single draws as small
dots. (B) The intervals of the excess over families (thick bars) and over families and phyla (thin bars), and the
estimates of the jackknife without one phylum. (C) Mesophiles of 33 to 38 °C against mesophiles of 20 to 27 °C: the
excess of the warm class with free branch lengths and from the counts, against the ratio of the RED spanned by the
trees of the two classes, for three ways of drawing the classes (Table S11).

**How to read it.** A asks whether the result depends on which genomes were drawn and on how many. B asks how much
wider the intervals become when phyla, and not only families, are resampled. C is the test of the model inside the
mesophile range, where the difference in growth temperature is small and the predicted excess is small.

**Script and inputs.** `code/figures/figS_checks.py` reads `results/analysis/windows.json` and `win4.json`
(`code/analysis/win4.py`, from the fits in `results/ratefit/out3`). Tables S9 to S11 are written by
`code/analysis/si_checks.py` from the same two files. `win4.py` is long (it also holds comparisons of machines and
of versions of IQ-TREE, regressions on the divergence spanned, and the composition of the classes); below we
recompute from the fits every number that enters Fig. S5 and Tables S9 to S11, and say where we stop.

**Panel A and Table S9: draws and sample size.** The eight draws of a window are independent samples of genomes, so
the spread of the single-draw means (each the mean over the families fitted in that draw) measures how much the
estimate depends on the genomes drawn. To test whether the rise reflects the number of genomes per class (28 in the
coolest window, 14 in the hottest), every window was also fitted with at most 14 genomes per class (runs
`n14_s<draw>_t<window>`, four draws). The last column of the table is a paired comparison: for every family and
draw fitted with both sample sizes, the excess with at most 14 minus the excess with at most 32, averaged over the
draws of a family and then over families.

The intervals of `win4.py` come from one generator (seed 1) used in a fixed order, and a faster form of the same
bootstrap (all 4000 samples drawn in one call). The cell repeats the calls of the script for each window: interval
and standard error of the excess with at most 14, the intervals of its counts and of its rate per class on RED, the
interval with at most 32 again, the difference in the families fitted with both, and the paired difference.
""")

code(r"""
provenance('tab:draws')
def s4_ci4(x, rng, B=4000):
    # mean and 95% bootstrap interval over families, as ci() of code/analysis/win4.py
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    bs = x[rng.integers(0, len(x), (B, len(x)))].mean(1)
    return [float(x.mean())] + [float(v) for v in np.percentile(bs, [2.5, 97.5])]
def s4_se4(x, rng, B=2000):
    # standard error of the mean over families (bootstrap), as se() of win4.py
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.std(x[rng.integers(0, len(x), (B, len(x)))].mean(1)))

# the fits with at most 14 genomes per class: one row per window, family and draw (four draws)
s4_S4 = s4_SEEDS[:4]
s4_n14_fd = pd.concat([s4_derive(s4_runs(['n14_s%d_t%s' % (s, w) for s in s4_S4])).assign(w=w) for w in s4_WN], ignore_index=True)
s4_n14_fam = s4_n14_fd.drop(columns='seed').groupby(['w', 'cog']).mean(numeric_only=True)
print('family-draws with at most 14 genomes per class:', s4_n14_fd.groupby('w').size().to_dict())
display(s4_n14_fd[['w', 'cog', 'seed', 'n', 'L', 'free', 'cnt', 'red']].head())
""")

code(r"""
s4_rng4 = np.random.default_rng(1); rows = []; s4_paired = {}
for w in s4_WN:
    P14 = s4_n14_fam.loc[w]; P32 = s4_P[w]; d14 = s4_n14_fd[s4_n14_fd.w == w]; d32 = s4_fd[s4_fd.w == w]
    free = s4_ci4(P14.free, s4_rng4); se = s4_se4(P14.free, s4_rng4)                     # excess with at most 14
    cnt = s4_ci4(P14.cnt, s4_rng4); red = s4_ci4(P14.red, s4_rng4)                       # its counts and rate per class on RED
    n32 = s4_ci4(P32.free, s4_rng4)                                                      # at most 32 again
    cm = P14.index.intersection(P32.index); common = s4_ci4(P14.free[cm] - P32.free[cm], s4_rng4)      # families fitted with both
    # paired: the same family and draw with both sample sizes -> difference -> mean over draws -> mean over families
    j = d14.merge(d32[['cog', 'seed', 'free']], on=['cog', 'seed'], suffixes=('', '_32'))
    j['d'] = j.free - j.free_32; s4_paired[w] = j; paired = s4_ci4(j.groupby('cog').d.mean(), s4_rng4)
    by_seed = [d14[d14.seed == s].groupby('cog').free.mean().mean() for s in s4_S4]
    rows.append(dict(w=w, fam=len(P14), n=P14.n.mean(), free=free[0], free_lo=free[1], free_hi=free[2], se=se, by_seed=by_seed,
                     pairs=len(j), paired_fam=j.cog.nunique(), paired=paired[0], paired_lo=paired[1], paired_hi=paired[2]))
s4_n14 = pd.DataFrame(rows).set_index('w')
display(s4_n14.drop(columns='by_seed').round(2))
""")

code(r"""
# Table S9 from s4_windows (at most 32) and s4_n14 (at most 14), compared with the stored table and with win4.json
A_, B_ = s4_windows, s4_n14
s4_tab_draws = pd.DataFrame({
    'window (deg C)': s4_LAB, 'families': ['%d' % v for v in A_.fam], 'genomes per class': ['%.1f' % v for v in A_.n],
    'excess': [s4_iv(v) for v in zip(A_.free, A_.free_lo, A_.free_hi)], 'single draws (range)': ['%s to %s' % (s4_num(min(v)), s4_num(max(v))) for v in A_.by_seed],
    's.d. of draws': ['%.1f' % v for v in A_.sd_draws], 'families (14)': ['%d' % v for v in B_.fam], 'genomes per class (14)': ['%.1f' % v for v in B_.n],
    'excess (14)': [s4_iv(v) for v in zip(B_.free, B_.free_lo, B_.free_hi)], '14 minus 32, same draws': [s4_iv(v) for v in zip(B_.paired, B_.paired_lo, B_.paired_hi)]})
s4_stored_draws = show_table('tab_draws'); s4_compare(s4_tab_draws, s4_stored_draws, 'tab_draws')

s4_Q = json.load(open('results/analysis/win4.json'))
for w in s4_WN:
    q = s4_Q['n14']['windows'][w]; r = s4_n14.loc[w]
    assert np.allclose([r.fam, r.n, r.se, r.pairs, r.paired_fam], [q['fam'], q['n'], q['se'], q['paired']['pairs'], q['paired']['fam']], rtol=0, atol=1e-9)
    assert np.allclose([r.free, r.free_lo, r.free_hi], q['free'], rtol=0, atol=1e-9) and np.allclose([r.paired, r.paired_lo, r.paired_hi], q['paired']['diff'], rtol=0, atol=1e-9)
    assert np.allclose(r.by_seed, q['by_seed'], rtol=0, atol=1e-9)
print('at most 14 genomes per class: excess, single draws and paired differences agree with win4.json to 1e-9')
""")

md(r"""
**Panel B and Table S10: the jackknife over phyla.** The intervals so far are over families, but the genomes of all
families come from the same phyla, and a few phyla could carry the excess of a window. In the first two draws of
every window (71001 and 72001) each phylum in turn was left out of both classes and both classes were fitted again
(runs `jack_s<draw>_t<window>`). A row of these files is one family-draw: the fit of the whole sample (`D_t`, `D_m`,
tree lengths `len_*`, RED spanned `red_*`) and, in the column `jack`, one entry per phylum removed,
`phylum:D_t:D_m:len_t:len_m:red_t:red_m:n_t:n_m`. A phylum is not removed from a family-draw in which a class would
keep fewer than six genomes; there the family-draw keeps its estimate with all phyla.

With $\hat\theta$ the excess of the window with all phyla and $\hat\theta_{(-p)}$ the excess when phylum $p$ is
removed from every family-draw from which it can be removed (mean over the draws of a family, then over families),
the delete-one jackknife gives the standard error over the $g$ phyla of the window

$$\mathrm{s.e.}_{\mathrm{phyla}}=\sqrt{\frac{g-1}{g}\sum_{p=1}^{g}\big(\hat\theta_{(-p)}-\bar\theta_{(\cdot)}\big)^2},\qquad
\bar\theta_{(\cdot)}=\frac1g\sum_p\hat\theta_{(-p)} .$$

The phyla of a window are those present in the genomes drawn for its family-draws, whether or not they could be
removed anywhere. The last column of Table S10 and the thin bars of panel B combine the two sources of error for the
estimate from eight draws: $\pm1.96\,\sqrt{\mathrm{s.e.}_{\mathrm{families}}^2+\mathrm{s.e.}_{\mathrm{phyla}}^2}$.
""")

code(r"""
# the jackknife runs: one row per window, family and draw (two draws), with the fit of the whole sample
s4_S2 = s4_SEEDS[:2]
s4_jack = pd.concat([s4_runs(['jack_s%d_t%s' % (s, w) for s in s4_S2], strcols=('cog', 'jack')).assign(w=w) for w in s4_WN], ignore_index=True)
s4_jack['dD'] = s4_jack.D_t - s4_jack.D_m                                              # excess with all phyla
s4_jack['lrr'] = np.log(s4_jack.len_t / s4_jack.len_m) - np.log(s4_jack.red_t / s4_jack.red_m)
display(s4_jack[['w', 'cog', 'seed', 'n', 'nphyla', 'L', 'D_t', 'D_m', 'dD']].head(3)); print('one entry of the column jack:', s4_jack.jack.iloc[0].split(';')[0])

# long form: one row per window, family, draw and phylum removed, with the excess of the fit without the phylum
rows = []
for r in s4_jack.itertuples():
    for e in str(r.jack).split(';'):
        if ':' not in e: continue
        q = e.split(':'); rows.append((r.w, r.cog, r.seed, q[0], float(q[1]) - float(q[2])))
s4_jack_long = pd.DataFrame(rows, columns=['w', 'cog', 'seed', 'phylum', 'dD_without'])
print('fits without one phylum: %d (family-draws: %d)' % (len(s4_jack_long), len(s4_jack))); display(s4_jack_long.head(3))
""")

code(r"""
def s4_jk_se(v):
    v = np.asarray(v, float); g = len(v); return float(np.sqrt((g - 1) / g * ((v - v.mean()) ** 2).sum()))

s4_rng3 = np.random.default_rng(3); rows = []; shifts = []      # win4.py starts a new generator (seed 3) for this part
for w in s4_WN:
    whole = s4_jack[s4_jack.w == w].set_index(['cog', 'seed']); lng = s4_jack_long[s4_jack_long.w == w]
    # phyla of the window: those of the genomes drawn for these family-draws (both classes)
    x = s4_draws[(s4_draws.w == w) & s4_draws.seed.isin(s4_S2)].merge(whole.reset_index()[['cog', 'seed']], on=['cog', 'seed'])
    phyla = sorted(set(x.ph) | set(lng.phylum))
    # family-draws x phyla: the excess without the phylum; where it was not removed, the excess with all phyla
    M = lng.pivot(index=['cog', 'seed'], columns='phylum', values='dD_without').reindex(index=whole.index, columns=phyla)
    M = M.apply(lambda col: col.fillna(whole.dD))
    Pw = whole.groupby(level='cog')[['dD', 'lrr']].mean()                              # family means over the two draws
    theta = float(Pw.dD.mean()); theta_without = M.groupby(level='cog').mean().mean()  # with all phyla; without each phylum
    se_fam = s4_se4(Pw.dD, s4_rng3); s4_se4(Pw.lrr, s4_rng3)                           # (the script also takes the s.e. of the tree length ratio here)
    sh = theta_without - theta; top = sh.abs().sort_values(ascending=False).index[:2]
    rows.append(dict(w=w, fam=len(Pw), phyla=len(phyla), theta=theta, se_fam=se_fam, se_phyla=s4_jk_se(theta_without), min=theta_without.min(), max=theta_without.max(),
                     top=', '.join('%s %s' % (p, s4_num(sh[p], '%+.1f')) for p in top)))
    shifts.append(pd.DataFrame({'w': w, 'phylum': theta_without.index, 'excess_without': theta_without.values, 'shift': sh.values}))
s4_jk = pd.DataFrame(rows).set_index('w'); s4_jk_shifts = pd.concat(shifts, ignore_index=True)

# the script next draws a joint bootstrap of the five window means of these two draws (for the line through the windows quoted in
# SI paragraph "Phyla"); we do not use it, and only make the same call so that the generator stays in step
nW = s4_jack.cog.nunique(); s4_rng3.integers(0, nW, (4000, nW))
# the estimate of the paper (eight draws) with both errors in quadrature
s4_jk['excess8'] = s4_windows.free; s4_jk['se_fam8'] = [s4_se4(s4_P[w].free, s4_rng3) for w in s4_WN]
s4_jk['se_both8'] = np.hypot(s4_jk.se_fam8, s4_jk.se_phyla)
s4_jk['lo8'] = s4_jk.excess8 - 1.96 * s4_jk.se_both8; s4_jk['hi8'] = s4_jk.excess8 + 1.96 * s4_jk.se_both8
display(s4_jk.round(2))
""")

code(r"""
J_ = s4_jk
s4_tab_jack = pd.DataFrame({
    'window (deg C)': s4_LAB, 'families': ['%d' % v for v in J_.fam], 'phyla': ['%d' % v for v in J_.phyla], 'excess': ['%.1f' % v for v in J_.theta],
    's.e. families': ['%.1f' % v for v in J_.se_fam], 's.e. phyla': ['%.1f' % v for v in J_.se_phyla],
    'without one phylum (range)': ['%s to %s' % (s4_num(a), s4_num(b)) for a, b in zip(J_['min'], J_['max'])], 'largest shifts': list(J_.top),
    'eight draws': ['%.1f (%s, %s)' % (e, s4_num(a), s4_num(b)) for e, a, b in zip(J_.excess8, J_.lo8, J_.hi8)]})
s4_stored_jack = show_table('tab_jack'); s4_compare(s4_tab_jack, s4_stored_jack, 'tab_jack')

for w in s4_WN:
    q = s4_Q['jack']['windows'][w]; r = s4_jk.loc[w]; p = q['paper']
    assert np.allclose([r.fam, r.phyla, r.theta, r.se_fam, r.se_phyla, r['min'], r['max']], [q['fam'], q['phyla'], q['theta'], q['se_fam'], q['se_phyla'], q['min'], q['max']], rtol=0, atol=1e-9), w
    assert np.allclose([r.excess8, r.se_fam8, r.se_both8, r.lo8, r.hi8], [p['excess'], p['se_fam'], p['se_both'], p['lo'], p['hi']], rtol=0, atol=1e-9), w
    s = s4_jk_shifts[s4_jk_shifts.w == w].set_index('phylum')['shift']
    assert set(s.index) == set(q['shifts']) and np.allclose(s.values, [q['shifts'][k] for k in s.index], rtol=0, atol=1e-9), w
print('jackknife over phyla: estimates, both standard errors, every shift and the intervals for eight draws agree with win4.json to 1e-9')
""")

md(r"""
**Panel C and Table S11: mesophiles of 35 against 26 °C.** The set has no bacterial genome predicted above 40 and
below 50 °C, so the windows cannot be continued towards the mesophiles. Instead the mesophiles of 33 to 38 °C (the
warm class, in the files class `t`) were compared with those of 20 to 27 °C (the cool class, `m`), in eight draws,
with four ways of drawing the classes (the "arms"; runs `<arm>_s<draw>`):

| arm | how the classes are drawn |
|---|---|
| `meso` | as the thermophiles and mesophiles of a window |
| `mesofree` | the same, from genomes whose isolation source is annotated and is not a host |
| `mesobal` | balanced: per phylum the same number of orders in the two classes, per pair of orders the same number of genomes |
| `mesomatch` | balanced and matched: of 256 balanced draws of a family, the one in which the trees of the two classes span the most similar RED |

The estimate with free branch lengths depends on how much divergence the sample of each class spans (SI paragraph
"The divergence spanned by the two classes"), which is why the arms differ in the ratio of the RED spanned, and why
panel C plots the excess against this ratio. The model is that of step 3, $\gamma\Delta\Delta G$ for the growth
temperatures of the genomes drawn (about 35 against 26 °C), computed with the same function.

Everything is processed as for the windows: differences per family-draw, the temperatures of the genomes drawn and
the model, means over the draws of a family.
""")

code(r"""
s4_ARMS = ['meso', 'mesofree', 'mesobal', 'mesomatch']
s4_meso_fd = pd.concat([s4_derive(s4_runs(['%s_s%d' % (a, s) for s in s4_SEEDS])).assign(arm=a) for a in s4_ARMS], ignore_index=True)
s4_meso_draws = pd.concat([s4_read_draws('%s_s%d' % (a, s), arm=a, seed=s) for a in s4_ARMS for s in s4_SEEDS], ignore_index=True)
s4_meso_fd = s4_with_model(s4_meso_fd, s4_meso_draws, 'arm'); assert s4_meso_fd.T_t.notna().all()
s4_meso_fd['minus_model'] = s4_meso_fd.free - s4_meso_fd['pred_Tg+14']                # excess minus model
print('family-draws per arm:', s4_meso_fd.groupby('arm', sort=False).size().to_dict())
display(s4_meso_fd[['arm', 'cog', 'seed', 'n', 'L', 'T_t', 'T_m', 'free', 'cnt', 'red', 'lr', 'lred', 'lrr', 'pred_Tg+14']].head())
s4_meso_fam = s4_meso_fd.drop(columns='seed').groupby(['arm', 'cog']).mean(numeric_only=True)
""")

md(r"""
The intervals again follow the order of calls of `win4.py`, which starts a new generator (seed 4) for this part:
first, for each arm, the excess with free branch lengths and its standard error, the counts, the rate per class on
RED, the excess minus the model, and the two tree length ratios. The interval of the RED spanned (row 4 of Table S11)
is computed later in the script, in a block that compares the two classes in other properties of their genomes
(genome size, GC content, share of metagenome-assembled and of host-associated genomes; covariates of
`data/rate_cov.tsv`, differences warm minus cool of the class means per family-draw). The second loop of the cell
repeats that block as far as the intervals go.
""")

code(r"""
s4_rng5 = np.random.default_rng(4); rows = {}
for a in s4_ARMS:
    P = s4_meso_fam.loc[a]
    r = dict(fam=len(P), n=P.n.mean(), Tt=P.T_t.mean(), Tm=P.T_m.mean(), free=s4_ci4(P.free, s4_rng5), se=s4_se4(P.free, s4_rng5),
             counts=s4_ci4(P.cnt, s4_rng5), red=s4_ci4(P.red, s4_rng5), model=[P['pred_Tg+14'].mean(), P.pred_Tg.mean(), P['pred_Tg+25'].mean()],
             minus_model=s4_ci4(P.minus_model, s4_rng5))
    r['len_ratio'] = list(np.exp(s4_ci4(P.lr, s4_rng5))); r['len_ratio_red'] = list(np.exp(s4_ci4(P.lrr, s4_rng5))); rows[a] = r

# differences between the classes in properties of the genomes drawn (warm minus cool), per family-draw
s4_cov = pd.read_csv('data/rate_cov.tsv', sep='\t').set_index('acc')[['genome_size', 'gc_percentage', 'mag', 'host_any']]
x = s4_meso_draws.join(s4_cov, on='acc'); x['ls'] = np.log(x.genome_size)
g = x.groupby(['arm', 'cog', 'seed', 'cls'])[['ls', 'gc_percentage', 'mag', 'host_any']].mean().unstack('cls')
s4_meso_cov = pd.DataFrame({k: g[c]['t'] - g[c]['m'] for k, c in (('dls', 'ls'), ('dgc', 'gc_percentage'), ('dmag', 'mag'), ('dhost', 'host_any'))}).reset_index()
s4_meso_fd = s4_meso_fd.merge(s4_meso_cov, on=['arm', 'cog', 'seed'], how='left')
for a in s4_ARMS:
    Pq = s4_meso_fd[s4_meso_fd.arm == a].groupby('cog')[['lr', 'lred', 'dls', 'dgc', 'dmag', 'dhost']].mean()
    rows[a]['class_differences'] = {k: s4_ci4(Pq[k].dropna(), s4_rng5) for k in ('lr', 'lred', 'dls', 'dgc', 'dmag', 'dhost')}
    rows[a]['red_ratio'] = list(np.exp(rows[a]['class_differences']['lred']))          # RED spanned, warm / cool (geometric mean)
s4_meso = pd.DataFrame(rows).T
display(pd.DataFrame({a: {k: (s4_iv(v, '%.3f') if 'ratio' in k else s4_iv(v, '%.2f')) for k, v in rows[a].items() if isinstance(v, list)} for a in s4_ARMS}))
""")

code(r"""
M_ = s4_meso
s4_tab_meso = pd.DataFrame({a: ['%d' % M_.fam[a], '%.1f' % M_.n[a], '%.1f / %.1f' % (M_.Tt[a], M_.Tm[a]), '%.3f (%.3f, %.3f)' % tuple(M_.red_ratio[a]),
                                s4_iv(M_.free[a]), s4_iv(M_.counts[a]), s4_iv(M_.red[a]), '%.1f (%.1f, %.1f)' % tuple(M_.model[a]), s4_iv(M_.minus_model[a]),
                                '%.3f (%.3f, %.3f)' % tuple(M_.len_ratio[a]), '%.3f (%.3f, %.3f)' % tuple(M_.len_ratio_red[a])] for a in s4_ARMS})
s4_tab_meso.insert(0, 'quantity', ['families', 'genomes per class', 'growth temperature, warm / cool ( deg C)', 'RED spanned, warm / cool', 'Delta D, free branch lengths', 'Delta D, counts',
                                   'Delta D, rate per class on RED', 'model, gammaddG', 'Delta D with free branch lengths minus model', 'tree length, warm / cool', 'tree length per RED, warm / cool'])
s4_stored_meso = show_table('tab_meso'); s4_compare(s4_tab_meso, s4_stored_meso, 'tab_meso')

for a in s4_ARMS:
    q = s4_Q['meso'][a]; r = s4_meso.loc[a]
    assert np.allclose([r.fam, r.n, r.Tt, r.Tm, r.se], [q['fam'], q['n'], q['Tt'], q['Tm'], q['se']], rtol=0, atol=1e-9), a
    for k, kq in (('free', 'free'), ('counts', 'counts'), ('red', 'red'), ('minus_model', 'minus_model'), ('len_ratio', 'lr_ci'), ('len_ratio_red', 'lrr_ci')):
        assert np.allclose(r[k], q[kq], rtol=0, atol=1e-9), (a, k)
    assert np.allclose(r.model, [q['pred'], q['pred_Tg'], q['pred_Tg25']], rtol=0, atol=1e-9), a
    for k, v in r.class_differences.items(): assert np.allclose(v, q['class_differences'][k], rtol=0, atol=1e-9), (a, k)
print('mesophiles of 35 against 26 deg C: every number of Table S11 and the differences between the classes agree with win4.json to 1e-9')
""")

md(r"""
**The plotted values of Fig. S5.** Three tidy frames, one per panel: `s4_figS5a` (one row per window and sample
size, with the list of single-draw means), `s4_figS5b` (one row per window; `s4_jk_shifts` holds the estimates
without one phylum, one row per window and phylum) and `s4_figS5c` (one row per arm and estimator).
""")

code(r"""
# A: at most 32 (eight draws) and at most 14 (four draws); x: mean growth temperature of the thermophiles drawn (n <= 32)
s4_figS5a = pd.concat([
    pd.DataFrame({'w': s4_WN, 'sample': 'at most 32', 'x': s4_Tt, 'value': s4_windows.free.values, 'lo': s4_windows.free_lo.values, 'hi': s4_windows.free_hi.values,
                  'single_draws': list(s4_windows.by_seed), 'x_draws': s4_Tt - 0.9}),
    pd.DataFrame({'w': s4_WN, 'sample': 'at most 14', 'x': s4_Tt + 1.3, 'value': s4_n14.free.values, 'lo': s4_n14.free_lo.values, 'hi': s4_n14.free_hi.values,
                  'single_draws': list(s4_n14.by_seed), 'x_draws': s4_Tt + 2.2})], ignore_index=True)
# B: eight draws with the interval over families and over families and phyla; two draws of the jackknife
s4_figS5b = pd.DataFrame({'w': s4_WN, 'x': s4_Tt, 'excess8': s4_windows.free.values, 'lo_families': s4_windows.free_lo.values, 'hi_families': s4_windows.free_hi.values,
                          'lo_families_phyla': s4_jk.lo8.values, 'hi_families_phyla': s4_jk.hi8.values, 'x_jack': s4_Tt + 1.5, 'excess2': s4_jk.theta.values})
# C: three arms, two estimators, against the RED spanned by the warm class relative to the cool class
s4_figS5c = pd.DataFrame([dict(arm=a, estimator=est, x=s4_meso.red_ratio[a][0], value=s4_meso[k][a][0], lo=s4_meso[k][a][1], hi=s4_meso[k][a][2])
                          for a in ('meso', 'mesobal', 'mesomatch') for est, k in (('counts', 'counts'), ('free branch lengths', 'free'))])
s4_model_meso = s4_meso.model['mesomatch']                 # model for the matched arm: Tg + 14 K, Tg, Tg + 25 K
display(s4_figS5a.drop(columns='x_draws').round(2)); display(s4_figS5b.round(2)); display(s4_figS5c.round(3))
""")

code(r"""
def s4_small(a, x, v, col=EXC):
    v = np.sort(np.asarray(v, float)); a.plot(np.full(len(v), x), v, 'o', ms=1.9, mfc=col, mec='none', alpha=0.55, zorder=2)
def s4_key(a, x, y, txt, mk='o', fill=True, ms=4.4, col=EXC, dx=0.05, mew=1.1, **kw):
    a.plot([x], [y], marker=mk, ms=ms, mfc=col if fill else 'white', mec=col, mew=mew, ls='none', transform=a.transAxes, clip_on=False, zorder=5, **kw)
    a.text(x + dx, y, txt, transform=a.transAxes, va='center', ha='left', color=INK)

plt.rcParams['font.size'] = 7          # text size of the paper figures (pstyle)
fig, (aa, ab, ac) = plt.subplots(1, 3, figsize=(W2, 6.4 / 2.54), gridspec_kw=dict(width_ratios=[1, 1, 0.95]))
# A: draws and sample size
for r in s4_figS5a.itertuples(): s4_small(aa, r.x_draws, r.single_draws)
q = s4_figS5a[s4_figS5a['sample'] == 'at most 14']; pts(aa, q.x.values, q.value.values, q.lo.values, q.hi.values, col=EXC, filled=False, ms=3.6)
q = s4_figS5a[s4_figS5a['sample'] == 'at most 32']; pts(aa, q.x.values, q.value.values, q.lo.values, q.hi.values, col=EXC, z=4)
s4_key(aa, 0.06, 0.945, 'at most 32 genomes per class'); s4_key(aa, 0.06, 0.865, 'at most 14', fill=False, ms=3.6)
s4_key(aa, 0.06, 0.785, 'single draws', ms=1.9, mew=0, alpha=0.55)
aa.set_ylabel('excess information ' + DDp)
# B: phyla
for r in s4_figS5b.itertuples():
    ab.plot([r.x, r.x], [r.lo_families_phyla, r.hi_families_phyla], color=EXC, lw=0.9, zorder=3, solid_capstyle='butt')
    ab.plot([r.x, r.x], [r.lo_families, r.hi_families], color=EXC, lw=2.6, zorder=3, solid_capstyle='butt')
    ab.plot([r.x], [r.excess8], 'o', ms=4.4, mfc=EXC, mec=EXC, mew=1.1, zorder=4)
    sh = s4_jk_shifts[s4_jk_shifts.w == r.w].excess_without.values
    ab.plot(np.full(len(sh), r.x_jack), sh, marker='_', ms=5.0, mew=0.6, color=EXC, alpha=0.6, ls='none', zorder=2)
    ab.plot([r.x_jack], [r.excess2], 'o', ms=3.6, mfc='white', mec=EXC, mew=1.1, zorder=4)
ax_, ay = 0.06, 0.945
ab.plot([ax_, ax_], [ay - 0.045, ay + 0.045], color=EXC, lw=2.6, transform=ab.transAxes, solid_capstyle='butt', clip_on=False)
ab.text(ax_ + 0.05, ay, 'interval over families', transform=ab.transAxes, va='center', color=INK)
ab.plot([ax_, ax_], [ay - 0.125, ay - 0.035], color=EXC, lw=0.9, transform=ab.transAxes, solid_capstyle='butt', clip_on=False)
ab.text(ax_ + 0.05, ay - 0.08, 'over families and phyla', transform=ab.transAxes, va='center', color=INK)
ab.plot([ax_], [ay - 0.16], marker='_', ms=5.0, mew=0.6, color=EXC, alpha=0.8, ls='none', transform=ab.transAxes, clip_on=False)
ab.text(ax_ + 0.05, ay - 0.16, 'without one phylum', transform=ab.transAxes, va='center', color=INK)
lo = min(-1.5, s4_figS5b.lo_families_phyla.min() - 1.0); hi = max(s4_figS5b.hi_families_phyla.max(), s4_figS5a.hi.max()) + 6.5
for a in (aa, ab):
    zero(a); grid(a); a.set_ylim(lo, hi); a.set_xlabel('growth temperature (' + DEG + ')'); a.set_xlim(47.5, 77); a.set_xticks([50, 55, 60, 65, 70, 75])
plt.setp(ab.get_yticklabels(), visible=False)
# C: warm against cool mesophiles; line and band: the model for the matched arm
ac.axhspan(s4_model_meso[1], s4_model_meso[2], color=PALE, alpha=0.5, lw=0, zorder=1); ac.axhline(s4_model_meso[0], color=INK2, lw=1.0, zorder=2)
NAMES = {'meso': 'as in the\nwindows', 'mesobal': 'balanced', 'mesomatch': 'balanced\nand matched'}
for arm, q in s4_figS5c.groupby('arm', sort=False):
    c = q[q.estimator == 'counts'].iloc[0]; f = q[q.estimator == 'free branch lengths'].iloc[0]
    pts(ac, [c.x], c.value, c.lo, c.hi, col=EXC, filled=False, marker='s', ms=3.8); pts(ac, [f.x], f.value, f.lo, f.hi, col=EXC, z=4)
    if arm == 'mesomatch': ac.text(c.x, c.lo - 0.5, NAMES[arm], ha='center', va='top', color=INK, linespacing=1.1)
    else: ac.text(f.x, f.hi + 0.5, NAMES[arm], ha='center', va='bottom', color=INK, linespacing=1.1)
zero(ac); grid(ac); ac.set_xlim(0.985, 1.185); ac.set_xticks([1.0, 1.05, 1.1, 1.15]); ac.set_xticklabels(['1.00', '1.05', '1.10', '1.15'])
ac.set_ylim(-8.6, 10.5); ac.set_yticks([-5, 0, 5, 10]); ac.set_xlabel('RED spanned, warm / cool class')
ac.set_ylabel('excess of mesophiles at 35 ' + DEG + '\nover mesophiles at 26 ' + DEG + ' (bits per domain)', linespacing=1.15)
s4_key(ac, 0.06, 0.945, 'free branch lengths'); s4_key(ac, 0.06, 0.865, 'counts', mk='s', fill=False, ms=3.8)
ac.text(1.183, s4_model_meso[0] + 0.25, 'model', color=INK2, ha='right', va='bottom')
fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=1.6); s4_letters(fig, [aa, ab, ac]); plt.show()
""")

md(r"""
#### SI Tables S10 and S11. Jackknife over phyla, and the comparison among mesophiles

Table S10 belongs to panel B of Fig. S5 and Table S11 to panel C; both were rebuilt and compared with the stored
tables in the cells above (`s4_tab_jack`, `s4_tab_meso`).

Data frames in memory: `s4_n14_fd` and `s4_n14_fam` (at most 14 genomes per class: per family-draw, per family),
`s4_paired` (per window, the family-draws fitted with both sample sizes), `s4_jack` (one row per family-draw of the
jackknife), `s4_jack_long` (one row per family-draw and phylum removed), `s4_jk` and `s4_jk_shifts` (per window; per
window and phylum), `s4_meso_fd`, `s4_meso_fam` and `s4_meso_draws` (the comparison among mesophiles: per
family-draw, per family, per genome drawn), `s4_meso` (per arm), and the three frames of Fig. S5. Two questions
that they answer directly follow: which phyla move the excess of a window most when they are left out, and how many
distinct genomes the eight draws of a window use.
""")

code(r"""
# the three largest shifts per window (estimate without the phylum minus the estimate with all phyla, bits)
q = s4_jk_shifts.assign(a=s4_jk_shifts['shift'].abs()).sort_values(['w', 'a'], ascending=[True, False]).groupby('w').head(3)
display(q.drop(columns='a').round(2).style.hide(axis='index'))

# distinct genomes used by the fitted family-draws of the eight draws (SI paragraph "Samples")
x = s4_draws.merge(s4_fd[['w', 'seed', 'cog']], on=['w', 'seed', 'cog'])
used = x.groupby(['w', 'cls']).acc.nunique().unstack('cls').rename(columns={'t': 'thermophile genomes used', 'm': 'mesophile genomes used'})
used['thermophile pool'] = [len(s4_pool[w]) for w in used.index]; used['phyla of the genomes used'] = x.groupby('w').ph.nunique()
display(used)
print('over all windows: %d thermophile genomes, %d of the %d mesophile genomes, %d phyla'
      % (x[x.cls == 't'].acc.nunique(), x[x.cls == 'm'].acc.nunique(), len(s4_meso_pool), x.ph.nunique()))
""")
