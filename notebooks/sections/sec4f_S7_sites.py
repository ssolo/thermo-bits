# Section file: SI section S7 (sites): SI Fig. S8 (tilt of accepted substitutions) and burial. Prefix of the globals: s7_
md(r"""
### SI section S7. Sites: language models, the tilt of accepted substitutions and burial

#### SI Fig. S8. Steepening of selection measured on accepted substitutions (SI section S7.2)

*Supports: main text, "Sites", and Methods, "Language models and tilt".*

**What it shows.** If all sites contribute additively to stability, a higher requirement steepens selection at
every site by a fraction $\varepsilon$. The figure measures this on the substitutions that were accepted: the tilt
of accepted substitutions toward favorable scores of a structure-conditioned language model (ProSST), in
thermophiles relative to mesophiles, $\kappa_t/\kappa_m-1$. Points are pairs of sequences binned by identity. The
line and band are the estimate over all pairs matched on family and identity, and the dashed line is the estimate
with all pairs of a family pooled. The grey band is what the estimator returns for selection steeper by 3 to 7% in
simulations with exact site scores.

**How to read it.** The pooled estimate and the matched estimate differ several fold. The text ("Sites") gives both
and discusses the two explanations.

**What the tilt is.** Take two sequences of the same class (thermophiles or mesophiles) and the same family. Every
site at which they differ is a substitution that was *accepted* somewhere along the path between them. The language
model gives every single substitution of the first sequence a score, $s=\ln p(\mathrm{mutant})/p(\mathrm{native})$,
so the accepted substitution can be compared with the *possible* ones: the 19 alternatives of the residue of the
first sequence at the same site. If selection did not care about $s$, accepted substitutions would have the scores of
the possible ones. They do not: accepted substitutions are enriched at favorable scores. The tilt $\kappa$ of a set of
substitutions is the exponent of the exponential reweighting of the possible substitutions that reproduces the mean
score of the accepted ones,

$$\langle s\rangle_{\mathrm{possible},\kappa}\equiv\frac{\sum_{\mathrm{possible}}s\,e^{\kappa s}}{\sum_{\mathrm{possible}}e^{\kappa s}}
=\langle s\rangle_{\mathrm{accepted}} .$$

**Why it should be steeper in thermophiles: the site relation.** For a site $i$ whose stationary distribution is a
tilt of the background, $\psi_i(a)\propto\varphi(a)\,e^{-\lambda e_i(a)}$ ($e_i(a)$ the contribution of residue $a$
to the energy), the information of the site is $\mathcal{D}_i=-\lambda\langle e_i\rangle-\ln Z_i$ and
$d\mathcal{D}_i/d\lambda=\lambda\,\mathrm{Var}_{\psi_i}(e_i)$. Since
$\mathrm{Var}_{\psi_i}[\ln(\psi_i/\varphi)]=\lambda^2\mathrm{Var}_{\psi_i}(e_i)$, a small steepening
$\varepsilon=\Delta\lambda/\lambda$ gives, summed over sites,

$$\Delta\mathcal{D}=\varepsilon\sum_i\mathrm{Var}_{\psi_i}[\ln(\psi_i/\varphi)],\qquad
\varepsilon=\frac{\Delta\lambda}{\lambda}=\frac{\lambda\,\Delta\Delta G}{\sum_i\mathrm{Var}_{\psi_i}[\ln(\psi_i/\varphi)]}
\qquad\text{(SI Eq. S9)}.$$

For Gaussian site energies and $\lambda=\gamma$ the sum is $\gamma hL$, so that $\varepsilon=\Delta\Delta G/(hL)$: for
the growth temperatures of the samples used here (63.0 and 34.5 °C), 140 residues and $h=1$ kcal/mol the model expects
$\varepsilon=5.7\%$. (The scripts `burial_eq5.py` and `figS_tilt.py` call this relation "Eq. 5", its number in an
earlier draft; in the paper it is SI Eq. S9.)

**The estimator.** The tilt itself rises with the identity of the pair, and thermophile pairs are more alike, so
the two classes have to be compared at matched identity. The paper fits, by maximum likelihood, one tilt
$\kappa_{fb}$ per family $f$ and bin $b$ of pair identity, shared by the two classes, and one steepening
$\varepsilon$ of the thermophiles: in each cell $(f,b)$ the accepted scores of a class are distributed as the
possible ones weighted by $e^{\kappa_{fb}(1+\varepsilon)s}$ in thermophiles and $e^{\kappa_{fb}s}$ in mesophiles.
$\varepsilon$ is found by profile likelihood on a grid (for each $\varepsilon$, every $\kappa_{fb}$ is maximized),
with a bootstrap over families.

**Script and inputs.** `code/figures/figS_tilt.py` reads `results/analysis/tilt_ml.npz` and `tilt_calib.npz`,
written by `code/analysis/tilt_ml.py` and `tilt_calib.py` from the accepted substitutions in `results/plm`
(`code/pipeline/08_plm_structure`, language model scores computed on GPUs). The table of accepted and possible
substitutions, `results/plm/accept_curves2.npz`, is the stored product from which we start: everything after it
(the tilts, the maximum likelihood fit and its bootstrap, the calibration) is computed below.
""")

code(r"""
provenance('fig:tilt')
""")

md(r"""
**Step 1. The counts of accepted and possible substitutions.** The stored table has, for each of 756 families, each
class (0 thermophiles, 1 mesophiles), each of 10 bins of pair identity and each of 36 bins of score (width 0.5, from
$-14$ to 4), the number of accepted substitutions (`seen`) and of possible ones (`prop`). We keep the arrays for the
computation and also lay them out as a long data frame, one row per family, class, identity bin and score bin that
is not empty.
""")

code(r"""
s7_Z = np.load('results/plm/accept_curves2.npz')
s7_E, s7_IDE = s7_Z['edges'], s7_Z['idedges']                  # edges of the score bins and of the identity bins
s7_S, s7_P = s7_Z['seen'].astype(float), s7_Z['prop'].astype(float)   # (family, class, identity bin, score bin)
s7_fams = s7_Z['families'].astype(str)
s7_x = (s7_E[1:] + s7_E[:-1]) / 2                              # centre of each score bin: the score s used below
s7_F, s7_B = s7_S.shape[0], s7_S.shape[2]
print('array shape (families, classes, identity bins, score bins):', s7_S.shape)
print('identity bins:', s7_IDE)

s7_f, s7_c, s7_b, s7_k = np.nonzero(s7_P + s7_S > 0)
s7_cells = pd.DataFrame({'family': s7_fams[s7_f], 'cls': np.array(['thermophile', 'mesophile'])[s7_c],
                         'id_lo': s7_IDE[s7_b], 'id_hi': np.minimum(s7_IDE[s7_b + 1], 1.0), 'score': s7_x[s7_k],
                         'accepted': s7_S[s7_f, s7_c, s7_b, s7_k], 'possible': s7_P[s7_f, s7_c, s7_b, s7_k]})
display(s7_cells.head())
print(s7_cells.groupby('cls')[['accepted', 'possible']].sum().astype(int))
""")

md(r"""
**Step 2. Accepted against possible, and the tilt.** Pooled over families and identity bins: the share of accepted
and of possible substitutions in each score bin and the logarithm of their ratio. An exponential tilt would make the
log ratio a straight line of slope $\kappa$.
""")

code(r"""
s7_acc = s7_cells.groupby(['cls', 'score'])[['accepted', 'possible']].sum().reset_index()
s7_acc = s7_acc[s7_acc.accepted >= 100].copy()                 # score bins with enough accepted substitutions
s7_tot = s7_acc.groupby('cls')[['accepted', 'possible']].transform('sum')
s7_acc['log_ratio'] = np.log((s7_acc.accepted / s7_tot.accepted) / (s7_acc.possible / s7_tot.possible))
display(s7_acc[s7_acc.score.isin([-8.25, -6.25, -4.25, -2.25, -0.25, 1.75])].style.hide(axis='index').format(precision=3))

fig, a = plt.subplots(figsize=(W1, 2.2))
for s7_n, s7_col in (('mesophile', COLD), ('thermophile', HOT)):
    s7_g = s7_acc[s7_acc.cls == s7_n]; a.plot(s7_g.score, s7_g.log_ratio, 'o-', ms=2.5, lw=0.8, color=s7_col, label=s7_n)
a.set_xlabel('score of the substitution, ln p(mutant)/p(native)'); a.set_ylabel('ln accepted / possible'); a.legend(frameon=False); grid(a)
fig.tight_layout(); plt.show()
""")

md(r"""
The log ratio rises with the score over most of the range and flattens for favorable substitutions. The tilt
$\kappa$ summarizes it in one number. The function below solves the defining equation by bisection, as
`code/analysis/tilt_matched.py` does. Applied to the substitutions pooled over families within each identity bin, it
shows the two facts that force the matched comparison: the tilt rises with the identity of the pair, and thermophile
pairs are more alike.
""")

code(r"""
def s7_tilt(s, p, lo=0.0, hi=5.0, nit=60):
    # tilt k of one set: mean score of the possible substitutions (p) weighted by exp(k s) = mean score of the accepted (s)
    if s.sum() <= 0 or p.sum() <= 0: return np.nan            # an empty set has no tilt
    target = (s * s7_x).sum() / s.sum()
    for it in range(nit):
        k = (lo + hi) / 2; w = p * np.exp(k * (s7_x - s7_x.max())); m = (w * s7_x).sum() / w.sum()
        if m < target: lo = k
        else: hi = k
    return k

s7_kbin = pd.DataFrame({'id_lo': s7_IDE[:-1], 'id_hi': np.minimum(s7_IDE[1:], 1.0),
                        'k_thermo': [s7_tilt(s7_S[:, 0, b].sum(0), s7_P[:, 0, b].sum(0)) for b in range(s7_B)],
                        'k_meso': [s7_tilt(s7_S[:, 1, b].sum(0), s7_P[:, 1, b].sum(0)) for b in range(s7_B)],
                        'accepted_thermo': s7_S[:, 0].sum((0, 2)), 'accepted_meso': s7_S[:, 1].sum((0, 2))})
s7_kbin['share_thermo'] = s7_kbin.accepted_thermo / s7_kbin.accepted_thermo.sum()
s7_kbin['share_meso'] = s7_kbin.accepted_meso / s7_kbin.accepted_meso.sum()
display(s7_kbin.style.hide(axis='index').format({'k_thermo': '{:.3f}', 'k_meso': '{:.3f}', 'accepted_thermo': '{:.0f}', 'accepted_meso': '{:.0f}', 'share_thermo': '{:.3f}', 'share_meso': '{:.3f}'}))
""")

md(r"""
**Step 3. The maximum likelihood fit.** In a cell (family, identity bin) with $N_c$ accepted substitutions of class
$c$ in score bins $S_c(s)$ and possible ones $P_c(s)$, the log-likelihood is

$$\ell(\kappa,\varepsilon)=\sum_{c}\Big[a_c\kappa\sum_sS_c(s)\,s-N_c\ln\frac{\sum_sP_c(s)\,e^{a_c\kappa s}}{\sum_sP_c(s)}\Big],
\qquad a_t=1+\varepsilon,\ a_m=1 .$$

It is concave in $\kappa$, with gradient $\sum_cN_ca_c(\langle s\rangle_{\mathrm{acc},c}-\langle s\rangle_{a_c\kappa})$
and curvature $-\sum_cN_ca_c^2\,\mathrm{Var}_{a_c\kappa}(s)$, so a few Newton steps find the maximum. The function
below is `cell_ll` of `code/analysis/tilt_ml.py` (40 Newton steps from $\kappa=0.25$, for all cells at once). We
evaluate it for every $\varepsilon$ of the grid of the script ($-10\%$ to $+15\%$ in steps of 0.25%) on the cells that
have accepted substitutions in both classes: `s7_LLc` holds the profile log-likelihood of every cell, one row per
cell and one column per value of $\varepsilon$. This takes about 10 seconds.
""")

code(r"""
s7_GRID = np.round(np.arange(-0.10, 0.1501, 0.0025), 4)        # grid of the steepening eps

def s7_cell_ll(Sc, Pc, eps):
    # Sc, Pc: (cells, 2 classes, score bins). Log-likelihood of every cell at this eps, maximised over its tilt k.
    a = np.array([1.0 + eps, 1.0]); N = Sc.sum(2); ok = (N > 0) & (Pc.sum(2) > 0)
    mseen = np.where(N > 0, (Sc * s7_x).sum(2) / np.maximum(N, 1), 0.0)          # mean accepted score per class
    k = np.full(Sc.shape[0], 0.25)
    for it in range(40):                                                         # Newton steps on k
        kk = k[:, None] * a[None, :]; lw = kk[:, :, None] * s7_x[None, None, :]; lw -= lw.max(2, keepdims=True)
        w = Pc * np.exp(lw); Zs = np.maximum(w.sum(2), 1e-300)
        m = (w * s7_x).sum(2) / Zs; v = (w * s7_x * s7_x).sum(2) / Zs - m * m    # mean and variance of the tilted possible scores
        g = (ok * N * a[None, :] * (mseen - m)).sum(1); h = -(ok * N * a[None, :] ** 2 * v).sum(1)
        step = np.where(h < 0, -g / np.minimum(h, -1e-12), 0.0)
        k = np.clip(k + np.clip(step, -0.2, 0.2), -2, 5)
    kk = k[:, None] * a[None, :]; lw = kk[:, :, None] * s7_x[None, None, :]; mx = lw.max(2, keepdims=True)
    lZ = np.log(np.maximum((Pc * np.exp(lw - mx)).sum(2), 1e-300)) + mx[:, :, 0] - np.log(np.maximum(Pc.sum(2), 1e-300))
    return (ok * (kk * (Sc * s7_x).sum(2) - N * lZ)).sum(1), k

# the cells: family x identity bin with accepted substitutions in both classes
s7_fi, s7_bi = np.nonzero((s7_S.sum(3) > 0).all(1))
s7_cS = np.stack([s7_S[s7_fi, 0, s7_bi], s7_S[s7_fi, 1, s7_bi]], 1); s7_cP = np.stack([s7_P[s7_fi, 0, s7_bi], s7_P[s7_fi, 1, s7_bi]], 1)
print('cells with both classes: %d; accepted substitutions in them: thermophiles %d, mesophiles %d' % (len(s7_fi), s7_cS[:, 0].sum(), s7_cS[:, 1].sum()))
s7_LLc = np.stack([s7_cell_ll(s7_cS, s7_cP, e)[0] for e in s7_GRID], 1)
s7_k0 = s7_cell_ll(s7_cS, s7_cP, 0.0)[1]                        # the tilt of every cell at eps = 0
s7_cell = pd.DataFrame({'family': s7_fams[s7_fi], 'id_lo': s7_IDE[s7_bi], 'accepted_thermo': s7_cS[:, 0].sum(1), 'accepted_meso': s7_cS[:, 1].sum(1),
                        'k_shared': s7_k0, 'eps_best': s7_GRID[s7_LLc.argmax(1)]})
display(s7_cell.head().style.hide(axis='index').format(precision=4))
""")

md(r"""
The estimate of $\varepsilon$ is the maximum of the summed profile, and the bootstrap resamples families: the
profiles of the cells are first summed per family, and 2000 times a sample of 756 families is drawn with replacement
(seed 1, as in the script) and the maximum located again. The same is done for each identity bin separately (one
$\varepsilon$ per bin, bins with at least 20 cells), and, for the dashed line of the figure, without matching on
identity: all identity bins of a family pooled into one cell.
""")

code(r"""
def s7_by_family(ll, fam_index):
    # sum the profile log-likelihoods of the cells of each family: array (families, grid)
    out = np.zeros((s7_F, len(s7_GRID))); np.add.at(out, fam_index, ll); return out

def s7_estimate(LL, nboot=2000):
    # maximum of the summed profile, and 95% interval from a bootstrap over families
    rng = np.random.default_rng(1)
    bs = [s7_GRID[int(np.argmax(LL[rng.integers(0, s7_F, s7_F)].sum(0)))] for i in range(nboot)]
    return (s7_GRID[int(np.argmax(LL.sum(0)))],) + tuple(np.percentile(bs, [2.5, 97.5]))

# (1) matched on family and identity bin: one eps for all cells
s7_matched = s7_estimate(s7_by_family(s7_LLc, s7_fi))
# (2) one eps per identity bin
s7_rows = []
for b in range(s7_B):
    s7_sel = s7_bi == b
    if s7_sel.sum() < 20: continue
    s7_rows.append((s7_IDE[b], min(s7_IDE[b + 1], 1.0), s7_sel.sum()) + s7_estimate(s7_by_family(s7_LLc[s7_sel], s7_fi[s7_sel])))
s7_bins = pd.DataFrame(s7_rows, columns=['id_lo', 'id_hi', 'families', 'eps', 'lo', 'hi'])
# (3) not matched on identity: all identity bins of a family pooled into one cell
s7_fu = np.nonzero((s7_S.sum((2, 3)) > 0).all(1))[0]
s7_uS = np.stack([s7_S[s7_fu, 0].sum(1), s7_S[s7_fu, 1].sum(1)], 1); s7_uP = np.stack([s7_P[s7_fu, 0].sum(1), s7_P[s7_fu, 1].sum(1)], 1)
s7_LLu = np.stack([s7_cell_ll(s7_uS, s7_uP, e)[0] for e in s7_GRID], 1)
s7_unmatched = s7_estimate(s7_by_family(s7_LLu, s7_fu))

s7_lines = pd.DataFrame([s7_matched, s7_unmatched], columns=['eps', 'lo', 'hi'], index=['matched on family and identity', 'all pairs of a family pooled'])
display(s7_lines.style.format('{:+.4f}'))
display(s7_bins.style.hide(axis='index').format({'id_lo': '{:.2f}', 'id_hi': '{:.2f}', 'eps': '{:+.4f}', 'lo': '{:+.4f}', 'hi': '{:+.4f}'}))
""")

md(r"""
**Step 4. Calibration: what does the estimator return for a known steepening?** `code/analysis/tilt_calib.py`
computes the expected accepted and possible substitutions exactly, for two sequences separated by a path of length
$t$ under the mutation-selection dynamics of SI section S3: a column with profile $P_k$ of the bank of 64 profiles
evolves with the rate matrix of Halpern and Bruno,
$Q_{ab}\propto S_{ab}\,\varphi_b\,\dfrac{\sigma_{ab}}{1-e^{-\sigma_{ab}}}$ with
$\sigma_{ab}=\ln\dfrac{P_k(b)/\varphi_b}{P_k(a)/\varphi_a}$ and $S$ the exchangeabilities of LG. Mesophile columns
have the profile $P_k$, thermophile columns the steeper profile $\varphi\,(P_k/\varphi)^{1+\varepsilon}$. The pair
$(a,b)$ at a site has probability $P(a)\,[e^{Qt}]_{ab}$; the pairs with $a\ne b$ are the accepted substitutions, scored
with the mesophile log-profile, $s=\ln P_k(b)-\ln P_k(a)$, in both classes (an exact score in place of the language
model), and the possible ones are the 19 alternatives of $a$. The tilts of the two classes are then compared at the
same identity. The cell defines the pieces; the bank and LG are files of `data/`.
""")

code(r"""
s7_bank = np.load('data/bank64.npy'); s7_wb = np.load('data/bank64_w.npy'); s7_wb = s7_wb / s7_wb.sum()   # 64 profiles and their weights
# amino-acid order of the bank (stated in code/pipeline/07_ratefit/rf2.py), and LG exchangeabilities permuted to it
s7_AA = re.search(r"^AA\s*=\s*'([A-Z]{20})'", open('code/pipeline/07_ratefit/rf2.py').read(), re.M).group(1)
s7_v = [float(v) for v in open('data/lg.dat').read().split()[:190]]; s7_LG = np.zeros((20, 20)); s7_n = 0
for i in range(1, 20):
    for j in range(i): s7_LG[i, j] = s7_LG[j, i] = s7_v[s7_n]; s7_n += 1
s7_perm = ['ARNDCQEGHILKMFPSTWYV'.index(a) for a in s7_AA]; s7_LG = s7_LG[np.ix_(s7_perm, s7_perm)]
s7_phi0 = (s7_wb[:, None] * s7_bank).sum(0)                     # background: the mean profile of the bank
s7_c0 = (s7_phi0[:, None] * s7_LG * s7_phi0[None, :]).sum()     # normalisation of the neutral rate

def s7_hb(prof):
    # Halpern-Bruno rate matrix of every profile, as eigenvalues and eigenvectors of its symmetrised form
    out = []
    for k in range(len(prof)):
        xx = prof[k] / s7_phi0; sab = np.log(xx[None, :]) - np.log(xx[:, None])
        with np.errstate(divide='ignore', invalid='ignore'): fix = np.where(np.abs(sab) < 1e-8, 1.0, sab / (1.0 - np.exp(-sab)))
        Q = s7_LG * s7_phi0[None, :] / s7_c0 * fix; np.fill_diagonal(Q, 0); np.fill_diagonal(Q, -Q.sum(1))
        sp = np.sqrt(prof[k]); A = sp[:, None] * Q / sp[None, :]; A = (A + A.T) / 2; lam, U = np.linalg.eigh(A); out.append((lam, U, sp))
    return out

def s7_steeper(prof, eps):
    # profiles under selection steeper by eps: phi (P/phi)^(1+eps), normalised
    t = s7_phi0[None, :] * (prof / s7_phi0[None, :]) ** (1 + eps); return t / t.sum(1, keepdims=True)

s7_score = np.log(s7_bank[:, None, :]) - np.log(s7_bank[:, :, None])           # s[k, a, b] = ln P_k(b) - ln P_k(a)
s7_sbin = np.clip(np.digitize(s7_score, s7_E) - 1, 0, len(s7_x) - 1)           # its score bin (the bins of the data)

def s7_pairs(H, prof, t):
    # expected accepted and possible substitutions per score bin, and identity, for two sequences a path t apart
    seen = np.zeros(len(s7_x)); prop = np.zeros(len(s7_x)); ident = 0.0
    alt = np.ones((20, 20)); np.fill_diagonal(alt, 0)
    for k in range(len(prof)):
        lam, U, sp = H[k]; Et = (U * np.exp(lam * t)[None, :]) @ U.T * (sp[None, :] / sp[:, None]); Et = np.clip(Et, 0, None)
        J = prof[k][:, None] * Et; ident += s7_wb[k] * np.trace(J)             # joint distribution of the pair (a, b)
        off = J.copy(); np.fill_diagonal(off, 0); pa = off.sum(1)              # pairs that differ; probability that the site differs, by a
        np.add.at(seen, s7_sbin[k].ravel(), (s7_wb[k] * off).ravel())
        np.add.at(prop, s7_sbin[k].ravel(), (s7_wb[k] * pa[:, None] * alt).ravel())
    return seen, prop, ident
""")

md(r"""
For 60 path lengths $t$ between 0.02 and 20, the identity and the tilt of each class; the tilts are then interpolated
to a common grid of identity and their ratio taken. `s7_calib` has one row per identity and one column per true
steepening.
""")

code(r"""
s7_T = np.exp(np.linspace(np.log(0.02), np.log(20), 60)); s7_gid = np.round(np.arange(0.36, 0.905, 0.01), 3)
s7_Hm = s7_hb(s7_bank)
s7_meso = np.array([(i, s7_tilt(s, p, -2.0, 5.0, 80)) for s, p, i in (s7_pairs(s7_Hm, s7_bank, t) for t in s7_T)])   # identity, tilt
s7_calib = pd.DataFrame({'identity': s7_gid}); s7_om = np.argsort(s7_meso[:, 0])
for s7_e in (0.01, 0.03, 0.04, 0.07):
    s7_Pt = s7_steeper(s7_bank, s7_e); s7_Ht = s7_hb(s7_Pt)
    s7_th = np.array([(i, s7_tilt(s, p, -2.0, 5.0, 80)) for s, p, i in (s7_pairs(s7_Ht, s7_Pt, t) for t in s7_T)])
    s7_ot = np.argsort(s7_th[:, 0])
    s7_calib['eps_%g' % s7_e] = np.interp(s7_gid, s7_th[s7_ot, 0], s7_th[s7_ot, 1]) / np.interp(s7_gid, s7_meso[s7_om, 0], s7_meso[s7_om, 1]) - 1
display(s7_calib[s7_calib.identity.isin([0.4, 0.5, 0.6, 0.7, 0.9])].style.hide(axis='index').format(precision=4))
print('tilt of the mesophile pairs with exact scores: %.3f at identity %.2f, %.3f at identity %.2f' % (s7_meso[0, 1], s7_meso[0, 0], s7_meso[-1, 1], s7_meso[-1, 0]))

# the fraction of a steepening that the estimator returns, at identities of 0.4 to 0.7
s7_mid = s7_calib[(s7_calib.identity >= 0.4) & (s7_calib.identity <= 0.7)]
s7_ret = pd.DataFrame({'true_eps': [0.01, 0.03, 0.04, 0.07]})
s7_ret['returned_min'] = [s7_mid['eps_%g' % e].min() for e in s7_ret.true_eps]; s7_ret['returned_max'] = [s7_mid['eps_%g' % e].max() for e in s7_ret.true_eps]
s7_ret['fraction_min'] = s7_ret.returned_min / s7_ret.true_eps; s7_ret['fraction_max'] = s7_ret.returned_max / s7_ret.true_eps
display(s7_ret.style.hide(axis='index').format(precision=4))
""")

md(r"""
With exact scores the estimator returns 73 to 85% of a steepening, at any identity. What the model expects for these
samples is $\varepsilon=\Delta\Delta G/(hL)$, with $\Delta\Delta G$ from Eq. 4 of the main text (entropy of unfolding of
Ghosh and Dill, melting 14 K above the growth temperature; see SI section S5 above):
""")

code(r"""
def s7_int(Tc):
    # integral of the entropy of unfolding per residue up to a melting temperature 14 K above Tc (kcal/mol per residue)
    Tk = Tc + 14 + 273.15; return (16.8 * Tk + 62.0 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0
s7_ddG = 140 * (s7_int(63.0) - s7_int(34.5)); s7_eps_model = s7_ddG / (1.0 * 140)
print('ddG for growth at 63.0 and 34.5 %s, 140 residues: %.2f kcal/mol; eps = ddG/(hL) = %.4f' % (DEG, s7_ddG, s7_eps_model))
print('of which the estimator returns 73 to 85%%: %.4f to %.4f' % (0.73 * s7_eps_model, 0.85 * s7_eps_model))
print('stored:', [l for l in open('results/analysis/si_tables.txt').read().splitlines() if l.startswith('tilt sample')][0])
""")

md(r"""
**The figure.** Drawn from `s7_bins` (points: bins of at least 100 families), `s7_lines` (the matched estimate with its
interval as line and band, the pooled estimate dashed) and `s7_calib` (grey band: the returned steepening for a true
one of 3 to 7%, at identities of 0.40 to 0.70; pairs simulated from the bank do not fall much below an identity of
0.34).
""")

code(r"""
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
s7_em, s7_elo, s7_ehi = s7_lines.iloc[0]; s7_eu = s7_lines.eps.iloc[1]
fig = plt.figure(figsize=(W1, 6.2 / 2.54))
a = fig.add_subplot(fig.add_gridspec(1, 1, left=0.15, right=0.985, top=0.97, bottom=0.19)[0, 0])
s7_g = s7_calib[(s7_calib.identity >= 0.40) & (s7_calib.identity <= 0.70)]
a.fill_between(s7_g.identity, 100 * s7_g['eps_0.03'], 100 * s7_g['eps_0.07'], color=NULL, alpha=0.22, lw=0, zorder=0)
a.axhline(0, color=INK, lw=0.5, zorder=1)
a.axhspan(100 * s7_elo, 100 * s7_ehi, color=EXC, alpha=0.12, lw=0, zorder=0); a.axhline(100 * s7_em, color=EXC, lw=0.8, zorder=1)
a.axhline(100 * s7_eu, color=NULL, lw=0.8, ls='--', zorder=1)
a.legend(handles=[Line2D([], [], marker='o', color=EXC, ms=3.6, mec='white', mew=0.5, lw=0.9, label='pairs binned by identity'),
                  Line2D([], [], color=EXC, lw=0.8, label='all pairs, matched on identity (%.1f%%)' % (100 * s7_em)),
                  Line2D([], [], color=NULL, lw=0.8, ls='--', label='all pairs of a family pooled (%.1f%%)' % (100 * s7_eu)),
                  Patch(color=NULL, alpha=0.22, lw=0, label='selection 3 to 7% steeper (simulated)')],
         loc='upper left', frameon=False, handlelength=1.8, borderaxespad=0.2, labelspacing=0.35)
for r in s7_bins[s7_bins.families >= 100].itertuples():
    s7_xm = (r.id_lo + r.id_hi) / 2 if r.id_lo > 0 else 0.225
    a.plot([max(r.id_lo, 0.15), r.id_hi], [100 * r.eps] * 2, color=EXC, lw=0.6, alpha=0.5, zorder=2, clip_on=True)
    a.plot([s7_xm, s7_xm], [100 * r.lo, 100 * r.hi], color=EXC, lw=0.9, zorder=3)
    a.plot([s7_xm], [100 * r.eps], 'o', ms=3.6, color=EXC, mec='white', mew=0.5, zorder=4)
a.set_xlim(0.15, 0.72); a.set_ylim(-2.5, 11.5); a.set_xticks([0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
a.set_xlabel('identity of the pair of sequences'); a.set_ylabel('steeper tilt in thermophiles (%)'); grid(a)
plt.show()
""")

md(r"""
**Check.** The recomputed estimates against the stored products of the two scripts (`results/analysis/tilt_ml.npz`
and `tilt_calib.npz`). The estimates are values of a grid and percentiles of grid values, so they have to agree
exactly (tolerance $10^{-9}$); the calibration curves to a relative $10^{-8}$.
""")

code(r"""
s7_zm = np.load('results/analysis/tilt_ml.npz'); s7_zc = np.load('results/analysis/tilt_calib.npz')
print(open('results/analysis/tilt_ml.txt').read().splitlines()[0])
print('matched:  recomputed %+.4f (%+.4f to %+.4f)   stored %+.4f (%+.4f to %+.4f)' % (tuple(s7_lines.iloc[0]) + tuple(s7_zm['matched'])))
print('pooled:   recomputed %+.4f (%+.4f to %+.4f)   stored %+.4f (%+.4f to %+.4f)' % (tuple(s7_lines.iloc[1]) + tuple(s7_zm['unmatched'])))
assert np.allclose(s7_lines.values, [s7_zm['matched'], s7_zm['unmatched']], rtol=0, atol=1e-9)
assert np.allclose(s7_bins.values, s7_zm['bins'], rtol=0, atol=1e-9)
assert np.allclose(s7_calib.identity, s7_zc['identity']) and np.allclose(s7_calib['eps_0.03'], s7_zc['eps_0.03'], rtol=1e-8) and np.allclose(s7_calib['eps_0.07'], s7_zc['eps_0.07'], rtol=1e-8)
assert abs(s7_eps_model - 0.0567) < 5e-5
print('agree: the 10 identity bins (eps and interval), the two lines, the two calibration curves (55 points each), and eps of the model')
""")

md(r"""
**Two simpler estimators (SI section S7.2).** `code/analysis/tilt_matched.py` computes the tilt of each class in each
cell separately (cells in which both classes have at least 30 accepted substitutions) and averages the ratio
$\kappa_t/\kappa_m-1$ over cells with weights $\min(N_t,N_m)$; the SI notes that this is biased upward by the noise of
the tilt in the denominator. It also gives the tilt per family with all pairs pooled. Both are recomputed here and
compared with `results/analysis/tilt_matched.txt`.
""")

code(r"""
s7_N = s7_S.sum(3)                                              # accepted substitutions per family, class and identity bin
s7_K = np.full((s7_F, 2, s7_B), np.nan)                         # tilt of every class in every cell with at least 30 accepted
for f, c, b in zip(*np.nonzero(s7_N >= 30)): s7_K[f, c, b] = s7_tilt(s7_S[f, c, b], s7_P[f, c, b])
s7_R = s7_K[:, 0] / s7_K[:, 1] - 1; s7_W = np.minimum(s7_N[:, 0], s7_N[:, 1]); s7_ok = np.isfinite(s7_R)
s7_RW = np.where(s7_ok, s7_R * s7_W, 0.0); s7_Wk = np.where(s7_ok, s7_W, 0.0)
s7_rng = np.random.default_rng(1)                               # one stream for all the bootstraps of this script, in its order
s7_bs = [(lambda i: s7_RW[i].sum() / s7_Wk[i].sum())(s7_rng.integers(0, s7_F, s7_F)) for n in range(2000)]
s7_ratio = (s7_RW.sum() / s7_Wk.sum(),) + tuple(np.percentile(s7_bs, [2.5, 97.5]))
s7_rows = []
for b in range(s7_B):                                           # the same per identity bin (500 resamples of the families)
    s7_idx = [s7_rng.integers(0, s7_F, s7_F) for n in range(500)]
    s7_bb = [s7_RW[i, b].sum() / s7_Wk[i, b].sum() for i in s7_idx if s7_ok[i, b].any()]
    s7_o = s7_ok[:, b]
    s7_rows.append((s7_IDE[b], min(s7_IDE[b + 1], 1.0), s7_o.sum(), np.nanmedian(s7_K[s7_o, 0, b]), np.nanmedian(s7_K[s7_o, 1, b]),
                    s7_RW[:, b].sum() / s7_Wk[:, b].sum()) + tuple(np.percentile(s7_bb, [2.5, 97.5])))
s7_simple = pd.DataFrame(s7_rows, columns=['id_lo', 'id_hi', 'cells', 'k_thermo', 'k_meso', 'relative', 'lo', 'hi'])
# per family with all pairs pooled
s7_U = np.array([[s7_tilt(s7_S[f, c].sum(0), s7_P[f, c].sum(0)) for c in range(2)] for f in range(s7_F)])
s7_fam = pd.DataFrame({'family': s7_fams, 'k_thermo': s7_U[:, 0], 'k_meso': s7_U[:, 1], 'difference': s7_U[:, 0] - s7_U[:, 1]})
s7_d = s7_fam.difference.dropna().values
s7_bu = [np.median(s7_d[s7_rng.integers(0, len(s7_d), len(s7_d))]) for n in range(2000)]
display(s7_simple.style.hide(axis='index').format({'id_lo': '{:.2f}', 'id_hi': '{:.2f}', 'k_thermo': '{:.3f}', 'k_meso': '{:.3f}', 'relative': '{:+.4f}', 'lo': '{:+.4f}', 'hi': '{:+.4f}'}))
print('recomputed: cells %d; mean ratio of the tilts over cells %+.4f (%+.4f to %+.4f)' % ((s7_ok.sum(),) + s7_ratio))
print('recomputed: per family, median k thermophiles %.3f, mesophiles %.3f, difference %+.4f (%+.4f to %+.4f)' % (
    s7_fam.k_thermo.median(), s7_fam.k_meso.median(), np.median(s7_d), *np.percentile(s7_bu, [2.5, 97.5])))
s7_mid_id = (s7_IDE[1:] + s7_IDE[:-1]) / 2
print('recomputed: mean identity of the accepted substitutions: thermophiles %.3f, mesophiles %.3f' % tuple((s7_N[:, c].sum(0) * s7_mid_id).sum() / s7_N[:, c].sum() for c in (0, 1)))
print('stored (tilt_matched.txt):')
for l in open('results/analysis/tilt_matched.txt').read().splitlines(): 
    if not l.startswith('  identity'): print('   ', l)
# check against the stored printout (4 decimals)
s7_txt = open('results/analysis/tilt_matched.txt').read()
s7_st = [float(v) for v in re.search(r'relative tilt difference (\S+) \((\S+) to (\S+)\)', s7_txt).groups()]
s7_su = [float(v) for v in re.search(r'thermophiles (\S+), mesophiles (\S+), difference (\S+) \((\S+) to (\S+)\)', s7_txt).groups()]
s7_sb = np.array([[float(v) for v in m] for m in re.findall(r'relative (\S+) \((\S+) to (\S+)\)', s7_txt)])
assert np.allclose(s7_ratio, s7_st, atol=5.01e-5) and np.allclose(s7_simple[['relative', 'lo', 'hi']].values, s7_sb, atol=5.01e-5)
assert np.allclose([s7_fam.k_thermo.median(), s7_fam.k_meso.median()], s7_su[:2], atol=5.01e-4)
assert np.allclose([np.median(s7_d)] + list(np.percentile(s7_bu, [2.5, 97.5])), s7_su[2:], atol=5.01e-5)
print('agree with tilt_matched.txt to the decimals printed there')
""")

md(r"""
The stored printout of the script and the recomputation agree. The SI text (section S7.2, "Acceptance of
substitutions") quotes for the families with all pairs pooled a tilt of 0.262 in thermophiles and 0.251 in mesophiles
and a median difference of $+0.010$ (0.008 to 0.014), where the script of the repository gives 0.266, 0.253 and
$+0.012$ (0.009 to 0.014): the numbers of the text are not those of this script and this table of counts. The
conclusion drawn from them (a pooled difference of a few per cent, positive in most families) is the same.

**How to read the result.** Matched on family and identity the accepted substitutions of thermophiles are tilted 1.0%
more steeply (0.25 to 1.75), against 4.5% with all pairs of a family pooled, and against the 4.1 to 4.8% that the
estimator would return if selection were steeper by the 5.7% of the model. The matched estimate rises with identity,
to 2.5 to 4.5% for pairs of 50 to 70% identity. The SI notes that the tilt itself falls by about 40% from pairs of 60
to 70% identity to pairs below 30% (table of step 2), far more than with exact scores (about 5%, step 4): the
language-model scores describe the substitutions of distant pairs less well.
""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""
#### Burial and the site relation (SI section S7.2): an open point

SI section S7.2 also asks *where* along the sequence the excess sits, and whether that is where a uniform steepening
would put it. By SI Eq. S9 a steepening $\varepsilon$ that is the same at all sites raises the information of column
$i$ by $\varepsilon\,\mathrm{Var}_{\psi_i}[\ln(\psi_i/\varphi)]$. With the fits of the profile mixture
(rate per class on RED, two draws), the stationary information of a column of class $c$ is
$\sum_kp_c(k|i)\,D_{\mathrm{KL}}(P_k\|\varphi_c)$, with $p_c(k|i)$ the posterior of profile $k$ at the column, and
the variance of the log-odds is $\sum_kp_m(k|i)\,\mathrm{Var}_{P_k}[\ln(P_k/\varphi_m)]$. Burial is the contact number
of a column (residues with C$_\beta$ within 10 Å) in AlphaFold models.

**Inputs.** The per-column output of the fits (`results/ratefit/out2_sims_fits/fit_LG_RED_tm_colsv_s*/`, written on
the cluster by `code/pipeline/07_ratefit/rf2.py --savecols`; stored products) and the contact numbers
(`data/structure/burial.tsv.gz`). `code/analysis/burial_rate.py` and `burial_eq5.py` compute the summaries that we
recompute here.
""")

code(r"""
s7_files = sorted(glob.glob('results/ratefit/out2_sims_fits/fit_LG_RED_tm_colsv_s*/part_*.tsv.cols.tsv'))
s7_raw = pd.concat([pd.read_csv(f, sep='\t').assign(draw=f.split('_colsv_s')[1].split('/')[0]) for f in s7_files], ignore_index=True)
s7_bur = pd.read_csv('data/structure/burial.tsv.gz', sep='\t')
print('%d files; %d rows (one per family, column and draw); %d families' % (len(s7_files), len(s7_raw), s7_raw.cog.nunique()))
display(s7_raw.head(3)); display(s7_bur.head(3))
""")

md(r"""
`s7_raw`: `Dpost_t`, `Dpost_m` are the stationary information of the column in thermophiles and mesophiles (bits),
`H_t`, `H_m` the entropies of the column in the two samples (bits, from the counts), `Vpost_t`, `Vpost_m` the variance
of the log-odds (nats$^2$). `s7_bur`: `cn` is the contact number of the column (mean over `n` models), `plddt` the
confidence of the models.

Per column: the excess, the difference in entropy and the prediction of SI Eq. S9 per unit of $\varepsilon$ (in bits),
averaged over the two draws, joined with the contact numbers and cut into fifths of contact number.
""")

code(r"""
s7_raw['excess'] = s7_raw.Dpost_t - s7_raw.Dpost_m             # stationary excess of the column (bits)
s7_raw['entropy'] = s7_raw.H_m - s7_raw.H_t                    # difference in column entropy (bits)
s7_raw['var'] = s7_raw.Vpost_m / np.log(2)                     # SI Eq. S9 per unit eps, in bits
s7_cols = s7_raw.groupby(['cog', 'col'])[['excess', 'entropy', 'var', 'Dpost_m']].mean().reset_index()
s7_cols = s7_cols.merge(s7_bur[['cog', 'col', 'cn']], on=['cog', 'col'])
s7_cols = s7_cols[np.isfinite(s7_cols.cn)].copy()
s7_cols['fifth'] = pd.qcut(s7_cols.cn, 5, labels=False)        # 0 = most exposed, 4 = most buried
print('columns %d, families %d' % (len(s7_cols), s7_cols.cog.nunique()))
display(s7_cols.head())
s7_eps_fit = s7_cols.excess.sum() / s7_cols['var'].sum()       # the eps that puts the measured total into SI Eq. S9
print('steepening that gives the measured total: eps = %.4f' % s7_eps_fit)
""")

md(r"""
Means per fifth, with a bootstrap over families (500 resamples, seed 1, as in the scripts). A resample of families
changes how often each family counts, so it is enough to keep, per family and fifth, the sums and the number of
columns: the mean of a fifth in a resample is the ratio of the resampled sums. In each resample the uniform
steepening is scaled to the measured total of that resample.
""")

code(r"""
s7_VARS = ['excess', 'entropy', 'var', 'Dpost_m']
def s7_family_sums(d, cols):
    # sums (families, 5 fifths, variables) and numbers of columns (families, 5), families in sorted order
    g = d.groupby(['cog', 'fifth'])[cols].agg(['sum', 'size'])
    idx = pd.MultiIndex.from_product([sorted(d.cog.unique()), range(5)])
    g = g.reindex(idx).fillna(0.0)
    return np.stack([g[(c, 'sum')].values.reshape(-1, 5) for c in cols], 2), g[(cols[0], 'size')].values.reshape(-1, 5)

def s7_boot_fifths(sums, cnt, nboot):
    # bootstrap over families: means per fifth (nboot, 5, variables) and the totals of the variables (nboot, variables)
    rng = np.random.default_rng(1); nf = len(cnt); means = []; tots = []
    for i in range(nboot):
        j = rng.choice(nf, nf); s = sums[j].sum(0); means.append(s / cnt[j].sum(0)[:, None]); tots.append(s.sum(0))
    return np.array(means), np.array(tots)

s7_sums, s7_cnt = s7_family_sums(s7_cols, s7_VARS)
s7_bm, s7_bt = s7_boot_fifths(s7_sums, s7_cnt, 500)
s7_keps = s7_bt[:, 0] / s7_bt[:, 2]                             # eps of every resample
s7_unif = s7_keps[:, None] * s7_bm[:, :, 2]                     # uniform steepening with the same total, per fifth
def s7_ci(a): return np.percentile(a, 2.5, 0), np.percentile(a, 97.5, 0)

s7_pt = s7_cols.groupby('fifth')[['cn'] + s7_VARS].mean()
s7_burial = pd.DataFrame({'fifth': np.arange(1, 6), 'contact_number': s7_pt.cn.values, 'columns': s7_cnt.sum(0).astype(int),
                          'excess': s7_pt.excess.values, 'excess_lo': s7_ci(s7_bm[:, :, 0])[0], 'excess_hi': s7_ci(s7_bm[:, :, 0])[1],
                          'entropy': s7_pt.entropy.values, 'entropy_lo': s7_ci(s7_bm[:, :, 1])[0], 'entropy_hi': s7_ci(s7_bm[:, :, 1])[1],
                          'var_per_unit_eps': s7_pt['var'].values, 'uniform': s7_eps_fit * s7_pt['var'].values,
                          'uniform_lo': s7_ci(s7_unif)[0], 'uniform_hi': s7_ci(s7_unif)[1], 'D_meso': s7_pt.Dpost_m.values})
display(s7_burial.style.hide(axis='index').format(precision=4))
# buried minus exposed fifth: measured, uniform steepening, and their difference
s7_dm = s7_bm[:, 4, 0] - s7_bm[:, 0, 0]; s7_du = s7_unif[:, 4] - s7_unif[:, 0]
s7_contrast = pd.DataFrame([('measured', s7_burial.excess[4] - s7_burial.excess[0]) + s7_ci(s7_dm),
                            ('uniform steepening', s7_burial.uniform[4] - s7_burial.uniform[0]) + s7_ci(s7_du),
                            ('measured minus uniform', s7_burial.excess[4] - s7_burial.excess[0] - s7_burial.uniform[4] + s7_burial.uniform[0]) + s7_ci(s7_dm - s7_du),
                            ('eps of the measured total', s7_eps_fit) + s7_ci(s7_keps)], columns=['quantity', 'value', 'lo', 'hi'])
display(s7_contrast.style.hide(axis='index').format(precision=4))
""")

md(r"""
**Check** against the stored printouts of the two scripts (`results/analysis/burial_rate.txt`, `burial_eq5.txt`), to
the decimals printed there.
""")

code(r"""
print(open('results/analysis/burial_eq5.txt').read())
s7_num = r'([-+]?\d+\.\d+)'
s7_t5 = open('results/analysis/burial_eq5.txt').read(); s7_tr = open('results/analysis/burial_rate.txt').read()
# burial_eq5.txt: per fifth  contact, excess (lo, hi), variance per unit eps, uniform (lo, hi), eps 0.010, D_m
s7_q5 = np.array([[float(v) for v in re.findall(s7_num, l)] for l in s7_t5.splitlines() if re.match(r'  \d  ', l)])
s7_mine = s7_burial[['contact_number', 'excess', 'excess_lo', 'excess_hi', 'var_per_unit_eps', 'uniform', 'uniform_lo', 'uniform_hi']].values
assert np.allclose(s7_mine[:, 1:4], s7_q5[:, 1:4], atol=5.01e-5)
assert np.allclose(s7_mine[:, 0], s7_q5[:, 0], atol=0.0501) and np.allclose(s7_mine[:, 4], s7_q5[:, 4], atol=5.01e-4) and np.allclose(s7_mine[:, 5:], s7_q5[:, 5:8], atol=5.01e-5)
assert np.allclose(s7_burial.D_meso, s7_q5[:, 9], atol=5.01e-4)
s7_e5 = [float(v) for v in re.search(r'profiles: %s \(%s to %s\)' % (s7_num, s7_num, s7_num), s7_t5).groups()]
s7_l5 = [float(v) for v in re.findall(s7_num, s7_t5.splitlines()[-1])]
assert np.allclose(s7_contrast.iloc[3, 1:].astype(float), s7_e5, atol=5.01e-5)
assert np.allclose(s7_contrast.iloc[:3, 1:].astype(float).values.ravel(), s7_l5, atol=5.01e-5)
# burial_rate.txt: per fifth  contact, excess (lo, hi), entropy difference (lo, hi)
s7_qr = np.array([[float(v) for v in re.findall(s7_num, l)] for l in s7_tr.splitlines() if 'quintile' in l])
assert np.allclose(s7_burial[['excess', 'excess_lo', 'excess_hi', 'entropy', 'entropy_lo', 'entropy_hi']].values, s7_qr[:, 1:], atol=5.01e-5)
assert '%d, families %d' % (len(s7_cols), s7_cols.cog.nunique()) in s7_t5.splitlines()[0]
print('agree: every number of burial_eq5.txt and burial_rate.txt (burial_rate.py reads the fits saved without the variance,')
print('fit_LG_RED_tm_cols_s*; the columns it uses are the same in the two sets of files)')
""")

md(r"""
**How to read it.** The stationary excess is 0.040 bits per column in the most exposed fifth and 0.049 in the most
buried one, a difference of $+0.009$ ($-0.017$ to 0.034). The variance of the log-odds differs little between exposed
and buried columns (1.41 and 1.73 bits per unit of $\varepsilon$), so a uniform steepening with the same total would
put 0.043 and 0.052 bits there: measured minus predicted, buried minus exposed, $-0.001$ ($-0.025$ to 0.024). Over
sites the stationary excess is distributed as expected from a uniform steepening, and the burial profile does not
distinguish it from other forms.

**The open point.** The recomputation agrees with the stored output of the scripts, and both differ slightly from the
numbers printed in the SI (section S7.2, paragraph "Sites", and "The site relation"). The cell puts them side by
side. The SI gives 58,960 columns where the scripts of the repository give 59,011 (the number of families, 442,
agrees), and $\varepsilon=0.031$ (0.020 to 0.042) where the scripts give 0.0302 (0.0195 to 0.0419); the values per
fifth differ in the third decimal. The differences are small against the intervals and change no statement of the
text, but their origin was not found: the numbers of the text were computed from a table of columns that differs by
51 columns from the one the repository produces. We state it here as an open point.
""")

code(r"""
# the numbers printed in the SI text (section S7.2), typed in here, next to the recomputed ones
s7_open = pd.DataFrame({'fifth': np.arange(1, 6), 'excess_SI_text': [0.042, 0.042, 0.047, 0.050, 0.050], 'excess_recomputed': s7_burial.excess.round(4),
                        'uniform_SI_text': [0.043, 0.042, 0.044, 0.049, 0.053], 'uniform_recomputed': s7_burial.uniform.round(4),
                        'entropy_SI_text': [0.116, 0.124, 0.143, 0.130, 0.126], 'entropy_recomputed': s7_burial.entropy.round(4)})
display(s7_open.style.hide(axis='index').format(precision=4))
print('columns: SI text 58,960; recomputed %d' % len(s7_cols))
print('eps of the measured total: SI text 0.031 (0.020 to 0.042); recomputed %.4f (%.4f to %.4f)' % tuple(s7_contrast.iloc[3, 1:]))
print('buried minus exposed: SI text +0.008 (-0.018 to 0.033); recomputed %+.4f (%+.4f to %+.4f)' % tuple(s7_contrast.iloc[0, 1:]))
print('measured minus uniform: SI text -0.002 (-0.026 to 0.022); recomputed %+.4f (%+.4f to %+.4f)' % tuple(s7_contrast.iloc[2, 1:]))
""")

md(r"""
**Burial from the counts (SI Fig. S1d).** The same split on the counts of the columns
(`data/structure/percol_hot60_n16.cols.tsv.gz`: 16 genomes per class, mean of 200 draws; written by
`code/pipeline/08_plm_structure`), which include the slower rate of thermophile lineages. Here the excess of a
column, $D_{\mathrm{KL}}(\psi\|\varphi)=-H(\psi)-\sum_a\psi(a)\log_2\varphi(a)$, splits into the difference in column
entropy and a background term. `code/analysis/burial_split.py` writes `results/analysis/burial_split.tsv`; the cell
recomputes it (1000 resamples of the families, seed 1) and compares.
""")

code(r"""
s7_pc = pd.read_csv('data/structure/percol_hot60_n16.cols.tsv.gz', sep='\t').merge(s7_bur, on=['cog', 'col'])
s7_pc = s7_pc[np.isfinite(s7_pc.cn)].copy()
s7_pc['total'] = s7_pc.KL_hot - s7_pc.KL_meso; s7_pc['entropy'] = s7_pc.H_meso - s7_pc.H_hot; s7_pc['background'] = s7_pc.total - s7_pc.entropy
s7_pc['fifth'] = pd.qcut(s7_pc.cn, 5, labels=False)
display(s7_pc.head(3))
s7_KS = ['total', 'entropy', 'background']
s7_ps, s7_pn = s7_family_sums(s7_pc, s7_KS); s7_pb, s7_x_ = s7_boot_fifths(s7_ps, s7_pn, 1000)
s7_pp = s7_pc.groupby('fifth')[s7_KS + ['cn']].mean()
s7_split = pd.DataFrame({'quintile': np.arange(1, 6), 'cn': s7_pp.cn.values})
for j, k in enumerate(s7_KS):
    s7_split[k] = s7_pp[k].values; s7_split[k + '_lo'], s7_split[k + '_hi'] = s7_ci(s7_pb[:, :, j])
s7_split['columns'] = s7_pn.sum(0).astype(int)
display(s7_split.style.hide(axis='index').format(precision=4))
s7_stored = pd.read_csv('results/analysis/burial_split.tsv', sep='\t')
print('columns %d families %d; stored: %s' % (len(s7_pc), s7_pc.cog.nunique(), open('results/analysis/burial_split.txt').read().strip()))
assert np.allclose(s7_split.drop(columns='cn').values, s7_stored.drop(columns='cn').values, atol=5.01e-5) and np.allclose(s7_split.cn, s7_stored.cn, atol=0.00501)
print('agree with burial_split.tsv to the 4 decimals stored there')
""")

md(r"""
From the counts the excess rises from 0.089 to 0.164 bits per column with burial, of which the difference in column
entropy rises from 0.123 to 0.145 and the background term from $-0.033$ to $+0.019$; with the rate per class on RED
(above) the rise of the excess with burial is no longer distinguishable from zero.

**Data frames in memory.** `s7_cells` (one row per family, class, identity bin and score bin: accepted and possible
substitutions), `s7_acc` (per class and score bin, pooled), `s7_kbin` (tilt per identity bin, pooled over families),
`s7_cell` (one row per family and identity bin of the fit: accepted substitutions, shared tilt, and the
$\varepsilon$ that the cell alone prefers), `s7_bins` and `s7_lines` (the points and lines of Fig. S8), `s7_calib` and
`s7_ret` (calibration), `s7_simple` and `s7_fam` (the simpler estimators; `s7_fam` has one row per family),
`s7_cols` (one row per alignment column: excess, entropy difference, variance of the log-odds, contact number, fifth),
`s7_burial`, `s7_contrast`, `s7_open`, and `s7_pc`, `s7_split` (the same from the counts). The array `s7_LLc` holds the
profile log-likelihood of every cell on `s7_GRID`. A question one can now ask: is the larger steepening of the pairs
above 50% identity carried by a few large families, or is it spread over them?
""")

code(r"""
# pairs of 50 to 70% identity: the eps of the bootstrap when the families with the most substitutions are left out
s7_hi = (s7_cell.id_lo >= 0.5) & (s7_cell.id_lo < 0.7)
s7_size = s7_cell[s7_hi].groupby('family')[['accepted_thermo', 'accepted_meso']].sum().min(axis=1).sort_values(ascending=False)
print('%d cells in %d families; the 10 largest families hold %.0f%% of the substitutions' % (s7_hi.sum(), len(s7_size), 100 * s7_size[:10].sum() / s7_size.sum()))
for s7_drop in (0, 10, 50):
    s7_keep = (s7_hi & ~s7_cell.family.isin(s7_size.index[:s7_drop])).values
    print('without the %2d largest families: eps %+.4f (%+.4f to %+.4f)' % ((s7_drop,) + s7_estimate(s7_by_family(s7_LLc[s7_keep], s7_fi[s7_keep]))))
""")
