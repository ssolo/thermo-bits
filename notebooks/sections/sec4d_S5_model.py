# Section file: SI section S5 (the stability model): SI Table S12, SI Fig. S6, SI Table S13. Prefix of the globals: s5_
md(r"""
### SI section S5. The stability model

#### SI Table S12, SI Fig. S6 and SI Table S13

*Supports: main text, "The information cost of a higher stability requirement" (Eqs. 2 to 4, Fig. 1) and Materials and
Methods, "Stability model".*

This is the theory section, and it reads no measurement except, at the end, the growth temperatures of the genomes
that were drawn. We go through the argument in the order of the main text and compute each step in the kernel:

1. the density of sequences $\varphi(G)\propto e^{-\gamma G}$ (Eq. 2), as the stationary distribution of a random walk
   of stability under mutation alone;
2. the information above a wall, and why it grows by $\gamma\,\Delta\Delta G$ when the wall moves up by
   $\Delta\Delta G$ (Eq. 3), for rare mutations and in the deterministic limit of Zeldovich *et al.* with an upper
   limit of stability, which gives **SI Table S12**;
3. the two-state form of the fitness, in which the wall is soft, which gives **SI Fig. S6**;
4. the stability difference $\Delta\Delta G$ from the entropy of unfolding (Eq. 4), which gives **SI Table S13**.

**Scripts and inputs.** `code/analysis/physics/window.py` holds the numerical model with a wall (the kernel, its
leading eigenvector, the case of rare mutations), `code/analysis/wall_model.py` prints it in the two regimes
(`results/analysis/wall_model.txt`), `code/analysis/si_tables.py` writes `tables/tab_wall.tex` and
`tables/tab_tmrel.tex`, and `code/figures/figS1.py` draws Fig. S6 and reads no data. The stability differences of the
windows come from `code/analysis/windows.py` (`results/analysis/windows.json`). Below, all of this is computed again
in the cells, and compared with the stored tables and printouts.
""")

code(r"""
provenance('fig:S1')
print()
provenance('tab:wall')
""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""
#### Step 1. The density of sequences falls as $e^{-\gamma G}$ (Eq. 2)

Let $G$ be the free energy of unfolding of a domain at a reference temperature. A random substitution changes $G$ by
a step $\delta$, drawn from a density $f(\delta)$ with mean $-h$ and variance $\sigma^2$ that does not depend on $G$
(most substitutions destabilize). Under mutation alone $G$ performs a random walk that drifts toward instability, and
because no sequence is less stable than the least stable ones ($G_{\min}$), the walk settles into a stationary
distribution $\varphi(G)$: the density of sequences at stability $G$, as mutation samples them. It is stationary when
one more substitution leaves it unchanged,

$$\varphi(G)=\int\varphi(G-\delta)\,f(\delta)\,d\delta .$$

Insert $\varphi\propto e^{-\gamma G}$: the right-hand side becomes $\varphi(G)\,\langle e^{\gamma\delta}\rangle$, so the
balance holds at every $G$ above $G_{\min}$ when

$$\varphi(G)\propto e^{-\gamma G},\qquad \langle e^{\gamma\delta}\rangle=1,\qquad \gamma\simeq\frac{2h}{\sigma^2}
\qquad\text{(main text, Eq. 2)}.$$

$M(\gamma)=\langle e^{\gamma\delta}\rangle$ is convex with $M(0)=1$ and $M'(0)=-h<0$, and it grows without bound if
some substitutions stabilize, so there is exactly one positive root (SI section S5). For Gaussian steps
$M=e^{-\gamma h+\gamma^2\sigma^2/2}$, and the root is $\gamma=2h/\sigma^2$. With the numbers in common use,
$h=1$ kcal/mol and $\sigma=1.7$ kcal/mol, $\gamma=0.69$ per kcal/mol, about one bit per kcal/mol.

The first cell sets the parameters. The second lets the walk run: stabilities on a grid from $G_{\min}=0$ to 30
kcal/mol, Gaussian steps, and a step that would leave the range is not made. This treatment of the two ends is our
choice for the illustration (the argument only needs that there is a least stable end); with it, Gaussian steps obey
detailed balance with respect to $e^{-\gamma G}$, $f(\delta)=f(-\delta)\,e^{-\gamma\delta}$, so that the stationary
distribution is the exponential down to $G_{\min}$.
""")

code(r"""
# parameters of the model: mean and standard deviation of the stability effect of a substitution (kcal/mol)
s5_h, s5_sig = 1.0, 1.7
s5_gam = 2 * s5_h / s5_sig ** 2          # exponent of the density of sequences for Gaussian steps (per kcal/mol)
s5_LN2 = np.log(2)
print('gamma = 2h/sigma^2 = %.4f per kcal/mol = %.3f bits per kcal/mol' % (s5_gam, s5_gam / s5_LN2))
print('<exp(gamma delta)> for Gaussian steps = exp(-gamma h + gamma^2 sigma^2 / 2) = %.6f' % np.exp(-s5_gam * s5_h + s5_gam ** 2 * s5_sig ** 2 / 2))
""")

code(r"""
# the walk of stability under mutation alone, on a grid
s5_dx = 0.05
s5_G = (np.arange(600) + 0.5) * s5_dx                      # stabilities from G_min = 0 to 30 kcal/mol (midpoints)

def s5_step(d):
    # density of a step of size d: Gaussian with mean -h and standard deviation sigma
    return np.exp(-(d + s5_h) ** 2 / (2 * s5_sig ** 2)) / (s5_sig * np.sqrt(2 * np.pi))

s5_K0 = s5_step(s5_G[:, None] - s5_G[None, :]) * s5_dx     # K0[i, j]: probability of a step from G_j to G_i
s5_K0 += np.diag(1 - s5_K0.sum(0))                         # a step that would leave the range is not made

# iterate "one more substitution" until the distribution no longer changes
s5_p = np.ones(len(s5_G)) / (len(s5_G) * s5_dx)
for s5_i in range(20000):
    s5_p = s5_K0 @ s5_p
print('largest change in one more substitution: %.1e' % np.abs(s5_K0 @ s5_p - s5_p).max())

s5_phi = pd.DataFrame({'G': s5_G, 'phi': s5_p})            # one row per grid point: the density of sequences
s5_phi['ln_phi'] = np.log(s5_phi.phi)
display(s5_phi.iloc[::100].style.hide(axis='index').format(precision=4))

# slope of ln(phi) against G, by least squares between 2 and 20 kcal/mol
s5_sel = s5_phi[(s5_phi.G > 2) & (s5_phi.G < 20)]
s5_slope = np.polyfit(s5_sel.G, s5_sel.ln_phi, 1)[0]
print('slope of ln(phi): %.4f per kcal/mol; -gamma = %.4f' % (s5_slope, -s5_gam))
assert np.allclose(s5_slope, -s5_gam, rtol=1e-6)
""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""
#### Step 2. The cost of a higher requirement (Eq. 3)

In the model a sequence enters only through its stability, so the stationary information of a class of lineages
(Eq. 1 of the main text, $\mathcal{D}=D_{\mathrm{KL}}(\psi\,\|\,\varphi)$) is the relative entropy of the stationary
distribution of stabilities $\psi(G)$ with respect to the density of sequences,

$$\mathcal{D}=\int\psi(G)\,\ln\frac{\psi(G)}{\varphi(G)}\,dG\qquad\text{(SI Eq. S3)}.$$

Let fitness depend on $G$ only through the margin $x=G-G_{\mathrm{req}}$ above a requirement $G_{\mathrm{req}}$, and
write $\psi(G)=p(G-G_{\mathrm{req}})$. With $\varphi(G)=C\,e^{-\gamma G}$,

$$\mathcal{D}=\int p(x)\ln p(x)\,dx+\gamma\,(G_{\mathrm{req}}+\langle x\rangle)-\ln C\qquad\text{(SI Eq. S4)}.$$

Mutation changes $G$ by a step that does not depend on $G$, and selection and drift depend on $G$ only through $x$.
Written in terms of the margin, the dynamics are therefore the same for two requirements, and so is $p(x)$: a
requirement that is higher by $\Delta\Delta G$ shifts the distribution of stabilities by $\Delta\Delta G$ and leaves
the distribution of margins unchanged, for any $N$, any supply of mutations and any dependence of fitness on the
margin. The first term and $\langle x\rangle$ are then the same in the two classes, and what remains is

$$\Delta\mathcal{D}=\gamma\,\Delta\Delta G\qquad\text{(main text, Eq. 3)}.$$

**Rare mutations and a hard wall.** If a sequence is viable when $G>G_{\mathrm{req}}$ and mutations are rare, a line
of descent performs a neutral walk on the viable sequences and visits them in proportion to their number:
$\psi=\varphi/q$ above the wall, with $q$ the fraction of all sequences above the wall. Then
$p(x)=\gamma e^{-\gamma x}$, the mean margin is $1/\gamma=1.4$ kcal/mol, and $\mathcal{D}=-\ln q$, so that Eq. 3 is
$\ln(q_m/q_t)$. The next cell does this with the numerical density of step 1: one row per position of the wall.
""")

code(r"""
# rare mutations, hard wall: the population is the density of sequences cut off below the wall
s5_rows = []
for s5_w in np.arange(0.0, 15.0, 1.0):
    s5_keep = s5_G > s5_w
    s5_q = s5_p[s5_keep].sum() * s5_dx                                   # fraction of all sequences above the wall
    s5_psi = s5_p[s5_keep] / s5_q                                        # stationary distribution of stabilities
    s5_D = (s5_psi * np.log(s5_psi / s5_p[s5_keep])).sum() * s5_dx       # SI Eq. S3, in nats
    s5_rows.append(dict(wall=s5_w, q=s5_q, D_bits=s5_D / s5_LN2, mean_margin=(s5_psi * (s5_G[s5_keep] - s5_w)).sum() * s5_dx))
s5_rare_walls = pd.DataFrame(s5_rows)
s5_rare_walls['step_bits'] = s5_rare_walls.D_bits.diff()                 # gain of information per kcal/mol of wall
s5_rare_walls['gamma_wall_bits'] = s5_gam * s5_rare_walls.wall / s5_LN2
display(s5_rare_walls.style.hide(axis='index').format({'q': '{:.3e}', 'D_bits': '{:.3f}', 'mean_margin': '{:.3f}', 'step_bits': '{:.4f}', 'gamma_wall_bits': '{:.3f}'}))
print('gamma / ln 2 = %.4f bits per kcal/mol; mean margin 1/gamma = %.3f kcal/mol' % (s5_gam / s5_LN2, 1 / s5_gam))
assert np.allclose(s5_rare_walls.step_bits.dropna(), s5_gam / s5_LN2, atol=1e-3)
""")

md(r"""
Every kcal/mol by which the wall rises removes the same fraction of the remaining sequences and costs
$\gamma/\ln 2\approx1$ bit. (The last digits drift because the grid ends at 30 kcal/mol: an upper limit of stability,
which is the subject of the next step.)

**Many mutations and an upper limit of stability (SI Table S12).** Zeldovich *et al.* consider the opposite,
deterministic limit, in which many mutations segregate. The population is then the leading eigenvector of the mutation
kernel restricted to the viable range, and the leading eigenvalue $\rho$ is the fraction of mutations along a line
of descent that are not lethal, i.e. the substitution rate per mutation. Their viable range has two ends: the wall and
an upper limit beyond which there are no sequences, about 20 kcal/mol above the wall. A mutation that leaves the
range at either end is lost. The upper limit stays where it is when the wall moves up, so the range of a thermophile
is narrower by $\Delta\Delta G$, the distribution of margins is *not* exactly the same, and Eq. 3 holds only
approximately. How well is what Table S12 answers.

By SI Eq. S4 the difference of information between a wall at $\Delta\Delta G$ and a wall at 0 is

$$\Delta\mathcal{D}=\gamma\,\Delta\Delta G+c(W-\Delta\Delta G)-c(W),\qquad
c(W)=\int_0^W p_W(x)\ln p_W(x)\,dx+\gamma\langle x\rangle_W ,$$

with $p_W$ the distribution of margins in a viable range of width $W$. The cell defines the two distributions of
margins as `code/analysis/physics/window.py` does (`detZ` and `rare` there): the leading eigenvector by power
iteration for many mutations, and $p_W(x)\propto e^{-\gamma x}$ on $0<x<W$ for rare mutations.
""")

code(r"""
def s5_many(W, dx):
    # deterministic limit (many mutations): the kernel on the viable range 0 < x < W, steps that leave it are lost;
    # leading eigenvalue rho and eigenvector (the population) by power iteration, as window.py (lead)
    x = (np.arange(int(round(W / dx))) + 0.5) * dx
    K = s5_step(x[:, None] - x[None, :]) * dx
    u = np.ones(len(x)); r_old = 0.0
    for k in range(200000):
        u2 = K @ u; r = u2.sum() / u.sum(); u = u2 / u2.sum()
        if k % 50 == 0:
            if abs(r - r_old) < 1e-13: break
            r_old = r
    return x, u / (u.sum() * dx), r

def s5_rare(W, dx=0.01):
    # rare mutations: the density of sequences between the wall and the upper limit
    x = (np.arange(int(round(W / dx))) + 0.5) * dx
    p = np.exp(-s5_gam * x)
    return x, p / (p.sum() * dx)

def s5_c(x, p):
    # the part of SI Eq. S4 that depends on the distribution of margins: int p ln p dx + gamma <x>  (nats)
    dx = x[1] - x[0]
    return (p * np.log(p)).sum() * dx + s5_gam * (p * x).sum() * dx

def s5_mean(x, p): return (p * x).sum() * (x[1] - x[0])

s5_erf = np.vectorize(__import__('math').erf)
def s5_Phi(z): return 0.5 * (1.0 + s5_erf(np.asarray(z, float) / np.sqrt(2.0)))        # normal distribution function

def s5_accepted(W):
    # rare mutations: fraction of mutations that stay inside the viable range, averaged over the population
    x, p = s5_rare(W)
    return (p * (s5_Phi((W - x + s5_h) / s5_sig) - s5_Phi((-x + s5_h) / s5_sig))).sum() * (x[1] - x[0])

def s5_eq7(W):
    # Eq. 7 of Zeldovich et al. (their diffusion approximation of the leading eigenvalue), with D = sigma^2
    D = s5_sig ** 2
    return 1.0 - 0.5 * (s5_h ** 2 / (s5_h ** 2 + D) + np.pi ** 2 * (s5_h ** 2 + D) / W ** 2)
""")

md(r"""
First a sweep: the wall is moved up in steps of 1 kcal/mol below a fixed upper limit (20 and 40 kcal/mol above its
first position), and the information is computed in the two regimes. `s5_sweep` has one row per upper limit and
position of the wall.
""")

code(r"""
s5_rows = []; s5_pop = {}
for s5_Wm in (20.0, 40.0):
    s5_dxz = 0.05 if s5_Wm <= 20 else 0.1                          # grid of the eigenvector, as in the scripts
    s5_x0, s5_p0, s5_r0 = s5_many(s5_Wm, s5_dxz); s5_xr0, s5_pr0 = s5_rare(s5_Wm)
    for s5_w in np.arange(0.0, 15.0, 1.0):
        s5_x1, s5_p1, s5_r1 = s5_many(s5_Wm - s5_w, s5_dxz); s5_xr1, s5_pr1 = s5_rare(s5_Wm - s5_w)
        s5_pop[(s5_Wm, s5_w)] = (s5_x1, s5_p1)
        s5_rows.append(dict(upper_limit=s5_Wm, wall=s5_w, gamma_wall_bits=s5_gam * s5_w / s5_LN2,
                            D_many_bits=(s5_gam * s5_w + s5_c(s5_x1, s5_p1) - s5_c(s5_x0, s5_p0)) / s5_LN2,
                            D_rare_bits=(s5_gam * s5_w + s5_c(s5_xr1, s5_pr1) - s5_c(s5_xr0, s5_pr0)) / s5_LN2,
                            margin_many=s5_mean(s5_x1, s5_p1), margin_rare=s5_mean(s5_xr1, s5_pr1), rho=s5_r1))
s5_sweep = pd.DataFrame(s5_rows)
s5_sweep['shortfall_many_pct'] = 100 * (1 - s5_sweep.D_many_bits / s5_sweep.gamma_wall_bits)
display(s5_sweep[s5_sweep.wall.isin([0, 2, 4, 6, 8, 10, 12, 14])].style.hide(axis='index').format(precision=3))
""")

md(r"""
The information (relative to the first position of the wall) rises by $\gamma$ per kcal/mol in both regimes. For rare
mutations the upper limit does not matter, since few sequences lie that far above the wall. For many mutations the
population lies further above the wall (the sequences close to the wall lose more of their offspring to lethal
mutations), it feels the upper limit, and the excess falls short of $\gamma\,\Delta\Delta G$ by a few per cent with
the limit at 20 kcal/mol and by about 1% with the limit at 40 kcal/mol. The figure below shows the two distributions
of margins for two positions of the wall (this is the content of Fig. 1B of the main text, drawn here from the sweep;
it is not a figure of the SI), and the information against the position of the wall.
""")

code(r"""
fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.4))
# left: distributions of stability for the wall at 0 and at 8 kcal/mol, upper limit 20 kcal/mol
for s5_w, s5_col in ((0.0, COLD), (8.0, HOT)):
    s5_x1, s5_p1 = s5_pop[(20.0, s5_w)]; s5_xr1, s5_pr1 = s5_rare(20.0 - s5_w)
    a.fill_between(s5_w + s5_xr1, 0, s5_pr1, color=s5_col, alpha=0.25, lw=0)
    a.plot(s5_w + s5_x1, s5_p1, color=s5_col, lw=1.4, label='wall at %g kcal/mol' % s5_w)
    a.axvline(s5_w, color=s5_col, lw=0.8)
a.axvline(20, color=NULL, lw=0.8, ls='--'); a.set_xlim(-1, 21); a.set_ylim(0, 0.75)
a.set_xlabel('stability $G$ above the first wall (kcal/mol)'); a.set_ylabel('distribution of stabilities')
a.legend(loc='upper right', frameon=False, title='filled: rare mutations\nline: many mutations', title_fontsize=7)
# right: information against the position of the wall
s5_s20 = s5_sweep[s5_sweep.upper_limit == 20]; s5_s40 = s5_sweep[s5_sweep.upper_limit == 40]
b.plot(s5_s20.wall, s5_s20.gamma_wall_bits, color=NULL, lw=1.0, label=r'$\gamma\,\times$ position of the wall')
b.plot(s5_s20.wall, s5_s20.D_rare_bits, 'o', ms=3.5, color=EXC, label='rare mutations')
b.plot(s5_s20.wall, s5_s20.D_many_bits, 's', ms=3.5, mfc='white', mec=EXC, label='many mutations, upper limit 20')
b.plot(s5_s40.wall, s5_s40.D_many_bits, '^', ms=3.5, mfc='white', mec=INK2, label='many mutations, upper limit 40')
b.set_xlabel('position of the wall (kcal/mol)'); b.set_ylabel('information above the wall (bits,\nrelative to the wall at 0)')
b.legend(loc='upper left', frameon=False); grid(b)
fig.tight_layout(); plt.show()
""")

md(r"""
**SI Table S12** is the same computation at the stability differences of the five windows of growth temperature
(melting 14 K above the growth temperature, genomes drawn; they are derived in step 4 below, here we take them from
`results/analysis/windows.json`). The columns are: $\gamma\,\Delta\Delta G$ in bits; the excess in the two regimes;
the rate of substitution along a line of descent per mutation, thermophiles relative to mesophiles, in the two
regimes ($\rho_t/\rho_m$ for many mutations, the ratio of the accepted fractions for rare mutations); and the ratio
that Eq. 7 of Zeldovich *et al.* (their diffusion approximation of the eigenvalue) gives.
""")

code(r"""
# stability differences of the five windows (kcal/mol), stored by code/analysis/windows.py
s5_J = json.load(open('results/analysis/windows.json'))
s5_WN = ['50 to 55', '55 to 60', '60 to 65', '65 to 70', '>=70']
s5_dd = np.array(s5_J['fits']['Tg+14|drawn']['ddG'])
print('ddG of the five windows:', np.round(s5_dd, 2))

s5_rows = []; s5_meso = []
for s5_Wm in (20.0, 40.0):
    s5_dxz = 0.05 if s5_Wm <= 20 else 0.1
    s5_x0, s5_p0, s5_r0 = s5_many(s5_Wm, s5_dxz); s5_xr0, s5_pr0 = s5_rare(s5_Wm)          # the mesophile wall
    s5_meso.append(dict(upper_limit=s5_Wm, rho=s5_r0, eq7=s5_eq7(s5_Wm), margin_many=s5_mean(s5_x0, s5_p0),
                        margin_rare=s5_mean(s5_xr0, s5_pr0), accepted_rare=s5_accepted(s5_Wm)))
    for s5_i, s5_d in enumerate(s5_dd):
        s5_x1, s5_p1, s5_r1 = s5_many(s5_Wm - s5_d, s5_dxz); s5_xr1, s5_pr1 = s5_rare(s5_Wm - s5_d)   # the thermophile wall
        s5_rows.append(dict(upper_limit=s5_Wm, window=s5_WN[s5_i], ddG=s5_d, gamma_ddG_bits=s5_gam * s5_d / s5_LN2,
                            excess_many=(s5_gam * s5_d + s5_c(s5_x1, s5_p1) - s5_c(s5_x0, s5_p0)) / s5_LN2,
                            excess_rare=(s5_gam * s5_d + s5_c(s5_xr1, s5_pr1) - s5_c(s5_xr0, s5_pr0)) / s5_LN2,
                            rate_many=s5_r1 / s5_r0, rate_rare=s5_accepted(s5_Wm - s5_d) / s5_accepted(s5_Wm),
                            rate_eq7=s5_eq7(s5_Wm - s5_d) / s5_eq7(s5_Wm), margin_many=s5_mean(s5_x1, s5_p1)))
s5_wall = pd.DataFrame(s5_rows); s5_wall_meso = pd.DataFrame(s5_meso)
s5_wall['shortfall_many_pct'] = 100 * (1 - s5_wall.excess_many / s5_wall.gamma_ddG_bits)
print('the mesophile wall:'); display(s5_wall_meso.style.hide(axis='index').format(precision=4))
print('the five thermophile walls, below the same upper limit:'); display(s5_wall.style.hide(axis='index').format(precision=3))
""")

md(r"""
**Check.** The table written by `si_tables.py`, and the lines of `results/analysis/wall_model.txt` for the same
parameters. The recomputed values have to agree with the printed ones to half a unit of the last printed digit.
""")

code(r"""
s5_t_wall = show_table('tab_wall')
# columns 2 to 8 of the table as numbers, against the recomputed data frame
s5_tab = s5_t_wall.iloc[:, 2:].astype(float).values
s5_new = s5_wall[['ddG', 'gamma_ddG_bits', 'excess_many', 'excess_rare', 'rate_many', 'rate_rare', 'rate_eq7']].values
s5_half = np.array([0.05, 0.005, 0.005, 0.005, 0.0005, 0.0005, 0.0005]) + 1e-9
print('largest difference per column (recomputed minus table):', np.abs(s5_new - s5_tab).max(0).round(4))
assert (np.abs(s5_new - s5_tab) <= s5_half).all()

# wall_model.txt, first block (h = 1, sigma = 1.7): mean margins and shortfall
s5_txt = open('results/analysis/wall_model.txt').read().split('== h = 1, sigma^2 = 3')[0]
s5_marg = [[float(v) for v in l.split()[-5:]] for l in s5_txt.splitlines() if 'Z mean margin, thermophile' in l]
s5_short = [[float(v) for v in l.split()[-5:]] for l in s5_txt.splitlines() if 'Z shortfall' in l]
s5_m0 = [float(v) for v in re.findall(r'Z mesophile rho = [\d.]+ \(their Eq. 7: [\d.]+\), mean margin ([\d.]+)', s5_txt)]
print('mean margin of the mesophile population, many mutations: stored', s5_m0, 'recomputed', s5_wall_meso.margin_many.round(2).tolist())
print('mean margin, thermophiles, many mutations: stored', s5_marg[0], '(upper limit 20)')
print('                                      recomputed', s5_wall.margin_many[:5].round(2).tolist())
print('shortfall of the excess (%): stored', s5_short, 'recomputed', s5_wall.shortfall_many_pct.round(1).tolist())
assert np.allclose(s5_wall.margin_many, np.ravel(s5_marg), atol=0.00501)
assert np.allclose(s5_wall.shortfall_many_pct, np.ravel(s5_short), atol=0.0501)
assert np.allclose(s5_wall_meso.margin_many, s5_m0, atol=0.00501)
print('agree: tab_wall.tex and wall_model.txt')
""")

md(r"""
**How to read Table S12.** With the upper limit 20 kcal/mol above the mesophile wall, the excess in the deterministic
limit falls 5 to 7% short of $\gamma\,\Delta\Delta G$, and with the limit at 40 kcal/mol by about 1%: as the limit
recedes the shortfall vanishes, as the argument for Eq. 3 requires. For rare mutations the same upper limit changes
the excess by less than 0.01 bits. The mean margin of the population is 4.2 kcal/mol for many mutations against
$1/\gamma=1.4$ for rare ones, and falls from 3.8 to 2.5 kcal/mol over the five windows as the range narrows.
""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""
#### Step 3. The two-state form: a soft wall (SI Fig. S6)

Eq. 3 holds for every fitness that depends on the margin alone. A hard wall is one such fitness; the two-state form is
another. Let fitness fall in proportion to the fraction of the domain that is unfolded at the growth temperature $T$,

$$w(G)\simeq-c\,(1-p_{\mathrm{fold}})\simeq-c\,e^{-(G-\Delta G_T)/k_BT},$$

with $c$ the cost of a domain that does not fold and $\Delta G_T$ the stability that a sequence loses between the
reference temperature and $T$. For rare mutations the stationary distribution is $\psi=\varphi\,e^{2Nw}/Z$ (the form
that Eq. 1 maximizes). Write $u=-2Nw=2Nc\,e^{-(G-\Delta G_T)/k_BT}$ and take
$\varphi(G)=\gamma e^{-\gamma(G-G_{\min})}$ for $G\ge G_{\min}$. Then (SI Eqs. S5 and S6), when selection removes the
least stable sequences,

$$Z=\int\varphi\,e^{-u}\,dG=\gamma k_BT\,e^{\gamma(G_{\min}-\Delta G_T)}\,(2Nc)^{-\gamma k_BT}\,\Gamma(\gamma k_BT),\qquad
\langle u\rangle=\gamma k_BT ,$$

$$\mathcal{D}=-\langle u\rangle-\ln Z=\gamma\,(\Delta G_T+k_BT\ln 2Nc)+\mathrm{const},\qquad 2N\langle w\rangle=-\gamma k_BT .$$

The requirement is here $G_{\mathrm{req}}=\Delta G_T+k_BT\ln 2Nc$, the stability at which $u=1$. The information is
again $\gamma$ times the requirement, and the load $2N\langle w\rangle$ does not depend on the requirement: a
population under a higher requirement keeps its fitness and pays in information.

**What the figure shows.** (a) The selection weight $e^{2Nw(G)}=e^{-u}$ of a sequence against its stability $G$, for
a mesophile and for a thermophile, whose requirement is shifted by $\Delta\Delta G$. (b) The density of sequences,
which falls as $e^{-\gamma G}$, and the part of it that selection keeps in each of the two, $\varphi\,e^{-u}$.

**How to read it.** The figure is the smooth counterpart of the hard wall of Fig. 1B. The shift of the requirement
moves the population along $G$ without changing its shape, which is the content of Eq. 3. The figure is a schematic:
`code/figures/figS1.py` draws it with $k_BT=0.6$ kcal/mol, $\gamma=1.5$ per kcal/mol, $\Delta\Delta G=3.7$ kcal/mol and
the mode of the mesophile population at 5 kcal/mol, and writes $u$ with the mode $G_s$ of $\psi$, at which
$u=\gamma k_BT$: $u(G)=\gamma k_BT\,e^{-(G-G_s)/k_BT}$.

**Script and inputs.** `code/figures/figS1.py` computes the model and reads no data (its first output is a figure of
an earlier draft that the paper does not use). The first cell below builds the curves as a data frame, one row per
class and value of $G$; the second integrates them and checks the three statements above; the third draws the figure.
""")

code(r"""
# parameters of the schematic, as in code/figures/figS1.py
s5f_kT, s5f_gam, s5f_ddG, s5f_Gm = 0.6, 1.5, 3.7, 5.0     # kcal/mol, per kcal/mol, kcal/mol, mode of the mesophile population
s5f_Gt = s5f_Gm + s5f_ddG
s5f_G = np.linspace(0, 16, 1601)                          # stability at the reference temperature (kcal/mol), G_min = 0

def s5f_u(G, Gs):
    # u = -2N w = 2Nc exp(-(G - dG_T)/kT), written with the mode Gs of the population (u = gamma kT at G = Gs)
    return s5f_gam * s5f_kT * np.exp(-(G - Gs) / s5f_kT)

s5_curves = pd.concat([pd.DataFrame({'cls': s5_n, 'G': s5f_G, 'u': s5f_u(s5f_G, s5_Gs)})
                       for s5_n, s5_Gs in (('mesophile', s5f_Gm), ('thermophile', s5f_Gt))], ignore_index=True)
s5_curves['weight'] = np.exp(-s5_curves.u)                                  # selection weight exp(2N w), panel a
s5_curves['log10_phi'] = -s5f_gam * s5_curves.G / np.log(10)                # density of sequences relative to G = 0, panel b
s5_curves['log10_kept'] = s5_curves.log10_phi - s5_curves.u / np.log(10)    # what selection keeps of it, panel b
display(s5_curves[s5_curves.G.isin([2, 5, 8.7, 12])].style.hide(axis='index').format(precision=4))
""")

code(r"""
# integrate the curves: load <u>, partition function Z, information D = -<u> - ln Z (nats)
from math import lgamma
s5_rows = []
for s5_n, s5_g in s5_curves.groupby('cls'):
    s5_dG = s5_g.G.values[1] - s5_g.G.values[0]
    s5_phi_n = s5f_gam * np.exp(-s5f_gam * s5_g.G.values)                # normalised density of sequences, G_min = 0
    s5_kept = s5_phi_n * s5_g.weight.values
    s5_Z = s5_kept.sum() * s5_dG
    s5_um = (s5_kept * s5_g.u.values).sum() * s5_dG / s5_Z
    s5_Gs = s5f_Gm if s5_n == 'mesophile' else s5f_Gt
    s5_A = s5f_gam * s5f_kT * np.exp(s5_Gs / s5f_kT)                     # 2Nc exp(dG_T / kT)
    s5_lnZ_formula = np.log(s5f_gam * s5f_kT) - s5f_gam * s5f_kT * np.log(s5_A) + lgamma(s5f_gam * s5f_kT)   # SI Eq. S5
    s5_rows.append(dict(cls=s5_n, mode=s5_Gs, mean_G=(s5_kept * s5_g.G.values).sum() * s5_dG / s5_Z, load_u=s5_um,
                        lnZ=np.log(s5_Z), lnZ_formula=s5_lnZ_formula, D_bits=(-s5_um - np.log(s5_Z)) / s5_LN2))
s5_two = pd.DataFrame(s5_rows)
display(s5_two.style.hide(axis='index').format(precision=4))
s5_dD = s5_two.D_bits[1] - s5_two.D_bits[0]
print('load <u> = -2N<w>: %.4f and %.4f; gamma kT = %.4f' % (s5_two.load_u[0], s5_two.load_u[1], s5f_gam * s5f_kT))
print('excess D_t - D_m: %.4f bits; gamma ddG = %.4f bits' % (s5_dD, s5f_gam * s5f_ddG / s5_LN2))
assert np.allclose(s5_two.load_u, s5f_gam * s5f_kT, atol=1e-4)          # the load does not depend on the requirement
assert np.allclose(s5_two.lnZ, s5_two.lnZ_formula, atol=1e-4)           # SI Eq. S5
assert np.allclose(s5_dD, s5f_gam * s5f_ddG / s5_LN2, atol=1e-4)        # Eq. 3
""")

code(r"""
# SI Fig. S6, drawn from s5_curves in the style of figstyle.py (which figS1.py uses: Helvetica Neue, two columns of 7.1 in)
s5_CL = (('mesophile', COLD, s5f_Gm), ('thermophile', HOT, s5f_Gt))
s5_XG = r'stability $G$ at the reference temperature (kcal/mol)'
with plt.rc_context({'font.family': 'Helvetica Neue', 'font.size': 7.5, 'axes.labelsize': 7.2, 'legend.fontsize': 7, 'mathtext.fontset': 'dejavusans',
                     'legend.handlelength': 1.5, 'legend.borderaxespad': 0.0, 'legend.labelspacing': 0.28}):
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.6))
    # (a) selection weight
    for s5_n, s5_col, s5_Gs in s5_CL:
        s5_g = s5_curves[s5_curves.cls == s5_n]; a.plot(s5_g.G, s5_g.weight, color=s5_col, lw=1.6, label=s5_n)
    s5_hw = s5f_kT * np.log(s5f_gam * s5f_kT / s5_LN2)                  # the selection weight is 1/2 at G = Gs + hw
    a.annotate('', xy=(s5f_Gt + s5_hw, 0.5), xytext=(s5f_Gm + s5_hw, 0.5), arrowprops=dict(arrowstyle='->', color=INK2, lw=0.8, shrinkA=0, shrinkB=0))
    a.text((s5f_Gm + s5f_Gt) / 2 + s5_hw, 0.54, r'$\Delta\Delta G$', color=INK2, ha='center')
    a.set_xlim(0, 16); a.set_ylim(0, 1.3); a.set_yticks([0, 0.5, 1]); a.set_xticks([0, 5, 10, 15])
    a.set_xlabel(s5_XG); a.set_ylabel(r'selection weight $e^{2Nw(G)}$')
    a.legend(loc='upper left', ncol=2, columnspacing=1.0, frameon=False)
    # (b) density of sequences and what selection keeps of it
    s5_g = s5_curves[s5_curves.cls == 'mesophile']
    b.plot(s5_g.G, s5_g.log10_phi, color=NULL, lw=1.2, label=r'all sequences, $\varphi\propto e^{-\gamma G}$')
    for s5_n, s5_col, s5_Gs in s5_CL:
        s5_g = s5_curves[s5_curves.cls == s5_n]
        b.plot(s5_g.G, s5_g.log10_kept, color=s5_col, lw=1.6, label='kept, ' + s5_n)
        b.fill_between(s5_g.G, -14, s5_g.log10_kept, color=s5_col, alpha=0.13, lw=0)
    b.set_xlim(0, 16); b.set_ylim(-14, 3.5); b.set_yticks([-12, -8, -4, 0]); b.set_xticks([0, 5, 10, 15])
    b.set_xlabel(s5_XG); b.set_ylabel(r'density of sequences ($\log_{10}$)')
    b.legend(loc='upper right', frameon=False)
    fig.tight_layout(rect=(0, 0, 1, 0.94), w_pad=1.6); fig.canvas.draw(); s5_r = fig.canvas.get_renderer()
    for s5_ax, s5_t in zip((a, b), 'ab'):
        s5_bb = s5_ax.get_tightbbox(s5_r).transformed(fig.transFigure.inverted()); s5_pos = s5_ax.get_position()
        fig.text(max(s5_bb.x0, 0.004), s5_pos.y1 + 0.03, s5_t, fontsize=10, fontweight='bold', color=INK, va='bottom', ha='left')
    plt.show()
""")

md(r"""
**Check: the constant of SI Eq. S6.** The constant in $\mathcal{D}=\gamma\,(\Delta G_T+k_BT\ln 2Nc)+\mathrm{const}$ is
$-\gamma G_{\min}-\gamma k_BT-\ln\Gamma(\gamma k_BT+1)$. It depends on temperature only through $\gamma k_BT$ (the soft
wall is wider at the higher temperature). SI section S5 states that between 35 and 65 °C it changes by 0.04 nats
(0.06 bits) for $\gamma=0.69$ per kcal/mol and by 0.07 nats (0.10 bits) for $\gamma=1.0$, so that Eq. 3 holds to
within 0.1 bits; and that at equal $Nc$ the requirement of a thermophile is higher by an additional
$k_B(T_t-T_m)\ln 2Nc$, 0.55 to 1.10 kcal/mol for $2Nc$ of $10^4$ to $10^8$. The cell evaluates these numbers
(`si_tables.py` prints the second set in `results/analysis/si_tables.txt`).
""")

code(r"""
s5_kB = 0.0019872                                              # kcal/(mol K)
def s5_const(gam, Tc):
    # temperature-dependent part of the constant of SI Eq. S6 (nats)
    a = gam * s5_kB * (Tc + 273.15); return -a - lgamma(a + 1)
s5_const_T = pd.DataFrame([dict(gamma=g, const_35C=s5_const(g, 35), const_65C=s5_const(g, 65)) for g in (0.69, 1.0)])
s5_const_T['change_nats'] = s5_const_T.const_65C - s5_const_T.const_35C
s5_const_T['change_bits'] = s5_const_T.change_nats / s5_LN2
display(s5_const_T.style.hide(axis='index').format(precision=4))
assert np.allclose(s5_const_T.change_nats.abs().round(2), [0.04, 0.07])       # the two numbers of the SI text
s5_extra = [s5_kB * 30 * np.log(v) for v in (1e4, 1e8)]
print('k (65 - 35) ln(2Nc) for 2Nc of 1e4 and 1e8: %.2f and %.2f kcal/mol' % tuple(s5_extra))
print('stored:', [l for l in open('results/analysis/si_tables.txt').read().splitlines() if l.startswith('kT (kcal/mol)')][0])
assert np.allclose(np.round(s5_extra, 2), [0.55, 1.10])
""")

# ---------------------------------------------------------------------------------------------------------------------
md(r"""
#### Step 4. The stability difference from the entropy of unfolding (Eq. 4, SI Table S13)

What Eq. 3 needs is the difference in stability, *at a common temperature*, between the domains of thermophiles and
of mesophiles. The stability of a sequence changes with temperature as $dG/dT=-\Delta S(T)$, with $\Delta S$ the
entropy of unfolding. If the stability curve of a thermophile domain is that of a mesophile one shifted rigidly, so
that the two have the same $\Delta S(T)$ and melt at $T_1$ and $T_2$, they differ at every temperature by

$$\Delta\Delta G=\int_{T_1}^{T_2}\Delta S(T)\,dT\qquad\text{(main text, Eq. 4)}.$$

For $\Delta S$ the paper uses the fits against chain length of Ghosh and Dill: per residue
$\Delta s(T)=16.8+62\ln(T/385\,\mathrm{K})$ J K$^{-1}$ mol$^{-1}$, and $\Delta S=L\,\Delta s$ for a domain of $L$
residues. The integral is elementary: with $A(T)=T$ and $B(T)=T\ln(T/385)-T$,
$\int\Delta s\,dT=16.8\,A+62\,B$. The fits also have intercepts (85 J K$^{-1}$ mol$^{-1}$ in the entropy at 385 K and
$-530$ in the heat capacity), with which $\int\Delta S\,dT=(16.8L+85)\,A+(62L-530)\,B$.

What the limits $T_1,T_2$ are depends on how the melting temperature $T_m$ follows the growth temperature $T_g$. The
main text uses $T_m=T_g+14$ K (our fit to the meltome atlas), with the range from equal stability at the growth
temperatures ($T_m=T_g$) to an offset of 25 K as the band of Fig. 2B. Table S13 adds two regressions,
$T_m=0.84\,T_g+22$ °C and $T_m=0.62\,T_g+42.9$ °C.

The first cell evaluates the entropy and the integral for a domain of 140 residues and growth at 35 and 65 °C, the
example of the main text (5.9 and 8.6 kcal/mol).
""")

code(r"""
def s5_ds(Tc):
    # entropy of unfolding per residue, J/(K mol), at Tc degrees Celsius (Ghosh and Dill)
    return 16.8 + 62 * np.log((np.asarray(Tc, float) + 273.15) / 385.0)
def s5_A(Tk): return np.asarray(Tk, float)
def s5_B(Tk): Tk = np.asarray(Tk, float); return Tk * np.log(Tk / 385.0) - Tk
def s5_int(Tk, L=1.0, icpt=0):
    # integral of the entropy of unfolding of L residues up to Tk (kelvin), in kcal/mol; icpt = 1 adds the intercepts
    return ((16.8 * L + 85.0 * icpt) * s5_A(Tk) + (62.0 * L - 530.0 * icpt) * s5_B(Tk)) / 4184.0

# the five relations of Table S13 (and the regression without the psychrophile): growth temperature (C) -> melting temperature (K)
s5_REL = {'Tg': lambda t: t + 273.15, 'Tg+14': lambda t: t + 14 + 273.15, 'Tg+25': lambda t: t + 25 + 273.15,
          '0.84Tg+22': lambda t: 0.84 * t + 22 + 273.15, '0.62Tg+42.9': lambda t: 0.62 * t + 42.9 + 273.15}

print('entropy of unfolding per residue, J/(K mol):', ', '.join('%g C %.2f' % (t, s5_ds(t)) for t in (25, 35, 49, 65, 79)))
print('it vanishes at %.1f C' % (385.0 * np.exp(-16.8 / 62.0) - 273.15))
s5_ex = pd.DataFrame([dict(relation=k, Tm_meso=f(35.0) - 273.15, Tm_thermo=f(65.0) - 273.15,
                           ddG=s5_int(f(65.0), 140) - s5_int(f(35.0), 140), ddG_icpt=s5_int(f(65.0), 140, 1) - s5_int(f(35.0), 140, 1))
                      for k, f in list(s5_REL.items()) + [('1.03Tg+12', lambda t: 1.03 * t + 12 + 273.15)]])
s5_ex['bits_at_0.69'] = 0.69 * s5_ex.ddG / s5_LN2
display(s5_ex.style.hide(axis='index').format(precision=2))

# check against the lines that si_tables.py prints (results/analysis/si_tables.txt)
s5_st = open('results/analysis/si_tables.txt').read()
s5_stored = np.array([[float(v) for v in m] for m in re.findall(r'C: ddG ([\d.]+) kcal/mol, ([\d.]+) bits \| with intercepts ([\d.]+)', s5_st)])
assert np.allclose(s5_ex[['ddG', 'bits_at_0.69', 'ddG_icpt']].values, s5_stored, atol=0.00501)
print('agree with si_tables.txt to the two decimals printed there (6 relations x 3 numbers)')
""")

md(r"""
The entropy of unfolding nearly doubles between 49 and 79 °C, so $\Delta\Delta G$ rises faster than linearly with the
growth temperature.

**The five windows.** For every window the paper uses the growth temperatures of the genomes that were actually drawn
for the fits and the length of each family. The raw unit is one family in one draw (eight draws per window): its $L$,
and the thermophile and mesophile genomes drawn for it. We load the genomes of every draw
(`results/ratefit/out3/draws`, written by the replay of the sampler) and the table of the fits
(`results/ratefit/out3/cat`, of which we need only the length $L$ and which family-draws have a fit with free branch
lengths), attach the growth temperature of each genome (`data/streamlined/genomes.tsv`), and average $A(T_m)$ and
$B(T_m)$ over the genomes of each class, as `code/analysis/windows.py` does.
""")

code(r"""
s5_WK = ['50_55', '55_60', '60_65', '65_70', '70_200']; s5_SEEDS = range(71001, 78002, 1000)
s5_gen = pd.read_csv('data/streamlined/genomes.tsv', sep='\t'); s5_gen = s5_gen[s5_gen.domain == 'Bacteria']
s5_OGT = dict(zip(s5_gen.acc, s5_gen.ogt))

def s5_read_fits(w, s):
    # collected fits of one window and draw (the files repeat their header line; the last copy of a family counts)
    f = 'results/ratefit/out3/cat/' + ('hot_o4_v3_s%d.tsv' % s if w == '70_200' else 'w32_s%d_t%s.tsv' % (s, w))
    d = pd.read_csv(f, sep='\t', dtype=str, keep_default_na=False); d = d[(d.cog != 'cog') & (d.cog != '')]
    d = d[['cog', 'seed', 'L', 'iqfree_D_t', 'iqfree_D_m', 'iqfree_len_t', 'iqfree_len_m']].copy()
    for c in d.columns[1:]: d[c] = pd.to_numeric(d[c], errors='coerce')
    return d
def s5_read_draw(w, s):
    # genomes drawn in one window and draw: family, class (t or m), accession
    f = 'results/ratefit/out3/draws/' + ('hot_o4_s%d.tsv' % s if w == '70_200' else 'win_s%d_t%s.tsv' % (s, w))
    x = pd.read_csv(f, sep='\t', header=None, names=['cog', 'cls', 'acc']); x['seed'] = s; return x

s5_fits = pd.concat([s5_read_fits(w, s).assign(window=w) for w in s5_WK for s in s5_SEEDS], ignore_index=True)
s5_fits = s5_fits.drop_duplicates(['window', 'cog', 'seed'], keep='last')
s5_fits['free'] = s5_fits.iqfree_D_t - s5_fits.iqfree_D_m; s5_fits['lr'] = np.log(s5_fits.iqfree_len_t / s5_fits.iqfree_len_m)
s5_fits = s5_fits[np.isfinite(s5_fits.free) & np.isfinite(s5_fits.lr)][['window', 'cog', 'seed', 'L', 'free']]
s5_drawn = pd.concat([s5_read_draw(w, s).assign(window=w) for w in s5_WK for s in s5_SEEDS], ignore_index=True)
s5_drawn['T'] = s5_drawn.acc.map(s5_OGT); assert s5_drawn['T'].notna().all()
print('family-draws with a fit: %d; genomes drawn (rows): %d' % (len(s5_fits), len(s5_drawn)))
display(s5_drawn.head(3)); display(s5_fits.head(3))
""")

md(r"""
`s5_drawn` has one row per genome drawn (window, draw `seed`, family `cog`, class, accession, growth temperature `T`
in °C); `s5_fits` has one row per family and draw (`L`: length of the domain, `free`: the excess with free branch
lengths, kept so that the reader can put it next to the prediction).

Next, per family and draw: the mean growth temperature of each class, and the stability difference for each of the
five relations, without (`ddG_`) and with (`ddGi_`) the intercepts.
""")

code(r"""
# A(Tm) and B(Tm) of every genome drawn, for each relation
for s5_k, s5_f in s5_REL.items():
    s5_drawn['A_' + s5_k] = s5_A(s5_f(s5_drawn['T'].values)); s5_drawn['B_' + s5_k] = s5_B(s5_f(s5_drawn['T'].values))
# mean over the genomes of a class, per window, draw and family; then thermophiles minus mesophiles
s5_cols = ['T'] + ['%s_%s' % (c, k) for k in s5_REL for c in 'AB']
s5_m = s5_drawn.groupby(['window', 'seed', 'cog', 'cls'])[s5_cols].mean().unstack('cls')
s5_fd = s5_fits.set_index(['window', 'seed', 'cog']).copy()
s5_fd['Tt'] = s5_m[('T', 't')]; s5_fd['Tm'] = s5_m[('T', 'm')]
for s5_k in s5_REL:
    s5_dA = s5_m[('A_' + s5_k, 't')] - s5_m[('A_' + s5_k, 'm')]; s5_dB = s5_m[('B_' + s5_k, 't')] - s5_m[('B_' + s5_k, 'm')]
    s5_dA, s5_dB = s5_dA.reindex(s5_fd.index), s5_dB.reindex(s5_fd.index)
    s5_fd['ddG_' + s5_k] = (16.8 * s5_fd.L * s5_dA + 62.0 * s5_fd.L * s5_dB) / 4184.0
    s5_fd['ddGi_' + s5_k] = ((16.8 * s5_fd.L + 85.0) * s5_dA + (62.0 * s5_fd.L - 530.0) * s5_dB) / 4184.0
s5_fd = s5_fd.reset_index()
display(s5_fd[['window', 'seed', 'cog', 'L', 'Tt', 'Tm', 'free', 'ddG_Tg', 'ddG_Tg+14', 'ddGi_Tg+14', 'ddG_Tg+25']].head().style.hide(axis='index').format(precision=2))

# mean over the draws of a family, then mean over the families of a window
s5_fam = s5_fd.drop(columns='seed').groupby(['window', 'cog']).mean()
s5_win = s5_fam.groupby('window').mean().loc[s5_WK]
display(s5_win[['L', 'Tt', 'Tm', 'free', 'ddG_Tg', 'ddG_Tg+14', 'ddG_Tg+25']].style.format(precision=2))
""")

md(r"""
The third variant of the table uses the *pools* in place of the genomes drawn: the mean of the integral over all
bacterial genomes of the table whose growth temperature lies in the window (thermophiles) or between 20 and 40 °C
(mesophiles), times the mean length of the families of the window. The classes are formed on temperatures rounded to
one decimal, as the sampler does.
""")

code(r"""
s5_t1 = s5_gen.ogt.map(lambda v: float('%.1f' % v))
s5_pool_m = s5_gen[(s5_t1 >= 20) & (s5_t1 <= 40)]
s5_rows = []
for s5_k, s5_f in s5_REL.items():
    for s5_i, s5_w in enumerate(s5_WK):
        s5_lo, s5_hi = [float(v) for v in s5_w.split('_')]
        s5_pool_t = s5_gen[(s5_t1 >= s5_lo) & (s5_t1 < s5_hi)]
        s5_pool = s5_win.L[s5_w] * (s5_int(s5_f(s5_pool_t.ogt.values)).mean() - s5_int(s5_f(s5_pool_m.ogt.values)).mean())
        s5_rows += [dict(relation=s5_k, temperatures='drawn', window=s5_w, ddG=s5_win['ddG_' + s5_k][s5_w]),
                    dict(relation=s5_k, temperatures='drawn+icpt', window=s5_w, ddG=s5_win['ddGi_' + s5_k][s5_w]),
                    dict(relation=s5_k, temperatures='pool', window=s5_w, ddG=s5_pool)]
s5_ddG = pd.DataFrame(s5_rows)                     # tidy: one row per relation, variant and window
s5_ddG['bits_at_0.69'] = 0.69 * s5_ddG.ddG / s5_LN2
# the layout of Table S13: one row per relation and variant, the five windows as columns
s5_tm = s5_ddG.pivot(index=['relation', 'temperatures'], columns='window', values='ddG')[s5_WK].reindex(
    [(k, v) for k in s5_REL for v in ('drawn', 'drawn+icpt', 'pool')])
display(s5_tm.style.format(precision=2))
""")

md(r"""
**The exponent that the measured excess implies.** The last three columns of Table S13 fit the measured excess of the
five windows (free branch lengths, SI Table S7) against $\Delta\Delta G$ through the origin by generalized least
squares, with the covariance of the five window means from a joint bootstrap over families. These fits are stored
products: `code/analysis/windows.py` writes them to `results/analysis/windows.json` (`fits`), and its bootstrap
shares one stream of random numbers with the earlier steps of that script, so we do not repeat it here and attach the
stored values to the recomputed $\Delta\Delta G$.

**Check.** The recomputed $\Delta\Delta G$ against the stored ones (`windows.json`, full precision) and against the
table as printed.
""")

code(r"""
s5_stored = pd.DataFrame({k: v['ddG'] for k, v in s5_J['fits'].items()}, index=s5_WK).T
s5_stored.index = pd.MultiIndex.from_tuples([tuple(k.split('|')) for k in s5_stored.index])
s5_diff = (s5_tm - s5_stored.reindex(s5_tm.index)).abs().values.max()
print('largest difference between recomputed and stored ddG: %.1e kcal/mol' % s5_diff)
assert np.allclose(s5_tm.values, s5_stored.reindex(s5_tm.index).values, rtol=0, atol=1e-9)

# the stored fits next to the recomputed ddG: the rows of Table S13
s5_tmrel = s5_tm.round(1).astype(str).agg(', '.join, axis=1).rename('ddG in the five windows (kcal/mol)').to_frame()
for s5_c2, s5_key in (('fitted gamma', 'gamma'), ('chi2 of the fit', 'chi2_fit'), ('chi2 at 0.69', 'chi2_069')):
    s5_tmrel[s5_c2] = [s5_J['fits']['%s|%s' % k][s5_key] for k in s5_tmrel.index]
s5_tmrel['gamma 95% interval'] = ['%.2f, %.2f' % tuple(s5_J['fits']['%s|%s' % k]['gamma_ci']) for k in s5_tmrel.index]
display(s5_tmrel.style.format(precision=2))

s5_t_tmrel = show_table('tab_tmrel')
assert (s5_t_tmrel.iloc[:, 2].values == s5_tmrel.iloc[:, 0].values).all()          # the ddG as printed, all 15 rows
assert (s5_t_tmrel.iloc[:, 3].str.split(' ').str[0].astype(float).values == s5_tmrel['fitted gamma'].round(2).values).all()
print('agree: the 75 values of ddG of tab_tmrel.tex (one decimal) and the fitted gamma (stored fits)')
print('ddG of the windows used in Table S12 (Tm = Tg + 14, genomes drawn): recomputed', s5_tm.loc[('Tg+14', 'drawn')].round(2).tolist())
""")

md(r"""
**How to read Table S13.** The stability difference of the five windows is 4.3 to 12.6 kcal/mol with melting 14 K
above the growth temperature, and with $\gamma=0.69$ per kcal/mol the predicted excess in bits is 0.995 times
$\Delta\Delta G$ in kcal/mol. Fitted through the origin, the measured excess implies $\gamma=0.70$ per kcal/mol
(0.61 to 0.78) for the offset of 14 K, 1.05 for equal stability at the growth temperatures and 0.56 for an offset of
25 K: the exponent and the relation between melting and growth temperature are not determined separately by these
data. The rigid shift assumed in Eq. 4 is an upper bound on $\Delta\Delta G$ if thermophile proteins have the lower
entropy of unfolding (SI section S5, "The stability difference").

**Data frames in memory.** `s5_phi` (one row per grid point of $G$: the density of sequences under mutation alone),
`s5_rare_walls` and `s5_sweep` (one row per position of the wall: information and mean margin, the second in both
regimes and for two upper limits), `s5_wall` and `s5_wall_meso` (the rows of Table S12, with the mean margins),
`s5_curves` and `s5_two` (the curves of Fig. S6 and their integrals), `s5_drawn` (one row per genome drawn),
`s5_fd` (one row per family and draw: lengths, temperatures drawn, $\Delta\Delta G$ under the five relations, and the
measured excess `free`), `s5_fam` and `s5_win` (means per family and per window), `s5_ddG` (tidy, one row per
relation, variant and window), `s5_tmrel` (the rows of Table S13). A question one can now ask: how far is the
$\Delta\Delta G$ of a window from what one would get from the mean temperatures and the mean length of the window
alone, that is, how much does the spread of the growth temperatures within a window matter?
""")

code(r"""
# ddG from the window means (L, Tt, Tm) against the mean over families and draws, Tm = Tg + 14 K
s5_q = s5_win[['L', 'Tt', 'Tm', 'ddG_Tg+14']].copy()
s5_q['from_window_means'] = s5_q.L * (s5_int(s5_q.Tt + 14 + 273.15) - s5_int(s5_q.Tm + 14 + 273.15))
s5_q['difference'] = s5_q['ddG_Tg+14'] - s5_q.from_window_means
display(s5_q.style.format(precision=2))
""")
