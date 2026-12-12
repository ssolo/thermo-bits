md(r"""
## 3. The figures of the main text

Each figure of the main text is computed here in the kernel, step by step, from the files of the repository. Every
subsection has the same order: the theory that the figure rests on, the inputs as data frames, the computation of the
analysis script restated one step per cell, one tidy data frame with the plotted values, the figure drawn from that
frame, and a check against the numbers stored in `results/analysis`.

### Fig. 1. Why a domain of a thermophile should carry more information

*Main text: Results, "The information cost of a higher stability requirement", Eqs. 2 to 4. Methods: "Stability
model". SI Appendix: section S5, "The stability model", with SI Tables S12 and S13 and SI Fig. S6 (shown in section 4
below).*

**What it shows.** Panel A plots stability against temperature for a domain of 140 residues of a mesophile that
grows at 35 °C and of a thermophile that grows at 65 °C, each melting 14 K above the growth temperature of its
organism. With the same entropy of unfolding the two curves differ by a constant $\Delta\Delta G$ (Eq. 4). Panel B
shows what this costs. At a common temperature the density of sequences falls with stability with slope $-\gamma$
(dashed line), and the wall below which the domain unfolds lies $\Delta\Delta G$ higher for the thermophile. The
excess information is the drop of the dashed line between the two walls, $\gamma\,\Delta\Delta G$ (Eq. 3).

**How to read it.** In A, the vertical distance between the curves is $\Delta\Delta G$. In B, the filled
distributions are the populations when mutations are rare, and the lines are the deterministic limit of Zeldovich
et al., with no sequences more than 20 kcal/mol above the mesophile wall.

**Script and inputs.** `code/figures/fig1_pnas.py`. The figure is computed from the model alone and reads no data
file. The cells below restate the script and build the curves as data frames.

**Theory.** Three statements of the main text make the figure.

*The density of sequences (Eq. 2).* Let $G$ be the free energy of unfolding of a domain at a reference temperature,
and let a random substitution change it by $\delta$, independently of $G$, with mean $-h$ and variance $\sigma^2$.
Under mutation alone the stationary density of sequences at stability $G$ is an exponential,

$$\varphi(G)\propto e^{-\gamma G},\qquad \langle e^{\gamma\delta}\rangle=1,\qquad \gamma\simeq\frac{2h}{\sigma^2},$$

where the last form holds for Gaussian steps. With $h=1$ kcal/mol and $\sigma=1.7$ kcal/mol, $\gamma=0.69$ per
kcal/mol, about one bit per kcal/mol.

*The cost of a higher requirement (Eq. 3).* If fitness depends on $G$ only through the margin $x=G-G_{\mathrm{req}}$
above a requirement, a requirement higher by $\Delta\Delta G$ shifts the stationary distribution of stabilities by
$\Delta\Delta G$ and leaves the distribution of margins $p(x)$ unchanged. With $\varphi\propto e^{-\gamma G}$ the
information is $\mathcal{D}=\int p\ln p\,dx+\gamma\langle G\rangle+\mathrm{const}$, so that two classes with the same
margins differ by

$$\Delta\mathcal{D}=\gamma\,\Delta\Delta G$$

in nats (divide by $\ln 2$ for bits). When mutations are rare and the wall is hard, $p(x)=\gamma e^{-\gamma x}$.

*The stability difference (Eq. 4).* Stability changes with temperature as $dG/dT=-\Delta S(T)$, with $\Delta S$ the
entropy of unfolding. Two sequences with the same $\Delta S(T)$ that melt at $T_1$ and $T_2$ differ at every
temperature by

$$\Delta\Delta G=\int_{T_1}^{T_2}\Delta S(T)\,dT .$$

For $\Delta S$ the Methods use the entropy of unfolding per residue of Ghosh and Dill,
$\Delta s(T)=16.8+62\ln(T/385\,\mathrm{K})$ J K$^{-1}$ mol$^{-1}$, with $\Delta S=L\,\Delta s$ for a domain of $L$
residues. The limits $T_1$, $T_2$ are the two melting temperatures, taken 14 K above the growth temperatures, or the
two growth temperatures if the domains are equally stable where their organisms grow.

The numbers that the caption and the text quote are $\Delta\Delta G=8.6$ kcal/mol and $\gamma\Delta\Delta G=8.5$ bits
with melting 14 K above growth, and 5.9 kcal/mol and 5.9 bits for equal stability at the growth temperatures. We
derive them now.
""")

md(r"""
**Step 1. Parameters and the slope $\gamma$ (Eq. 2).** For Gaussian steps
$\langle e^{\gamma\delta}\rangle=e^{-\gamma h+\gamma^2\sigma^2/2}$, which is one at $\gamma=2h/\sigma^2$.
""")

code(r"""
provenance('fig:model')

# parameters, as in code/figures/fig1_pnas.py
f1_L = 140.0                                   # residues of the domain
f1_h, f1_sigma = 1.0, 1.7                      # mean destabilization and sd of the effect of a substitution (kcal/mol)
f1_gamma = 0.69                                # per kcal/mol: the value of the text, 2 h / sigma^2 rounded
f1_off = 14.0                                  # melting temperature minus growth temperature (K)
f1_Tg = {'mesophile': 35.0, 'thermophile': 65.0}   # growth temperatures (deg C)
f1_K, f1_LN2 = 273.15, np.log(2)
f1_col = {'mesophile': COLD, 'thermophile': HOT}

print('2 h / sigma^2 = %.3f per kcal/mol' % (2 * f1_h / f1_sigma**2))
print('<exp(gamma delta)> at this value: %.6f (Eq. 2 asks for 1)' % np.exp(-(2 * f1_h / f1_sigma**2) * f1_h + (2 * f1_h / f1_sigma**2)**2 * f1_sigma**2 / 2))
print('value used in the paper: %.2f per kcal/mol = %.3f bits per kcal/mol' % (f1_gamma, f1_gamma / f1_LN2))
""")

md(r"""
**Step 2. The entropy of unfolding.** One row per temperature: the entropy per residue $\Delta s(T)$ in
J K$^{-1}$ mol$^{-1}$ and the entropy of the domain $\Delta S=L\,\Delta s$ in kcal mol$^{-1}$ K$^{-1}$, which is minus
the slope of the curves of panel A.
""")

code(r"""
def f1_ds(Tk):
    # entropy of unfolding per residue (J / K / mol) at the absolute temperature Tk (Methods, "Stability model")
    return 16.8 + 62.0 * np.log(Tk / 385.0)

f1_entropy = pd.DataFrame({'T_C': np.arange(0.0, 100.5, 1.0)})
f1_entropy['ds_per_residue'] = f1_ds(f1_entropy.T_C + f1_K)                 # J / K / mol
f1_entropy['dS_domain'] = f1_L * f1_entropy.ds_per_residue / 4184.0         # kcal / mol / K, L = 140
display(f1_entropy[f1_entropy.T_C.isin([35, 49, 65, 79])].style.hide(axis='index').format(precision=3))
print('the entropy at 79 %s is %.2f times that at 49 %s (the text: "it nearly doubles")'
      % (DEG, f1_ds(79 + f1_K) / f1_ds(49 + f1_K), DEG))
""")

md(r"""
**Step 3. $\Delta\Delta G$ (Eq. 4) and the excess (Eq. 3).** The integral of $\ln(T/385)$ is $T\ln(T/385)-T$, so
that Eq. 4 has a closed form: $\Delta\Delta G=L\,[F(T_2)-F(T_1)]$ with
$F(T)=16.8\,T+62\,(T\ln(T/385)-T)$ per residue. The cell evaluates the closed form (this is what the script does),
integrates $\Delta S$ numerically as a control, and multiplies by $\gamma$. One row per assumption about the limits of
the integral.
""")

code(r"""
def f1_F(Tk):
    # antiderivative of the entropy per residue, in kcal/mol per residue
    return (16.8 * Tk + 62.0 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0

rows = []
for name, off in (('melting 14 K above growth', f1_off), ('equal stability at the growth temperatures', 0.0)):
    T1, T2 = f1_Tg['mesophile'] + off + f1_K, f1_Tg['thermophile'] + off + f1_K
    closed = f1_L * (f1_F(T2) - f1_F(T1))
    t = np.linspace(T1, T2, 3001); y = f1_L * f1_ds(t) / 4184.0             # numerical integral (trapezoids) of L ds(T)
    numeric = float(((y[1:] + y[:-1]) / 2 * np.diff(t)).sum())
    rows.append({'limits of the integral': name, 'T1_C': T1 - f1_K, 'T2_C': T2 - f1_K, 'ddG_closed': closed, 'ddG_numeric': numeric,
                 'excess_nats': f1_gamma * closed, 'excess_bits': f1_gamma * closed / f1_LN2})
f1_ddg = pd.DataFrame(rows)
display(f1_ddg.style.hide(axis='index').format(precision=3))
f1_ddG = float(f1_ddg.ddG_closed[0]); f1_bits = float(f1_ddg.excess_bits[0])     # the values drawn in the figure
""")

md(r"""
**Step 4. The curves of panel A.** A sequence that melts at $T_m$ has stability
$G(T)=\int_T^{T_m}\Delta S\,dT'=L\,[F(T_m)-F(T)]$, which is zero at $T_m$. `f1_curves` has one row per temperature,
`f1_marks` one row per marked point (growth, open circle; melting, filled circle).
""")

code(r"""
def f1_G(T_C, Tg_C):
    # stability (kcal/mol) at T_C of the sequence of an organism that grows at Tg_C and melts f1_off above
    return f1_L * (f1_F(Tg_C + f1_off + f1_K) - f1_F(T_C + f1_K))

f1_curves = pd.DataFrame({'T_C': np.linspace(0, 100, 801)})
for cls, Tg in f1_Tg.items(): f1_curves['G_' + cls] = f1_G(f1_curves.T_C, Tg)
f1_curves['difference'] = f1_curves.G_thermophile - f1_curves.G_mesophile
display(f1_curves.iloc[::160].style.hide(axis='index').format(precision=3))

f1_marks = pd.DataFrame([{'class': cls, 'point': pt, 'T_C': T, 'G': f1_G(T, Tg)}
                         for cls, Tg in f1_Tg.items() for pt, T in (('grows', Tg), ('melts', Tg + f1_off))])
display(f1_marks.style.hide(axis='index').format(precision=3))
""")

md(r"""
The difference between the two curves is the same at every temperature, which is the content of Eq. 4. The stability
at the growth temperature is not the same: with melting 14 K above growth in both, the thermophile sequence is the
more stable one where its organism grows, since the entropy of unfolding is larger at high temperature.

**Step 5. The axis of stability of panel B.** `f1_density` is the dashed line, $\log_2\varphi(G)=-\gamma G/\ln 2$,
with $G$ measured from the mesophile wall. `f1_pop` has one row per class and stability: the population when
mutations are rare, $p(x)\propto e^{-\gamma x}$ in the margin $x$ above the wall of the class (filled), and the
deterministic limit in the diffusion approximation of Zeldovich et al. (their Eq. 6, as cited in the script),
$p(x)\propto e^{-hx/(h^2+\sigma_Z^2)}\sin(\pi x/W)$ with step variance $\sigma_Z^2=3$ (kcal/mol)$^2$ and $W$ the
width of the viable range, from the wall to the upper limit 20 kcal/mol above the mesophile wall (line). Both are
drawn in arbitrary units: the first scaled to one at the wall, the second to a maximum of 0.62.
""")

code(r"""
f1_W0 = 20.0                                   # upper limit of stability above the mesophile wall (kcal/mol)
f1_Dv = 3.0                                    # step variance of Zeldovich et al. (kcal/mol)^2
f1_wall = {'mesophile': 0.0, 'thermophile': f1_ddG}

f1_density = pd.DataFrame({'G': np.linspace(-2.5, f1_W0, 600)})
f1_density['log2_density'] = -f1_gamma * f1_density.G / f1_LN2

parts = []
for cls, wall in f1_wall.items():
    G = np.linspace(wall, f1_W0, 500); x = G - wall
    rare = np.exp(-f1_gamma * x)
    zel = np.exp(-f1_h * x / (f1_h**2 + f1_Dv)) * np.sin(np.pi * x / (f1_W0 - wall)); zel = zel / zel.max() * 0.62
    parts.append(pd.DataFrame({'class': cls, 'G': G, 'margin': x, 'p_rare': rare, 'p_zeldovich': zel}))
f1_pop = pd.concat(parts, ignore_index=True)
display(f1_pop.groupby('class', sort=False).head(2).style.hide(axis='index').format(precision=3))

# mean margin above the wall in the two regimes (weights: the curves on their grids)
f1_margin = pd.DataFrame([{'class': cls, 'wall': d.G.min(), 'mean margin, rare mutations': np.average(d.margin, weights=d.p_rare),
                           'mean margin, deterministic limit': np.average(d.margin, weights=d.p_zeldovich)}
                          for cls, d in f1_pop.groupby('class', sort=False)]).set_index('class')
display(f1_margin.style.format(precision=2))
print('drop of the dashed line between the walls: %.2f bits' % (np.interp(0.0, f1_density.G, f1_density.log2_density) - np.interp(f1_ddG, f1_density.G, f1_density.log2_density)))
""")

md(r"""
For rare mutations the mean margin is $1/\gamma$ in both classes (slightly less in the table, where the exponential is
cut at the upper limit). In the deterministic limit the population lies further above the wall, and the thermophile
population, whose viable range is narrower by $\Delta\Delta G$, lies closer to its wall than the mesophile one. This
is why with an upper limit the excess falls somewhat short of $\gamma\Delta\Delta G$ (SI Appendix, section S5, SI
Table S12, where the model is solved numerically; the curves drawn here are the diffusion approximation).

**Step 6. The figure**, drawn from `f1_curves`, `f1_marks`, `f1_density` and `f1_pop` at the size of the paper
(17.8 by 6 cm).
""")

code(r"""
plt.rcParams['font.size'] = 7                  # the inline backend resets the base font size of pstyle (7 pt); set it again
fig, ax = plt.subplots(1, 2, figsize=(W2, 6.0 / 2.54), gridspec_kw={'width_ratios': [1, 1.12]})

# ---- A: stability against temperature
a = ax[0]
a.axhline(0, color=INK, lw=0.6); a.text(1.5, -0.45, 'unfolded', color=INK2, va='top')
for cls in f1_Tg:
    a.plot(f1_curves.T_C, f1_curves['G_' + cls], color=f1_col[cls], lw=1.5, zorder=3)
for m in f1_marks.itertuples():
    col = f1_col[m[1]]
    if m.point == 'melts': a.plot([m.T_C], [m.G], 'o', ms=4.5, color=col, zorder=5, clip_on=False)
    else: a.plot([m.T_C], [m.G], 'o', ms=4.5, mfc='white', mec=col, mew=1.0, zorder=5)
Tp = 44.0; gm, gt = f1_G(Tp, f1_Tg['mesophile']), f1_G(Tp, f1_Tg['thermophile'])
a.annotate('', xy=(Tp, gt - 0.2), xytext=(Tp, gm + 0.2), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.7, shrinkA=0, shrinkB=0))
a.text(Tp + 1.6, (gt + gm) / 2, r'$\Delta\Delta G$', color=INK, va='center')
a.text(1.5, 3.3, 'mesophile sequence', color=COLD, va='bottom'); a.text(1.5, 12.0, 'thermophile sequence', color=HOT, va='bottom')
Tm_, Tt_ = f1_Tg['mesophile'], f1_Tg['thermophile']
a.text(Tm_ - 1.6, f1_G(Tm_, Tm_) - 0.5, 'grows', color=COLD, va='top', ha='right'); a.text(Tm_ + f1_off + 1.8, 0.3, 'melts', color=COLD, va='bottom')
a.text(Tt_ + 2.0, f1_G(Tt_, Tt_) + 0.1, 'grows', color=HOT, va='bottom'); a.text(Tt_ + f1_off + 1.8, 0.3, 'melts', color=HOT, va='bottom')
a.set_xlim(0, 100); a.set_ylim(-3, 13.5); a.set_xticks([0, 20, 35, 49, 65, 79, 100]); a.set_yticks([0, 5, 10])
a.set_xlabel('temperature (' + DEG + ')'); a.set_ylabel('stability $G(T)$ of a sequence (kcal/mol)')

# ---- B: density of sequences (upper part) and the two populations (lower part) on the axis of stability
b = ax[1]; sl = -f1_gamma / f1_LN2
y0, hgt, top = -29.0, 8.6, 2.2                 # baseline and height of the populations, top of the walls (axis units)
b.plot(f1_density.G, f1_density.log2_density, color=NULL, lw=1.0, ls='--', zorder=2)
b.text(15.6, sl * 15.6 + 0.9, r'slope $-\gamma$', color=INK2, rotation=np.degrees(np.arctan(sl)), transform_rotates_text=True,
       rotation_mode='anchor', ha='center', va='bottom')
for cls, d in f1_pop.groupby('class', sort=False):
    col = f1_col[cls]; wall = f1_wall[cls]
    b.fill_between(d.G, y0, y0 + hgt * d.p_rare, color=col, alpha=0.28, lw=0, zorder=3); b.plot(d.G, y0 + hgt * d.p_rare, color=col, lw=0.6, zorder=3)
    b.plot(d.G, y0 + hgt * d.p_zeldovich, color=col, lw=1.2, zorder=4); b.plot([wall, wall], [y0, top], color=col, lw=1.0, zorder=4)
# key to the two populations (grey: applies to both classes)
kx0, kx1, kt, ky1, ky2, kh = 0.75, 1.75, 2.15, -18.6, -21.0, 0.75
b.fill_between([kx0, kx1], ky1 - kh, ky1 + kh, color=INK2, alpha=0.28, lw=0, zorder=3); b.plot([kx0, kx1], [ky1 + kh, ky1 + kh], color=INK2, lw=0.6, zorder=3)
b.plot([kx0, kx1], [ky2, ky2], color=INK2, lw=1.2, zorder=4)
b.text(kt, ky1, 'mutations rare', color=INK2, va='center', ha='left'); b.text(kt, ky2, 'Zeldovich et al.', color=INK2, va='center', ha='left')
b.plot([f1_W0, f1_W0], [y0, top], color=INK2, lw=1.0); b.plot([-2.5, f1_W0 + 1.5], [y0, y0], color=INK2, lw=0.6)
b.text(0.0, top + 0.6, 'mesophile\nunfolds', color=COLD, va='bottom', ha='center'); b.text(f1_ddG, top + 0.6, 'thermophile\nunfolds', color=HOT, va='bottom', ha='center')
b.text(f1_W0 + 1.4, top + 0.6, 'no\nsequences', color=INK2, va='bottom', ha='right')
b.annotate('', xy=(f1_ddG - 0.12, 0), xytext=(0.12, 0), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.7, shrinkA=0, shrinkB=0))
b.text(f1_ddG / 2, 0.35, r'$\Delta\Delta G$', color=INK, ha='center', va='bottom')
xa = f1_ddG + 0.55
b.annotate('', xy=(xa, -f1_bits), xytext=(xa, 0), arrowprops=dict(arrowstyle='<->', color=INK, lw=0.7, shrinkA=0, shrinkB=0))
b.text(xa + 0.45, -f1_bits / 2 + 0.6, r'$\Delta\mathcal{D}=\gamma\,\Delta\Delta G$', color=INK, va='center')
b.set_xlim(-2.5, f1_W0 + 1.5); b.set_ylim(y0, 8.2); b.set_yticks([0, -5, -10, -15]); b.set_xticks([0, 5, 10, 15, 20])
b.spines['left'].set_bounds(-17, top); b.spines['bottom'].set_visible(False); b.tick_params(axis='x', length=3)
b.set_xlabel('stability relative to the mesophile wall (kcal/mol)')
fy = lambda y: (y - y0) / (8.2 - y0)
b.set_ylabel('log$_2$ density\nof sequences (bits)', linespacing=1.15); b.yaxis.set_label_coords(-0.125, fy(-7.4))
b.text(-0.095, fy(y0 + hgt / 2), 'population', transform=b.transAxes, rotation=90, va='center', ha='center', color=INK)
fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=2.0)
fig.canvas.draw(); r = fig.canvas.get_renderer()
for a_, t in zip(ax, 'AB'):                    # panel letters at the left edge of each panel, as pstyle.letters
    bb = a_.get_tightbbox(r).transformed(fig.transFigure.inverted())
    fig.text(max(bb.x0, 0.002), min(a_.get_position().y1 + 0.01, 0.985), t, fontsize=9, color=INK, va='bottom', ha='left')
plt.show()
""")

md(r"""
**Check.** The figure script stores no printout (it reads no data), so the check is against the numbers quoted in the
caption and the text of the paper, to the digits given there, and against the value of $\gamma$ that the analysis
layer uses for Fig. 2 (`results/analysis/windows.json`).
""")

code(r"""
f1_quoted = {'melting 14 K above growth': (8.6, 8.5), 'equal stability at the growth temperatures': (5.9, 5.9)}   # kcal/mol, bits (text and caption)
for r_ in f1_ddg.itertuples(index=False):
    q = f1_quoted[r_[0]]
    print('%-44s ddG %.2f kcal/mol (text %.1f), gamma ddG %.2f bits (text %.1f)' % (r_[0], r_.ddG_closed, q[0], r_.excess_bits, q[1]))
    assert round(r_.ddG_closed, 1) == q[0] and round(r_.excess_bits, 1) == q[1]
assert np.allclose(f1_ddg.ddG_closed, f1_ddg.ddG_numeric, atol=1e-6)            # closed form against the numerical integral
assert np.allclose(f1_curves.difference, f1_ddG, atol=1e-9)                     # the two curves differ by a constant
assert json.load(open('results/analysis/windows.json'))['gamma'] == f1_gamma    # the same gamma in Fig. 2
m = f1_marks.set_index(['class', 'point']).G
print('stability at the growth temperature: mesophile %.2f, thermophile %.2f kcal/mol' % (m[('mesophile', 'grows')], m[('thermophile', 'grows')]))
print('closed form and numerical integral agree to 1e-6 kcal/mol; the curves differ by %.4f kcal/mol at every temperature' % f1_ddG)
""")

md(r"""
**Data frames in memory:** `f1_entropy` (one row per temperature: entropy of unfolding per residue and per domain),
`f1_ddg` (one row per assumption about the melting temperatures: $\Delta\Delta G$ and the excess), `f1_curves` and
`f1_marks` (panel A), `f1_density` and `f1_pop` (panel B; one row per class and stability). The functions `f1_F` and
`f1_G` take any temperatures, so a question such as "what does the model give for a domain of 100 residues of an
organism that grows at 80 °C?" is one line:
""")

code(r"""
# gamma ddG for other growth temperatures and domain lengths, relative to a mesophile at 35 deg C, melting 14 K above growth
f1_q = pd.DataFrame([{'L': L, 'T_growth_C': T, 'ddG': L * (f1_F(T + f1_off + f1_K) - f1_F(35 + f1_off + f1_K))}
                     for L in (100, 140, 200) for T in (50, 65, 80)])
f1_q['excess_bits'] = f1_gamma * f1_q.ddG / f1_LN2
display(f1_q.pivot(index='T_growth_C', columns='L', values='excess_bits').style.format(precision=1))
""")

md(r"""
### Fig. 2. Excess information and tree lengths in five windows of growth temperature

*Main text: Results, "Stationary information in windows of growth temperature" (panel A, Eqs. 5 and 6), "The excess
rises with growth temperature" (panel B) and "Thermophile trees are shorter" (panel C). SI Appendix: section S4,
"Windows of growth temperature", with SI Tables S6 to S11 and SI Figs. S4 and S5, and section S6 for the line of
panel C.*

**What it shows.** Panel A is one draw for one family (COG0290, the family of the worked examples of this notebook):
the GTDB tree pruned to the genomes drawn, one thermophile and one mesophile from each of 8 phyla, and the alignment
of the same sequences in the same order. Residues that differ from the most common residue of their class in the
column are colored, so that the more uniform columns of the thermophiles can be seen by eye. Panel B is the main
result: the excess stationary information of thermophile over mesophile domains (Eq. 6, free branch lengths) in the
five windows, against the mean growth temperature of the thermophiles drawn. Panel C is the length of the
thermophile tree of a family relative to its mesophile tree, per unit of RED, in the same fits.

**How to read it.** In B and C, filled points are all families of a window and open points are the families present
in every window. The grey point compares two samples of mesophiles and should lie at zero in B and at one in C. The
point at 26 °C compares mesophiles of 20 to 27 °C with mesophiles of 33 to 38 °C. The line of B is the prediction
$\gamma\,\Delta\Delta G$ of Fig. 1 for the mean length of the families of each window, and the band goes from equal
stability at the growth temperatures to melting 25 K above them.

**Script and inputs.** `code/figures/fig2_pnas.py` reads `results/analysis/windows.json` (written by
`code/analysis/windows.py` from the fits in `results/ratefit/out3`, which are the output of
`code/pipeline/07_ratefit/launch_win4.sh` on the cluster), `results/analysis/win4.json` (written by
`code/analysis/win4.py`) for the comparison among mesophiles, and for panel A the three files of `data/figdata`.
Below we do not read the two JSON files for the figure. We recompute their numbers from the per-family fit tables and
use the JSON files only in the check at the end.

**Theory.** The simplest estimate of the information of a class treats its $n$ sequences as independent draws and
counts the residues of each column (Eq. 5),

$$\mathcal{D}_{\mathrm{sites}}=\sum_{i=1}^{L}\sum_a\hat\psi_i(a)\log_2\frac{\hat\psi_i(a)}{\varphi(a)},$$

with $\hat\psi_i(a)$ the frequency of residue $a$ in column $i$ and $\varphi$ the amino acid composition of the
class. Column $i$ contributes $-H_i-\sum_a\hat\psi_i(a)\log_2\varphi(a)$, with $H_i$ the entropy of the column, so
that a class with more uniform columns has the larger $\mathcal{D}_{\mathrm{sites}}$. Panel A shows this part: the
running sum over columns of $H_i^{\mathrm{meso}}-H_i^{\mathrm{thermo}}$. Sequences of a class can also be more alike
because fewer substitutions separate them, so that the counts overestimate the excess if thermophile lineages evolve
slowly. The estimate of panels B and C therefore comes from a substitution model fitted to every family and class. A
column draws one of 64 amino acid profiles $P_k$ with weights $w_{ck}$ that are free in each class $c$, and evolves
along the tree of the sampled genomes, with the topology of GTDB fixed and every branch length free. The stationary
information of the class is (Eq. 6)

$$\mathcal{D}_c=L\sum_k w_{ck}\,D_{\mathrm{KL}}(P_k\,\|\,\varphi_c)$$

in bits, with $\varphi_c$ the composition of the class sample of the family. The **excess** of a family in a draw of
genomes is $\Delta\mathcal{D}=\mathcal{D}_t-\mathcal{D}_m$, thermophiles minus mesophiles. The **tree length** of a
class is the sum of its fitted branch lengths, and we divide it by the RED that the same tree spans, so that panel C
plots $(\ell_t/R_t)/(\ell_m/R_m)$.

*The estimator over families.* Every window has eight independent draws of genomes. Per family the excess is averaged
over the draws in which the family was fitted, the window value is the mean over families, and its interval is a 95%
bootstrap interval over families (4,000 resamples). Ratios of tree lengths are averaged as logarithms and
exponentiated at the end.

*The model line.* For the genomes of every family and draw we evaluate Eq. 4 with the entropy of unfolding of Fig. 1,
$\Delta\Delta G=L\,[\langle F(T+\Delta)\rangle_t-\langle F(T+\Delta)\rangle_m]$, with $F$ the antiderivative of
$\Delta s$, the averages over the genomes of each class, $L$ the length of the family and $\Delta$ the offset of the
melting temperature above the growth temperature (14 K for the line, 0 and 25 K for the edges of the band). The
prediction is $\gamma\,\Delta\Delta G/\ln 2$ bits with $\gamma=0.69$ per kcal/mol (Eq. 3). The line of panel C is the
fraction of amino acid changes accepted when the higher requirement is spread over all sites: selection steepens at
every site by $\varepsilon=\Delta\Delta G/(hL)$, and for a hard wall the accepted fraction changes as
$d\ln(K/m)/d\varepsilon=-zH(z)$, with $z=h/\sigma$ and $H(z)=\phi(z)/[1-\Phi(z)]$ the hazard of the normal
distribution (SI Appendix, section S6).
""")

md(r"""
#### Panel A: one draw of one family

**Step 1. The sample, the tree and the alignment.** `data/figdata/fig2_sample.tsv` lists the 16 genomes,
`fig2_tree.nwk` is the GTDB tree pruned to them (branch lengths in substitutions per site of the marker proteins),
and `fig2_aln.fa` holds their sequences of COG0290 as rows of the family alignment. We keep the tree as a table of
nodes (`f2_tree`: depth from the root, vertical position, parent) and the alignment as a table of residues
(`f2_aln`: one row per genome in the order of the tips, one column per alignment column in which fewer than 20% of
the 16 sequences have a gap).
""")

code(r"""
provenance('fig:obs')
from Bio import Phylo

# the 16 genomes of the draw
f2_sample = pd.read_csv('data/figdata/fig2_sample.tsv', sep='\t').set_index('acc')
print('%d genomes, %d phyla, classes: %s' % (len(f2_sample), f2_sample.phylum.nunique(), f2_sample['class'].value_counts().to_dict()))

# the tree as a table of nodes: depth = distance from the root, y = row of a tip, or the mean over the children
f2_phy = Phylo.read('data/figdata/fig2_tree.nwk', 'newick'); f2_phy.root.branch_length = 0
f2_depth = f2_phy.depths(); f2_nodes = []; f2_ntip = [0]
def f2_add(clade, parent):
    me = len(f2_nodes); f2_nodes.append({'node': me, 'parent': parent, 'name': clade.name, 'tip': clade.is_terminal(), 'depth': f2_depth[clade]})
    if clade.is_terminal():
        y = f2_ntip[0] + 0.5; f2_ntip[0] += 1; lo = hi = y
    else:
        ys = [f2_add(ch, me) for ch in clade.clades]; y = float(np.mean(ys)); lo, hi = min(ys), max(ys)
    f2_nodes[me].update(y=y, y_lo=lo, y_hi=hi)          # y_lo, y_hi: span of the children (the vertical line of the node)
    return y
f2_add(f2_phy.root, -1)
f2_tree = pd.DataFrame(f2_nodes).set_index('node')
f2_tips = f2_tree[f2_tree.tip].join(f2_sample, on='name')[['name', 'depth', 'y', 'class', 'phylum', 'genus', 'ogt']]
display(f2_tips.style.hide(axis='index').format(precision=3))
""")

code(r"""
# the alignment: sequences in the order of the tips, columns with fewer than 20% gaps
seqs = {}; k = None
for l in open('data/figdata/fig2_aln.fa'):
    if l[0] == '>': k = l[1:].strip(); seqs[k] = ''
    else: seqs[k] += l.strip()
A = np.array([list(seqs[x]) for x in f2_tips.name])
keep = (A == '-').mean(0) < 0.2
f2_aln = pd.DataFrame(A[:, keep], index=f2_tips.name.values, columns=np.arange(1, keep.sum() + 1))
f2_aln.columns.name = 'column'
f2_cls = f2_tips.set_index('name')['class']              # class of every row
print('alignment of the family: %d columns; kept: %d columns' % (A.shape[1], f2_aln.shape[1]))
display(f2_aln.iloc[:, :30])
""")

md(r"""
**Step 2. What is colored, and the entropy of the columns.** For every column and class we find the most common
residue (ties go to the residue that comes first in the order of the tips, as `collections.Counter` does in the
script) and give every cell a state: gap, agrees with the most common residue of its class, or differs.
`f2_state` holds the states. `f2_entropy` has one row per column: the entropy of the residues (gaps left out) among
the 8 mesophiles and among the 8 thermophiles, in bits, their difference, and its running sum.
""")

code(r"""
f2_mode = pd.DataFrame({c: [collections.Counter(f2_aln[f2_cls.values == c][j]).most_common(1)[0][0] for j in f2_aln.columns]
                        for c in ('thermophile', 'mesophile')}, index=f2_aln.columns)

# state of every cell: 0 gap, 1 agrees with the most common residue of its class, 2 thermophile differs, 3 mesophile differs
f2_state = pd.DataFrame(0, index=f2_aln.index, columns=f2_aln.columns)
for acc in f2_aln.index:
    c = f2_cls[acc]; row = f2_aln.loc[acc]
    f2_state.loc[acc] = np.where(row == '-', 0, np.where(row == f2_mode[c], 1, 2 if c == 'thermophile' else 3))

def f2_H(col):
    # entropy (bits) of the residues of one column of one class, gaps left out
    p = col[col != '-'].value_counts(normalize=True).values
    return float(-(p * np.log2(p)).sum())

f2_entropy = pd.DataFrame({'H_meso': f2_aln[f2_cls.values == 'mesophile'].apply(f2_H),
                           'H_thermo': f2_aln[f2_cls.values == 'thermophile'].apply(f2_H)})
f2_entropy['difference'] = f2_entropy.H_meso - f2_entropy.H_thermo
f2_entropy['running_sum'] = f2_entropy.difference.cumsum()
display(f2_entropy.head(8).style.format(precision=3))
d = (f2_state.values >= 2)
print('cells that differ from the most common residue of their class: thermophiles %.3f, mesophiles %.3f of the residues'
      % (d[f2_cls.values == 'thermophile'].sum() / (f2_state.values[f2_cls.values == 'thermophile'] > 0).sum(),
         d[f2_cls.values == 'mesophile'].sum() / (f2_state.values[f2_cls.values == 'mesophile'] > 0).sum()))
print('sum of the entropy difference over the %d columns: %.1f bits; columns with lower entropy in thermophiles %d, in mesophiles %d'
      % (len(f2_entropy), f2_entropy.running_sum.iloc[-1], (f2_entropy.difference > 1e-12).sum(), (f2_entropy.difference < -1e-12).sum()))
""")

md(r"""
With 8 sequences per class the entropy of a column is at most 3 bits and is biased downward in both classes, so the
sum above illustrates the effect for one draw and is not an estimate of the excess. The estimates are those of
panels B and C.

#### Panels B and C: the windows

**Step 3. The fit tables.** `results/ratefit/out3/cat` holds one file per window and draw, with one row per family:
the output of `code/pipeline/07_ratefit` on the cluster (IQ-TREE fits; they are stored and cannot be rerun here,
section 5 of this notebook reruns one of them). The four cooler windows are the files `w32_s<draw>_t<window>.tsv`,
the window of 70 °C or above is `hot_o4_v3_s<draw>.tsv` (this is `code/analysis/win_src.py`). We load all forty
files into one data frame, `f2_fits`, with one row per window, draw and family.

The columns used below: `n` genomes per class, `nphyla`, `L` columns of the alignment, `counts_t` and `counts_m`
(Eq. 5 for thermophiles and mesophiles, bits), `iqfree_D_t` and `iqfree_D_m` (Eq. 6 from the fit with free branch
lengths, bits), `iqfree_len_t` and `iqfree_len_m` (the fitted tree lengths, substitutions per site), `tred_t` and
`tred_m` (the RED that the tree of each class spans), `red_D_t` and `red_D_m` (Eq. 6 from the fit with one rate per
class on RED, not plotted here).
""")

code(r"""
f2_WN = ['50_55', '55_60', '60_65', '65_70', '70_200']             # the five windows (deg C; 70_200 is 70 or above)
f2_SEEDS = list(range(71001, 78002, 1000))                          # the eight draws of genomes
f2_CAT, f2_DRW = 'results/ratefit/out3/cat/', 'results/ratefit/out3/draws/'

def f2_read_cat(name):
    # one collected file of fits. The collector repeats the header line between parts: drop these rows, then make
    # every column but the family numeric ('nan' for fits that were not run)
    d = pd.read_csv(f2_CAT + name + '.tsv', sep='\t', dtype=str, keep_default_na=False)
    d = d[(d.cog != 'cog') & (d.cog != '')]
    d = pd.concat([d[['cog']], d.drop(columns='cog').apply(pd.to_numeric, errors='coerce')], axis=1)
    d['seed'] = d.seed.astype(int)
    return d

parts = []
for w in f2_WN:
    for s in f2_SEEDS:
        d = f2_read_cat('hot_o4_v3_s%d' % s if w == '70_200' else 'w32_s%d_t%s' % (s, w))
        parts.append(d.assign(window=w))
f2_fits = pd.concat(parts, ignore_index=True).drop_duplicates(['window', 'cog', 'seed'], keep='last').reset_index(drop=True)
print('rows (window x draw x family): %d' % len(f2_fits))
f2_show = ['window', 'seed', 'cog', 'n', 'nphyla', 'L', 'counts_t', 'counts_m', 'iqfree_D_t', 'iqfree_D_m', 'iqfree_len_t', 'iqfree_len_m', 'tred_t', 'tred_m']
display(f2_fits[f2_show].head())
display(f2_fits.groupby('window').agg(rows=('cog', 'size'), families=('cog', 'nunique'), draws=('seed', 'nunique')))
""")

md(r"""
**Step 4. Per family and draw: the excess and the tree length ratio.** For every row,

- `free` $=\mathcal{D}_t-\mathcal{D}_m$ from the fit with free branch lengths (the quantity of panel B),
- `cnt`: the same difference by the counts, and `red`: by the fit with one rate per class on RED,
- `lr` $=\ln(\ell_t/\ell_m)$, the log ratio of the fitted tree lengths, `lred` $=\ln(R_t/R_m)$, the log ratio of the
  RED spanned, and `lrr` $=$ `lr` $-$ `lred`, the log ratio of the tree lengths per RED (panel C).

Rows without a finite fit with free branch lengths are dropped, as in `windows.py`.
""")

code(r"""
f2_fd = f2_fits[['window', 'seed', 'cog', 'n', 'nphyla', 'L']].copy()
f2_fd['free'] = f2_fits.iqfree_D_t - f2_fits.iqfree_D_m
f2_fd['cnt'] = f2_fits.counts_t - f2_fits.counts_m
f2_fd['red'] = f2_fits.red_D_t - f2_fits.red_D_m
f2_fd['lr'] = np.log(f2_fits.iqfree_len_t / f2_fits.iqfree_len_m)
f2_fd['lred'] = np.log(f2_fits.tred_t / f2_fits.tred_m)
f2_fd['lrr'] = f2_fd.lr - f2_fd.lred
f2_fd = f2_fd[np.isfinite(f2_fd.free) & np.isfinite(f2_fd.lr)].reset_index(drop=True)
print('family-draws with a fit, per window:', f2_fd.groupby('window').size().to_dict())
display(f2_fd.head())
""")

md(r"""
**Step 5. The genomes drawn, and the model for them.** `results/ratefit/out3/draws` lists, for every window and
draw, the genomes of every family and class (`t` thermophiles, `m` mesophiles; the sampler replayed without the
fit). We attach the growth temperature of each genome from `data/streamlined/genomes.tsv` and the antiderivative
$F(T+\Delta)$ of the entropy of unfolding for the three offsets $\Delta$ = 0, 14 and 25 K, average over the genomes
of each class per family and draw, and form $\Delta\Delta G=L\,[\langle F\rangle_t-\langle F\rangle_m]$ (Eq. 4)
and $\gamma\Delta\Delta G$ in bits (Eq. 3). `f2_genomes` has one row per window, draw, family and genome drawn.
""")

code(r"""
f2_GAM, f2_LN2 = 0.69, np.log(2)
f2_OFF = {'Tg': 0.0, 'Tg+14': 14.0, 'Tg+25': 25.0}                  # melting temperature = growth temperature + offset
def f2_F(Tk):
    # antiderivative of the entropy of unfolding per residue, kcal/mol per residue (the f1_F of Fig. 1)
    return (16.8 * Tk + 62.0 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0

g = pd.read_csv('data/streamlined/genomes.tsv', sep='\t'); g = g[g.domain == 'Bacteria']
f2_TG = dict(zip(g.acc, g.ogt)); f2_PH = dict(zip(g.acc, g.phylum))

def f2_read_draw(name):
    # genomes of one draw: family, class (t or m), genome; with growth temperature, phylum and F(T + offset)
    x = pd.read_csv(f2_DRW + name + '.tsv', sep='\t', header=None, names=['cog', 'cls', 'acc'])
    x['T'] = x.acc.map(f2_TG); x['phylum'] = x.acc.map(f2_PH); assert x['T'].notna().all()
    for k, off in f2_OFF.items(): x['F_' + k] = f2_F(x['T'] + off + 273.15)
    return x

parts = []
for w in f2_WN:
    for s in f2_SEEDS:
        parts.append(f2_read_draw('hot_o4_s%d' % s if w == '70_200' else 'win_s%d_t%s' % (s, w)).assign(window=w, seed=s))
f2_genomes = pd.concat(parts, ignore_index=True)
print('rows (genomes drawn): %d; distinct genomes: %d thermophiles, %d mesophiles'
      % (len(f2_genomes), f2_genomes[f2_genomes.cls == 't'].acc.nunique(), f2_genomes[f2_genomes.cls == 'm'].acc.nunique()))
display(f2_genomes.head(3))
""")

code(r"""
# mean over the genomes of each class, per window, draw and family; one column per class
cl = f2_genomes.groupby(['window', 'seed', 'cog', 'cls'])[['T'] + ['F_' + k for k in f2_OFF]].mean().unstack('cls')
ng = f2_genomes.groupby(['window', 'seed', 'cog', 'cls']).size().unstack('cls')
f2_drawn = pd.DataFrame({'Tt': cl[('T', 't')], 'Tm': cl[('T', 'm')], 'n_t': ng['t'], 'n_m': ng['m']})
for k in f2_OFF: f2_drawn['dF_' + k] = cl[('F_' + k, 't')] - cl[('F_' + k, 'm')]     # kcal/mol per residue

# attach to the fitted family-draws; ddG = L dF (kcal/mol), prediction = gamma ddG / ln 2 (bits)
f2_fd = f2_fd.drop(columns=[c for c in f2_fd if c in f2_drawn or c.startswith(('ddG_', 'pred_'))]).join(f2_drawn, on=['window', 'seed', 'cog'])
for k in f2_OFF:
    f2_fd['ddG_' + k] = f2_fd.L * f2_fd['dF_' + k]
    f2_fd['pred_' + k] = f2_GAM * f2_fd['ddG_' + k] / f2_LN2
# every fitted family-draw is in the replay, with the same number of genomes per class as the fit reports
assert f2_fd.Tt.notna().all() and (f2_fd.n_t == f2_fd.n).all() and (f2_fd.n_m == f2_fd.n).all()
display(f2_fd[['window', 'seed', 'cog', 'n', 'L', 'free', 'lrr', 'Tt', 'Tm', 'ddG_Tg+14', 'pred_Tg+14']].head())
""")

md(r"""
**Step 6. Mean over the draws, per family.** `f2_fam` has one row per window and family: the mean over the draws in
which the family was fitted (`nd` of them) of every column of `f2_fd`. From it we get the sets of families: those in
at least one window, in the four windows below 70 °C, and in all five (the open points of panel B).
""")

code(r"""
f2_fam = f2_fd.drop(columns='seed').groupby(['window', 'cog']).mean(numeric_only=True)
f2_fam['nd'] = f2_fd.groupby(['window', 'cog']).size()
f2_sets = {w: set(f2_fam.loc[w].index) for w in f2_WN}
f2_common = set.intersection(*f2_sets.values()); f2_any = set.union(*f2_sets.values())
f2_four = set.intersection(*[f2_sets[w] for w in f2_WN[:4]])
print('families in at least one window: %d, in the four windows below 70 %s: %d, in every window: %d' % (len(f2_any), DEG, len(f2_four), len(f2_common)))
display(f2_fam[['nd', 'n', 'L', 'free', 'cnt', 'lr', 'lrr', 'Tt', 'Tm', 'pred_Tg+14']].head())
""")

md(r"""
**Step 7. Mean over families with bootstrap intervals.** The window value is the mean of `free` over the families of
the window, and the interval is the 2.5 to 97.5 percentile range of the means of 4,000 resamples of the families
with replacement. For the tree lengths the same is done on `lrr` and the three numbers are exponentiated.

One detail matters for reproducing the stored numbers to the last digit: `windows.py` draws all its resamples from
one random stream (`numpy.random.default_rng(1)`), in a fixed order. Per window it draws the interval of the excess,
a standard error (2,000 resamples), the interval for the common families, for the counts and for the fit on RED;
then 4,000 joint resamples of the families over all windows (for the covariance of the window means); then the
interval of the slope of the excess against temperature within the common families; then, per window, the intervals
of the two tree length ratios. The cell below makes the same draws in the same order.
""")

code(r"""
f2_rng = np.random.default_rng(1)
def f2_ci(x, B=4000):
    # mean and 95% bootstrap interval over families, from the shared random stream (the ci of windows.py)
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    bs = [x[f2_rng.integers(0, len(x), len(x))].mean() for _ in range(B)]
    return [float(x.mean())] + [float(v) for v in np.percentile(bs, [2.5, 97.5])]

rows = []
for w in f2_WN:
    p = f2_fam.loc[w]
    e = f2_ci(p.free)                                                                   # all families of the window
    se = float(np.std([p.free.values[f2_rng.integers(0, len(p), len(p))].mean() for _ in range(2000)]))
    cm = f2_ci(p.free[p.index.isin(f2_common)])                                         # the families present in every window
    ct = f2_ci(p.cnt); rd = f2_ci(p.red)                                                # counts, fit with one rate per class on RED
    rows.append(dict(window=w, families=len(p), draws_per_family=p.nd.mean(), L=p.L.mean(), n=p.n.mean(), Tt=p.Tt.mean(), Tm=p.Tm.mean(),
                     excess=e[0], excess_lo=e[1], excess_hi=e[2], se=se, common=cm[0], common_lo=cm[1], common_hi=cm[2],
                     counts=ct[0], counts_lo=ct[1], counts_hi=ct[2], red=rd[0], red_lo=rd[1], red_hi=rd[2]))
f2_win = pd.DataFrame(rows).set_index('window')

# joint resamples of the families over the five windows (a family that is not in a window is left out of its mean)
f2_W = pd.concat([f2_fam.loc[w].free.rename(w) for w in f2_WN], axis=1)
f2_bs = np.array([np.nanmean(f2_W.values[f2_rng.integers(0, len(f2_W), len(f2_W))], axis=0) for _ in range(4000)])
f2_win['se_joint'] = np.sqrt(np.diag(np.cov(f2_bs.T)))

# slope of the excess against the temperature of the window within each common family (bits per kelvin)
f2_slope = pd.Series([np.polyfit(f2_win.Tt.values, v, 1)[0] for v in f2_W.loc[sorted(f2_common)].values], index=sorted(f2_common), name='slope')
f2_within = f2_ci(f2_slope)
print('slope within the %d common families: %.3f (%.3f to %.3f) bits per kelvin' % (len(f2_slope), *f2_within))

# tree lengths: thermophile over mesophile, raw and per RED spanned (means and intervals of the logs, exponentiated)
for w in f2_WN:
    p = f2_fam.loc[w]; r = np.exp(f2_ci(p.lr)); rr = np.exp(f2_ci(p.lrr))
    f2_win.loc[w, ['len_ratio', 'len_ratio_lo', 'len_ratio_hi']] = r
    f2_win.loc[w, ['len_ratio_red', 'len_ratio_red_lo', 'len_ratio_red_hi']] = rr
display(f2_win[['families', 'draws_per_family', 'L', 'n', 'Tt', 'Tm', 'excess', 'excess_lo', 'excess_hi', 'common', 'common_lo', 'common_hi',
                'counts', 'len_ratio_red', 'len_ratio_red_lo', 'len_ratio_red_hi']].style.format(precision=2))
""")

md(r"""
These are the numbers of the text: 3.7, 5.4, 8.7, 11.3 and 12.8 bits in the five windows, and thermophile trees that
are 0.93, 0.90, 0.89, 0.93 and 0.86 times as long as mesophile ones per RED. The counts (Eq. 5) give 8.5 to 21 bits
on the same samples.

**Step 8. The model at the windows and the curves.** `f2_model` has one row per window: the mean over families of
$\Delta\Delta G$ and of $\gamma\Delta\Delta G$ for the three offsets, the steepening
$\varepsilon=\Delta\Delta G/(hL)$ with the mean length of the families, and the accepted fraction relative to
mesophiles, exactly, $[1-\Phi(z(1+\varepsilon))]/[1-\Phi(z)]$, and to first order, $e^{-zH(z)\,\varepsilon}$.

The script draws the model as a smooth curve through these five values. Between the windows it takes the closed
form of Fig. 1 for one thermophile at temperature $T$ against one mesophile at the mean temperature of the
mesophiles drawn, for a domain of the mean length of the window (interpolated in $T$), and multiplies it by the
ratio of the value for the genomes drawn to this closed form at the windows (`factor`, also interpolated). The
factor is not one since the mean of $F$ over genomes of different temperatures and families of different lengths is
not $F$ of the means. `f2_curve` has one row per temperature.
""")

code(r"""
from math import erf, sqrt, pi, exp
f2_h, f2_sd = 1.0, 1.7; f2_z = f2_h / f2_sd
def f2_Phi(v): return 0.5 * (1 + erf(v / sqrt(2)))                               # normal distribution function
f2_Hz = exp(-f2_z**2 / 2) / sqrt(2 * pi) / (1 - f2_Phi(f2_z))                    # hazard of the normal distribution at z
f2_a = f2_z * f2_Hz                                                              # -d ln(accepted fraction) / d epsilon
print('z = h / sigma = %.3f, z H(z) = %.3f; accepted fraction for rare mutations and a hard wall: %.3f' % (f2_z, f2_a, 2 * (1 - f2_Phi(f2_z))))

f2_model = pd.DataFrame({'Tt': f2_win.Tt, 'L': f2_win.L})
for k in f2_OFF:
    f2_model['ddG_' + k] = [f2_fam.loc[w]['ddG_' + k].mean() for w in f2_WN]
    f2_model['bits_' + k] = f2_GAM * f2_model['ddG_' + k] / f2_LN2
f2_model['eps'] = f2_model['ddG_Tg+14'] / (f2_h * f2_model.L)
f2_model['accepted'] = [(1 - f2_Phi(f2_z * (1 + e))) / (1 - f2_Phi(f2_z)) for e in f2_model.eps]
f2_model['accepted_first_order'] = np.exp(-f2_a * f2_model.eps)

# the curves: closed form at the mean temperatures and lengths, times the factor interpolated between the windows
f2_Tm0 = float(f2_win.Tm.mean())                                                 # mean growth temperature of the mesophiles drawn
f2_curve = pd.DataFrame({'T': np.linspace(24.0, 75.5, 520)})
Li = np.interp(f2_curve['T'], f2_win.Tt, f2_win.L)
def f2_closed(t, L, off): return f2_GAM * L * (f2_F(t + off + 273.15) - f2_F(f2_Tm0 + off + 273.15)) / f2_LN2
for k, off in f2_OFF.items():
    f2_model['factor_' + k] = f2_model['bits_' + k] / f2_closed(f2_model.Tt, f2_model.L, off)
    f2_curve['bits_' + k] = f2_closed(f2_curve['T'], Li, off) * np.interp(f2_curve['T'], f2_model.Tt, f2_model['factor_' + k])
f2_curve['eps'] = np.interp(f2_curve['T'], f2_model.Tt, f2_model.eps / f2_model['bits_Tg+14']) * f2_curve['bits_Tg+14']
f2_curve['accepted'] = np.exp(-f2_a * f2_curve.eps)
display(f2_model[['Tt', 'L', 'ddG_Tg', 'ddG_Tg+14', 'ddG_Tg+25', 'bits_Tg', 'bits_Tg+14', 'bits_Tg+25', 'factor_Tg+14', 'eps', 'accepted', 'accepted_first_order']].style.format(precision=3))
""")

md(r"""
With melting 14 K above growth the model gives 4.3, 5.8, 7.6, 9.9 and 12.6 bits, each inside the interval of its
window in `f2_win`; with equal stability at the growth temperatures it gives 2.7 to 9.0 bits, below every interval.

**Step 9. The control: two samples of mesophiles.** In the control the orders of each phylum are assigned
alternately to two samples of mesophiles, which are then fitted as the two classes. The fits are in
`results/ratefit/out2_deigo/axisR_s7201_mm` and `axisR_s8201_mm` (two draws; IQ-TREE 2.3.6 on the cluster), one
file per batch of families. We compute the family means and their mean as above. The **interval** that the figure
shows is a stored product: `windows.py` takes it from `results/analysis/pooled_designs.json`, where the bootstrap of
the pooled designs was kept as first computed, so that it does not move with the random numbers that the windows
consume. We load it, and print next to it a bootstrap of our own (`mean_ci` of the setup, another random stream) to
show that nothing depends on this.
""")

code(r"""
fs = [f for s in ('7201_mm', '8201_mm') for f in sorted(glob.glob('results/ratefit/out2_deigo/axisR_s%s/part_*.tsv' % s)) if os.path.getsize(f) > 0]
d = pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True); d = d[d.cog.notna()]
f2_ctl_fd = pd.DataFrame({'cog': d.cog, 'seed': d.seed, 'L': d.L, 'n': d.n, 'free': d.iqfree_D_t - d.iqfree_D_m,
                          'lr': np.log(d.iqfree_len_t / d.iqfree_len_m)})
f2_ctl_fd['lrr'] = f2_ctl_fd.lr - np.log(d.tred_t / d.tred_m)
f2_ctl_fd = f2_ctl_fd[np.isfinite(f2_ctl_fd.free) & np.isfinite(f2_ctl_fd.lr)]
f2_ctl_fam = f2_ctl_fd.groupby('cog')[['free', 'lr', 'lrr', 'L', 'n']].mean()

f2_PD = json.load(open('results/analysis/pooled_designs.json'))['control']      # stored intervals (see the text above)
own_e = mean_ci(f2_ctl_fam.free); own_r = np.exp(mean_ci(f2_ctl_fam.lrr))
f2_ctl = pd.DataFrame({'recomputed mean': [f2_ctl_fam.free.mean(), np.exp(f2_ctl_fam.lrr.mean())],
                       'stored mean': [f2_PD['free'][0], f2_PD['len_ratio_red'][0]],
                       'stored lo': [f2_PD['free'][1], f2_PD['len_ratio_red'][1]], 'stored hi': [f2_PD['free'][2], f2_PD['len_ratio_red'][2]],
                       'own bootstrap lo': [own_e[1], own_r[1]], 'own bootstrap hi': [own_e[2], own_r[2]]},
                      index=['excess (bits)', 'tree length ratio per RED'])
print('control: %d families, %d family-draws' % (len(f2_ctl_fam), len(f2_ctl_fd)))
display(f2_ctl.style.format(precision=3))
""")

md(r"""
**Step 10. Cool against warm mesophiles.** To test the smaller slope that the model predicts below the windows, the
paper compares mesophiles of 33 to 38 °C (fitted as class `t`) with mesophiles of 20 to 27 °C (class `m`), in eight
draws. Four designs were fitted (SI Appendix, section S4, SI Table S11): `meso`, the two classes drawn as those of a
window; `mesofree`, the same from genomes that are not host-associated; `mesobal`, a balanced draw (in every phylum
the same number of orders in the two classes, in every pair of orders the same number of genomes); and `mesomatch`,
which keeps, of 256 balanced draws of a family, the one in which the two classes span the most similar RED. The
figure shows `mesomatch`.

The logic of `code/analysis/win4.py` for this point is the same as for the windows, so we recompute it from the fit
tables (`results/ratefit/out3/cat/<design>_s<draw>.tsv`) and the genomes drawn (`out3/draws`). `win4.py` starts a
random stream of its own for this section (`default_rng(4)`) and goes through the four designs in the order above,
so we compute all four, in that order, to arrive at the same resamples for the fourth. Per design it draws the
interval of the excess, a standard error, the intervals of the counts and of the fit on RED, of the excess minus
the model, and of the two tree length ratios.
""")

code(r"""
f2_ARMS = ['meso', 'mesofree', 'mesobal', 'mesomatch']
parts, gparts = [], []
for arm in f2_ARMS:
    for s in f2_SEEDS:
        parts.append(f2_read_cat('%s_s%d' % (arm, s)).assign(arm=arm))
        gparts.append(f2_read_draw('%s_s%d' % (arm, s)).assign(arm=arm, seed=s))
d = pd.concat(parts, ignore_index=True).drop_duplicates(['arm', 'cog', 'seed'], keep='last')
f2_meso_genomes = pd.concat(gparts, ignore_index=True)

# per design, family and draw: warm (t) minus cool (m)
f2_meso_fd = pd.DataFrame({'arm': d.arm, 'seed': d.seed, 'cog': d.cog, 'n': d.n, 'L': d.L, 'free': d.iqfree_D_t - d.iqfree_D_m,
                           'cnt': d.counts_t - d.counts_m, 'red': d.red_D_t - d.red_D_m, 'lr': np.log(d.iqfree_len_t / d.iqfree_len_m),
                           'lred': np.log(d.tred_t / d.tred_m)})
f2_meso_fd['lrr'] = f2_meso_fd.lr - f2_meso_fd.lred
f2_meso_fd = f2_meso_fd[np.isfinite(f2_meso_fd.free) & np.isfinite(f2_meso_fd.lr)]

# temperatures of the genomes drawn and the model (melting 14 K above growth) per family and draw
cl = f2_meso_genomes.groupby(['arm', 'seed', 'cog', 'cls'])[['T', 'F_Tg+14']].mean().unstack('cls')
x = pd.DataFrame({'Tt': cl[('T', 't')], 'Tm': cl[('T', 'm')], 'dF': cl[('F_Tg+14', 't')] - cl[('F_Tg+14', 'm')]})
f2_meso_fd = f2_meso_fd.join(x, on=['arm', 'seed', 'cog'])
f2_meso_fd['pred'] = f2_GAM * f2_meso_fd.L * f2_meso_fd.dF / f2_LN2
assert f2_meso_fd.pred.notna().all()
f2_meso_fam = f2_meso_fd.drop(columns='seed').groupby(['arm', 'cog']).mean(numeric_only=True)
display(f2_meso_fam.loc['mesomatch'][['n', 'L', 'free', 'cnt', 'lr', 'lred', 'lrr', 'Tt', 'Tm', 'pred']].head())
""")

code(r"""
f2_rng4 = np.random.default_rng(4)
def f2_ci4(x, B=4000):
    # mean and 95% bootstrap interval over families (the ci of win4.py: all resamples of one interval in one call)
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    bs = x[f2_rng4.integers(0, len(x), (B, len(x)))].mean(1)
    return [float(x.mean())] + [float(v) for v in np.percentile(bs, [2.5, 97.5])]

rows = []
for arm in f2_ARMS:                                    # the order of win4.py
    p = f2_meso_fam.loc[arm]
    e = f2_ci4(p.free)
    x = p.free.values; se = float(np.std(x[f2_rng4.integers(0, len(x), (2000, len(x)))].mean(1)))
    ct = f2_ci4(p.cnt); rd = f2_ci4(p.red); mm = f2_ci4(p.free - p.pred)
    r = np.exp(f2_ci4(p.lr)); rr = np.exp(f2_ci4(p.lrr))
    rows.append(dict(design=arm, families=len(p), T_warm=p.Tt.mean(), T_cool=p.Tm.mean(), red_ratio=np.exp(p.lred.mean()),
                     excess=e[0], excess_lo=e[1], excess_hi=e[2], se=se, counts=ct[0], red=rd[0], model=p.pred.mean(),
                     minus_model=mm[0], minus_model_lo=mm[1], minus_model_hi=mm[2],
                     len_ratio_red=rr[0], len_ratio_red_lo=rr[1], len_ratio_red_hi=rr[2]))
f2_meso = pd.DataFrame(rows).set_index('design')
display(f2_meso.style.format(precision=2))
""")

md(r"""
Warm minus cool, the matched design gives 1.5 bits (0.0 to 2.9) where the model gives 1.4, and the excess falls from
design to design as the RED spanned by the two classes becomes more similar (`red_ratio`). The figure plots this
comparison with the sign reversed, cool minus warm, at the mean growth temperature of the cool class, so that it
reads like the other points: a class at temperature $T$ relative to mesophiles of about 34 °C.

**Step 11. The plotted values.** `f2_points` has one row per point of panels B and C, with its interval.
""")

code(r"""
rows = []
for w in f2_WN:
    q = f2_win.loc[w]
    rows.append(dict(panel='B', series='all families of a window', label=w, x=q.Tt, y=q.excess, lo=q.excess_lo, hi=q.excess_hi))
    if w != '70_200':        # in the hottest window the common families are all its families
        rows.append(dict(panel='B', series='families in every window', label=w, x=q.Tt + 1.1, y=q.common, lo=q.common_lo, hi=q.common_hi))
    rows.append(dict(panel='C', series='all families of a window', label=w, x=q.Tt, y=q.len_ratio_red, lo=q.len_ratio_red_lo, hi=q.len_ratio_red_hi))
# control: recomputed mean, stored interval, at the mean temperature of the mesophiles drawn
rows.append(dict(panel='B', series='two mesophile samples', label='control', x=f2_Tm0, y=f2_ctl_fam.free.mean(), lo=f2_PD['free'][1], hi=f2_PD['free'][2]))
rows.append(dict(panel='C', series='two mesophile samples', label='control', x=f2_Tm0, y=np.exp(f2_ctl_fam.lrr.mean()), lo=f2_PD['len_ratio_red'][1], hi=f2_PD['len_ratio_red'][2]))
# cool against warm mesophiles: sign reversed (excess), ratio inverted (tree length), at the temperature of the cool class
q = f2_meso.loc['mesomatch']
rows.append(dict(panel='B', series='cool vs. warm mesophiles', label='mesomatch', x=q.T_cool, y=-q.excess, lo=-q.excess_hi, hi=-q.excess_lo))
rows.append(dict(panel='C', series='cool vs. warm mesophiles', label='mesomatch', x=q.T_cool, y=1 / q.len_ratio_red, lo=1 / q.len_ratio_red_hi, hi=1 / q.len_ratio_red_lo))
f2_points = pd.DataFrame(rows).sort_values(['panel', 'series', 'x']).reset_index(drop=True)
display(f2_points.style.hide(axis='index').format(precision=3))
""")

md(r"""
**Step 12. The figure**, at the size of the paper (17.8 by 10 cm). Panel A is drawn from `f2_tree`, `f2_tips`,
`f2_state` and `f2_entropy`, panels B and C from `f2_points` and `f2_curve`.
""")

code(r"""
from matplotlib.colors import ListedColormap
plt.rcParams['font.size'] = 7                  # the inline backend resets the base font size of pstyle (7 pt); set it again
fig = plt.figure(figsize=(W2, 10.0 / 2.54))
gs = fig.add_gridspec(2, 5, width_ratios=[0.47, 1.02, 1.86, 0.50, 1.72], height_ratios=[2.5, 0.95], wspace=0.04, hspace=0.12,
                      left=0.012, right=0.988, top=0.95, bottom=0.115)
at = fig.add_subplot(gs[0, 0]); al = fig.add_subplot(gs[0, 1], sharey=at); am = fig.add_subplot(gs[0, 2], sharey=at)
asum = fig.add_subplot(gs[1, 2], sharex=am); gr = gs[:, 4].subgridspec(2, 1, height_ratios=[1.75, 1.0], hspace=0.13)
ab = fig.add_subplot(gr[0]); ac = fig.add_subplot(gr[1], sharex=ab)
ccol = {'thermophile': HOT, 'mesophile': COLD}

# ---- A, tree: a vertical line per internal node over its children, a horizontal line per node from its parent
for nd in f2_tree.itertuples():
    if not nd.tip: at.plot([nd.depth] * 2, [nd.y_lo, nd.y_hi], color=INK2, lw=0.6)
    if nd.parent >= 0: at.plot([f2_tree.depth[nd.parent], nd.depth], [nd.y] * 2, color=INK2, lw=0.6)
xmax = f2_tips.depth.max()
for t in f2_tips.itertuples():
    col = ccol[t[4]]
    at.plot([t.depth], [t.y], 'o', ms=2.8, color=col, zorder=4, clip_on=False)
    at.plot([t.depth, xmax], [t.y] * 2, color=GRID, lw=0.5, ls=':', zorder=1)
    al.text(0.02, t.y, t.genus.split('_')[0], style='italic', va='center', fontsize=6, color=INK)
    al.text(0.98, t.y, '%.0f\u2009%s' % (t.ogt, DEG), va='center', ha='right', fontsize=6, color=col)
at.plot([0.02, 0.22], [17.3, 17.3], color=INK2, lw=0.7); at.text(0.02, 17.7, '0.2 substitutions per site', ha='left', va='top', fontsize=6, color=INK2)
at.set_xlim(-0.03, xmax + 0.02); at.axis('off'); al.set_xlim(0, 1); al.axis('off')

# ---- A, alignment: one cell per residue, coloured by its state
nseq, L = f2_state.shape
am.pcolormesh(np.arange(L + 1), np.arange(nseq + 1), f2_state.values, cmap=ListedColormap(['#ffffff', '#e4e2dc', HOT, COLD]),
              vmin=-0.5, vmax=3.5, edgecolors='none', rasterized=False)
am.set_ylim(nseq + 2.4, 0); am.set_xlim(0, L); am.axis('off')
lg = fig.add_subplot(gs[1, 0:2]); lg.axis('off'); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
lg.add_patch(plt.Rectangle((0.03, 0.66), 0.045, 0.12, color=HOT, lw=0)); lg.add_patch(plt.Rectangle((0.085, 0.66), 0.045, 0.12, color=COLD, lw=0))
lg.text(0.15, 0.72, 'differs from the most common\nresidue of its class in the column', va='center', fontsize=6, color=INK)
lg.add_patch(plt.Rectangle((0.03, 0.30), 0.045, 0.12, color='#e4e2dc', lw=0)); lg.text(0.15, 0.36, 'agrees with it', va='center', fontsize=6, color=INK)
lg.add_patch(plt.Rectangle((0.03, 0.02), 0.045, 0.12, fc='white', ec=INK2, lw=0.4)); lg.text(0.15, 0.08, 'gap', va='center', fontsize=6, color=INK)

# ---- A, running sum of the entropy difference along the columns
cs = f2_entropy.running_sum.values
asum.plot(np.arange(L) + 0.5, cs, color=EXC, lw=1.3); asum.axhline(0, color=INK, lw=0.5)
asum.set_xlim(0, L); asum.set_ylim(min(0, cs.min()) - 1, cs.max() * 1.45); asum.set_xlabel('alignment column'); asum.set_ylabel('bits')
asum.text(2, cs.max() * 1.42, 'running sum of the entropy difference,\n%.0f bits over %d columns' % (cs[-1], L), va='top', color=INK2)
grid(asum)

# ---- B: model band and line, then the points of f2_points
def f2_draw(a, panel, series, **kw):
    q = f2_points[(f2_points.panel == panel) & (f2_points.series == series)]
    pts(a, q.x, q.y, q.lo, q.hi, **kw); return q
ab.fill_between(f2_curve['T'], f2_curve['bits_Tg'], f2_curve['bits_Tg+25'], color=PALE, alpha=0.5, lw=0, zorder=1)
ab.plot(f2_curve['T'], f2_curve['bits_Tg+14'], color=INK2, lw=1.0, zorder=2)
ab.text(76.4, 3.0, 'model:\n' + r'$\gamma\,\Delta\Delta G(T)$', color=INK2, ha='right', va='center', linespacing=1.25)
f2_draw(ab, 'B', 'two mesophile samples', col=NULL)
ab.text(f2_Tm0 + 1.7, -0.75, 'two mesophile samples', color=INK2, va='top', ha='left')
q = f2_draw(ab, 'B', 'cool vs. warm mesophiles', col=EXC)
ab.text(22.4, q.lo.iloc[0] - 0.55, 'mesophiles at %.0f vs. %.0f %s' % (f2_meso.T_cool['mesomatch'], f2_meso.T_warm['mesomatch'], DEG), color=INK2, va='top', ha='left')
f2_draw(ab, 'B', 'families in every window', col=EXC, filled=False, ms=3.6)
f2_draw(ab, 'B', 'all families of a window', col=EXC)
for yy, fl, tx in ((0.945, True, 'all families of a window'), (0.865, False, 'the %d families in every window' % len(f2_common))):
    ab.plot([0.055], [yy], 'o', ms=4.4 if fl else 3.6, mfc=EXC if fl else 'white', mec=EXC, mew=1.1, transform=ab.transAxes, clip_on=False, zorder=5)
    ab.text(0.105, yy, tx, transform=ab.transAxes, va='center', color=INK)
zero(ab); grid(ab); ab.set_ylim(-5.4, 21.5); ab.set_yticks([0, 5, 10, 15, 20]); ab.set_ylabel('excess information ' + DDp)
plt.setp(ab.get_xticklabels(), visible=False)

# ---- C: tree length per RED, thermophiles relative to mesophiles
ac.axhline(1, color=INK, lw=0.6, zorder=1); ac.plot(f2_curve['T'], f2_curve.accepted, color=INK2, lw=1.0, zorder=2)
ac.text(28.4, 0.968, 'model: fraction of\nchanges accepted', color=INK2, ha='left', va='top', linespacing=1.2)
f2_draw(ac, 'C', 'two mesophile samples', col=NULL)
f2_draw(ac, 'C', 'all families of a window', col=EXC); f2_draw(ac, 'C', 'cool vs. warm mesophiles', col=EXC)
grid(ac); ac.set_ylim(0.795, 1.045); ac.set_yticks([0.8, 0.85, 0.9, 0.95, 1.0]); ac.set_yticklabels(['0.80', '0.85', '0.90', '0.95', '1.00'])
ac.set_ylabel('tree length per RED,\nrelative to mesophiles', linespacing=1.15); ac.set_xlabel('growth temperature (' + DEG + ')')
ac.set_xlim(21.5, 77); ac.set_xticks([30, 40, 50, 60, 70]); fig.align_ylabels([ab, ac])

# ---- panel letters
fig.canvas.draw(); r = fig.canvas.get_renderer()
xb = min(a_.get_tightbbox(r).transformed(fig.transFigure.inverted()).x0 for a_ in (ab, ac)) - 0.004
for a_, t, xx in ((at, 'A', None), (ab, 'B', xb), (ac, 'C', xb)):
    bb = a_.get_tightbbox(r).transformed(fig.transFigure.inverted()); yy = 0.955 if t != 'C' else a_.get_position().y1 + 0.004
    fig.text(max(bb.x0 - 0.005, 0.002) if xx is None else xx, yy, t, fontsize=9, color=INK, va='bottom', ha='left')
plt.show()
""")

md(r"""
**Check.** We compare every recomputed number with the stored products: `results/analysis/windows.json` for the
windows, the model and the control, and `results/analysis/win4.json` for the comparison among mesophiles. Since the
resamples are drawn from the same random streams in the same order, the intervals should agree as well as the means
(tolerance $10^{-6}$ on every number).
""")

code(r"""
f2_J = json.load(open('results/analysis/windows.json')); f2_Q = json.load(open('results/analysis/win4.json'))['meso']
jw = f2_J['windows']; chk = []
def f2_cmp(name, mine, stored, atol=1e-6):
    mine, stored = np.ravel(np.asarray(mine, float)), np.ravel(np.asarray(stored, float))
    chk.append({'quantity': name, 'values': len(mine), 'max |recomputed - stored|': float(np.abs(mine - stored).max()), 'agree': bool(np.allclose(mine, stored, atol=atol, rtol=0))})

# windows.json: the windows
f2_cmp('families per window', f2_win.families, [x['fam'] for x in jw])
f2_cmp('mean T of thermophiles, mesophiles drawn; L; n', f2_win[['Tt', 'Tm', 'L', 'n']], [[x['Tt'], x['Tm'], x['L'], x['n']] for x in jw])
f2_cmp('excess, all families (mean, lo, hi)', f2_win[['excess', 'excess_lo', 'excess_hi']], [x['free'] for x in jw])
f2_cmp('excess, common families (mean, lo, hi)', f2_win[['common', 'common_lo', 'common_hi']], [x['common'] for x in jw])
f2_cmp('excess by the counts (mean, lo, hi)', f2_win[['counts', 'counts_lo', 'counts_hi']], [x['counts'] for x in jw])
f2_cmp('standard error over families', f2_win.se, [x['se'] for x in jw])
f2_cmp('standard error, joint resamples', f2_win.se_joint, f2_J['se_window'])
f2_cmp('slope within the common families (mean, lo, hi)', f2_within, f2_J['within_slope'])
f2_cmp('tree length ratio (mean, lo, hi)', f2_win[['len_ratio', 'len_ratio_lo', 'len_ratio_hi']], [x['len_ratio'] for x in jw])
f2_cmp('tree length ratio per RED (mean, lo, hi)', f2_win[['len_ratio_red', 'len_ratio_red_lo', 'len_ratio_red_hi']], [x['len_ratio_red'] for x in jw])
f2_cmp('numbers of families (any, four, common)', [len(f2_any), len(f2_four), len(f2_common)], [f2_J['n_any'], f2_J['n_four'], f2_J['n_common']])
# windows.json: the model
for k in f2_OFF:
    f2_cmp('model %s: ddG and bits for the genomes drawn' % k, f2_model[['ddG_' + k, 'bits_' + k]].T, [f2_J['fits'][k + '|drawn']['ddG'], f2_J['fits'][k + '|drawn']['bits']])
f2_cmp('steepening eps and accepted fraction', f2_model[['eps', 'accepted']].T, [f2_J['accepted']['eps'], f2_J['accepted']['ratio']])
f2_cmp('z H(z)', [f2_a], [f2_J['accepted']['a']])
# windows.json: the control (means recomputed; the intervals are the stored ones)
f2_cmp('control: families, excess, tree length ratio per RED (means)', [len(f2_ctl_fam), f2_ctl_fam.free.mean(), np.exp(f2_ctl_fam.lrr.mean())],
       [f2_J['control']['fam'], f2_J['control']['free'][0], f2_J['control']['len_ratio_red'][0]])
# win4.json: the four designs of the comparison among mesophiles
for arm in f2_ARMS:
    q = f2_meso.loc[arm]; s = f2_Q[arm]
    f2_cmp('%s: families, T warm, T cool, model' % arm, [q.families, q.T_warm, q.T_cool, q.model], [s['fam'], s['Tt'], s['Tm'], s['pred']])
    f2_cmp('%s: excess (mean, lo, hi), se' % arm, [q.excess, q.excess_lo, q.excess_hi, q.se], s['free'] + [s['se']])
    f2_cmp('%s: tree length ratio per RED (mean, lo, hi)' % arm, [q.len_ratio_red, q.len_ratio_red_lo, q.len_ratio_red_hi], s['lrr_ci'])
    f2_cmp('%s: excess minus model (mean, lo, hi)' % arm, [q.minus_model, q.minus_model_lo, q.minus_model_hi], s['minus_model'])
f2_check = pd.DataFrame(chk)
display(f2_check.style.hide(axis='index').format({'max |recomputed - stored|': '{:.1e}'}))
print(f2_check[~f2_check.agree].to_string() if not f2_check.agree.all() else 'all %d comparisons agree to 1e-6' % len(f2_check))
assert f2_check.agree.all()

# panel A: the caption gives 142 columns; the curves against the model at the windows; first order against exact accepted fraction
assert f2_aln.shape == (16, 142)
assert np.allclose(np.interp(f2_model.Tt, f2_curve['T'], f2_curve['bits_Tg+14']), f2_model['bits_Tg+14'], atol=0.02)
print('accepted fraction at the windows, exact %s, first order (the curve) %s' % (np.round(f2_model.accepted.values, 3), np.round(f2_model.accepted_first_order.values, 3)))
q = f2_meso.loc['mesomatch']
print('cool against warm mesophiles at %.2f %s (warm %.2f): %.2f (%.2f, %.2f) bits; curve there %.2f, model for the genomes drawn %.2f'
      % (q.T_cool, DEG, q.T_warm, -q.excess, -q.excess_hi, -q.excess_lo, float(np.interp(q.T_cool, f2_curve['T'], f2_curve['bits_Tg+14'])), -q.model))
print('tree length per RED, cool / warm mesophiles: %.3f (%.3f, %.3f); model curve %.3f'
      % (1 / q.len_ratio_red, 1 / q.len_ratio_red_hi, 1 / q.len_ratio_red_lo, float(np.interp(q.T_cool, f2_curve['T'], f2_curve.accepted))))
""")

md(r"""
What was verified: all numbers of panels B and C, means and intervals, follow from the per-family fit tables of
`results/ratefit` and the lists of genomes drawn, and agree with `windows.json` and `win4.json`. What was not
recomputed: the fits themselves (IQ-TREE on the cluster; section 5 reruns one), the interval of the control, which is
the stored one of `pooled_designs.json`, and the choice of the sample of panel A (`fig2_prep.py`, not in the
repository, since it needs the full GTDB tree). The model curve is drawn to first order in $\varepsilon$ in panel C,
which differs from the exact accepted fraction in the third decimal.

The excess rises from window to window, the model with melting 14 K above growth passes through the interval of
every window, and the thermophile trees are shorter than the mesophile trees per RED in every window.

**Data frames in memory.** Panel A: `f2_sample`, `f2_tips` (one row per genome), `f2_tree` (per node of the tree),
`f2_aln` (genome by column: residues), `f2_state` (the same cells: what is colored), `f2_entropy` (per column).
Panels B and C: `f2_fits` (window by draw by family: the raw fit tables), `f2_genomes` (one row per genome drawn),
`f2_fd` (per window, draw and family: excess, tree length ratios, temperatures and model), `f2_fam` (per window and
family: means over the draws), `f2_win` (per window: means over families with intervals), `f2_model` (per window)
and `f2_curve` (per temperature), `f2_ctl_fd` and `f2_ctl_fam` (the control), `f2_meso_fd`, `f2_meso_fam` and
`f2_meso` (the comparison among mesophiles, four designs), and `f2_points`, the plotted values. Two questions that
can now be asked directly: which families have the largest excess in the hottest window, and how does the excess of
the family of panel A change from window to window?
""")

code(r"""
# the families with the largest excess in the hottest window (means over the eight draws)
display(f2_fam.loc['70_200'].nlargest(5, 'free')[['nd', 'n', 'L', 'free', 'cnt', 'lrr', 'Tt', 'Tm', 'pred_Tg+14']].style.format(precision=2))

# the family of panel A (COG0290) in every window: mean and sd over the draws of the excess, and the model for its genomes
q = f2_fd[f2_fd.cog == 'COG0290'].groupby('window').agg(draws=('free', 'size'), L=('L', 'mean'), excess=('free', 'mean'), sd_over_draws=('free', 'std'),
                                                       counts=('cnt', 'mean'), model=('pred_Tg+14', 'mean'), len_ratio_red=('lrr', lambda v: np.exp(v.mean())))
display(q.style.format(precision=2))
""")
