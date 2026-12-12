"""SI Fig. S3 (former PNAS Fig. 3): rate of evolution and stationary information separated, all estimators. A) simulations (rf2 sim runs): fitted minus
realized difference in stationary information for the plug-in counts, one shared rate and a rate per class, with a
rate difference alone, a difference of profiles alone and both differences, in four settings. B) data: difference per domain from the three
estimators and from fits with lineage rates free, for the two sampling designs, and the mesophile controls (two
samples of mesophiles: every fit in the main design, axisR_s7201_mm and axisR_s8201_mm; a rate per class on the dated
tree in the dated-tree design, chr_ctrl); every family averaged over draws, mean over families, 95% bootstrap
interval. usage: figS_rate.py <out2 local copy> <stem>"""
import sys, glob, os
import pandas as pd
from figpnas import *
import ratefit_pool as rp
root, stem = sys.argv[1], sys.argv[2]
def load(run):
    fs = [f for f in glob.glob(os.path.join(root, run, 'part_*.tsv')) if os.path.getsize(f) > 0]
    return pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True) if fs else None
def axis_per(prefix, seeds, key):
    d = pd.concat([load(prefix + s) for s in seeds], ignore_index=True)
    x = d['counts_t'] - d['counts_m'] if key == 'counts' else d[key + '_D_t'] - d[key + '_D_m']
    return pd.Series(x.values, index=d.cog.values).groupby(level=0).mean()
fig, ax = plt.subplots(1, 2, figsize=(W2, 4.0), gridspec_kw={'width_ratios': [1, 1.25]})
a = ax[0]; zero(a, True); y = 0; ticks = []
for run, lab in (('sim_LG_RED', 'RED'), ('sim_LG_RED_clock03', 'RED, relaxed clock'), ('sim_LG_RED_offbank50', 'RED, profiles off the bank'), ('sim_LG_CHRONO', 'dated tree')):
    S = load(run)
    for scen, sl in (('sim_rate', 'rate'), ('sim_profile', 'profiles'), ('sim_both', 'both')):
        q = S[S['mode'] == scen]; tr = q.real_D_t - q.real_D_m
        for k, (est, mk, col) in enumerate(((q.counts_t - q.counts_m, 's', NULL), (q.D0_t - q.D0_m, 'D', NULL), (q.D_t - q.D_m, 'o', EXC))):
            m, lo, hi = rp.mci(est - tr, B=2000); pts(a, y + 0.24 * (k - 1), m, lo, hi, col=col, marker=mk, horiz=True, ms=3.2 if mk != 'D' else 2.8)
        ticks.append((y, '%s: %s' % (lab, sl))); y += 1
    y += 0.35
a.set_yticks([t for t, _ in ticks]); a.set_yticklabels([l for _, l in ticks], fontsize=6.5); a.tick_params(axis='y', length=0); a.set_ylim(y - 0.5, -0.8)
a.set_xlabel(r'fitted minus realized $\Delta\mathcal{D}$ (bits per domain)'); grid(a, 'x')
a.plot([], [], 's', color=NULL, ms=3.2, ls='none', label='counts'); a.plot([], [], 'D', color=NULL, ms=2.8, ls='none', label='one shared rate')
a.plot([], [], 'o', color=EXC, ms=3.2, ls='none', label='rate per class'); a.legend(loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=3, fontsize=6.5, handletextpad=0.2, columnspacing=0.7)
a = ax[1]; zero(a, True); y = 0; ticks = []
def head(t):
    global y
    a.text(-0.02, y, t, fontsize=6.5, fontweight='bold', color=INK, va='center', ha='right', transform=a.get_yaxis_transform()); y += 1
def row(per, lab, col, mk, ms=3.4):
    global y
    m, lo, hi = rp.mci(per, B=2000); pts(a, y, m, lo, hi, col=col, marker=mk, horiz=True, ms=ms); ticks.append((y, lab)); y += 1
head('Main design')
for key, lab, col, mk in (('counts', 'counts', EXC, 's'), ('red', 'rate per class, RED', EXC, 'o'), ('iqred', 'rate per class, RED (IQ-TREE)', EXC, '^'),
                          ('sub', 'marker branch lengths', EXC, 'o'), ('iqfree', 'free branch lengths (IQ-TREE)', EXC, '^')):
    row(axis_per('axisR_s', ['7101', '8101', '9101'], key), lab, col, mk)
y += 0.4; head('Dated-tree design')
for key, lab, col, mk in (('counts', 'counts', EXC, 's'), ('chr', 'rate per class, dated tree', EXC, 'o'), ('iqchr', 'rate per class, dated tree (IQ-TREE)', EXC, '^'),
                          ('red', 'rate per class, RED', EXC, 'o'), ('iqred', 'rate per class, RED (IQ-TREE)', EXC, '^'),
                          ('sub', 'marker branch lengths', EXC, 'o'), ('iqfree', 'free branch lengths (IQ-TREE)', EXC, '^')):
    row(axis_per('axis_s', ['7001', '8001', '9001'], key), lab, col, mk)
y += 0.4; head('Mesophiles against mesophiles')
for key, lab, mk in (('counts', 'counts', 's'), ('red', 'rate per class, RED', 'o'), ('iqred', 'rate per class, RED (IQ-TREE)', '^'), ('sub', 'marker branch lengths', 'o'), ('iqfree', 'free branch lengths (IQ-TREE)', '^')):
    row(axis_per('axisR_s', ['7201_mm', '8201_mm'], key), lab, NULL, mk)
per, _ = rp.per_family(root, rp.RUNS['chr_ctrl']); row(per.dD, 'rate per class, dated tree (dated-tree design)', NULL, 'o')
a.set_yticks([t for t, _ in ticks]); a.set_yticklabels([l for _, l in ticks], fontsize=6.5); a.tick_params(axis='y', length=0)
a.set_ylim(y - 0.6, -0.8); a.set_xlim(-3, 18); a.set_xticks([0, 4, 8, 12, 16]); grid(a, 'x')
a.set_xlabel(r'$\Delta\mathcal{D}$, thermophiles minus mesophiles' + '\n' + '(bits per domain)', fontsize=6.8)
fig.tight_layout(rect=(0, 0, 1, 0.95), w_pad=2.2); letters(fig, ax, stem)
