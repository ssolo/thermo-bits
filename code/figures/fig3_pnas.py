"""PNAS Fig. 3 (one column, 8.7 x 6.9 cm): the excess of the thermophiles growing at 60 C and above, and its controls.
Every row is one comparison of two classes of genomes, with the excess from the counts (squares, pale) and from the fit
with free branch lengths (circles; the estimate) on the same alignments. Purple: thermophiles against mesophiles drawn
from the same phyla on the GTDB tree (axisR 7101/8101/9101) and on the dated tree (axis 7001/8001/9001), and (open:
matched) from the same band of the marker rate relative to the phylum (axisR 7401/8401_r{mid,fast}_o4). Grey: two
samples of mesophiles (axisR 7201_mm/8201_mm). Aqua: mesophiles on slowly against rapidly evolving lineages (axisR
7301_sf/8301_sf) and with large against small genomes (axisR 7601_ls/8601_ls).
Every family is averaged over its draws; means over families with 95% bootstrap intervals.
usage: fig3_pnas.py <out2 local copy> <stem>"""
import sys, glob
import pandas as pd
from pstyle import *
import ratefit_pool as rp
root, stem = sys.argv[1], sys.argv[2]
def tab(prefix, seeds):
    fs = [f for s in seeds for f in glob.glob(os.path.join(root, prefix + s, 'part_*.tsv')) if os.path.getsize(f) > 0]
    return pd.concat([pd.read_csv(f, sep='\t') for f in fs], ignore_index=True)
def per(d, key):
    x = d['counts_t'] - d['counts_m'] if key == 'counts' else d[key + '_D_t'] - d[key + '_D_m']
    return pd.Series(x.values, index=d.cog.values).groupby(level=0).mean()
ROWS = [('h', 'thermophiles vs. mesophiles', EXC),
        ('main', 'same phyla', ('axisR_s', ['7101', '8101', '9101']), EXC, True),
        ('dated', 'same phyla, dated tree', ('axis_s', ['7001', '8001', '9001']), EXC, True),
        ('mid', 'same rate, middle band', ('axisR_s', ['7401_rmid_o4', '8401_rmid_o4']), EXC, False),
        ('fast', 'same rate, fast band', ('axisR_s', ['7401_rfast_o4', '8401_rfast_o4']), EXC, False),
        ('h', 'mesophiles vs. mesophiles', INK2),
        ('mm', 'two samples', ('axisR_s', ['7201_mm', '8201_mm']), NULL, True),
        ('slowfast', 'slow vs. fast lineages', ('axisR_s', ['7301_sf', '8301_sf']), OTHER, True),
        ('largesmall', 'large vs. small genomes', ('axisR_s', ['7601_ls', '8601_ls']), OTHER, True)]
fig, a = plt.subplots(figsize=(W1, 6.9 / 2.54)); out = {}; ticks = []; y = 0.0
fig.subplots_adjust(left=0.375, right=0.985, top=0.985, bottom=0.135)
for r in ROWS:
    if r[0] == 'h':
        y += 0.25; a.text(-0.60, y, r[1], transform=a.get_yaxis_transform(), color=r[2], va='center', ha='left'); y += 1.0; continue
    tag, lab, (prefix, seeds), col, filled = r; d = tab(prefix, seeds)
    for key, mk, ms, al in (('counts', 's', 3.4, 0.42), ('iqfree', 'o', 4.4, 1.0)):
        s_ = per(d, key); m, lo, hi = rp.mci(s_, B=2000); out[(tag, key)] = (m, lo, hi, int(np.isfinite(s_).sum()))
        e = pts(a, y, m, lo, hi, col=col, marker=mk, horiz=True, ms=ms, filled=filled, z=3 if key == 'counts' else 4)
        if al < 1:
            for art in [e.lines[0]] + list(e.lines[2]): art.set_alpha(al)
    ticks.append((y, lab)); y += 1.0
m0 = out[('main', 'iqfree')][0]; c0 = out[('main', 'counts')][0]; y0 = ticks[0][0]
a.text(m0, y0 - 0.42, 'free branch lengths', color=EXC, ha='center', va='bottom'); a.text(c0, y0 - 0.42, 'counts', color=EXC, alpha=0.6, ha='center', va='bottom')
a.set_yticks([t for t, _ in ticks]); a.set_yticklabels([l for _, l in ticks]); a.tick_params(axis='y', length=0, pad=2)
for t in a.get_yticklabels(): t.set_color(INK)
a.set_ylim(y - 0.45, -0.2); zero(a, True); grid(a, 'x'); a.spines['left'].set_visible(False)
a.set_xlim(-3.6, 17.6); a.set_xticks([0, 5, 10, 15]); a.set_xlabel('excess information ' + DDp)
fig.savefig(stem + '.pdf'); fig.savefig(stem + '.png', dpi=600); plt.close(fig)
for k, v in sorted(out.items()): print('%-10s %-7s %+6.2f (%+6.2f to %+6.2f)  %d families' % (k[0], k[1], *v))
