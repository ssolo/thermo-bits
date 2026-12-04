"""Meltome atlas (Jarzab et al. 2020, Supplementary Tables 1 and 2): melting temperature against growth temperature for the
prokaryote datasets. usage: meltome.py <table 1 xlsx> <table 2 xlsx> <out tsv>"""
import sys, openpyxl, numpy as np
w1 = openpyxl.load_workbook(sys.argv[1], read_only=True); w2 = openpyxl.load_workbook(sys.argv[2], read_only=True)
rows = list(w1['Meltome data set'].iter_rows(values_only=True)); R = []
for r in rows[1:15]:
    if r[0] is None: continue
    tm = []; non = 0; n = 0
    for q in list(w2[r[0].replace(':', '_')].iter_rows(values_only=True))[1:]:
        n += 1
        try: tm.append(float(q[1]))
        except (TypeError, ValueError): non += 1
    tm = np.array(tm); lo, hi = map(float, r[8].split('-'))
    R.append((r[0], r[2].strip(), r[5], float(r[4]), lo, hi, n, non / n, np.median(tm), *np.percentile(tm, [25, 75])))
with open(sys.argv[3], 'w') as fo:
    fo.write('dataset\torganism\tsample\tOGT\trange_lo\trange_hi\tproteins\tshare_without_Tm\tTm_median\tTm_q25\tTm_q75\n')
    for t in R: fo.write('%s\t%s\t%s\t%g\t%g\t%g\t%d\t%.3f\t%.1f\t%.1f\t%.1f\n' % t); print('%-8s %-30s %-6s OGT %4g  range %g-%g  n %5d  no Tm %.2f  Tm median %.1f [%.1f, %.1f]  Tm - OGT %.1f' % (t + (t[8] - t[3],)))
P = np.array([(t[3], t[8]) for t in R if t[2] == 'lysate' and t[0] <= 'ma:0009']); p = np.polyfit(P[:, 0], P[:, 1], 1)
print('prokaryote lysates (%d species): median Tm = %.2f x OGT + %.1f; mean Tm - OGT %.1f' % (len(P), p[0], p[1], (P[:, 1] - P[:, 0]).mean()))
