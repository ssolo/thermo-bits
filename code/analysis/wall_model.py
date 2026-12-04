"""Wall model in its two regimes, at the stability differences of the five windows (Tm = Tg + 14 K, genomes drawn).
Uses the kernel code of committee_20261203/physics/window.py (hard lower wall at x = 0, no sequences above x = W,
Gaussian steps N(-h, sigma^2)).  Z: deterministic limit of Zeldovich et al. (leading eigenvector of the kernel on
the window; rate along a line of descent = m * leading eigenvalue).  R: rare mutations (psi ~ exp(-gamma x)).
Prints, per window: gamma*ddG (bits), excess in Z and R (bits), shortfall of Z, rate ratios (Z exact, their Eq. 7, R).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): python3 analysis/wall_model.py > analysis/wall_model.txt     ASCII only."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
sys.path.insert(0, os.path.join(HERE, 'physics'))
from window import detZ, rare, zeld_eq7, Phi
LN2 = math.log(2.0)
w = json.load(open(os.path.join(paths.ANALYSIS, 'windows.json')))
dd = [float(x) for x in w['fits']['Tg+14|drawn']['ddG']]
print('ddG (kcal/mol), Tm = Tg + 14 K, genomes drawn:', ' '.join('%.2f' % d for d in dd))
for (h, sig, lab) in [(1.0, 1.7, 'h = 1, sigma = 1.7'), (1.0, math.sqrt(3.0), 'h = 1, sigma^2 = 3 (Zeldovich et al.)')]:
    gam = 2 * h / sig ** 2
    print('\n== %s: gamma = 2h/sigma^2 = %.3f per kcal/mol; accepted fraction, rare mutations, no upper limit: %.4f; mean margin 1/gamma = %.2f kcal/mol' % (lab, gam, 2 * (1 - Phi(h / sig)), 1 / gam))
    for Wm in (20.0, 40.0):
        dx = 0.05 if Wm <= 20 else 0.1
        zm = detZ(Wm, h, sig, dx); rm = rare(Wm, h, sig)
        print('-- upper limit %g kcal/mol above the mesophile wall: Z mesophile rho = %.4f (their Eq. 7: %.4f), mean margin %.2f; R accepted %.4f, mean margin %.2f' % (Wm, zm['rho'], zeld_eq7(Wm, h, sig ** 2), zm['mean'], rm['acc'], rm['mean']))
        rows = []
        for d in dd:
            zt = detZ(Wm - d, h, sig, dx); rt = rare(Wm - d, h, sig)
            full = gam * d / LN2
            dz = (gam * d + zt['c'] - zm['c']) / LN2
            dr = (gam * d + rm['lnq_corr'] - rt['lnq_corr']) / LN2
            rows.append((full, dz, 100 * (1 - dz / full), dr, dr - full, zt['rho'] / zm['rho'], zeld_eq7(Wm - d, h, sig ** 2) / zeld_eq7(Wm, h, sig ** 2), rt['acc'] / rm['acc'], zt['mean']))
        for name, k, f in (('gamma*ddG (bits)', 0, '%.2f'), ('Z excess (bits)', 1, '%.2f'), ('Z shortfall (%)', 2, '%.1f'), ('R excess (bits)', 3, '%.2f'), ('R minus gamma*ddG (bits)', 4, '%.3f'),
                           ('Z rate ratio, exact', 5, '%.3f'), ('Z rate ratio, their Eq. 7', 6, '%.3f'), ('R rate ratio', 7, '%.4f'), ('Z mean margin, thermophile', 8, '%.2f')):
            print('   %-28s %s' % (name, ' '.join(f % r[k] for r in rows)))
        red_exact = [1 - r[5] for r in rows]; red_eq7 = [1 - r[6] for r in rows]
        print('   reduction Eq. 7 / exact      ' + ' '.join('%.1f' % (b / a) for a, b in zip(red_exact, red_eq7)))
