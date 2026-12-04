"""Small numbers quoted in the text that follow from the entropy form, gamma and the window results (analysis/windows.json).
usage (as run in the original project, from paper/pnas; here: see run_all.sh): /usr/bin/python3 analysis/misc_numbers.py > analysis/misc_numbers.txt"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); import paths
LN2 = np.log(2); K = 273.15; gam = 0.69; R = 1.987204e-3                      # kcal/(mol K)
def F(Tk): return (16.8 * Tk + 62 * (Tk * np.log(Tk / 385.0) - Tk)) / 4184.0      # integral of the entropy per residue, kcal/mol
def ds(Tk): return 16.8 + 62 * np.log(Tk / 385.0)                               # J/(K mol) per residue
def ddG(L, T1, T2, off): return L * (F(T2 + off + K) - F(T1 + off + K))
print('entropy per residue zero at %.1f C; at 35, 49, 65, 79 C: %s J/(K mol)' % (385.0 * np.exp(-16.8 / 62) - K, ['%.1f' % ds(t + K) for t in (35, 49, 65, 79)]))
print('unfolding entropy of 140 residues at 49 and 79 C: %.3f and %.3f kcal/(mol K)' % (140 * ds(49 + K) / 4184, 140 * ds(79 + K) / 4184))
for off in (0, 14, 25):
    g = ddG(140, 35, 65, off); print('L 140, growth at 35 and 65 C, Tm = Tg + %2d K: ddG %.2f kcal/mol, %.2f bits at gamma %.2f' % (off, g, gam * g / LN2, gam))
print('bits per kcal/mol at gamma 0.69: %.3f; 2h/sigma^2 with h 1, sigma 1.7: %.3f; with sigma^2 3: %.3f' % (gam / LN2, 2 / 1.7 ** 2, 2 / 3.0))
for L in (135, 140): print('mesophiles at 25 against 35 C, L %d, Tm = Tg + 14 K: ddG %.2f kcal/mol, %.2f bits; Tm = Tg: %.2f bits; Tg + 25: %.2f bits' % (L, ddG(L, 25, 35, 14), gam * ddG(L, 25, 35, 14) / LN2, gam * ddG(L, 25, 35, 0) / LN2, gam * ddG(L, 25, 35, 25) / LN2))
w = json.load(open(os.path.join(paths.ANALYSIS, 'windows.json'))); x = w['windows']; M = w['main']      # every window value from windows.json (no value typed in here)
for b in (x[0]['free'][0], M['free'][0], x[2]['free'][0], x[4]['free'][0]): print('%.2f bits: one sequence in %.0f' % (b, 2 ** b))
kT = R * (65 + K); print('kT at 65 C %.3f kcal/mol; at 35 C %.3f' % (kT, R * (35 + K)))
for g in (0.57, 0.69, 0.7, 1.0, 1.07):
    nat = M['free'][0] * LN2; f = np.exp(nat / (g * kT)); sl = w['line']['slope'] * LN2
    print('gamma %.2f: population factor for %.2f bits %.3g; tenfold N adds %.2f nats = %.2f bits; with %.3f bits/K: tenfold per %.1f K' % (g, M['free'][0], f, g * kT * np.log(10), g * kT * np.log(10) / LN2, w['line']['slope'], g * kT * np.log(10) / sl))
    kTh = R * (x[4]['Tt'] + K); print('            hottest window, %.2f bits: population factor 10^%.1f with kT at 65 C, 10^%.1f with kT at %.1f C' % (x[4]['free'][0], x[4]['free'][0] * LN2 / (g * kT) / np.log(10), x[4]['free'][0] * LN2 / (g * kTh) / np.log(10), x[4]['Tt']))
print('kT ln 40 at 65 C: %.2f kcal/mol; kT ln 3500: %.2f; kT ln 1e5: %.2f' % (kT * np.log(40), kT * np.log(3500), kT * np.log(1e5)))
var = 1.05
for b, L in ((M['free'][0], M['L']), (x[2]['free'][0], x[2]['L']), (x[3]['free'][0], x[3]['L']), (x[4]['free'][0], x[4]['L'])): print('%.2f bits, L %.1f: steepening from the site variance (%.2f nats^2 per column): %.3f' % (b, L, var, b * LN2 / (var * L)))
print('eps = ddG/(hL), windows:', [round(e, 3) for e in w['accepted']['eps']], '; times 0.73 and 0.85 (share returned by the tilt estimator):', [round(e * 0.73, 3) for e in w['accepted']['eps']], [round(e * 0.85, 3) for e in w['accepted']['eps']])
print('eps for L 140, 35 and 65 C, Tm = Tg + 14 K: %.3f' % (ddG(140, 35, 65, 14) / 140))
print('gamma from the site variance: %.2f per kcal/mol (h = 1), bits per kcal/mol %.2f' % (var, var / LN2))
print('ratio of excess hottest/coolest: %.2f; predicted %.2f' % (x[4]['free'][0] / x[0]['free'][0], w['fits']['Tg+14|drawn']['bits'][4] / w['fits']['Tg+14|drawn']['bits'][0]))
print('marker rate ratio per window:', [round(v['markers_red'], 3) for v in x], '| tree length per RED:', [round(v['len_ratio_red'][0], 3) for v in x])
print('reduction of the accepted fraction (model, additive sites):', [round(1 - r, 3) for r in w['accepted']['ratio']], '| observed 1 - tree length per RED:', [round(1 - v['len_ratio_red'][0], 3) for v in x])
print('one sequence in (windows):', ['%.0f' % 2 ** v['free'][0] for v in x], '| lower and upper end of the hottest window: %.0f, %.0f' % (2 ** x[4]['free'][1], 2 ** x[4]['free'][2]))
print('distance in growth temperature, hottest over coolest window (own classes): %.2f' % ((x[4]['Tt'] - x[4]['Tm']) / (x[0]['Tt'] - x[0]['Tm'])))
print('model minus measured per window (gamma 0.69, Tm = Tg + 14 K):', [round(b - v['free'][0], 2) for b, v in zip(w['fits']['Tg+14|drawn']['bits'], x)])
print('share of the observed reduction of the tree length per RED given by the model:', [round((1 - r) / (1 - v['len_ratio_red'][0]), 2) for r, v in zip(w['accepted']['ratio'], x)], '| of the raw tree length:', [round((1 - r) / (1 - v['len_ratio'][0]), 2) for r, v in zip(w['accepted']['ratio'], x)])
