# Window model (hard lower wall at x=0, upper wall at x=W), Gaussian steps N(-h, sig^2).
# Two regimes:
#  Z: deterministic (N m >> 1): population = leading right eigenvector u of the kernel restricted to
#     the window; substitution rate along the ancestral line = m * rho (rho = leading eigenvalue).
#  R: rare mutations (one lineage, origin-fixation): stationary psi ~ exp(-gam x) on the window
#     (detailed balance for Gaussian steps, gam = 2h/sig^2); rate = m * accepted fraction.
# For each: excess information D_KL(.||phi) relative to phi ~ exp(-gam G), and rate, as the lower
# wall moves up by ddG at a fixed upper wall.
# ASCII only. numpy only.
import numpy as np, math, sys
erf = np.vectorize(math.erf)
def Phi(z): return 0.5*(1.0+erf(np.asarray(z, dtype=float)/math.sqrt(2.0)))

def kernel(W, h, sig, dx, upper="absorb"):
    n = int(round(W/dx))
    x = (np.arange(n)+0.5)*dx
    # K[i,j] = prob density to go from x_j to x_i, times dx
    d = x[:,None]-x[None,:]
    K = np.exp(-(d+h)**2/(2*sig*sig))/(sig*math.sqrt(2*math.pi))*dx
    if upper == "reject":
        # mutations that would land above W do not exist: the walker stays
        pab = 1.0-Phi((W-x+h)/sig)   # P(x+delta > W)
        K = K + np.diag(pab)
    return x, K

def lead(K, it=200000, tol=1e-13):
    n = K.shape[0]
    u = np.ones(n); v = np.ones(n); r_old = 0
    for k in range(it):
        u2 = K@u; r = u2.sum()/u.sum(); u = u2/u2.sum()
        if k % 50 == 0:
            if abs(r-r_old) < tol: break
            r_old = r
    for k in range(it):
        v2 = K.T@v; v = v2/v2.sum()
        if k % 50 == 0 and k > 2000: 
            pass
        if k > 20000: break
    return r, u, v

def zeld_eq7(W, h, D):
    return 1.0-0.5*(h*h/(h*h+D)+math.pi**2*(h*h+D)/W**2)

def detZ(W, h, sig, dx, upper="absorb"):
    x, K = kernel(W, h, sig, dx, upper)
    r, u, v = lead(K)
    p = u/(u.sum()*dx)                      # density
    gam = 2*h/sig**2
    mx = (p*x).sum()*dx
    ent = -(p[p>0]*np.log(p[p>0])).sum()*dx
    c = gam*mx-ent                          # D = gam*(G_req-G_min) - ln(gam) + c
    a = u*v; a = a/(a.sum()*dx)
    ma = (a*x).sum()*dx
    # non-lethal fraction of the mutations of ancestors (NOT the substitution rate):
    nl_anc = ((K.sum(axis=0))*a).sum()*dx
    return dict(rho=r, mean=mx, ent=ent, c=c, mean_anc=ma, nl_anc=nl_anc, x=x, p=p, a=a)

def rare(W, h, sig, dx=0.01):
    gam = 2*h/sig**2
    n = int(round(W/dx)); x = (np.arange(n)+0.5)*dx
    psi = np.exp(-gam*x); psi /= psi.sum()*dx
    acc = Phi((W-x+h)/sig)-Phi((-x+h)/sig)   # P(0 < x+delta < W)
    a = (psi*acc).sum()*dx
    mx = (psi*x).sum()*dx
    lnq_corr = math.log(1-math.exp(-gam*W))  # ln q = -gam*(G_req-G_min) + lnq_corr
    return dict(acc=a, mean=mx, lnq_corr=lnq_corr)

if __name__ == "__main__":
    ln2 = math.log(2.0)
    sets = {"Tg+14K integral": [4.5, 6.1, 7.9, 10.2, 13.5],
            "0.25 kcal/mol/K": [4.9, 6.2, 7.4, 8.6, 10.3],
            "0.84Tg+22C": [3.9, 5.2, 6.7, 8.6, 11.3]}
    obs_bits = [3.26, 5.95, 8.40, 10.64, 15.71]
    obs_rate = [0.943, 0.918, 0.896, 0.902, 0.873]
    for (h, sig, lab) in [(1.0, math.sqrt(3.0), "h=1, D=3 (Zeldovich)"), (1.0, 1.7, "h=1, sig=1.7"), (0.73, 1.0, "h=0.73, sig=1.0 (Tsuboyama moments)")]:
        gam = 2*h/sig**2
        print("=====", lab, " gamma=2h/sig^2=%.3f per kcal/mol (%.3f bits per kcal/mol)" % (gam, gam/ln2))
        print("rare regime, W=inf: accepted fraction 2(1-Phi(h/sig)) = %.4f ; mean distance to wall 1/gam = %.2f" % (2*(1-Phi(h/sig)), 1/gam))
        for Wm in [20.0, 40.0]:
            dx = 0.05 if Wm <= 20 else 0.1
            for upper in ["absorb", "reject"]:
                zm = detZ(Wm, h, sig, dx, upper)
                rm = rare(Wm, h, sig)
                print("-- W_meso=%g, upper wall %s: Z: rho=%.4f (Eq.7 with D=sig^2: %.4f) mean x pop=%.2f, mean x ancestors=%.2f, nonlethal frac of ancestors' mutations=%.4f, c=%.3f nats | R: acc=%.4f mean=%.2f" % (
                    Wm, upper, zm["rho"], zeld_eq7(Wm, h, sig**2), zm["mean"], zm["mean_anc"], zm["nl_anc"], zm["c"], rm["acc"], rm["mean"]))
                for name, dd in sets.items():
                    outZ = []; outR = []
                    for d in dd:
                        Wt = Wm-d
                        zt = detZ(Wt, h, sig, dx, upper)
                        rt = rare(Wt, h, sig)
                        dDz = (gam*d+zt["c"]-zm["c"])/ln2
                        dDr = (gam*d+rm["lnq_corr"]-rt["lnq_corr"])/ln2
                        outZ.append((zt["rho"]/zm["rho"], zeld_eq7(Wt, h, sig**2)/zeld_eq7(Wm, h, sig**2), dDz, gam*d/ln2))
                        outR.append((rt["acc"]/rm["acc"], dDr))
                    print("   %-18s ddG=%s" % (name, dd))
                    print("     Z rate ratio exact : " + " ".join("%.3f" % o[0] for o in outZ))
                    print("     Z rate ratio Eq.7  : " + " ".join("%.3f" % o[1] for o in outZ))
                    print("     Z excess bits      : " + " ".join("%.2f" % o[2] for o in outZ) + "   (gamma*ddG: " + " ".join("%.2f" % o[3] for o in outZ) + ")")
                    print("     R rate ratio       : " + " ".join("%.4f" % o[0] for o in outR))
                    print("     R excess bits      : " + " ".join("%.2f" % o[1] for o in outR))
    print("observed bits:", obs_bits)
    print("observed tree length ratio:", obs_rate)
