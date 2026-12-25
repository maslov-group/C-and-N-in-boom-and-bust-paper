"""The two species F (fast, better carbon competitor) and S (slow, better nitrogen competitor) of Figure 1. Units: 1/g_S for time, k = k_F^(n) for
concentrations. Transfers are made after each boom has run to completion. x denotes log10 of the N:C ratio of the medium."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

KC, KN = np.array([0.1, 1.0]), np.array([1.0, 0.1])      # half-saturation constants of F and S
YC, YN = np.array([0.2, 1.0]), np.array([1.0, 0.2])      # yields
RHO = YC / YN                                            # nitrogen consumed per unit of carbon: 0.2 and 5
DG = 0.1                                                 # Delta g / g_F
F, S = 0, 1

def rates(dg=DG): return np.array([1 / (1 - dg), 1.0])
def mu(c, n, g): return g * np.minimum(c / (KC + c), n / (KN + n))
def mu_one(j, c, n, g): return g[j] * np.minimum(c / (KC[j] + c), n / (KN[j] + n))

def exponent(res, D, C, N, g, npts=6000):
    """growth exponent of the other species over one cycle of the periodic monoculture of res"""
    inv = 1 - res; X = N if N < RHO[res] * C else C                    # the nutrient that the resident exhausts
    s = np.unique(np.concatenate([np.logspace(-9, 0, npts // 2), np.linspace(0, 1, npts // 2)]))[1:] * X * (1 - 1 / D)
    c, n = ((C - N / RHO[res]) + s / RHO[res], s) if X == N and N < RHO[res] * C else (s, (N - RHO[res] * C) + RHO[res] * s)
    ratio = mu_one(inv, c, n, g) / mu_one(res, c, n, g); u = -np.log(X - s)
    return np.trapezoid(ratio, u) + ratio[0] * (np.log(X) - np.log(X - s[0]))

def window(D, C, dg=DG, scan=np.linspace(-3.5, 1.6, 120)):
    """signed width of the window of media (decades of N:C; positive: founder control, negative: coexistence) and its two edges:
    x1, where F starts to invade S, and x2, where S stops invading F"""
    g = rates(dg); lnD = np.log(D); f1 = lambda x: exponent(S, D, C, C * 10 ** x, g) - lnD; f2 = lambda x: exponent(F, D, C, C * 10 ** x, g) - lnD
    d1, d2 = np.array([f1(x) for x in scan]), np.array([f2(x) for x in scan]); i1, i2 = np.where((d1[:-1] < 0) & (d1[1:] > 0))[0], np.where((d2[:-1] > 0) & (d2[1:] < 0))[0]
    if len(i1) == 0 or len(i2) == 0: return np.nan, np.nan, np.nan
    x1, x2 = brentq(f1, scan[i1[0]], scan[i1[0] + 1], xtol=1e-6), brentq(f2, scan[i2[0]], scan[i2[0] + 1], xtol=1e-6); xm = (x1 + x2) / 2; w = abs(x2 - x1)
    return (-w if f1(xm) > 0 or f2(xm) > 0 else w), x1, x2

def critical_D(C, dg=DG):
    """D at which F starts to invade S in the medium N = rho_F C, full model"""
    g = rates(dg); return np.exp(brentq(lambda L: exponent(S, np.exp(L), C, RHO[F] * C, g) - L, np.log(1.0005), np.log(1e4), xtol=1e-10))

def boom(D, C, N, npts=40000, smin=1e-8):
    """growth rates of S and of a rare F during one boom of the nitrogen-limited monoculture of S"""
    g = rates(); s0 = N * (1 - 1 / D); s = np.unique(np.concatenate([np.geomspace(smin, s0, npts // 2), np.linspace(smin, s0, npts // 2)]))[::-1]; c = (C - N / RHO[S]) + s / RHO[S]
    muS, muF = mu_one(S, c, s, g), mu_one(F, c, s, g); dt = 1 / (muS * (N - s)); t = np.concatenate([[0], np.cumsum(0.5 * (dt[1:] + dt[:-1]) * -np.diff(s))]); d = muF - muS
    return dict(t=t, muS=muS, muF=muF, gain=np.trapezoid(d, t), red=np.trapezoid(np.clip(d, 0, None), t), blue=np.trapezoid(np.clip(-d, 0, None), t))

# ---------------------------------------------------------------- both species together
def grow(lnB, c, n, g):
    """one boom from biomasses exp(lnB) and nutrients c, n until growth stops"""
    def rhs(t, y): B = np.exp(y[:2]); m = mu(max(y[2], 0.0), max(y[3], 0.0), g); return [m[0], m[1], -np.sum(m * B / YC), -np.sum(m * B / YN)]
    def done(t, y): return np.max(mu(max(y[2], 0.0), max(y[3], 0.0), g)) - 1e-9
    done.terminal = True; done.direction = -1
    y = solve_ivp(rhs, (0, 5000.0), [lnB[0], lnB[1], c, n], method="LSODA", rtol=1e-10, atol=1e-13, events=done).y[:, -1]; return y[:2], max(y[2], 0.0), max(y[3], 0.0)

def advantage(f, D, C, N, g, start=None, tol=1e-9, itmax=60):
    """growth advantage of F over S per e-folding of the community when the share of F is held at f from cycle to cycle, and the periodic state"""
    x = np.array(start if start is not None else [C / 5, 0.0, 0.0]); lf = np.log([f, 1 - f])
    for it in range(itmax):
        B, cl, nl = x; b, c1, n1 = grow(np.log(B) + lf, cl / D + C * (1 - 1 / D), nl / D + N * (1 - 1 / D), g); m = np.array([np.exp(b).sum() / D, c1, n1])
        s = ((b[0] - lf[0]) - (b[1] - lf[1])) / np.log(D); new = (D * m - x) / (D - 1) if it >= 1 else m; new = np.array([max(new[0], 1e-6), max(new[1], 0.0), max(new[2], 0.0)])
        if np.max(np.abs(new - x) / (np.abs(x) + 1e-6)) < tol and it >= 2: return s, new
        x = new
    return s, x

def mixed_state(D, C, x, g):
    """share of F at which both species multiply equally over a cycle; nan if there is none"""
    h = lambda f: advantage(f, D, C, C * 10 ** x, g)[0]; return np.nan if h(1e-6) * h(1 - 1e-6) >= 0 else brentq(h, 1e-6, 1 - 1e-6, xtol=1e-5)

def path(D, C, N, g, f0, state, stop=(2e-3, 1 - 2e-3), settle=False, maxcyc=40000):
    """share of F and its rate of change per e-folding along a simulated trajectory that starts at the share f0"""
    B, cl, nl = state; lnB = np.log(B) + np.log([f0, 1 - f0]); c, n = cl / D + C * (1 - 1 / D), nl / D + N * (1 - 1 / D); shares, speeds, lnD = [], [], np.log(D)
    for k in range(maxcyc):
        z0 = lnB[0] - lnB[1]; b, c1, n1 = grow(lnB, c, n, g); z1 = b[0] - b[1]; a, e = 1 / (1 + np.exp(-z0)), 1 / (1 + np.exp(-z1)); shares.append((a + e) / 2); speeds.append((e - a) / lnD)
        lnB = b - lnD; c, n = c1 / D + C * (1 - 1 / D), n1 / D + N * (1 - 1 / D)
        if e < stop[0] or e > stop[1] or (settle and abs(z1 - z0) < 1e-7 * lnD and k > 50): break
    return np.array(shares), np.array(speeds)
