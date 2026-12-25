"""Two species that compete for one carbon and one nitrogen source: the invasion condition of Eqs. 5 and 6, the critical dilution factor, and the
exact share of random media with founder control (SI S1 and S3)."""
import ctypes
import numpy as np
from scipy.special import lambertw
from .clib import load
from .community import K0, G0

L = load("two_species", [])
_f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"); _i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
L.invade.argtypes = [ctypes.c_int] + [_f] * 10 + [ctypes.c_double, ctypes.c_double, ctypes.c_int, _f, ctypes.c_int, _i, _f]; L.invade.restype = None

# ---------------------------------------------------------------- formulas
def scarcity(X, D):
    """Eq. 6: share of the resident's generations during which the invader is short of the nutrient; X: its concentration in the fresh medium / k_inv"""
    return (1 + np.log1p((1 - 1 / D) * X) / np.log(D)) / (1 + X)

def ln_critical_D(dg, dk, X):
    """ln D_crit from Eq. S3 (dg = Delta g/g_inv, dk = Delta k/k_inv); inf: the invader fails at every D; nan: it succeeds at every D"""
    dg, X = np.broadcast_arrays(np.asarray(dg, float), np.asarray(X, float)); slope = (1 + X) * dg / dk - 1
    f = lambda lnD: lnD * slope - np.log1p(X * -np.expm1(-lnD)); lo, hi = np.full(dg.shape, -12.0), np.full(dg.shape, 6.0)      # bisection in log10 of ln D
    for _ in range(70): mid = (lo + hi) / 2; up = f(10 ** mid) > 0; hi = np.where(up, mid, hi); lo = np.where(up, lo, mid)
    return np.where(dg >= dk, np.nan, np.where(slope <= 0, np.inf, 10 ** ((lo + hi) / 2)))

def effective_D(q):
    """Eq. 7: regular dilution factor that corresponds to a sequence of booms in which the community grows by q[j] e-foldings"""
    A = np.mean(q) / np.mean(-np.expm1(-np.asarray(q))); return float(np.exp((A + lambertw(-A * np.exp(-A))).real))

# ---------------------------------------------------------------- random pairs
def random_pairs(n, seed=20261223, sg=0.3, sk=2.0, sY=0.57):
    """n random pairs, each with one random medium; u: share of carbon in the supply"""
    r = np.random.default_rng(seed); out = []
    for _ in range(2):
        z = r.standard_normal((5, n)); v = dict(g=G0 * np.exp(sg * z[0]), kc=K0 * np.exp(sk * z[1]), kn=K0 * np.exp(sk * z[2]), Yc=0.436 * np.exp(sY * z[3]), Yn=0.436 * np.exp(sY * z[4]))
        out.append({q: np.ascontiguousarray(w) for q, w in v.items()})
    return out[0], out[1], r.uniform(0, 1, n)

_S0 = np.unique(np.concatenate([[0.0], np.geomspace(1e-12, 1e-2, 140), np.linspace(1e-2, 1, 120)]))
def _grid(D):
    v = np.linspace(0, 1, 401); return np.ascontiguousarray(np.unique(np.concatenate([_S0, (1 - D ** (-v)) / (1 - 1 / D)])))

def invasion(R, I, C, N, D, T=None, contested_only=False):
    """resident R, rare invader I: does the monoculture of R exist, and the growth exponent of I per cycle minus ln D. T = ln D / delta by default"""
    n = len(C); ex = np.zeros(n, np.int32); mg = np.zeros(n); S = _grid(D)
    L.invade(n, R["g"], R["kc"], R["kn"], R["Yc"], R["Yn"], I["g"], I["kc"], I["kn"], C, N, float(D), float(T or np.log(D)), int(contested_only), S, len(S), ex, mg)
    return ex.astype(bool), mg

def invasion_chemostat(R, I, C, N, contested_only=False):
    """the same for a chemostat: does the monoculture of R exist, and the growth rate of I in it minus the dilution rate"""
    Rc, Rn = R["kc"] / (R["g"] - 1), R["kn"] / (R["g"] - 1)               # R* of the resident for the two nutrients
    if contested_only:                                                    # as if only the nutrient that the resident exhausts mattered
        lc = R["Yc"] * C <= R["Yn"] * N; return np.where(lc, C > Rc, N > Rn) & (R["g"] > 1), I["g"] * np.where(lc, Rc / (I["kc"] + Rc), Rn / (I["kn"] + Rn)) - 1
    Bc, Bn = R["Yc"] * (C - Rc), R["Yn"] * (N - Rn); B = np.minimum(Bc, Bn); lc = Bc <= Bn
    c = np.maximum(np.where(lc, Rc, C - B / R["Yc"]), 0); n = np.maximum(np.where(lc, N - B / R["Yn"], Rn), 0)
    return (C > Rc) & (N > Rn) & (R["g"] > 1), I["g"] * np.minimum(c / (I["kc"] + c), n / (I["kn"] + n)) - 1

def founder_control(A, B, u, C, D, **kw):
    """for each pair: do both monocultures exist in the medium with an average concentration C (in units of k0), with neither species able to invade the other?
    D = 0: chemostat"""
    c, n = np.ascontiguousarray(2 * C * K0 * u), np.ascontiguousarray(2 * C * K0 * (1 - u)); f = (lambda R, I: invasion_chemostat(R, I, c, n, **kw)) if D <= 1 else (lambda R, I: invasion(R, I, c, n, D, **kw))
    (e0, m0), (e1, m1) = f(A, B), f(B, A); return e0 & e1 & (m0 < 0) & (m1 < 0)
