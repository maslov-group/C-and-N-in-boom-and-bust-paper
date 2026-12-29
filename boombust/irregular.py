"""Irregular booms and busts (Section 3.5 and SI S6): separate events of random strength in random order.

After every event the next one is a boom with probability 1/(1+b), otherwise a bust (b: busts per boom). A bust divides everything in the culture by a factor whose
logarithm, the bust strength, is exponentially distributed with mean l. A boom adds nutrients; its size is log-normal, and s is the standard deviation of its logarithm.
Every boom runs until its nutrients are used up. Without death and lags the time to the next event then has no effect, so only the strengths and the order are drawn.

For every boom: q, the growth of total biomass in e-foldings, and x, the total amount of nutrient in cells and medium after the boom (Eqs. S11 and S12)."""
import ctypes
import numpy as np
from .clib import load
from . import two_species as ts
from .community import K0
from . import community as cm

_f4 = np.ctypeslib.ndpointer(np.float32, flags="C_CONTIGUOUS"); _f8 = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"); _i4 = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"); _i = ctypes.c_int; _d = ctypes.c_double
T = load("irregular_two_species", ["-ffast-math"]); T.exponents.argtypes = [_i] + [_f4] * 10 + [_i, _f4, _i, _f4, _f4, _f4]; T.exponents.restype = None
Z = load("irregular_ratios", []); Z.exponents.argtypes = [_i] + [_f8] * 10 + [_i, _i4, _f8, _f8, _i, _f8]; Z.exponents.restype = None
M = load("irregular_communities", ["-ffast-math", "-fno-finite-math-only"]); M.noise_settle.restype = _d
BOOM, BUST = 0, 1
f4 = lambda v: np.ascontiguousarray(v, np.float32)
_p = lambda a: a.ctypes.data_as(ctypes.POINTER(_d))

# ---------------------------------------------------------------- the events
def events(r, booms, b, l, s):
    """list of (BOOM, size with mean 1) and (BUST, dilution factor), up to the given number of booms; r: random generator"""
    ev, n = [], 0
    while n < booms:
        if r.random() < 1 / (1 + b): ev.append((BOOM, np.exp(s * r.standard_normal() - s * s / 2))); n += 1
        else: ev.append((BUST, np.exp(r.exponential(l))))
    return ev

def growth(ev, skip=0):
    """q, x and the size of every boom after the first `skip`"""
    X, q, x, a = 0.0, [], [], []
    for kind, v in ev:
        if kind == BUST: X /= v
        else: before = X; X += v; q.append(np.log(X / before) if before > 0 else 50.0); x.append(X); a.append(v)
    return tuple(np.array(z)[skip:] for z in (q, x, a))

def equivalent(q, a):
    """regular dilution that acts like the sequence: D_eff of Eq. 7 and the richness C = (geometric mean boom, weighted by growth) / (1 - 1/D_eff)"""
    D = ts.effective_D(q); return D, float(np.exp((q * np.log(a)).sum() / q.sum()) / (1 - 1 / D))

def average(q, a): D = np.exp(q.mean()); return float(D), float(a.mean() / (1 - 1 / D))      # regular dilution with the average growth per boom

# ---------------------------------------------------------------- two species, one C:N ratio: exact, no simulation of the competition
_V = np.unique(np.concatenate([np.geomspace(1e-6, .05, 40), np.linspace(.05, 1, 30), np.linspace(1, 6, 40), np.linspace(6, 25, 30)]))      # e-foldings that remain in a boom
_VM = np.sqrt(_V[1:] * _V[:-1]); _DV = np.diff(np.concatenate([[0], _V]))[1:]
def _weights(q, x):
    """how much growth, over all booms, takes place at each number of remaining e-foldings and each x (the medium depends on nothing else)"""
    lx = np.log(x); lo, hi = lx.min() - 1e-9, lx.max() + 1e-9; nx = int(min(24, max(2, np.ceil((hi - lo) / .25) + 1))); G = np.linspace(lo, hi, nx); W = np.zeros((nx, len(_VM))); p = (lx - lo) / (hi - lo) * (nx - 1); i = np.minimum(p.astype(int), nx - 2); f = p - i
    for j in range(len(q)): c = np.clip(q[j] - _V[:-1], 0, _DV); W[i[j]] += (1 - f[j]) * c; W[i[j] + 1] += f[j] * c
    return np.exp(G), W / q.sum()

def _advantage(R, I, u, X, W):
    """growth exponent of the rare species I minus that of the resident R, per e-folding of the resident"""
    o = np.zeros(len(u), np.float32); T.exponents(len(u), *(f4(R[k]) for k in ("g", "kc", "kn", "Yc", "Yn")), *(f4(I[k]) for k in ("g", "kc", "kn")), f4(2 * K0 * u), f4(2 * K0 * (1 - u)), len(X), f4(X), len(_VM), f4(np.exp(-_VM)), f4(W), o); return o

def founder_control(pairs, q, x):
    """share of the pairs in which neither species can invade the other; x in units of k0"""
    A, B, u = pairs; X, W = _weights(q, x); return float(((_advantage(A, B, u, X, W) < 0) & (_advantage(B, A, u, X, W) < 0)).mean())

def founder_control_regular(pairs, D, C): return founder_control(pairs, np.full(2, np.log(D)), np.array([C, C * 1.0000001]))

def random_ratios(pairs, ev, C, sd, seed, skip=40):
    """as founder_control, but the logarithm of the C:N ratio of each boom has the standard deviation sd; returns the shares with founder control and with coexistence"""
    A, B, u = pairs; n = len(u); ty = np.array([e[0] for e in ev], np.int32); v = np.array([e[1] for e in ev], float); z = np.random.default_rng(seed).standard_normal(len(ev)) * sd / 2
    vc, vn = np.where(ty == BOOM, v * C * np.exp(z), v), np.where(ty == BOOM, v * C * np.exp(-z), v); m = []
    for R, I in ((A, B), (B, A)): o = np.zeros(n); Z.exponents(n, *(R[k] for k in ("g", "kc", "kn", "Yc", "Yn")), *(I[k] for k in ("g", "kc", "kn")), 2 * K0 * u, 2 * K0 * (1 - u), len(ev), ty, vc, vn, skip, o); m.append(o)
    return float(((m[0] < 0) & (m[1] < 0)).mean()), float(((m[0] > 0) & (m[1] > 0)).mean())

# ---------------------------------------------------------------- communities: the sequence repeats until the community settles
def repeated_sequence(seed, P):
    """environment number `seed` with P booms that repeat: F[j], the product of all busts between booms j-1 and j; A[j], the size of boom j; q[j]"""
    r = np.random.default_rng([99, seed]); b, l, s = np.exp(r.uniform(np.log(.3), np.log(3))), np.exp(r.uniform(np.log(.03), np.log(3))), r.uniform(.7, 1.3)
    r = np.random.default_rng([77, seed]); F, A, q = np.ones(P), np.empty(P), np.empty(P); j = 0; X = 0.0
    while j < P:
        if r.random() < 1 / (1 + b): A[j] = np.exp(s * r.standard_normal() - s * s / 2); j += 1
        else: F[j] *= np.exp(r.exponential(l))
    for rep in range(200):
        for j in range(P): before = X / F[j]; X = before + A[j]; q[j] = np.log(X / before) if before > 0 else 50
    return F, A, q

def settle(pool, F, A, y0, accurate, tmin, tmax, longest_boom=20.0):
    """follows a community until its densities no longer change from one repeat to the next; times in units of 1/delta. Returns the number of repeats (-1: not settled),
    the densities and the average composition after a boom"""
    g, Y, k, S = pool; n = len(g); y = np.concatenate([y0, 0 * S.ravel()]).astype(float); e, mean = np.zeros(n), np.zeros(n); Q = np.log(F).sum(); tb = np.full(len(F), longest_boom); M.set_atol(_d(1e-7 if accurate else 3e-4))
    t = M.noise_settle(2, S.shape[1], n, _p(g), _p(Y), _p(k), _p(np.ascontiguousarray(S)), len(F), _p(F), _p(A), _p(tb), _d(3e-6 if accurate else 3e-3), _d((1e-4 if accurate else 1e-3) * max(Q / 20, 1)),
                       max(1, int(np.ceil(tmin / Q))), int(np.ceil(tmax / Q)), _p(y), _p(e), _p(mean)); return t, y[:n].copy(), mean

def stable_states(pool, F, A, starts):
    """number of distinct states reached from the inocula, as community.stable_states: candidates are rerun with higher accuracy and then followed ten times longer.
    Returns the number of states and the number of inocula from which the community did not settle"""
    first, used, unsettled = [], [], 0; new = lambda y, old: all(cm.distance(y, z) > cm.SAME for z in old)
    for y0 in starts:
        t, y, mean = settle(pool, F, A, y0, False, 40, 1500)
        if t <= 0: unsettled += 1
        elif new(mean, first): first.append(mean); used.append(y0)
    for tmin, tmax in ((400, 40000), (4000, 80000)):
        if len(first) < 2: break
        states, ends = [], []
        for y0 in used:
            t, y, mean = settle(pool, F, A, y0, True, tmin, tmax)
            if t > 0 and new(mean, states): states.append(mean); ends.append(y)
        first, used = states, ends
    return len(first), unsettled
