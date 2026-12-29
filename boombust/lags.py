"""Two species under serial dilution with lags that grow in proportion to the time starved, for any D > 1 (SI S7). Booms need not run to completion, so the
calculation extends to the chemostat, D -> 1. T = ln D / delta. Lags: arrays n x 2, after starvation for the first and for the second nutrient, reached after a starvation of length sat."""
import ctypes, sys
import numpy as np
from .clib import load
from . import two_species as ts
_f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"); _i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"); _d, _n = ctypes.c_double, ctypes.c_int
L = load("lag_cycle", ["-ffast-math"] + ([] if sys.platform == "darwin" else ["-fopenmp"])); L.invade_lag.argtypes = [_n] + [_f] * 12 + [_d, _d, _d, _n, _d, _f, _n, _i, _f]; L.invade_lag.restype = None

def invasion(R, I, C, N, lagR, lagI, D, delta, sat, frac=0.1):
    """does the monoculture of R exist, and does I grow by more than ln D per cycle in it (growth minus ln D)? A species counts as starved while it grows below the fraction frac of its maximal rate"""
    s = np.ascontiguousarray((1 - ts._grid(D))[::-1]); n = len(C); ex, M, q = np.zeros(n, np.int32), np.zeros(n), np.ascontiguousarray
    L.invade_lag(n, *(q(R[k]) for k in ("g", "kc", "kn", "Yc", "Yn")), *(q(I[k]) for k in ("g", "kc", "kn")), q(C), q(N), q(lagR), q(lagI), D, np.log(D) / delta, sat, 0, frac, s, len(s), ex, M); return ex.astype(bool), M

def founder_control(A, B, C, N, lagA, lagB, D, delta, sat):
    """both monocultures exist and neither species can invade the other; the second invasion is computed only where the first fails"""
    e, m = invasion(A, B, C, N, lagA, lagB, D, delta, sat); w = e & (m < 0); out = np.zeros(len(C), bool); s = lambda X: {k: v[w] for k, v in X.items()}
    if w.any(): e, m = invasion(s(B), s(A), C[w], N[w], lagB[w], lagA[w], D, delta, sat); out[w] = e & (m < 0)
    return out

def percent_of_pairs(A, B, C, N, lagA, lagB, D, delta, sat):
    """percentage of pairs with founder control in at least one medium. A, B: dicts of arrays, one entry for each pair; C, N: media; lags: pairs x 2. D = 0: chemostat with dilution rate delta"""
    n, m = len(A["g"]), len(C); e = lambda X: {k: np.repeat(v, m) for k, v in X.items()}; A, B, C, N = e(A), e(B), np.tile(C, n), np.tile(N, n)
    if D <= 1: r = lambda X: {**X, "g": X["g"] / delta}; (e0, m0), (e1, m1) = ts.invasion_chemostat(r(A), r(B), C, N), ts.invasion_chemostat(r(B), r(A), C, N); x = e0 & e1 & (m0 < 0) & (m1 < 0)
    else: x = founder_control(A, B, C, N, np.repeat(lagA, m, 0), np.repeat(lagB, m, 0), D, delta, sat)
    return 100 * float(x.reshape(n, m).any(1).mean())
