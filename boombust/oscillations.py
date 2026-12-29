"""Communities that do not settle: oscillations and slow drift (SI S8). Generalists with K = 3 at C = 300 k0, one random pool in one random medium per sample.

rule "independent": the K half-saturation constants of a species for the sources of an element are drawn independently (spread 2.0);
rule "correlated":  those of the paper (Eq. 4), which differ little within a species.
A community is followed from equal densities for 1500/delta. If it has not settled, it is followed for another 600/delta: if the logarithm of the density
of a species that reaches 1% of the biomass turns at least four times without fading, the community oscillates; otherwise it drifts slowly. Candidates
are confirmed in a longer and more accurate run (accurate=True)."""
import ctypes
import numpy as np
from . import community as cm

K, C, _RULE = 3, 300.0, {"independent": 1, "correlated": 2}

def pool(rule, m):
    r = np.random.default_rng([1221, _RULE[rule], K, m]); n = K * K; g = cm.G0 * np.exp(0.3 * r.standard_normal(n)); Y = 0.436 * np.exp(0.57 * r.standard_normal((2, n)))
    sb, sw = (np.sqrt(3.75), 0.5) if rule == "correlated" else (0.0, 2.0)
    k = K * cm.K0 * np.exp(sb * r.standard_normal((2, n, 1)) + sw * r.standard_normal((2, n, K))); x = r.exponential(size=2 * K)
    return tuple(np.ascontiguousarray(v) for v in (g, Y, k, (x / x.sum() * 2 * K).reshape(2, K) * cm.K0 * C))

def turning_points(x, swing):
    """number of turning points of the series x that are separated by changes larger than swing"""
    count, low, high, direction = 0, x[0], x[0], 0
    for v in x:
        if direction >= 0: high = max(high, v)
        if direction <= 0: low = min(low, v)
        if direction >= 0 and v < high - swing: count += 1; direction = -1; low = v
        elif direction <= 0 and v > low + swing: count += 1; direction = 1; high = v
    return count

def behavior(rule, D, m, accurate=False):
    """"settled", "oscillates", "fades" (an oscillation that dies out), "drifts" or "failed" for sample m; D = 0: chemostat"""
    P = pool(rule, m); n = K * K; long, watch = (8000.0, 2000.0) if accurate else (1500.0, 600.0)
    t, y, state = _settle(P, D, np.ones(n), long, accurate)
    if t != -1: return "settled" if t > 0 else "failed"
    out = _watch(P, D, state, watch, accurate); big = np.where((out / out.sum(1, keepdims=True)).max(0) > 1e-2)[0]; X = np.log(out[:, big]); h = len(X) // 2
    a1, a2 = [float(np.ptp(X[s], axis=0).max()) for s in (slice(0, h), slice(h, None))]; turns = max(turning_points(x, min(0.02, 0.3 * a1)) for x in X.T)
    return "drifts" if turns < 4 or a1 < 0.005 else "oscillates" if a2 > 0.7 * a1 else "fades"

def _call(P, D, state, tol, window, tmax, accurate, nout=0):
    g, Y, k, S = P; n = len(g); d = ctypes.c_double; p = cm._p; out = np.zeros((max(nout, 1), n)); lag = np.zeros((2, n))
    if D <= 1:
        cm.L.set_atol(d(1e-7)); t = cm.L.chemostat_settle(2, K, n, p(g), p(Y), p(k), p(S), d(1e-9), d(3e-4 if accurate else 1e-3), d(tol), d(window), d(tmax), p(state))
    else:
        cm.L.set_atol(d(1e-7 if accurate else 3e-4))
        t = cm.L.dilution_settle(2, K, n, p(g), p(Y), p(k), p(S), p(lag), d(D), d(2.4), d(0.1), d(3e-4 if accurate else 3e-3), d(tol), d(window), d(tmax), p(state), nout, p(out))
    return t, out

def _settle(P, D, y0, tmax, accurate):
    state = np.concatenate([y0, P[3].ravel()]).astype(float); t, _ = _call(P, D, state, 1e-4 if accurate else 1e-3, 20.0, tmax, accurate); return t, state[:len(y0)], state

def _watch(P, D, state, time, accurate):
    if D > 1: return _call(P, D, state, 0.0, 20.0, 0.0, accurate, int(time / np.log(D)))[1]
    out = []
    for _ in range(int(time / 0.5)): _call(P, D, state, 0.0, 0.5, 0.5, accurate); out.append(state[:K * K].copy())      # the chemostat, every 0.5/delta
    return np.array(out)
