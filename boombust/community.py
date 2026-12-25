"""Random pools of species in random media, and the count of media with two or more stable states (Section 2.3 and SI S3 of the paper).

A sample is one random pool in one random medium. Sample number m fixes the pool, the shares of the nutrients, the inocula and the lags, so
the same m at another dilution factor D or another richness C is the same pool in the same relative medium.

Kinds of pools: "spec"  K*K specialists, one per pair of a carbon and a nitrogen source
                "gen"   K*K generalists that use all sources (Eq. 4)
                "two"   two species that share one carbon and one nitrogen source (K = 1)
Units: time 1/delta (delta: dilution rate); concentrations such that the median half-saturation constant is K0. C is given in units of K0.
D = 0 stands for the chemostat."""
import ctypes, itertools
import numpy as np
from .clib import load

L = load("community", ["-ffast-math", "-fno-finite-math-only"])
L.chemostat_settle.restype = L.dilution_settle.restype = ctypes.c_double
_d = ctypes.c_double
def _p(a): return a.ctypes.data_as(ctypes.POINTER(_d))

K0 = 9 / 47.5            # median half-saturation constant, (g0 - delta) / 47.5
G0 = 10.0                # median maximal growth rate in units of delta
HOUR = 0.1               # one hour in units of 1/delta, for a median maximal growth rate of one per hour
SEED = 10000000          # added to the sample number in all random seeds
SAME = 0.02              # communities closer than this (Bray-Curtis dissimilarity) are the same state

# ---------------------------------------------------------------- random pools, media, inocula, lags
def pool(kind, K, m, C):
    """maximal growth rates g[n], yields Y[2, n], half-saturation constants k[2, n, K] and medium S[2, K] (first index: carbon, nitrogen)"""
    m = SEED + m
    if kind == "two":
        r = np.random.default_rng([555, m])
        g = G0 * np.exp(0.3 * r.standard_normal(2)); Y = 0.436 * np.exp(0.57 * r.standard_normal((2, 2))); k = K0 * np.exp(2 * r.standard_normal((2, 2, 1)))
        x = r.exponential(size=2); S = (x / x.sum() * 2).reshape(2, 1) * K0
    else:
        r = np.random.default_rng([777, K, m]); n = K * K
        g = G0 * np.exp(0.3 * r.standard_normal(n)); Y = 0.436 * np.exp(0.57 * r.standard_normal((2, n)))
        z_species, z_source = r.standard_normal((2, n, 1)), r.standard_normal((2, n, K))
        x = r.exponential(size=2 * K); S = (x / x.sum() * 2 * K).reshape(2, K) * K0
        if kind == "gen": k = K * K0 * np.exp(np.sqrt(4 - 0.25) * z_species + 0.5 * z_source)
        elif kind == "spec":
            k = np.full((2, n, K), 1e14)                              # a source that is not used
            for a in range(n):
                i, j = divmod(a, K); k[0, a, i] = K0 * np.exp(2 * z_species[0, a, 0]); k[1, a, j] = K0 * np.exp(2 * z_species[1, a, 0])
        else: raise ValueError(kind)
    return tuple(np.ascontiguousarray(v) for v in (g, Y, k, S * C))

def inocula(n, m, nrandom=30):
    """all species equal; each species 1000 times more abundant than the others; nrandom with densities log-uniform over six decades"""
    r = np.random.default_rng([4242, n, SEED + m])
    return [np.ones(n)] + [np.where(np.arange(n) == i, 1.0, 1e-3) for i in range(n)] + [10.0 ** r.uniform(-6, 0, n) for _ in range(nrandom)]

def lags(n, m, setting):
    """full lags [element, species] after 24 hours of starvation: 1 h after carbon and 3 h after nitrogen (SI S5)
    setting: "none"; "same" for all species; or the spread s: multiplied by exp(s z) for each species and element"""
    if setting == "none": return np.zeros((2, n))
    mean = np.array([[1.0], [3.0]]) * HOUR
    if setting == "same": return np.ascontiguousarray(mean * np.ones((2, n)))
    return np.ascontiguousarray(mean * np.exp(float(setting) * np.random.default_rng([991, n, SEED + m]).standard_normal((2, n))))

# ---------------------------------------------------------------- one community
def run(P, D, y0, lag=None, accurate=False, tmax=None, window=20.0, nout=0):
    """follows a community from the inoculum y0 until it settles. Returns the time at which it settled (-1: not before tmax, -2: failure) and the
    densities; with nout > 0 also the densities after nout further cycles if it has not settled"""
    g, Y, k, S = P; n = len(g); K = S.shape[1]; y = np.concatenate([y0, S.ravel()]).astype(float); lag = np.zeros((2, n)) if lag is None else lag
    tmax = tmax or (8000.0 if accurate else 1500.0); tol = 1e-4 if accurate else 1e-3; out = np.zeros((max(nout, 1), n))
    if D <= 1:
        L.set_atol(_d(1e-7))
        t = L.chemostat_settle(2, K, n, _p(g), _p(Y), _p(k), _p(S), _d(1e-9), _d(3e-4 if accurate else 1e-3), _d(tol), _d(window), _d(tmax), _p(y))
    else:
        L.set_atol(_d(1e-7 if accurate else 3e-4))
        t = L.dilution_settle(2, K, n, _p(g), _p(Y), _p(k), _p(S), _p(lag), _d(D), _d(24 * HOUR), _d(0.1), _d(3e-6 if accurate else 3e-3), _d(tol), _d(window), _d(tmax), _p(y), nout, _p(out))
    return (t, y[:n].copy(), out) if nout else (t, y[:n].copy())

def distance(a, b): return np.abs(a - b).sum() / (a + b).sum()       # Bray-Curtis dissimilarity
def _add(states, y):
    if all(distance(y, q) > SAME for q in states): states.append(y); return True
    return False

def stable_states(P, D, starts, lag=None):
    """the distinct steady states reached from the given inocula, and the number of inocula from which the community did not settle.
    Candidates for a second state are rerun with higher accuracy, and under serial dilution followed on with a settling window ten times longer."""
    first, used, unsettled = [], [], 0
    for y0 in starts:
        t, y = run(P, D, y0, lag)
        if t <= 0: unsettled += 1
        elif _add(first, y): used.append(y0)
    if len(first) < 2: return first, unsettled
    states = []
    for y0 in used:
        t, y = run(P, D, y0, lag, accurate=True)
        if t > 0: _add(states, y)
    if len(states) > 1 and D > 1:
        ends, states = states, []
        for y0 in ends:
            t, y = run(P, D, y0, lag, accurate=True, window=200.0, tmax=80000.0)
            if t > 0: _add(states, y)
    return states, unsettled

def count_sample(kind, K, D, C, m, lag="none", nrandom=30):
    """[sample number, number of stable states found, inocula that did not settle]"""
    P = pool(kind, K, m, C); n = len(P[0]); st, un = stable_states(P, D, inocula(n, m, nrandom), lags(n, m, lag)); return [m, len(st), un]

# ---------------------------------------------------------------- specialists in the chemostat: exact list of stable states
_ASSIGN = {}
def _assignments(K):
    """every way to give each of the 2K nutrients at most one species that it limits, with no species limited by two nutrients"""
    if K not in _ASSIGN:
        users = [[i * K + j for j in range(K)] for i in range(K)] + [[i * K + j for i in range(K)] for j in range(K)]
        _ASSIGN[K] = np.array([c for c in itertools.product(*[[-1] + u for u in users]) if len([a for a in c if a >= 0]) == len(set(a for a in c if a >= 0))], int)
    return _ASSIGN[K]

def exact_chemostat(P, chunk=40000):
    """all stable states of specialists in the chemostat, as in Dubinkina et al. (eLife 2019). Each assignment of limiting nutrients is a linear system
    for the densities and the unexhausted nutrients; it is a state if all of them are positive and no absent species can grow, and a stable one if
    all eigenvalues of the Jacobian are negative"""
    g, Yp, kp, Sp = P; K = Sp.shape[1]; n = K * K; i, j = np.divmod(np.arange(n), K); kk = np.stack([kp[0, np.arange(n), i], kp[1, np.arange(n), j]], 1)
    Rs = kk / (g[:, None] - 1); slope = (g[:, None] - 1) ** 2 / (g[:, None] * kk); Y = Yp.T; S = Sp.ravel(); A_all = _assignments(K)
    R = 2 * K; res = np.stack([np.arange(n) // K, K + np.arange(n) % K], 1); el = (np.arange(R) >= K).astype(int); out = []
    for c0 in range(0, len(A_all), chunk):
        A = A_all[c0:c0 + chunk]; nA = len(A); lim = A >= 0; Aa = np.where(lim, A, 0); M = np.zeros((nA, R, R)); b = np.tile(S, (nA, 1)); M[:, np.arange(R), np.arange(R)] = (~lim).astype(float); ar = np.arange(nA)
        for q in range(R):
            a = Aa[:, q]; ok = lim[:, q]
            for e in (0, 1): M[ar, res[a, e], q] += np.where(ok, 1 / Y[a, e], 0)
            b[:, q] -= np.where(ok, Rs[a, el[q]], 0)
        singular = np.abs(np.linalg.det(M)) < 1e-300; M[singular] = np.eye(R); x = np.linalg.solve(M, b[:, :, None])[:, :, 0]
        conc = np.where(lim, Rs[Aa, el[None, :]], x); B = np.where(lim, x, 0); good = (x > 0).all(1) & ~singular
        present = np.zeros((nA, n), bool); lime = np.zeros((nA, n), int)
        for q in range(R): idx = np.where(lim[:, q])[0]; present[idx, A[idx, q]] = True; lime[idx, A[idx, q]] = el[q]
        okc = conc[:, res[:, 0]] > Rs[None, :, 0]; okn = conc[:, res[:, 1]] > Rs[None, :, 1]; good &= np.where(present, np.where(lime == 0, okn, okc), ~(okc & okn)).all(1)
        for q0 in np.where(good)[0]:
            sp = A[q0][lim[q0]]; ns = len(sp); J = np.zeros((ns + R, ns + R)); J[ns + np.arange(R), ns + np.arange(R)] = -1.0
            for u, q in enumerate(np.where(lim[q0])[0]):
                a = A[q0, q]; d = slope[a, el[q]] * B[q0, q]; J[u, ns + q] = d
                for e in (0, 1): r = res[a, e]; J[ns + r, u] = -1 / Y[a, e]; J[ns + r, ns + q] -= d / Y[a, e]
            if np.linalg.eigvals(J).real.max() < -1e-9: y = np.zeros(n); y[sp] = B[q0][lim[q0]]; out.append(y)
    return out
