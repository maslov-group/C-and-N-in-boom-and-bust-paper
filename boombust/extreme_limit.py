"""The limit of rich media and strong dilution (Section 3.3, SI S4): every species grows at its maximal rate until one of its nutrients is gone.
Specialists: g, Yc, Yn are K x M arrays (rows: carbon sources, columns: nitrogen sources). C[K], N[M]: concentrations in the fresh medium."""
import numpy as np
from scipy.optimize import brentq

def community(C, N, g, Yc, Yn):
    """the one community of specialists that a medium supports, found by one pass through the species from the fastest to the slowest.
    Returns densities, limiting nutrients (1 carbon, 2 nitrogen, 0 absent) and what is left of the nutrients"""
    K, M = g.shape; B = np.zeros((K, M)); lim = np.zeros((K, M), int); c, n = np.array(C, float), np.array(N, float); c_gone, n_gone = np.zeros(K, bool), np.zeros(M, bool)
    for s in np.argsort(-g, axis=None):
        i, j = divmod(s, M)
        if c_gone[i] or n_gone[j]: continue
        bc, bn = Yc[i, j] * c[i], Yn[i, j] * n[j]
        if bc < bn: B[i, j] = bc; lim[i, j] = 1; n[j] -= bc / Yn[i, j]; c[i] = 0; c_gone[i] = True
        else: B[i, j] = bn; lim[i, j] = 2; c[i] -= bn / Yc[i, j]; n[j] = 0; n_gone[j] = True
    return B, lim, c, n

def generalist(S, g, Y):
    """generalists: the fastest species alone. S[2, K], g[n], Y[2, n]"""
    b = np.zeros(len(g)); a = int(np.argmax(g)); b[a] = min(Y[0, a] * S[0].sum(), Y[1, a] * S[1].sum()); return b

def all_communities(g):
    """the leaves of the decision tree: all communities that resist invasion, as arrays of limiting nutrients; binom(K+M, K) of them"""
    K, M = g.shape; order = np.argsort(-g, axis=None); out = []
    def go(pos, c_gone, n_gone, lim):
        while pos < order.size:
            i, j = divmod(order[pos], M)
            if not c_gone[i] and not n_gone[j]: break
            pos += 1
        if pos >= order.size: out.append(lim.copy()); return
        lim[i, j] = 1; c_gone[i] = True; go(pos + 1, c_gone, n_gone, lim); c_gone[i] = False
        lim[i, j] = 2; n_gone[j] = True; go(pos + 1, c_gone, n_gone, lim); n_gone[j] = False; lim[i, j] = 0
    go(0, np.zeros(K, bool), np.zeros(M, bool), np.zeros((K, M), int)); return out

def share_of_media(lim, Yc, Yn):
    """share of random media (uniform on the simplex) in which the community lim is found"""
    K, M = lim.shape; cols = []; gone = np.zeros(K + M, bool)
    for i, j in zip(*np.nonzero(lim)):
        v = np.zeros(K + M); v[i], v[K + j] = 1 / Yc[i, j], 1 / Yn[i, j]; cols.append(v / v.sum()); gone[i if lim[i, j] == 1 else K + j] = True
    cols += [np.eye(K + M)[x] for x in np.where(~gone)[0]]; return abs(np.linalg.det(np.array(cols)))

def medium(lim, B, leftover, Yc, Yn):
    """medium design, Eq. S9 (balance) read from right to left: densities B of the species of lim and leftovers [K + M] of the unexhausted nutrients -> C, N"""
    K = lim.shape[0]; B = np.where(lim > 0, B, 0); return (B / Yc).sum(1) + leftover[:K], (B / Yn).sum(0) + leftover[K:]

@np.errstate(over="ignore")                  # the bracket of the root search may overflow, which does no harm
def growth_cycle(B, c, n, g, Yc, Yn):
    """one growth cycle of the limit, exactly from one depletion event to the next"""
    K, M = g.shape; B, c, n = B.astype(float).copy(), c.astype(float).copy(), n.astype(float).copy(); c0, n0 = c.copy(), n.copy(); t = 0.0; events = []
    while True:
        on = (B > 0) & (c > 0)[:, None] & (n > 0)[None, :]
        if not on.any(): return B, c, n, events
        best, who = np.inf, None
        for q in range(K + M):
            use = on[q] if q < K else on[:, q - K]
            if not use.any(): continue
            b, y, r, left = (B[q][use], Yc[q][use], g[q][use], c[q]) if q < K else (B[:, q - K][use], Yn[:, q - K][use], g[:, q - K][use], n[q - K])
            f = lambda x: left - np.sum(b / y * np.expm1(r * x)); hi = 1.0
            while f(hi) > 0: hi *= 2
            x = brentq(f, 0, hi, xtol=1e-15, rtol=1e-15, maxiter=500)
            if x < best: best, who = x, q
        dB = np.where(on, B * np.expm1(g * best), 0.0); B += dB; c -= (dB / Yc).sum(1); n -= (dB / Yn).sum(0); t += best; events.append((t, who))
        if who < K: c[who] = 0.0
        else: n[who - K] = 0.0
        c[c < 1e-14 * (1 + c0)] = 0.0; n[n < 1e-14 * (1 + n0)] = 0.0
