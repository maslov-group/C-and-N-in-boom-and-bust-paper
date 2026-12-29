"""Pairs of real phytoplankton species that compete for phosphate and nitrate (SI S7). Traits: Edwards, Klausmeier and Litchman, Ecology 96:2311 (2015).
Units: micromole per liter and day. Biomass is counted in units of phosphorus, so the yields are 1 for phosphorus and 1/(N:P need) for nitrogen."""
import ctypes, csv, itertools
import numpy as np
from .clib import load
from . import two_species as ts
DELTA = 0.1; RATIO = np.geomspace(0.3, 3000, 241)                      # average dilution rate per day; N:P ratios of the medium
_f = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"); _i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
L = load("lag_threshold", []); L.threshold.argtypes = [ctypes.c_int] + [_f] * 10 + [ctypes.c_double, _f, ctypes.c_int, _i, _f]; L.threshold.restype = None

def traits(table, measured=False):
    """from the trait table (csv): {species: (g, k_P, k_N, need for N per P)} for all species with uptake and quota data for phosphate and nitrate.
    Droop growth m (1 - Q/q) with uptake V s/(K + s) is at steady state Monod growth with g = m V/(V + m Q) and k = K m Q/(V + m Q).
    Rows of one species are averaged geometrically; g is the geometric mean over the two nutrients.
    measured=True: only species whose half-saturation constants of growth themselves were measured, with these constants and the measured maximal growth rates."""
    def number(x):
        try: return float(x)
        except ValueError: return np.nan
    raw = {}
    for r in csv.DictReader(open(table, encoding="latin-1")): raw.setdefault(r["species"], []).append(r)
    out = {}
    for s, rows in sorted(raw.items()):
        def m(col):
            v = np.array([number(r[col]) for r in rows]); v = v[v > 0]; return np.exp(np.log(v).mean()) if len(v) else np.nan
        par = {}
        for e in ("p", "nit"):
            if measured:
                mu = m("mu_" + e) if m("mu_" + e) > 0 else m("mu_inf_" + e)
                if m("k_%s_m" % e) > 0: par[e] = (mu, m("k_%s_m" % e))
                continue
            mu = m("mu_inf_" + e) if m("mu_inf_" + e) > 0 else m("mu_" + e)
            for u in ("", "_c"):                                       # per cell, or per unit of carbon
                V, Q, K = m("vmax_%s%s" % (e, u)), m("qmin_%s%s" % (e, u)), m("k_" + e)
                if not np.isnan(V * Q * K * mu): par[e] = (mu * V / (V + mu * Q), K * mu * Q / (V + mu * Q)); break
        need = m("qmin_nit") / m("qmin_p"); need = m("qmin_nit_c") / m("qmin_p_c") if np.isnan(need) else need
        if len(par) == 2 and not np.isnan(need): out[s] = (float(np.exp(np.nanmean(np.log([par["p"][0], par["nit"][0]])))), float(par["p"][1]), float(par["nit"][1]), float(need))
    return out

class Pairs:
    """all pairs of the given species"""
    def __init__(self, tr):
        self.names = list(tr); self.g, self.kP, self.kN, self.need = np.array([tr[s] for s in self.names]).T
        self.a, self.b = np.array(list(itertools.combinations(range(len(self.names)), 2))).T; self._thr = {}

    def medium(self, fixed, value):
        """phosphate and nitrate of the fresh medium for all ratios, one of the two being fixed"""
        return (np.full(len(RATIO), float(value)), RATIO * value) if fixed == "P" else (value / RATIO, np.full(len(RATIO), float(value)))

    def founder_control(self, P, N, D):
        """pairs x media: do both monocultures exist, with neither species able to invade the other? D = 0: chemostat. No lags."""
        nR = len(P); out = np.zeros((len(self.a), nR), bool); P, N = np.ascontiguousarray(P), np.ascontiguousarray(N)
        inv = (lambda R, I: ts.invasion_chemostat(R, I, P, N)) if D <= 1 else (lambda R, I: ts.invasion(R, I, P, N, D))
        v = lambda s: {q: np.full(nR, float(w)) for q, w in dict(g=self.g[s] / DELTA, kc=self.kP[s], kn=self.kN[s], Yc=1.0, Yn=1 / self.need[s]).items()}
        for j, (s, t) in enumerate(zip(self.a, self.b)):
            (e0, m0), (e1, m1) = inv(v(s), v(t)), inv(v(t), v(s)); out[j] = e0 & e1 & (m0 < 0) & (m1 < 0)
        return out

    def _threshold(self, r, i, P, N, D):
        """for every pair and medium: nutrient that the resident exhausts (0 P, 1 N), x* in days, days that the resident needs to use up 99% of it"""
        nR = len(P); e = lambda w: np.ascontiguousarray(np.repeat(np.asarray(w, float), nR)); n = len(r) * nR; S = ts._grid(D); lim, x = np.zeros(n, np.int32), np.zeros(n); Pm, Nm = np.ascontiguousarray(np.tile(P, len(r))), np.ascontiguousarray(np.tile(N, len(r)))
        L.threshold(n, e(self.g[r]), e(self.kP[r]), e(self.kN[r]), np.ones(n), e(1 / self.need[r]), e(self.g[i]), e(self.kP[i]), e(self.kN[i]), Pm, Nm, D, S, len(S), lim, x)
        B = .99 * np.minimum(Pm, Nm / e(self.need[r]))[:, None] * (1 - (1 - 1 / D) * S[None]); p, m = Pm[:, None] - B, Nm[:, None] - B * e(self.need[r])[:, None]
        f = 1 / (e(self.g[r])[:, None] * np.minimum(p / (e(self.kP[r])[:, None] + p), m / (e(self.kN[r])[:, None] + m)) * B); boom = np.sum(.5 * (f[:, 1:] + f[:, :-1]) * (B[:, :-1] - B[:, 1:]), 1)
        return lim.reshape(-1, nR), x.reshape(-1, nR), boom.reshape(-1, nR)

    def with_lags(self, P, N, D, lagP, lagN, days=None):
        """number of pairs with founder control in at least one medium, for each draw of lags (days; arrays draws x species) after starvation for P and for N.
        days: if given, lags grow in proportion to the time starved, and the drawn values are those after this many days"""
        key = (P.tobytes(), N.tobytes(), D)
        if key not in self._thr: self._thr[key] = self._threshold(self.a, self.b, P, N, D), self._threshold(self.b, self.a, P, N, D)
        (ea, xa, ba), (eb, xb, bb) = self._thr[key]; T = np.log(D) / DELTA; a, b = self.a[:, None], self.b[:, None]; n = []; wa, wb = (1.0, 1.0) if days is None else (np.maximum(T - ba, 0) / days, np.maximum(T - bb, 0) / days)
        for lp, ln in zip(lagP, lagN):
            l = np.stack([lp, ln]); n.append(int(((wa * (l[ea, b] - l[ea, a]) > xa) & (wb * (l[eb, a] - l[eb, b]) > xb) & (ba + wa * l[ea, a] <= T) & (bb + wb * l[eb, b] <= T)).any(1).sum()))
        return np.array(n)
