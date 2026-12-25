"""Data of Figure 1: (b) media with one and two states and trajectories for the landscapes at D = 1.05, 1.3 and 4; (c) width of the window of media
on a grid of D and C/k. About 20 minutes on two cores."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); OUT = os.path.join(HERE, "..", "data")
from boombust import example_pair as ep
C = 300.0; CG = np.logspace(np.log10(3.0), np.log10(3000.0), 31); DM1 = np.logspace(np.log10(0.003), 3.0, 47); SCAN = np.linspace(-5.0, 3.0, 190)

def column(D):
    """edges x1, x2 of the window (log10 N:C); share fs of F in the mixed state at the media xs; the medium xh with the mixed state closest to equal shares and
    the trajectories (share of F, rate of change per e-folding) that start there"""
    g = ep.rates(); w, x1, x2 = ep.window(D, C); lo, hi = min(x1, x2), max(x1, x2); two = bool(x1 > x2); xs = lo + (hi - lo) * np.array([0.02, 0.06, 0.12, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.88, 0.94, 0.98])
    fs = np.array([ep.mixed_state(D, C, x, g) for x in xs]); ok = np.isfinite(fs); k = np.where(ok[:-1] & ok[1:] & ((fs[:-1] - 0.5) * (fs[1:] - 0.5) <= 0))[0]
    xh = brentq(lambda x: ep.mixed_state(D, C, x, g) - 0.5, xs[k[0]], xs[k[0] + 1], xtol=1e-4) if len(k) else xs[np.nanargmin(np.abs(fs - 0.5))]
    N = C * 10 ** xh; f = ep.mixed_state(D, C, xh, g); paths = []
    for f0 in ([1 / (1 + (1 - f) / f * np.exp(s * 0.03)) for s in (1, -1)] if two else [0.01, 0.99]):                # away from the unstable state, or from either species toward the stable one
        s, state = ep.advantage(f0, D, C, N, g); paths.append(ep.path(D, C, N, g, f0, state, stop=(2e-3, 1 - 2e-3) if two else (1e-4, 1 - 1e-4), settle=not two))
    slim = lambda v: v[np.unique(np.linspace(0, len(v) - 1, 1500).astype(int))].round(12).tolist()
    return dict(D=D, x1=x1, x2=x2, bist=two, xs=xs.tolist(), fs=[None if np.isnan(v) else v for v in fs.tolist()], xh=float(xh), fstar=float(f), s0=float(ep.exponent(ep.S, D, C, N, g) / np.log(D) - 1), paths=[[slim(a), slim(b)] for a, b in paths])

def cell(a):
    i, j = a
    try: return i, j, float(ep.window(1 + DM1[j], float(CG[i]), scan=SCAN)[0])
    except Exception: return i, j, float("nan")

if __name__ == "__main__":
    with ProcessPoolExecutor(os.cpu_count()) as p:
        json.dump(list(p.map(column, [1.05, 1.3, 4.0])), open(os.path.join(OUT, "fig1_landscapes.json"), "w"))
        W = np.full((len(CG), len(DM1)), np.nan)
        for i, j, w in p.map(cell, [(i, j) for i in range(len(CG)) for j in range(len(DM1))], chunksize=8): W[i, j] = w
    json.dump(dict(C=CG.tolist(), D_minus_1=DM1.tolist(), width=[[None if np.isnan(v) else round(v, 5) for v in r] for r in W.tolist()], note="signed width in decades of N:C; positive: founder control, negative: coexistence"), open(os.path.join(OUT, "fig1_map.json"), "w"))
