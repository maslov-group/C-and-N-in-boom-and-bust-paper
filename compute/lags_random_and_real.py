"""Figure S6: percentage of pairs of species with founder control at some ratio of the two nutrients, against D, without lags and with lags that grow in proportion to the
time starved. Random pairs (carbon and nitrogen) and the 105 pairs of real phytoplankton species (phosphate and nitrate). Writes data/lags_random_and_real.json."""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); DATA = os.path.join(HERE, "..", "data")
from boombust import lags, real_species as rs, two_species as ts
from boombust.community import K0
t0 = time.time(); DD = [0, 1.0001, 1.001, 1.003, 1.01, 1.03, 1.06, 1.1, 1.2, 1.5, 2, 3, 10, 30, 100]; F = os.path.join(DATA, "lags_random_and_real.json"); out = dict(D=DD)
draw = lambda r, shape, unit: np.maximum(1 + 16 / 24 * r.standard_normal(shape), 0) * unit     # mean 1, standard deviation 2/3: hours after 20 hours (random), days after 20 days (real)
BLOCKS, NB, DRAWS = 4, 1500, 200
# random pairs: time in units of 1/delta = 10 hours, carbon fixed at 100 k0
C = np.full(121, 100 * K0); N = 100 * K0 * np.geomspace(0.01, 100, 121); res = {k: np.zeros((BLOCKS, len(DD))) for k in ("none", "lags")}
for b in range(BLOCKS):
    A, B, _ = ts.random_pairs(NB, seed=77 + b); l = draw(np.random.default_rng(85 + b), (2, NB, 2), 0.1)
    for j, D in enumerate(DD): res["none"][b, j] = lags.percent_of_pairs(A, B, C, N, 0 * l[0], 0 * l[1], D, 1.0, 2.0); res["lags"][b, j] = lags.percent_of_pairs(A, B, C, N, l[0], l[1], D, 1.0, 2.0)
    out["random"] = dict(pairs=NB * (b + 1), none=res["none"][:b + 1].mean(0).round(2).tolist(), lags=res["lags"][:b + 1].mean(0).round(2).tolist()); json.dump(out, open(F, "w"), indent=1); print("random", out["random"], "%.0f s" % (time.time() - t0), flush=True)
# real species: time in days, 1 micromolar phosphate, every second N:P ratio
P = rs.Pairs(json.load(open(os.path.join(DATA, "real_species_traits.json")))["derived"]); C, N = [np.ascontiguousarray(x[::2]) for x in P.medium("P", 1)]; one = np.ones(len(P.a))
A, B = [dict(g=P.g[s], kc=P.kP[s], kn=P.kN[s], Yc=one, Yn=1 / P.need[s]) for s in (P.a, P.b)]; l = draw(np.random.default_rng(20261226), (DRAWS, len(P.names), 2), 1.0); Z = np.zeros((len(P.a), 2)); out["real"] = dict(pairs=len(P.a), draws=DRAWS, none=[], lags=[])
for D in DD:
    out["real"]["none"].append(round(lags.percent_of_pairs(A, B, C, N, Z, Z, D, rs.DELTA, 20.0), 2)); y = [lags.percent_of_pairs(A, B, C, N, l[w][P.a], l[w][P.b], D, rs.DELTA, 20.0) for w in range(DRAWS if D > 1 else 1)]
    out["real"]["lags"].append(round(float(np.mean(y)), 2)); json.dump(out, open(F, "w"), indent=1); print("real D = %g: %.1f %.1f (standard error %.2f)" % (D, out["real"]["none"][-1], out["real"]["lags"][-1], np.std(y) / np.sqrt(len(y))), "%.0f s" % (time.time() - t0), flush=True)
