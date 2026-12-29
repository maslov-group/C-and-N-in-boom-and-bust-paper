"""Pairs of real phytoplankton species (Figure 2) and the effect of lags on them (SI S7): data/real_species.json from the traits in data/real_species_traits.json.
To derive the traits again from table T1-2 of Edwards et al. 2015:  python compute/real_species.py nut_traits_T1-2.csv"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); DATA = os.path.join(HERE, "..", "data")
from boombust import real_species as rs
t0 = time.time(); F = os.path.join(DATA, "real_species_traits.json")
if len(sys.argv) > 1: json.dump({k: {s: [float("%.4g" % x) for x in v] for s, v in rs.traits(sys.argv[1], k == "measured").items()} for k in ("derived", "measured")}, open(F, "w"), indent=1)
pairs = rs.Pairs(json.load(open(F))["derived"]); n = len(pairs.a); print(len(pairs.names), "species,", n, "pairs"); out = dict(pairs=n)
m = rs.Pairs(json.load(open(F))["measured"]); out["measured_constants"] = dict(species=len(m.names), pairs=len(m.a), chemostat=int(m.founder_control(*m.medium("P", 1), 0).any(1).sum())); print("species with measured half-saturation constants of growth:", out["measured_constants"])
D1 = [0, 1.001, 1.003, 1.01, 1.03, 1.1, 1.2, 1.5, 2, 3, 5, 10, 30, 100]; out["D"] = D1
for fixed, values in (("P", (0.3, 1, 10)), ("N", (5, 16, 160))):       # number of pairs with founder control at some N:P ratio, without lags
    out["fixed_" + fixed] = {"%g" % v: [int(pairs.founder_control(*pairs.medium(fixed, v), D).any(1).sum()) for D in D1] for v in values}; print(fixed, out["fixed_" + fixed], "%.0f s" % (time.time() - t0), flush=True)
r = np.random.default_rng(20261226); zP, zN = r.standard_normal((2, 1000, len(pairs.names))); P, N = pairs.medium("P", 1)
sd = [0, 4, 8, 12, 16, 20, 24, 32]; out["sd_hours"] = sd             # lags grow in proportion to the time starved: mean 24 hours after 20 days, normal distribution with this standard deviation between species, not negative
def percent(D, s, rho=0.0): return round(100 * float(pairs.with_lags(P, N, D, np.maximum(1 + s / 24 * zP, 0), np.maximum(1 + s / 24 * (rho * zP + np.sqrt(1 - rho ** 2) * zN), 0), days=20).mean()) / n, 2)
out["lags"] = {str(D): [percent(D, x) for x in sd] for D in (2, 10, 100)}; print("percent of pairs against the standard deviation", sd, out["lags"], "%.0f s" % (time.time() - t0), flush=True)
out["correlated"] = {str(rho): percent(10, 16, rho) for rho in (0, 0.5, 0.8, 0.95, 1)}; print("D = 10, 16 hours, lags after N and P correlated:", out["correlated"])
json.dump(out, open(os.path.join(DATA, "real_species.json"), "w"), indent=1)
