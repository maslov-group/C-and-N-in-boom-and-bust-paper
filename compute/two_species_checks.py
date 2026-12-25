"""Data of the figure with three checks for two species (SI S3): exact share of random media with founder control, 100,000 random pairs.
(a) C = 3 k0: both nutrients or only the contested one set the growth rates; (b) D = 10: interval between transfers; (c) spreads of the pool parameters.
About 15 minutes on one core."""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import two_species as ts
N = 100000; DA = [1.01, 1.1, 1.5, 3, 10, 100, 1000]; FT = [1.1, 1.25, 1.5, 2, 3, 5, 10, 30]       # FT: interval in units of ln D / (median maximal growth rate)
SPREADS = [(0.3, 2.0, 0.57), (0.15, 2.0, 0.57), (0.6, 2.0, 0.57), (0.3, 1.0, 0.57), (0.3, 2.0, 0.2)]   # of ln g, ln k, ln Y
if __name__ == "__main__":
    P = ts.random_pairs(N); n = lambda C, D, P=P, **kw: int(ts.founder_control(*P, C, D, **kw).sum()); out = dict(pairs=N, chemostat={"3": n(3.0, 0), "300": n(300.0, 0)})
    out["a"] = dict(D=DA, both=[n(3.0, D) for D in DA], contested_only=[n(3.0, D, contested_only=True) for D in DA], chemostat_contested_only=n(3.0, 0, contested_only=True))
    out["b"] = dict(interval=FT, C3=[n(3.0, 10, T=f * np.log(10) / ts.G0) for f in FT], C300=[n(300.0, 10, T=f * np.log(10) / ts.G0) for f in FT])
    out["c"] = []
    for s in SPREADS: Q = ts.random_pairs(N, sg=s[0], sk=s[1], sY=s[2]); out["c"].append(dict(sg=s[0], sk=s[1], sY=s[2], chemostat=n(300.0, 0, Q), D10=n(300.0, 10, Q), D100=n(300.0, 100, Q)))
    json.dump(out, open(os.path.join(HERE, "..", "data", "two_species_checks.json"), "w"), indent=1)
