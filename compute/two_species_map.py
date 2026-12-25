"""Exact share of random media with founder control for two species against D and C/k0 (Section 3.2 and Figure 2b), 100,000 random pairs. About 30 minutes on two cores."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import two_species as ts
N = 100000; CS = [3, 10, 30, 100, 300, 1000, 3000]; DS = [0, 1.01, 1.03, 1.1, 1.2, 1.5, 2, 3, 10, 30, 100, 300, 1000]
def cell(a): return int(ts.founder_control(*ts.random_pairs(N), *a).sum())
if __name__ == "__main__":
    J = [(float(C), D) for C in CS for D in DS]
    with ProcessPoolExecutor(os.cpu_count()) as p: v = list(p.map(cell, J))
    json.dump(dict(pairs=N, C=CS, D=DS, note="media with founder control; D = 0: chemostat", count=[v[i * len(DS):(i + 1) * len(DS)] for i in range(len(CS))], also=[dict(C=300.0, D=1.003, count=cell((300.0, 1.003)))]), open(os.path.join(HERE, "..", "data", "two_species_map.json"), "w"))
