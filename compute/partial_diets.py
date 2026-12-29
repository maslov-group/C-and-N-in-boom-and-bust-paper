"""Numbers of the paragraph on generalists that use only some of the sources (SI S3): media with two or more stable states for K = 3 at C = 300 k0.
Every species uses a random number (1 to 3, equally likely) of random carbon sources, and the same for nitrogen. Everything else is as for the generalists of the paper,
except that the factor K in Eq. 4 is the number of sources used. Writes data/partial_diets.json: [sample number, stable states found, inocula that did not settle].
About 45 minutes on two cores. Usage: python compute/partial_diets.py"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import community as cm
K, MEDIA = 3, {0: 1740, 1.5: 700, 10: 1720, 100: 1720}                    # D: number of random media (D = 0: chemostat)
def pool(m):
    g, Y, k, S = cm.pool("gen", K, m, 300.0); r = np.random.default_rng([888, K, m]); k = k.copy()
    for e in (0, 1):
        for a in range(K * K): u = r.integers(1, K + 1); use = r.permutation(K)[:u]; no = np.ones(K, bool); no[use] = False; k[e, a, use] *= u / K; k[e, a, no] = 1e14       # not used
    return g, Y, np.ascontiguousarray(k), S
def part(a): D, m0, m1 = a; return D, [[m, *(lambda s, un: (len(s), un))(*cm.stable_states(pool(m), D, cm.inocula(K * K, m)))] for m in range(m0, m1)]
if __name__ == "__main__":
    R = {}
    with ProcessPoolExecutor(os.cpu_count()) as p:
        for D, rows in p.map(part, [(D, m, min(n, m + 20)) for D, n in MEDIA.items() for m in range(0, n, 20)]): R.setdefault("3 %g" % D, []).extend(rows)
    json.dump(R, open(os.path.join(HERE, "..", "data", "partial_diets.json"), "w"))
    for q, v in R.items(): print("K, D = %s: %d of %d media" % (q, sum(x[1] > 1 for x in v), len(v)))
