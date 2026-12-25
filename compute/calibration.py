"""Data of the figure on the accuracy of the count (SI S3): specialists in the chemostat at C = 300 k0, count by simulation against the exact list of stable states.
For every sample with two or more exact states: which of them each inoculum reaches (K*K + 1 standard and 60 random ones). For every tenth other sample: the number
of states found with 30 random inocula. Usage: python compute/calibration.py K SAMPLES"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import community as cm

def sample(a):
    K, m = a; P = cm.pool("spec", K, m, 300.0); ex = cm.exact_chemostat(P); n = K * K
    if len(ex) < 2: return [m, len(ex), cm.count_sample("spec", K, 0, 300.0, m)[1] if m % 10 == 0 else None]
    to = []
    for y0 in cm.inocula(n, m, 60):
        t, y = cm.run(P, 0, y0); d = [cm.distance(y, z) for z in ex]; to.append(-2 if t <= 0 else int(np.argmin(d)) if min(d) < cm.SAME else -1)      # -1: a state that is not on the list
    return [m, len(ex), to]

if __name__ == "__main__":
    K, M = int(sys.argv[1]), int(sys.argv[2]); t = time.time()
    with ProcessPoolExecutor(os.cpu_count()) as p: R = list(p.map(sample, [(K, m) for m in range(M)], chunksize=50))
    two = [r for r in R if r[1] > 1]; one = [r for r in R if r[1] < 2 and r[2] is not None]; found = lambda r, k: len({s for s in r[2][:K * K + 1 + k] if s >= 0}) > 1
    print("K = %d: %d samples, %d with two or more exact states (%.2f%%); found with 0, 10, 20, 30, 40, 60 random inocula: %s; states off the list: %d; false cases among %d others: %d; %.0f s"
          % (K, M, len(two), 100 * len(two) / M, [round(100 * float(np.mean([found(r, k) for r in two])), 1) for k in (0, 10, 20, 30, 40, 60)], sum(s == -1 for r in two for s in r[2]), len(one), sum(r[2] > 1 for r in one), time.time() - t))
    json.dump(dict(K=K, samples=M, columns="sample, exact states, state reached from each inoculum (two or more states) or number of states found (every tenth other sample)", two=two, others_checked=len(one), others_false=sum(r[2] > 1 for r in one)), open(os.path.join(HERE, "..", "data", "calibration_K%d.json" % K), "w"))
