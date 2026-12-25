"""Data of Figure 3b: how often the community of the full model is the one predicted for the extreme limit. Random pools and media at D = 100, one inoculum (equal densities).
Prediction: for specialists the one-pass rule, for generalists the fastest species alone. About 2 hours on two cores."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import community as cm, extreme_limit as el
CS = [10, 30, 100, 300, 1000, 3000, 10000]; MEDIA = {("spec", 2): 400, ("spec", 3): 400, ("spec", 4): 400, ("gen", 2): 400, ("gen", 3): 400, ("gen", 4): 400}

def job(a):
    kind, K, C, m = a; P = cm.pool(kind, K, m, C); g, Y, k, S = P; t, y = cm.run(P, 100.0, np.ones(len(g)), accurate=True)
    b = el.community(S[0], S[1], g.reshape(K, K), Y[0].reshape(K, K), Y[1].reshape(K, K))[0].ravel() if kind == "spec" else el.generalist(S, g, Y)
    return None if t <= 0 else float(np.abs(y / y.sum() - b / b.sum()).sum() / 2)

if __name__ == "__main__":
    out = []
    with ProcessPoolExecutor(os.cpu_count()) as p:
        for (kind, K), M in MEDIA.items():
            for C in CS:
                d = list(p.map(job, [(kind, K, C, m) for m in range(M)], chunksize=5)); s = [v for v in d if v is not None]
                out.append(dict(kind=kind, K=K, C=C, media=M, settled=len(s), as_predicted=sum(v < 0.05 for v in s))); print(out[-1], flush=True)
                json.dump(out, open(os.path.join(HERE, "..", "data", "limit_accuracy.json"), "w"), indent=0)
