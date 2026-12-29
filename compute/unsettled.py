"""SI S8: inocula that had not settled in the count of stable states (after 1500/delta) are followed 50 times longer (80000/delta) at higher accuracy.
Do they end in a state that other inocula of the same medium reach, in another state, or are they still changing? Numbers of the paper: data/unsettled.json (1,500 media each).
Usage: python compute/unsettled.py gen|spec K D MEDIA          (D = 0: chemostat; 1,500 media take 10 to 200 minutes on two cores)"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from boombust import community as cm

def drift(a):
    """[settled, distance to the nearest state of the other inocula] for up to three unsettled inocula of one medium"""
    kind, K, D, m = a; P = cm.pool(kind, K, m, 300.0); n = len(P[0]); first, left = [], []
    for y0 in cm.inocula(n, m):
        t, y = cm.run(P, D, y0)
        if t <= 0: left.append(y0)
        elif all(cm.distance(y, q) > cm.SAME for _, q in first): first.append((y0, y))
    if not left: return []
    far = dict(accurate=True, window=200.0, tmax=80000.0); ref = [y for t, y in (cm.run(P, D, y0, **far) for y0, _ in first) if t > 0]; out = []
    for y0 in left[:3]: t, y = cm.run(P, D, y0, **far); out.append((t > 0, min([float(cm.distance(y, q)) for q in ref], default=9.0)))
    return out

if __name__ == "__main__":
    kind, K, D, N = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    with ProcessPoolExecutor(os.cpu_count()) as p: r = [x for x in p.map(drift, [(kind, K, D, m) for m in range(N)], chunksize=5) if x]
    o = [q for x in r for q in x]
    print(json.dumps(dict(kind=kind, K=K, D=D, media=N, with_unsettled=len(r), followed=len(o), settled_same=sum(s and e <= cm.SAME for s, e in o), settled_other=sum(s and e > cm.SAME for s, e in o), moving_same=sum(not s and e <= cm.SAME for s, e in o), moving_other=sum(not s and e > cm.SAME for s, e in o))))
