"""Data of the figure in SI S6: share of media with founder control for two species in 16 random sequences of booms and busts, and under regular
serial dilution (a) with the average boom and the average growth per boom, (b) with D_eff of Eq. 7. About 25 minutes on two cores.
Usage: python compute/random_events.py [number of pairs]"""
import ctypes, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import two_species as ts
from boombust.clib import load
from boombust.community import K0
f8 = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"); i4 = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
L = load("random_events", []); L.exponents.argtypes = [ctypes.c_int] + [f8] * 10 + [ctypes.c_int, i4, f8, ctypes.c_int, f8]; L.exponents.restype = None
N = int(sys.argv[1]) if len(sys.argv) > 1 else 40000; SKIP, BOOMS = 20, 80
# mean boom (k0), busts per boom, mean ln D of a bust (exponential); boom sizes are log-normal with a spread of 1 of the logarithm.
# The last environment: booms of equal size and tenfold busts that are as frequent as booms
ENV = [(A, r, l, False) for A in (3., 30., 300.) for r, l in ((1, 2.3), (1, .7), (3, 1.), (.5, 3.), (.3, 1.5))] + [(30., 1, float(np.log(10)), True)]

def sequence(i, A, r, l, fixed):
    q = np.random.default_rng([22, i]); ev = []
    while sum(e[0] == 0 for e in ev) < BOOMS:
        if q.random() < 1 / (1 + r): ev.append((0, A if fixed else A * np.exp(q.standard_normal() - .5)))
        else: ev.append((1, np.exp(l if fixed else q.exponential(l))))
    return ev

def growth(ev):
    """growth of the community in each boom, in e-foldings"""
    b, q = 0.0, []
    for t, v in ev:
        if t: b /= v
        else: q.append(np.log((b + v) / b) if b > 0 else 50.0); b += v
    return np.array(q)

def share(pairs, ev, skip):
    A, B, u = pairs; sc, sn = 2 * K0 * u, 2 * K0 * (1 - u); ty = np.array([e[0] for e in ev], np.int32); v = np.array([e[1] for e in ev], float); m = []
    for R, I in ((A, B), (B, A)): o = np.zeros(len(u)); L.exponents(len(u), R["g"], R["kc"], R["kn"], R["Yc"], R["Yn"], I["g"], I["kc"], I["kn"], sc, sn, len(ev), ty, v, skip, o); m.append(o)
    return float(((m[0] < 0) & (m[1] < 0)).mean())

def regular(pairs, A, D): n = int(np.ceil(22 / np.log(D))) + 2; return share(pairs, [(0, A), (1, D)] * n, n - 1)

def environment(i):
    A, r, l, fixed = ENV[i]; pairs = ts.random_pairs(N); ev = sequence(i, A, r, l, fixed); q = growth(ev)[SKIP:]; a = np.array([e[1] for e in ev if e[0] == 0])[SKIP:]
    D = ts.effective_D(q); boom = float(np.exp((q * np.log(a)).sum() / q.sum()))                  # boom size averaged over generations
    return dict(mean_boom=A, busts_per_boom=r, mean_lnD=l, equal_events=fixed, growth_per_boom=float(q.mean()), D_eff=D, boom_eff=boom, chemostat=float(ts.founder_control(*pairs, A, 0).mean()),
                random=share(pairs, ev, SKIP), regular_average=regular(pairs, float(a.mean()), float(np.exp(q.mean()))), regular_D_eff=regular(pairs, boom, D))

if __name__ == "__main__":
    out = []
    with ProcessPoolExecutor(os.cpu_count()) as p:
        for r in p.map(environment, range(len(ENV))):
            out.append(r); c = r["chemostat"]; print("boom %g, busts per boom %g, ln D %.1f: D_eff %.0f | %% of chemostat: random %.1f, regular at the averages %.1f, regular at D_eff %.1f" % (r["mean_boom"], r["busts_per_boom"], r["mean_lnD"], r["D_eff"], 100 * r["random"] / c, 100 * r["regular_average"] / c, 100 * r["regular_D_eff"] / c), flush=True)
            json.dump(dict(pairs=N, environments=out), open(os.path.join(HERE, "..", "data", "random_events.json"), "w"), indent=1)
