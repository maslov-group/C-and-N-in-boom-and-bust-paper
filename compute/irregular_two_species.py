"""Data of Figure 5b and of the paragraph on random ratios in SI S6: share of media with founder control for two species in irregular environments, and under regular
serial dilution (a) at the effective bust strength, D_eff of Eq. 7, and (b) with the average growth per boom.
Usage: python compute/irregular_two_species.py [number of pairs]          (200,000 in the paper)"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import irregular as ir, two_species as ts
N = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 200000; CS = (30., 300., 3000.); ENVIRONMENTS = 60; _pairs = {}
GD = np.concatenate([1 + np.array([1e-3, 3e-3, .01, .02, .04, .07, .12, .2, .35, .6]), [2, 3, 5, 8, 14, 25, 50, 100, 200, 500, 1000]])
def pairs(n, seed): return _pairs.setdefault((n, seed), None) or _pairs.update({(n, seed): ts.random_pairs(n, seed=seed)}) or _pairs[n, seed]
def draw(i):
    """environment i: busts per boom 0.3 to 3, mean bust strength 0.02 to 3.5, spread of the boom sizes 0.5 to 1.5; 400 booms after a transient of 100"""
    r = np.random.default_rng([57, i]); b = np.exp(r.uniform(np.log(.3), np.log(3))); l = np.exp(r.uniform(np.log(.02), np.log(3.5))); s = r.uniform(.5, 1.5); return b, l, s, ir.growth(ir.events(r, 500, b, l, s), 100)
def environment(i, n=N):
    P = pairs(n, 20261225); b, l, s, (q, x, a) = draw(i); D, c = ir.equivalent(q, a); Dp, cp = ir.average(q, a)
    return dict(per=b, l=l, s=s, D=D, qmean=float(q.mean()), Dplain=Dp, share=[ir.founder_control(P, q, x * C / c) for C in CS], plain=[ir.founder_control_regular(P, Dp, C / c * cp) for C in CS], same=[ir.founder_control_regular(P, D, C) for C in CS])
def regular(D): return [ir.founder_control_regular(pairs(N, 20261225), D, C) for C in CS]
def chosen():
    """the first 60 environments with D_eff between 1.01 and 1000"""
    out, i = [], 0
    while len(out) < ENVIRONMENTS: q, x, a = draw(i)[3]; out += [i] if 1.01 <= ir.equivalent(q, a)[0] <= 1000 else []; i += 1
    return out
def ratios(a):
    b, l, s = a; r = np.random.default_rng([5, int(100 * l)]); ev = ir.events(r, 200, b, l, s); q, x, z = ir.growth(ev, 40); D, c = ir.equivalent(q, z); P = pairs(20000, 515)
    return dict(D=D, sd=[0, .3, 1, 2], shares=[ir.random_ratios(P, ev, 300 / c, sd, 9) for sd in (0, .3, 1, 2)])
if __name__ == "__main__":
    ch = [float(ts.founder_control(*pairs(N, 20261225), C, 0).mean()) for C in CS]
    with ProcessPoolExecutor(os.cpu_count()) as p: reg = np.array(list(p.map(regular, GD))).T.tolist(); pts = list(p.map(environment, chosen())); rat = list(p.map(ratios, ((3, .02, .5), (2, .1, 1.0), (1, .7, 1.0), (1, 2.3, 1.0))))
    json.dump(dict(C=CS, chemostat=ch, D=GD.tolist(), regular=reg, points=pts, pairs=N, random_ratios=rat), open(os.path.join(HERE, "..", "data", "irregular_two_species.json"), "w"))
    k = np.array([[a / b for a, b in zip(z["share"], z["same"])] for z in pts]); m = np.array([[b / a for a, b in zip(z["share"], z["plain"])] for z in pts])
    print("irregular / regular at D_eff: median %.2f, 5 to 95%%: %.2f to %.2f" % tuple(np.percentile(k, [50, 5, 95]))); print("regular at the averages / irregular: median %.2f, 5 to 95%%: %.2f to %.2f" % tuple(np.percentile(m, [50, 5, 95])))
    for z in rat: f, e = np.array(z["shares"]).T; print("random ratios, D_eff %.3g: founder control %s%% of that at a fixed ratio, coexistence %s%% of media" % (z["D"], (100 * f / f[0]).round(0), (100 * e).round(1)))
