"""Data of Figure 3a: stable states of one pool of four specialists (K = 2) on a map of media. Total carbon and total nitrogen are fixed (2 C k0 each);
x is the share of carbon source 1, y the share of nitrogen source 1. Chemostat: exact list of states on 80 x 80 media. Serial dilution: 21 x 21 media, each started from
its states at the previous, smaller dilution factor (the chemostat first), from equal densities and from three random inocula. About 10 minutes on two cores.
Usage: python compute/state_maps.py [sample number of the pool]            python compute/state_maps.py search   (how the pool was chosen, about 6 minutes)"""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); OUT = os.path.join(HERE, "..", "data")
from boombust import community as cm, extreme_limit as el
POOL = 106819; C0 = 300.0; DS = [1.2, 1.5, 3.0, 10.0, 30.0, 100.0, 1000.0]; N = 4

def medium(P, x, y, C): return P[:3] + (np.ascontiguousarray(np.array([[x, 1 - x], [y, 1 - y]]) * 2 * cm.K0 * C),)
def code(b): b = np.asarray(b); return int(sum(1 << i for i in range(N) if b[i] > 0.01 * b.sum()))        # species present (above 1%): bits 0 to 3 = species 11, 12, 21, 22
def rule(P, x, y): g, Y = P[0].reshape(2, 2), P[1].reshape(2, 2, 2); return code(el.community([x, 1 - x], [y, 1 - y], g, Y[0], Y[1])[0].ravel())
def grid(n): return (np.arange(n) + 0.5) / n

def chemostat_row(a): m, y, n = a; P = cm.pool("spec", 2, m, C0); return [[code(s) for s in cm.exact_chemostat(medium(P, x, y, C0))] for x in grid(n)]
def dilution_row(a):
    """one row of the map: {D: states of each medium} at C0, and at D = 1000 in richer media"""
    m, y, n = a; P = cm.pool("spec", 2, m, C0); more = cm.inocula(N, m, 3)[N + 1:]; out = {("%g" % D): [] for D in DS}; out.update({"1000, C = 3000": [], "1000, C = 10000": []})
    for x in grid(n):
        M = medium(P, x, y, C0); st = cm.exact_chemostat(M)
        for D in DS:
            starts = [np.maximum(s, 1e-9 * s.sum()) for s in st] + [np.ones(N)] + more; st, un = cm.stable_states(M, D, starts)
            if not st:                                                     # slow approach: accurate runs with a longer time limit
                for y0 in cm.inocula(N, m, 3):
                    t, s = cm.run(M, D, y0, accurate=True, tmax=40000.0)
                    if t > 0 and all(cm.distance(s, q) > cm.SAME for q in st): st.append(s)
            out["%g" % D].append([code(s) for s in st])
        for C in (3000.0, 10000.0): st = cm.stable_states(medium(P, x, y, C), 1000.0, cm.inocula(N, m, 7))[0]; out["1000, C = %g" % C].append([code(s) for s in st])
    return out

# ---------------------------------------------------------------- how the pool was chosen
def screen(a):
    """pools with nearly equal maximal growth rates (sd of ln g at most 0.16), four or more communities that each cover at least 8% of the map in the limit, and two
    stable states on at least a fifth of the map in the chemostat (9 x 9 media)"""
    out = []
    for m in range(*a):
        P = cm.pool("spec", 2, m, C0); sd = float(np.std(np.log(P[0])))
        if sd > 0.16: continue
        r = [rule(P, x, y) for y in grid(16) for x in grid(16)]; areas = sorted((r.count(q) / 256 for q in set(r)), reverse=True)
        if sum(v >= 0.08 for v in areas) < 4: continue
        two = [(x, y) for y in grid(9) for x in grid(9) if len(cm.exact_chemostat(medium(P, x, y, C0))) > 1]
        if len(two) >= 0.2 * 81: out.append((m, sd, areas, two))
    return out
def persistence(a):
    """share of up to 10 two-state media of the chemostat that still have two states at D = 1.5, 3, 10 and 30"""
    m, sd, areas, two = a; r = np.random.default_rng(m); two = [two[i] for i in sorted(r.choice(len(two), min(10, len(two)), replace=False))]; P = cm.pool("spec", 2, m, C0); keep = [0, 0, 0, 0]
    for x, y in two:
        M = medium(P, x, y, C0); st = cm.exact_chemostat(M)
        for i, D in enumerate((1.5, 3.0, 10.0, 30.0)):
            st, un = cm.stable_states(M, D, [np.maximum(s, 1e-9 * s.sum()) for s in st] + [np.ones(N)])
            if len(st) < 2: break
            keep[i] += 1
    return dict(pool=m, sd_ln_g=round(sd, 3), areas=[round(v, 3) for v in areas], kept=[k / len(two) for k in keep])

if __name__ == "__main__":
    with ProcessPoolExecutor(os.cpu_count()) as p:
        if sys.argv[1:] == ["search"]:
            found = [c for part in p.map(screen, [(a, a + 5000) for a in range(0, 400000, 5000)]) for c in part]; found.sort(key=lambda c: c[1]); print("%d pools of 400,000 qualify" % len(found)); res = list(p.map(persistence, found[:90]))
            res.sort(key=lambda r: -sum(r["kept"])); [print(r) for r in res[:10]]; sys.exit()
        m = int(sys.argv[1]) if len(sys.argv) > 1 else POOL; P = cm.pool("spec", 2, m, C0); maps = {"chemostat": list(p.map(chemostat_row, [(m, y, 80) for y in grid(80)]))}
        rows = list(p.map(dilution_row, [(m, y, 21) for y in grid(21)]))
    for key in rows[0]: maps[key] = [r[key] for r in rows]
    json.dump(dict(pool=m, C=C0, growth_rates=P[0].tolist(), note="maps[D][row y][column x]: codes of the stable states; bits 0 to 3 of a code: species 11, 12, 21, 22 present", rule=[[rule(P, x, y) for x in grid(80)] for y in grid(80)],
                   rule21=[[rule(P, x, y) for x in grid(21)] for y in grid(21)], maps=maps), open(os.path.join(OUT, "state_maps.json"), "w"), separators=(",", ":"))
