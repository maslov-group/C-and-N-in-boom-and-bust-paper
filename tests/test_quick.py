"""Quick checks (about a minute): run  python tests/test_quick.py  in the main folder."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from boombust import community as cm, two_species as ts, extreme_limit as el

def check(name, ok): print(("ok      " if ok else "FAILED  ") + name); return ok
R = []
# the critical dilution factors quoted in Section 3.1
D = [float(np.exp(ts.ln_critical_D(0.1, 0.9, 0.2 * C))) for C in (100, 300, 1000, 3000)]; R.append(check("D_crit = 9.02, 1.770, 1.174, 1.054: %s" % np.round(D, 3), np.allclose(D, [9.02, 1.770, 1.174, 1.054], atol=0.01)))
# share of media with founder control, two species, C = 300 k0
A, B, u = ts.random_pairs(20000); s = [100 * ts.founder_control(A, B, u, 300.0, d).mean() for d in (0, 1.5, 10)]; R.append(check("two species, chemostat, D = 1.5, D = 10: %.2f, %.2f, %.2f %% of media" % tuple(s), abs(s[0] - 4.9) < 0.5 and abs(s[1] - 1.26) < 0.3 and abs(s[2] - 0.34) < 0.15))
# the simulation finds the same pairs as the exact criterion in the chemostat
two = [m for m in range(300) if cm.count_sample("two", 1, 0, 300.0, m)[1] > 1]; ex = []
for m in range(300):
    g, Y, k, S = cm.pool("two", 1, m, 300.0); q = lambda a: dict(g=g[a:a + 1], kc=k[0, a], kn=k[1, a], Yc=Y[0, a:a + 1], Yn=Y[1, a:a + 1]); (e0, m0), (e1, m1) = ts.invasion_chemostat(q(0), q(1), S[0], S[1]), ts.invasion_chemostat(q(1), q(0), S[0], S[1])
    if e0[0] and e1[0] and m0[0] < 0 and m1[0] < 0: ex.append(m)
R.append(check("simulated and exact list of two-state media agree in the chemostat: %d and %d of 300" % (len(two), len(ex)), two == ex))
# generalists, K = 3, D = 10: known samples with two states among the first 80
got = [m for m in range(80) if cm.count_sample("gen", 3, 10, 300.0, m)[1] > 1]; R.append(check("generalists K = 3, D = 10, samples 0 to 79 with two states: %s" % got, got == [31, 74]))
# the extreme limit: number of communities, shares of media add up to one, a designed medium returns its community
r = np.random.default_rng(1); g, Yc, Yn = r.uniform(0.5, 1.5, (3, 3)), r.uniform(0.1, 1, (3, 3)), r.uniform(0.1, 1, (3, 3)); al = el.all_communities(g)
R.append(check("K = M = 3: %d communities, shares of media add up to %.10f" % (len(al), sum(el.share_of_media(q, Yc, Yn) for q in al)), len(al) == 20))
ok = True
for q in al:
    b = np.where(q > 0, r.uniform(0.2, 1, q.shape), 0); left = np.array([0.0 if (q[i] == 1).any() else r.uniform(0.1, 1) for i in range(3)] + [0.0 if (q[:, j] == 2).any() else r.uniform(0.1, 1) for j in range(3)])
    C, N = el.medium(q, b, left, Yc, Yn); bb, lim, c, n = el.community(C, N, g, Yc, Yn); ok &= np.allclose(bb, b) and (lim == q).all()
R.append(check("every community is recovered from its designed medium", ok))
# pairs of real phytoplankton species (Figure 2) and lags (Figure S6)
import json
from boombust import lags, real_species as rs
P = rs.Pairs(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "real_species_traits.json")))["derived"]); C, N = P.medium("P", 1); n = [int(P.founder_control(C, N, D).any(1).sum()) for D in (0, 1.5, 10)]; R.append(check("real species, 1 uM phosphate: %s of 105 pairs with founder control in the chemostat, at D = 1.5 and 10" % n, n == [11, 3, 0]))
A, B, _ = ts.random_pairs(60, seed=77); c = np.full(121, 100 * cm.K0); m = c * np.geomspace(0.01, 100, 121); l = np.maximum(1 + 2 / 3 * np.random.default_rng(85).standard_normal((2, 60, 2)), 0) * 0.1; q = [lags.percent_of_pairs(A, B, c, m, x * l[0], x * l[1], D, 1.0, 2.0) for D in (1.001, 10) for x in (0, 1)]; ch = lags.percent_of_pairs(A, B, c, m, l[0], l[1], 0, 1.0, 2.0)
R.append(check("60 random pairs: founder control in %.0f%% (chemostat), %.0f%% and %.0f%% (D = 1.001, without and with lags), %.0f%% and %.0f%% (D = 10)" % (ch, *q), abs(q[0] - ch) < 4 and abs(q[1] - ch) < 6 and q[2] < 0.5 * ch and q[3] > q[2]))
# irregular booms and busts (Figure 5): tenfold busts as frequent as equal booms act like 32-fold dilution; a sequence of equal events is regular dilution
from boombust import irregular as ir
r = np.random.default_rng(3); ev, n = [], 0
while n < 200000: k = r.random() < 0.5; ev.append((ir.BOOM, 1.0) if k else (ir.BUST, 10.0)); n += k
D = ts.effective_D(ir.growth(ev, 100)[0]); R.append(check("tenfold busts as frequent as booms: D_eff = %.1f" % D, abs(D - 32) < 2))
P = ts.random_pairs(20000); q, x, a = ir.growth([(ir.BOOM, 0.9), (ir.BUST, 10.0)] * 60, 40); s = [100 * v for v in (ir.founder_control(P, q, x * 300 / x[0]), ts.founder_control(*P, 300.0, 10).mean())]; R.append(check("two species, D = 10, as a sequence of equal events and as regular dilution: %.2f and %.2f %% of media" % tuple(s), abs(s[0] - s[1]) < 0.03))
D10 = (np.array([10.0]), np.array([0.9])); got = [m for m in range(80) if ir.stable_states(cm.pool("gen", 3, m, 300.0), *D10, cm.inocula(9, m))[0] > 1]; R.append(check("generalists K = 3, D = 10, the same samples as a repeated sequence: %s" % got, got == [31, 74]))
sys.exit(0 if all(R) else 1)
