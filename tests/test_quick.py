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
sys.exit(0 if all(R) else 1)
