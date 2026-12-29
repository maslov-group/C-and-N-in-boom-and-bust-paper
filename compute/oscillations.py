"""Data of the figure on communities that do not settle (SI S8): how many random media lead to oscillations, and how many have two or more stable states, against D.
Generalists with K = 3 at C = 300 k0 whose half-saturation constants are independent ("independent"), and those of the paper ("correlated").
Usage: python compute/oscillations.py scan D MEDIA [RULE]      oscillating media among samples 1000000 ..., candidates confirmed in a longer, more accurate run
       python compute/oscillations.py states D MEDIA           media with two or more stable states among the same samples (the count of the paper, with
                                                               the ten inocula that are not random)
D = 0 is the chemostat. data/oscillations.json holds the counts of a run on a larger computer (64 CPU hours; 300,000 media take 10 minutes in the chemostat)."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import community as cm, oscillations as osc
FIRST = 1000000

def scan(a):
    rule, D, m = a; b = osc.behavior(rule, D, m)
    return b if b in ("settled", "drifts", "failed") else osc.behavior(rule, D, m, accurate=True)
def states(a):
    rule, D, m = a; return len(cm.stable_states(osc.pool(rule, m), D, cm.inocula(osc.K ** 2, m, 0))[0])

if __name__ == "__main__":
    what, D, N = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]); rule = sys.argv[4] if len(sys.argv) > 4 else "independent"
    with ProcessPoolExecutor(os.cpu_count()) as p: r = list(p.map({"scan": scan, "states": states}[what], [(rule, D, FIRST + i) for i in range(N)], chunksize=10))
    if what == "scan": print(rule, "D =", D, {k: r.count(k) for k in sorted(set(r))}, "of", N)
    else: print(json.dumps(dict(rule=rule, D=D, media=N, two_or_more=sum(x > 1 for x in r), nothing_settled=sum(x == 0 for x in r))))
