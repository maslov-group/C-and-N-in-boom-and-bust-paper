"""Data of Figure 5c: random media with two or more stable states for generalists with K = 2 and 3 at C = 300 k0 in 14 irregular environments, and under regular dilution
run through the same code. Pools, media, inocula and the count are those of Figure 3. About 24 CPU hours (20 cores: 1.5 hours).

The environments were drawn with busts per boom from 0.3 to 3, mean bust strength from 0.03 to 3 and spread of the boom sizes from 0.7 to 1.3, and selected to cover D_eff
from 1.1 to 300 and to be clearly irregular, ln D_eff > 1.35 <q>. Each is a sequence of 40 to 250 booms that repeats.

  python compute/irregular_communities.py run OUTDIR [WORKERS] [SCALE]      SCALE multiplies the numbers of media (1 in the paper); finished parts are skipped after a restart
  python compute/irregular_communities.py summary OUTDIR                    writes data/irregular_communities.json"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust import community as cm, irregular as ir
C = 300.0
# seed, number of booms, D_eff (Eq. 7), richness that belongs to a mean boom of one
ENV = [(154, 250, 1.09579451261, 21.1169156397), (85, 250, 1.20321760501, 6.77848286217), (4, 161, 1.34192824166, 4.92620689932), (12, 127, 1.47257516136, 4.01678265316), (192, 92, 1.95706954774, 4.1240794373),
       (1, 40, 2.95394501735, 1.67176062158), (8, 43, 3.84797769325, 2.30038333215), (63, 40, 6.04679701912, 0.695338539282), (87, 40, 9.50750898106, 0.808529827707), (69, 40, 14.8984946039, 0.847804924272),
       (100, 40, 31.0773956878, 0.952781082246), (394, 40, 58.0981562753, 1.04700910974), (19, 40, 98.7169176213, 0.865054597282), (217, 40, 295.20470268, 0.628103391432)]
REG = [1.1, 1.5, 3, 10, 100]
def sequence(kind, i):
    if kind == "reg": return np.array([float(REG[i])]), np.array([1 - 1 / REG[i]]), 1.0
    F, A, q = ir.repeated_sequence(*ENV[i][:2]); return F, A, ENV[i][3]
def dilution(kind, i): return REG[i] if kind == "reg" else ENV[i][2]
def media(kind, i): D = dilution(kind, i); return 1000 if D < 1.25 else 4000 if D < 6 else 8000
def part(a):
    out, kind, K, i, m0, m1 = a; f = os.path.join(out, "%s_%d_%02d_%05d.json" % (kind, K, i, m0))
    if os.path.exists(f): return 0
    F, A, c = sequence(kind, i); rows = [[m, *ir.stable_states(cm.pool("gen", K, m, C / c), F, A, cm.inocula(K * K, m))] for m in range(m0, m1)]
    json.dump(rows, open(f + ".tmp", "w")); os.replace(f + ".tmp", f); return 1
def interval(k, n, z=1.96): p = k / n; m = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return [m - h, m + h]
def summary(out):
    R = {}
    for f in sorted(os.listdir(out)):
        if f.endswith(".json"): kind, K, i, m = f[:-5].split("_"); R.setdefault((kind, int(K), int(i)), []).extend(json.load(open(os.path.join(out, f))))
    S = []
    for (kind, K, i), w in sorted(R.items()):
        k = sum(x[1] > 1 for x in w); q = None if kind == "reg" else ir.repeated_sequence(*ENV[i][:2])[2]
        S.append(dict(kind=kind, K=K, i=i, D=dilution(kind, i), average_growth=None if q is None else float(np.exp(q.mean())), media=len(w), two_or_more=k, ci=interval(k, len(w)), with_unsettled=sum(x[2] > 0 for x in w), media_two_or_more=sorted(x[0] for x in w if x[1] > 1)))
        print("%s K = %d, D = %.4g: %d of %d media" % (kind, K, S[-1]["D"], k, len(w)))
    json.dump(S, open(os.path.join(HERE, "..", "data", "irregular_communities.json"), "w"), indent=0)
if __name__ == "__main__":
    if len(sys.argv) < 3: sys.exit(__doc__)
    out = sys.argv[2]
    if sys.argv[1] == "summary": summary(out)
    if sys.argv[1] == "run":
        os.makedirs(out, exist_ok=True); workers = int(sys.argv[3]) if len(sys.argv) > 3 else os.cpu_count(); scale = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0; J = []; t0 = time.time()
        for kind, n in (("env", len(ENV)), ("reg", len(REG))):
            for i in range(n):
                for K in (2, 3): N = max(1, int(media(kind, i) * scale)); step = 5 if media(kind, i) == 1000 else {2: 50, 3: 20}[K]; J += [(m / N, (out, kind, K, i, m, min(N, m + step))) for m in range(0, N, step)]
        with ProcessPoolExecutor(workers) as p:
            F = [p.submit(part, a) for _, a in sorted(J)]
            for n, f in enumerate(as_completed(F), 1):
                f.result()
                if n % 100 == 0 or n == len(F): print("%d of %d parts, %.0f min" % (n, len(F), (time.time() - t0) / 60), flush=True)
