"""Share of random media with two or more stable states (Figure 2, and the lag figure of the SI): runs a set of cells and writes one summary.
A cell is: kind of pool, K, D (0: chemostat), C/k0, lag setting, number of samples. Finished chunks are kept in data/share_chunks, so a run can be stopped and continued.
Specialists in the chemostat are counted with the exact list. The full set takes about 500 CPU hours; every cell can be run alone.
Usage: python compute/share_of_media.py CELLS.txt OUT.json        one cell per line, e.g.  gen 3 10 300 none 6000
The output has the form of data/share_of_media.json; `media` lists the sample numbers of the media with two or more stable states."""
import json, os, sys
from concurrent.futures import ProcessPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..")); OUT = os.path.join(HERE, "..", "data"); CHUNK = 50
from boombust import community as cm

def chunk(a):
    kind, K, D, C, lag, m0, m1 = a; f = os.path.join(OUT, "share_chunks", "%s_%d_%g_%g_%s_%d_%d.json" % a)
    if not os.path.exists(f):
        rows = [[m, len(cm.exact_chemostat(cm.pool(kind, K, m, C))), 0] if kind == "spec" and D == 0 else cm.count_sample(kind, K, D, C, m, lag) for m in range(m0, m1)]
        json.dump(rows, open(f + ".tmp", "w")); os.replace(f + ".tmp", f)
    return json.load(open(f))

if __name__ == "__main__":
    os.makedirs(os.path.join(OUT, "share_chunks"), exist_ok=True); cells = [l.split() for l in open(sys.argv[1]) if l.strip() and not l.startswith("#")]; done = []
    with ProcessPoolExecutor(os.cpu_count()) as p:
        for kind, K, D, C, lag, M in cells:
            K, D, C, M = int(K), float(D), float(C), int(M); rows = [r for part in p.map(chunk, [(kind, K, D, C, lag, a, min(a + CHUNK, M)) for a in range(0, M, CHUNK)]) for r in part]
            media = [r[0] for r in rows if r[1] > 1]; done.append(dict(kind=kind, K=K, D=D, C=C, lag=lag, samples=M, two=len(media), media=media, none_settled=sum(r[1] == 0 for r in rows)))
            print(kind, K, "D =", D, "C =", C, lag, ": %d of %d" % (len(media), M), flush=True); json.dump(dict(cells=done), open(sys.argv[2], "w"))
