"""Collects the output of compute/share_of_media.py for the cells of compute/cells_lags.txt into data/lags.json (Figure S5).
Usage: python compute/share_of_media.py compute/cells_lags.txt lags_all.json; python compute/lags_summary.py lags_all.json"""
import json, os, sys
R = {(c["D"], c["lag"]): c for c in json.load(open(sys.argv[1]))["cells"]}; n = 4000; q = lambda c: dict(samples=c["samples"], two=c["two"])
out = dict(note="generalists, K = 3, C = 300 k0: number of media with two or more stable states among the first `samples` random media; lag settings none, same, 0.2 and 0.5 as in boombust/community.py",
           chemostat=q(R[0, "none"]), by_D=[dict(D=D, lag=lag, **q(R[D, lag])) for D in (1.5, 3, 10, 100, 1000) for lag in ("none", "0.5")],
           same_media=[dict(lag=lag, two=sum(m < n for m in R[10, lag]["media"])) for lag in ("none", "same", "0.2", "0.5")], same_media_samples=n)
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "lags.json"), "w"), indent=1)
