"""Accuracy of the count (SI S3): specialists in the chemostat. Data: compute/calibration.py"""
from common import data, save, plt, marker
import numpy as np
fig, a = plt.subplots(figsize=(3.6, 2.8)); ks = [0, 5, 10, 20, 30, 40, 60]
for K, dy in ((2, 1.6), (3, -2.6)):
    d = data("calibration_K%d.json" % K); y = [100 * np.mean([len({s for s in r[2][:K * K + 1 + k] if s >= 0}) > 1 for r in d["two"]]) for k in ks]; a.plot(ks, y, clip_on=False, **marker("spec", K)); a.text(45, y[5] + dy, "K = %d" % K, color=marker("spec", K)["color"], fontsize=8, ha="center", va="center")
    print("K = %d: %d of %d samples have two or more states; found (%%) with %s random inocula: %s" % (K, len(d["two"]), d["samples"], ks, np.round(y, 1)))
a.axvline(30, color="0.6", lw=0.8, ls=":"); a.text(31, 72, "used in\nthe paper", fontsize=7, color="0.35", ha="left", va="center"); a.set_xlim(-2, 62); a.set_ylim(70, 100); a.set_xticks([0, 20, 40, 60]); a.set_yticks([70, 80, 90, 100])
a.set_xlabel("Random inocula added"); a.set_ylabel("Media with two or more\nstates that are found (%)"); save(fig, "figS2_calibration")
