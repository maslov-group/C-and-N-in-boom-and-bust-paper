"""Lags after starvation (SI S5): generalists, K = 3, C = 300 k0. Data: data/lags.json, a summary of compute/share_of_media.py run on the cells in compute/cells_lags.txt."""
from common import data, save, plt, letter
import numpy as np
S = data("lags.json"); NOL, LAG = "0.2", "#c8553d"

def interval(k, n, z=1.96):
    """Wilson 95% interval in percent"""
    p = k / n; m = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return 100 * (m - h), 100 * (m + h)

fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=[1.15, 1])); fig.subplots_adjust(left=0.085, right=0.985, top=0.88, bottom=0.17, wspace=0.75)
a.axhline(100 * S["chemostat"]["two"] / S["chemostat"]["samples"], color="0.6", lw=1.5); a.text(900, 31, "chemostat", color="0.4", fontsize=8, ha="right", va="center")
for lag, c, lab, ylab in (("0.5", LAG, "with lags", 15.5), ("none", NOL, "without lags", 1.35)):
    r = [q for q in S["by_D"] if q["lag"] == lag]; y = np.array([100 * q["two"] / q["samples"] for q in r]); e = np.array([interval(q["two"], q["samples"]) for q in r]); print(lag, y.round(2))
    a.errorbar([q["D"] - 1 for q in r], y, yerr=[y - e[:, 0], e[:, 1] - y], fmt="s-", color=c, ms=5, lw=1.5, elinewidth=0.9); a.text(900, ylab, lab, color=c, fontsize=8, ha="right", va="center")
D = [1.5, 3, 10, 100, 1000]; a.set_xscale("log"); a.set_xlim(0.35, 1500); a.set_yscale("log"); a.set_ylim(0.35, 45); a.minorticks_off(); a.set_xticks([d - 1 for d in D]); a.set_xticklabels(["%g" % d for d in D]); a.set_yticks([0.5, 1, 2, 5, 10, 20]); a.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
a.set_xlabel("Dilution factor D"); a.set_ylabel("Media with two or\nmore states (%)"); a.set_title("Lags soften the loss")
n = S["same_media_samples"]; k = [q["two"] for q in S["same_media"]]; v = np.array([100 * q / n for q in k]); e = np.array([interval(q, n) for q in k]); y = np.arange(4)[::-1]
b.barh(y, v, color=[NOL, NOL, LAG, LAG], height=0.6, xerr=[v - e[:, 0], e[:, 1] - v], error_kw=dict(elinewidth=0.9, ecolor="0.5"))
for yi, vi, hi in zip(y, v, e[:, 1]): b.text(hi + 0.4, yi, "%.1f%%" % vi, fontsize=8, va="center")
b.set_yticks(y); b.set_yticklabels(["no lags", "same lags in\nevery species", "lags differ\n1.2-fold", "lags differ\n1.6-fold"]); b.tick_params(axis="y", length=0, labelsize=8); b.set_xlim(0, 18); b.set_xlabel("Media with two or more states (%)"); b.set_title("Differences between species count (D = 10)", x=-0.55)
letter(a, "a", -0.2); letter(b, "b", -0.62); save(fig, "figS5_lags")
