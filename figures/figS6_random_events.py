"""Random booms and busts against regular serial dilution (SI S6). Data: compute/random_events.py"""
from common import data, save, plt, letter
import numpy as np
E = data("random_events.json")["environments"]; r = np.array([[100 * e[k] / e["chemostat"] for k in ("random", "regular_average", "regular_D_eff")] for e in E]); T = [2, 5, 10, 20, 50, 100]
fig, ax = plt.subplots(1, 2, figsize=(5.6, 2.7)); fig.subplots_adjust(left=0.11, right=0.985, top=0.87, bottom=0.19, wspace=0.38)
for a, j, t in ((ax[0], 1, "at the averages"), (ax[1], 2, "at D$_{\\rm eff}$")):
    a.plot([1.5, 100], [1.5, 100], color="0.55", lw=0.8); a.plot(r[:, j], r[:, 0], "s", ms=4.5, color="#4f8fcd", mec="white", mew=0.4)
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(1.5, 100); a.set_ylim(1.5, 100); a.minorticks_off(); a.set_xticks(T); a.set_xticklabels(T); a.set_yticks(T); a.set_yticklabels(T); a.set_title("Regular dilution " + t); a.set_xlabel("Regular, % of chemostat")
ax[0].set_ylabel("Random, % of chemostat"); letter(ax[0], "a", -0.3); letter(ax[1], "b", -0.25); save(fig, "figS6_random_events")
print("random / regular at the averages: median %.2f (%.2f to %.2f); random / regular at D_eff: median %.2f (%.2f to %.2f)" % (np.median(r[:, 0] / r[:, 1]), *(np.quantile(r[:, 0] / r[:, 1], q) for q in (0, 1)), np.median(r[:, 0] / r[:, 2]), *(np.quantile(r[:, 0] / r[:, 2], q) for q in (0, 1))))
