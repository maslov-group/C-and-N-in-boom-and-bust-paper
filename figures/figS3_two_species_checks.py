"""Three checks with two species (SI S3). Data: compute/two_species_checks.py"""
from common import data, save, plt, letter
import numpy as np
Q = data("two_species_checks.json"); BLUE, ORANGE = "#1f5aa6", "#d98c1f"; ch = Q["chemostat"]
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1, 1, 0.95])); fig.subplots_adjust(left=0.085, right=0.985, top=0.87, bottom=0.2, wspace=0.5)
def log_y(a): a.set_yscale("log"); a.set_ylim(1.5, 170); a.minorticks_off(); a.set_yticks([3, 10, 30, 100]); a.set_yticklabels(["3", "10", "30", "100"]); a.axhline(100, color="0.45", lw=0.7, ls=":", zorder=1)
a, q = ax[0], Q["a"]; x = np.array(q["D"]) - 1.0
a.plot(x, 100 * np.array(q["both"]) / ch["3"], "s-", ms=3.8, lw=1.4, color=BLUE); a.plot(x, 100 * np.array(q["contested_only"]) / q["chemostat_contested_only"], "s-", ms=3.8, lw=1.4, color=ORANGE)
a.set_xscale("log"); log_y(a); a.set_xticks([0.01, 0.1, 1, 9, 99, 999]); a.set_xticklabels(["1.01", "1.1", "2", "10", "100", "1000"]); a.set_xlabel("Dilution factor D"); a.set_ylabel("Media with two states,\n% of chemostat"); a.set_title("Dilute medium, C = 3 k$_0$")
a.text(1000, 128, "contested nutrient only", color=ORANGE, fontsize=8, ha="right", va="center"); a.text(0.3, 26, "both\nnutrients", color=BLUE, fontsize=8, ha="center", va="center", linespacing=1.1)
a, q = ax[1], Q["b"]; t = np.array(q["interval"]) * np.log(10)
for key, c, lab, y in (("C3", BLUE, "C = 3 k$_0$", 24), ("C300", ORANGE, "C = 300 k$_0$", 4.9)): a.plot(t, 100 * np.array(q[key]) / ch[key[1:]], "s-", ms=3.8, lw=1.4, color=c); a.text(30, y, lab, color=c, fontsize=8, ha="center", va="center")
a.set_xscale("log"); log_y(a); a.set_ylim(0.4, 170); a.set_yticks([1, 3, 10, 30, 100]); a.set_yticklabels(["1", "3", "10", "30", "100"]); a.set_xticks([3, 6, 12, 24, 48]); a.set_xticklabels(["3", "6", "12", "24", "48"]); a.set_xlabel("Hours between transfers"); a.set_title("Interval, D = 10")
a, q = ax[2], Q["c"]; names = ["as in the paper", "ln g: 0.15", "ln g: 0.6", "ln k: 1", "ln Y: 0.2"]; y = np.arange(len(q))[::-1]
for key, face in (("D10", BLUE), ("D100", "white")): a.plot([100 * r[key] / r["chemostat"] for r in q], y, "s", ms=5.5, mfc=face, mec=BLUE, mew=1.2, zorder=3)
for r, v in zip(q, y): a.plot([100 * r["D100"] / r["chemostat"], 100 * r["D10"] / r["chemostat"]], [v, v], color="0.75", lw=1, zorder=1)
a.set_yticks(y); a.set_yticklabels(names, fontsize=8); a.tick_params(axis="y", length=0); a.set_xlim(0, 13); a.set_ylim(-0.6, 4.9); a.set_xlabel("Media with two states,\n% of chemostat"); a.set_title("Spreads of the pool")
a.text(7.4, 4.32, "D = 10", fontsize=7, ha="center", color="0.3"); a.text(3.0, 4.32, "D = 100", fontsize=7, ha="center", color="0.3")
letter(ax[0], "a", -0.38, 1.03); letter(ax[1], "b", -0.2, 1.03); letter(ax[2], "c", -0.66, 1.03)
save(fig, "figS3_two_species_checks")
