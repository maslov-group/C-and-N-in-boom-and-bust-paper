"""Figure S7: communities that oscillate are rare, and busts remove them. Share of random media with two or more stable states and share in which the community oscillates, in the
same pools of generalists (K = 3, C = 300 k0, independent half-saturation constants). Data: data/oscillations.json (compute/oscillations.py)."""
from common import data, save, plt, BUST
import numpy as np
S = data("oscillations.json"); XC, YLO = 6e-4, 4e-4
def interval(k, n, z=1.96): p = k / n; m = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return 100 * (m - h), 100 * (m + h)
fig, a = plt.subplots(figsize=(4.9, 3.5))
for rows, key, c, m, lab, x, y in ((S["states"], "two_or_more", "#1f5aa6", "s", "two or more stable states", 2.2, 4.2), ([r for r in S["oscillations"] if r["rule"] == "independent"], "oscillate", "#c8553d", "o", "oscillations", 0.28, 0.0045)):
    r0 = [r for r in rows if r["D"] == 0][0]; rows = [r for r in rows if r["D"] > 1]; X = np.array([r["D"] - 1 for r in rows]); v = np.array([100 * r[key] / r["media"] for r in rows]); ok = v > 0
    e = np.array([interval(r[key], r["media"]) for r in rows]); v0 = 100 * r0[key] / r0["media"]; e0 = interval(r0[key], r0["media"]); print(lab, round(v0, 4), dict(zip([r["D"] for r in rows], v.round(4))))
    a.plot([XC, X[0]], [v0, v[0]], ls=(0, (1, 1.6)), color=c, lw=1.4); a.plot(X, np.where(ok, v, 0.2 * YLO), "-", color=c, lw=1.4)
    a.errorbar(np.r_[XC, X[ok]], np.r_[v0, v[ok]], yerr=[np.r_[v0 - e0[0], v[ok] - e[ok, 0]], np.r_[e0[1] - v0, e[ok, 1] - v[ok]]], fmt=m, ms=5, color=c, elinewidth=0.8, clip_on=False); a.text(x, y, lab, color=c, fontsize=8, ha="left" if m == "s" else "right", va="center")
a.set_xscale("log"); a.set_yscale("log"); a.minorticks_off(); a.set_xlim(3.8e-4, 2000); a.set_ylim(YLO, 60); a.set_xticks([XC, .01, .1, .5, 2, 9, 99, 999]); a.set_xticklabels(["chem.", "1.01", "1.1", "1.5", "3", "10", "100", "1000"])
a.set_yticks([1e-3, 1e-2, 0.1, 1, 10]); a.set_yticklabels(["0.001", "0.01", "0.1", "1", "10"]); a.set_xlabel(BUST); a.set_ylabel("Random media (%)"); save(fig, "figS7_oscillations")
