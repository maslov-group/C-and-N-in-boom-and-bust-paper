"""The critical dilution factor (SI S1, Eq. S3) against the difference of the maximal growth rates, for media of different richness. All other parameters: the pair of Figure 1."""
from common import save, plt
import numpy as np
from boombust import two_species as ts

DK, RHO_F = 0.9, 0.2                         # Delta k/k of the pair; nitrogen consumed per unit of carbon by F
TICKS = [1.01, 1.1, 2, 10, 100, 1000]
fig, a = plt.subplots(figsize=(3.9, 3.0)); dg = np.logspace(np.log10(0.002), np.log10(0.6), 4000)
for C, c, x, y in ((100, "#c9a66b", 0.083, 200), (300, "#a9743a", 0.0285, 200), (1000, "#7a4a1e", 0.0098, 200), (3000, "#3d2208", 0.0037, 200)):
    D = np.exp(np.minimum(ts.ln_critical_D(dg, DK, RHO_F * C), 50.0)); a.plot(100 * dg, D - 1, color=c, lw=1.8); a.text(100 * x, y, "C/k\n= %d" % C, color=c, fontsize=8, ha="left", va="center", linespacing=1.0)
D1 = float(np.exp(ts.ln_critical_D(0.1, DK, RHO_F * 300.0))); a.plot([10], [D1 - 1], "D", ms=6, color="#111111", mec="white", mew=0.8, zorder=5); a.plot([0.32], [0.02], "D", ms=6, color="#111111", mec="white", mew=0.8); a.text(0.42, 0.02, "pair of Figure 1", fontsize=8, color="#111111", ha="left", va="center"); print("pair of Figure 1: D_crit = %.2f" % D1)
a.set_xscale("log"); a.set_yscale("log"); a.minorticks_off(); a.set_xlim(0.2, 60); a.set_ylim(0.005, 1000); a.set_xticks([0.3, 1, 3, 10, 30]); a.set_xticklabels(["0.3", "1", "3", "10", "30"]); a.set_yticks([d - 1 for d in TICKS]); a.set_yticklabels(["%g" % d for d in TICKS])
a.set_xlabel("Difference of maximal growth rates, $\\Delta$g/g (%)"); a.set_ylabel("Critical dilution factor, D$_{\\rm crit}$"); save(fig, "figS1_critical_D")
