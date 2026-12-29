"""Figure 2: founder control in pairs of real phytoplankton species, against the dilution factor. (a) phosphate of the medium fixed, nitrate varied; (b) nitrate fixed, phosphate varied. Data: data/real_species.json (compute/real_species.py)."""
from common import data, save, plt, letter, BUST
S = data("real_species.json"); D, n, X0 = S["D"], S["pairs"], 4e-4
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.0), sharey=True, gridspec_kw=dict(wspace=0.1))
for ax, key, unit, col, lab in ((axs[0], "fixed_P", "phosphate", {"0.3": "#9ecae1", "1": "#4292c6", "10": "#08306b"}, {"0.3": (130, 4.9, "right", "#4a90b8"), "1": (.066, 4.9, "center", "#2171b5"), "10": (7e-3, 4.7, "right", "#08306b")}),
                                (axs[1], "fixed_N", "nitrate", {"5": "#a6d49f", "16": "#3f9b4f", "160": "#0b4a23"}, {"5": (130, 4.0, "right", "#5da955"), "16": (.053, 6.3, "center", "#2e7d3c"), "160": (9e-3, 4.7, "right", "#0b4a23")})):
    for c, color in col.items():
        x = [X0] + [d - 1 for d in D[1:]]; y = [100 * k / n for k in S[key][c]]; print(key, c, [round(v, 1) for v in y])
        ax.plot(x[:2], y[:2], ":", color=color, lw=1.3); ax.plot(x[1:], y[1:], "-o", color=color, ms=4, lw=1.5, clip_on=False, zorder=3)
        u, v, ha, tc = lab[c]; ax.text(u, v, "%s µM%s" % (c, " " + unit if u == 130 else ""), color=tc, fontsize=8, ha=ha, va="center")
    ax.plot([X0], [100 * S[key][list(col)[0]][0] / n], "D", color="#404040", ms=5.5, zorder=5, clip_on=False)
    ax.set_xscale("log"); ax.set_xticks([X0, .01, .1, .5, 2, 9, 99]); ax.set_xticklabels(["chemo-\nstat", "1.01", "1.1", "1.5", "3", "10", "100"]); ax.minorticks_off(); ax.set_xlim(2.4e-4, 140); ax.set_ylim(0, 13); ax.set_yticks([0, 2, 4, 6, 8, 10, 12]); ax.set_xlabel(BUST)
axs[0].set_ylabel("Pairs with founder control (%)"); axs[1].tick_params(labelleft=False); letter(axs[0], "a", -0.13); letter(axs[1], "b", -0.06); save(fig, "fig2")
