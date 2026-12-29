"""Figure S6: founder control in pairs of species against the dilution factor, without lags and with lags that grow in proportion to the time starved. (a) random pairs, (b) real phytoplankton species. Data: data/lags_random_and_real.json (compute/lags_random_and_real.py)."""
from common import data, save, plt, letter, BUST
S = data("lags_random_and_real.json"); D, X0 = S["D"], 2.2e-5
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), sharey=True, gridspec_kw=dict(wspace=0.1))
for ax, key, title, lab in ((axs[0], "random", "Random pairs of species,\ncarbon and nitrogen", (("none", 100, 6.4, "right"), ("lags", 100, 17.6, "right"))), (axs[1], "real", "Pairs of 15 phytoplankton species,\nphosphate and nitrate", (("none", 100, 1.7, "right"), ("lags", 100, 11.6, "right")))):
    s, x = S[key], [d - 1 for d in D[1:]]; ch = s["none"][0]; ax.axhline(ch, color="#404040", ls=":", lw=1)
    for k, c in (("none", "#707070"), ("lags", "#2171b5")): ax.plot([X0, x[0]], [ch, s[k][1]], ":", color=c, lw=1.2); ax.plot(x, s[k][1:], "-o", color=c, ms=3.8, lw=1.7, clip_on=False, zorder=4); print(key, k, s[k])
    for k, u, v, ha in lab: ax.text(u, v, {"none": "no lags", "lags": "with lags"}[k], color={"none": "#606060", "lags": "#2171b5"}[k], fontsize=9, ha=ha)
    ax.plot([X0], [ch], "D", color="#404040", ms=5.5, clip_on=False, zorder=6); ax.set_title(title); ax.set_xscale("log"); ax.set_xticks([X0, 1e-3, 1e-2, .1, .5, 2, 9, 99]); ax.set_xticklabels(["chemo-\nstat", "1.001", "1.01", "1.1", "1.5", "3", "10", "100"]); ax.minorticks_off(); ax.set_xlim(1.4e-5, 120); ax.set_ylim(0, 26); ax.set_xlabel(BUST)
axs[0].set_ylabel("Pairs with founder control (%)"); axs[1].tick_params(labelleft=False); letter(axs[0], "a", -0.15); letter(axs[1], "b", -0.07); save(fig, "figS6_lags_random_and_real")
