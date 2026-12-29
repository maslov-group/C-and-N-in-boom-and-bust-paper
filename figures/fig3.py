"""Figure 3: share of random media with two or more stable states.
(a) in the chemostat against K; (b) generalists with K = 2 against D and C/k0; (c, d) against D at C = 300 k0; (e, f) against C/k0 at D = 1.5, in percent of the chemostat share.
K = 1 (two species) is computed exactly: data/two_species_map.json (compute/two_species_map.py). K = 2 to 4: data/share_of_media.json (compute/share_of_media.py)."""
from common import data, save, plt, letter, marker, SHADE, BUST, BOOM
import numpy as np
from matplotlib.colors import LogNorm

T = data("two_species_map.json"); R = {(r["kind"], r["K"], r["D"], r["C"]): r for r in data("share_of_media.json")["cells"] if r["kind"] != "two"}
R.update({("two", 1, d, c): dict(two=T["count"][i][j], samples=T["pairs"]) for i, c in enumerate(T["C"]) for j, d in enumerate(T["D"])})      # K = 1: exact
R.update({("two", 1, q["D"], q["C"]): dict(two=q["count"], samples=T["pairs"]) for q in T["also"]})
GEN, SPEC = [("two", 1), ("gen", 2), ("gen", 3), ("gen", 4)], [("spec", 2), ("spec", 3), ("spec", 4)]; D_ROW = 1.5; YLO, XC = 0.5, 0.0005           # panels e and f; lower edge; place of the chemostat

def interval(k, n, z=1.96):
    p = k / n; m = (p + z * z / 2 / n) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n); return m - h, m + h
chem = lambda kind, K, C: R[kind, K, 0, C]["two"] / R[kind, K, 0, C]["samples"]
def left(kind, K, D, C): r = R[kind, K, D, C]; c = chem(kind, K, C); return [100 * v / c for v in (r["two"] / r["samples"], *interval(r["two"], r["samples"]))]
def curve(a, x, V, kind, K):
    """a point without any medium with two states lies below the panel: the line leaves through the lower edge"""
    v, lo, hi = np.array(V).T; s = marker(kind, K); ls = s.pop("ls"); w = np.where(v > 0, v, 0.2 * YLO); ok = v > 0; a.plot(x, w, ls=ls, lw=s["lw"], color=s["color"], zorder=2 + K); x = np.array(x)
    a.errorbar(x[ok], v[ok], yerr=[v[ok] - np.maximum(lo[ok], 0.2 * YLO), hi[ok] - v[ok]], ls="none", elinewidth=0.7, zorder=3 + K, **s); return w

fig, axes = plt.subplots(3, 2, figsize=(7.2, 8.6), gridspec_kw=dict(height_ratios=[0.9, 1, 1])); fig.subplots_adjust(left=0.105, right=0.975, top=0.962, bottom=0.062, hspace=0.5, wspace=0.3); (aK, aB), (aG, aS), (aE, aF) = axes
for ks, ls in ((GEN, "-"), (SPEC, (0, (4, 2)))):
    v = [100 * chem(k, K, 300) for k, K in ks]; aK.plot([K for k, K in ks], v, ls=ls, color="0.55", lw=1.3, zorder=2)
    for (k, K), y in zip(ks, v): s = marker(k, K); s.update(ls="none", ms=s["ms"] + 2.5); aK.plot([K], [y], zorder=5, **s)
aK.set_yscale("log"); aK.set_ylim(0.2, 70); aK.set_xlim(0.6, 4.4); aK.minorticks_off(); aK.set_xticks([1, 2, 3, 4]); aK.set_yticks([0.3, 1, 3, 10, 30]); aK.set_yticklabels(["0.3", "1", "3", "10", "30"])
aK.set_xlabel("K, number of resources per essential nutrient"); aK.set_ylabel("Media with two or\nmore states (%)"); aK.set_title("Chemostat (C = 300 k$_0$)"); aK.text(1.05, 26, "generalists", fontsize=8, color="0.25"); aK.text(2.75, 0.45, "specialists", fontsize=8, color="0.25")

DS, CM = [0, 1.01, 1.03, 1.1, 1.5, 3, 10, 100, 1000], [3, 10, 30, 100, 300, 1000, 3000]; norm, cm = LogNorm(0.1, 14), plt.get_cmap("viridis")
Z = np.array([[100 * R["gen", 2, d, c]["two"] / R["gen", 2, d, c]["samples"] if ("gen", 2, d, c) in R else np.nan for d in DS] for c in CM]); print("K = 2:", Z.round(2).tolist())
im = aB.imshow(Z, origin="lower", aspect="auto", cmap=cm, norm=norm)
for i in range(Z.shape[0]):
    for j in np.where(np.isfinite(Z[i]))[0]: c = cm(norm(max(Z[i, j], 0.1))); aB.text(j, i, ("%.0f" if Z[i, j] >= 9.95 else "%.1f" if Z[i, j] >= 0.095 else "%.2f") % Z[i, j], ha="center", va="center", fontsize=6.5, color="white" if np.dot(c[:3], (0.299, 0.587, 0.114)) < 0.55 else "black")
aB.axvline(0.5, color="white", lw=2.5); aB.set_xticks(range(len(DS))); aB.set_xticklabels(["chem."] + ["%g" % d for d in DS[1:]], fontsize=6.5); aB.set_yticks(range(len(CM))); aB.set_yticklabels(["%g" % c for c in CM]); aB.tick_params(length=0)
for s in aB.spines.values(): s.set_visible(False)
aB.set_xlabel(BUST); aB.set_ylabel(BOOM); aB.set_title("Generalists, K = 2: media with\ntwo or more states (%)")

for a, ks, t in ((aG, GEN, "Generalists (C = 300 k$_0$)"), (aS, SPEC, "Specialists (C = 300 k$_0$)")):
    a.axhline(100, color="0.45", lw=0.7, ls=":", zorder=1)
    for kind, K in ks:
        D = sorted(d for k, q, d, C in R if (k, q, C) == (kind, K, 300) and 1 < d <= 1000); v = curve(a, [d - 1 for d in D], [left(kind, K, d, 300) for d in D], kind, K); a.plot([XC, D[0] - 1], [100, v[0]], ls=(0, (1, 1.6)), lw=1.3, color=SHADE[K], zorder=3 + K)
    a.plot([XC], [100], "D", ms=5, color="0.25", zorder=9, clip_on=False); a.set_xscale("log"); a.set_xlim(0.0003, 2500); a.set_xticks([XC, 0.01, 0.1, 0.5, 2, 9, 99, 999]); a.set_xticklabels(["chem.", "1.01", "1.1", "1.5", "3", "10", "100", "1000"]); a.set_xlabel(BUST); a.set_title(t)
for a, ks, t in ((aE, GEN, "Generalists (D = %g)"), (aF, SPEC, "Specialists (D = %g)")):
    a.axhline(100, color="0.45", lw=0.7, ls=":", zorder=1); CS = [3, 10, 30, 100, 300, 1000, 3000]
    for kind, K in ks: C = [c for c in CS if (kind, K, D_ROW, c) in R]; curve(a, C, [left(kind, K, D_ROW, c) for c in C], kind, K)
    a.set_xscale("log"); a.set_xlim(2.2, 4200); a.set_xticks(CS); a.set_xticklabels(["%g" % c for c in CS]); a.set_xlabel(BOOM); a.set_title(t % D_ROW)
for a in (aG, aS, aE, aF): a.set_yscale("log"); a.set_ylim(YLO, 200); a.minorticks_off(); a.set_yticks([1, 3, 10, 30, 100]); a.set_yticklabels(["1", "3", "10", "30", "100"]); a.set_ylabel("Media with two or more\nstates, % of chemostat")
for a, l in zip(axes.ravel(), "abcdef"): letter(a, l, -0.2, 1.05)
save(fig, "fig3")
