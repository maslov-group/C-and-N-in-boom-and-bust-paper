"""Figure 3: from the chemostat to the extreme boom-and-bust limit.
(a) one pool of four specialists: which species persist, against the split of carbon and of nitrogen between their two sources (compute/state_maps.py);
(b) random pools at D = 100: how often the community is the one predicted for the limit, against the richness of the medium (compute/limit_accuracy.py)."""
from common import data, save, plt, letter
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

M = data("state_maps.json"); L = data("limit_accuracy.json"); TWO, OTHER = "#2b2b2b", "#e4e4e4"
PAL = ["#8fbde0", "#f6b26b", "#9ed39a", "#c3b1e1", "#f4a6c0", "#e6d36a", "#8fd0c9", "#c9a27e", "#b5b5b5"]
name = lambda q: " + ".join("%d%d" % (i // 2 + 1, i % 2 + 1) for i in range(4) if q >> i & 1)
RULE, RULE21 = np.array(M["rule"]), np.array(M["rule21"])
image = lambda key: np.array([[-2 if len(s) > 1 else (s[0] if s else -1) for s in r] for r in M["maps"][key]])      # -2: two or more states, -1: nothing settled
maps = [("Chemostat", "chemostat")] + [("D = " + d, d) for d in ("1.5", "3", "10", "30", "100", "1000")] + [("D = 1000, 3000 k$_0$", "1000, C = 3000")]
maps = [(t, image(k), RULE if k == "chemostat" else RULE21) for t, k in maps] + [("Rule of the limit", RULE, RULE)]
every = np.concatenate([Z.ravel() for t, Z, R in maps]); codes = sorted({int(q) for q in every if q >= 0}, key=lambda q: -1000 * int((RULE == q).sum()) - int((every == q).sum()))
big = [q for q in codes if (every == q).mean() > 0.03][:9]; col = {q: PAL[i] for i, q in enumerate(big)}; lut = [TWO, "#ffffff"] + [col.get(q, OTHER) for q in codes]; pos = {q: i + 2 for i, q in enumerate(codes)}; pos.update({-2: 0, -1: 1})

fig = plt.figure(figsize=(7.2, 6.9)); gs = fig.add_gridspec(3, 5, height_ratios=[1, 1, 1.35], left=0.08, right=0.985, top=0.955, bottom=0.07, hspace=0.5, wspace=0.14)
for i, (t, Z, R) in enumerate(maps):
    a = fig.add_subplot(gs[i // 5, i % 5]); two = 100 * float((Z == -2).mean()); ok = 100 * float(np.mean(Z == R)); print("%-24s two states %5.1f%%   species as in the rule %3.0f%%" % (t, two, ok))
    a.imshow(np.vectorize(pos.get)(Z), origin="lower", extent=(0, 1, 0, 1), cmap=ListedColormap(lut), vmin=-0.5, vmax=len(lut) - 0.5, interpolation="nearest", aspect="equal")
    a.set_xticks([0, 0.5, 1]); a.set_xticklabels(["0", "0.5", "1"]); a.set_yticks([0, 0.5, 1]); a.set_yticklabels(["0", "0.5", "1"] if i % 5 == 0 else []); a.set_title(t, fontsize=8)
    if i < len(maps) - 1: a.text(0.05, 0.05, ("two states: %.0f%%" if two >= 0.95 else "two states: %.1f%%") % two if two > 0 else "as in the rule: %.0f%%" % ok, transform=a.transAxes, fontsize=7, ha="left", va="bottom", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9))
    if i % 5 == 0: a.set_ylabel("Share of nitrogen\nsource 1")
    if i == 7: a.set_xlabel("Share of carbon source 1 in the carbon supply")
    if i == 0: first = a
k = fig.add_subplot(gs[1, 4]); k.axis("off")
h = [Patch(fc=TWO, ec="none", label="two stable states")] + [Patch(fc=col[q], ec="none", label=name(q)) for q in big] + ([Patch(fc=OTHER, ec="0.6", lw=0.4, label="other, small")] if len(big) < len(codes) else [])
k.legend(handles=h, loc="center left", bbox_to_anchor=(-0.12, 0.5), fontsize=7, title="Species present", title_fontsize=8, handlelength=1.1, labelspacing=0.22)._legend_box.align = "left"

b = fig.add_subplot(gs[2, 0:4]); CS = sorted({r["C"] for r in L})
share = lambda kind, K, C: next(100 * r["as_predicted"] / r["media"] for r in L if (r["kind"], r["K"], r["C"]) == (kind, K, C))
for kind, c, st, lab, x, y, ha in (("gen", "#1f5aa6", dict(marker="s", ms=5, mfc="#1f5aa6", ls="-"), "generalists:\nthe fastest species alone", 60, 88, "right"), ("spec", "#b5651d", dict(marker="o", ms=5.6, mfc="white", mew=1.5, ls=(0, (4, 2))), "specialists:\nthe rule of the limit", 260, 30, "left")):
    V = np.array([[share(kind, K, C) for C in CS] for K in (2, 3, 4)]); b.fill_between(CS, V.min(0), V.max(0), color=c, alpha=0.16, lw=0, zorder=2); b.plot(CS, V.mean(0), color=c, lw=1.5, zorder=4, **st); b.text(x, y, lab, color=c, fontsize=8, ha=ha, va="center"); print(kind, "K = 2, 3, 4:", V.round().astype(int).tolist())
b.set_xscale("log"); b.set_ylim(0, 104); b.set_xlim(7, 14000); b.minorticks_off(); b.set_xticks(CS); b.set_xticklabels(["%g" % c for c in CS]); b.set_yticks([0, 25, 50, 75, 100])
b.set_xlabel("Richness of the medium, C/k$_0$"); b.set_ylabel("Community as predicted\n(% of media)"); b.set_title("Random pools at D = 100: the prediction holds in rich media")
letter(first, "a", -0.5, 1.08); letter(b, "b", -0.13, 1.12); save(fig, "fig3")
