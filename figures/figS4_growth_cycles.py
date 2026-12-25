"""Panel (a) of the figure on the extreme boom-and-bust limit (SI S4): one community of specialists over two growth cycles. Panels (b) and (c) of that figure are
drawn in LaTeX (TikZ) in the source of the paper."""
from common import save, plt
import numpy as np
from boombust import extreme_limit as el

D, T, NCYC = 100.0, 8.0, 2                                               # dilution factor, cycle length (h), cycles shown
G = np.array([[1.0, 0.8], [0.9, 0.7]]); YC = np.array([[0.5, 0.4], [0.6, 0.3]]); YN = np.array([[0.8, 0.5], [0.4, 0.9]])      # rows: carbon source, columns: nitrogen source
CM, NM = np.array([1.0, 0.6]), np.array([0.8, 1.2])                      # fresh medium
invader = (1, 2); species = [(1, 1), (2, 1), (1, 2), (2, 2)]; tau = {s: np.log(D) / G[s[0] - 1, s[1] - 1] for s in species}

# exact dynamics: exponential growth from one depletion event to the next, sampled for the drawing
B, lim, c, n = el.community(CM, NM, G, YC, YN); B[0, 1] = 3e-3            # steady state plus species (1,2) at low density
tt, BB, CC, NN = [], {s: [] for s in species}, {1: [], 2: []}, {1: [], 2: []}
for cyc in range(NCYC):
    B, c, n = B / D, (1 - 1 / D) * CM + c / D, (1 - 1 / D) * NM + n / D; end = el.growth_cycle(B, c, n, G, YC, YN); t0 = 0.0; ts, bs, cs, ns = [], [], [], []
    for t1 in [e[0] for e in end[3]] + [T]:
        on = (c > 0)[:, None] & (n > 0)[None, :]
        for x in np.linspace(0, t1 - t0, 400): d = np.where(on, B * np.expm1(G * x), 0); ts.append(t0 + x); bs.append(B + d); cs.append(np.maximum(c - (d / YC).sum(1), 0)); ns.append(np.maximum(n - (d / YN).sum(0), 0))
        B, c, n, t0 = bs[-1], np.where(cs[-1] < 1e-9, 0, cs[-1]), np.where(ns[-1] < 1e-9, 0, ns[-1]), t1
    tt.append(np.array(ts) + cyc * T)
    for s in species: BB[s].append(np.array(bs)[:, s[0] - 1, s[1] - 1])
    for i in (1, 2): CC[i].append(np.array(cs)[:, i - 1]); NN[i].append(np.array(ns)[:, i - 1])

INK, MUTED = "#0b0b0b", "#52514e"
LINE = {"c1": "#b34a00", "c2": "#f0a030", "n1": "#00697a", "n2": "#58bccb"}       # carbon sources orange, nitrogen sources teal
TEXT = {"c1": "#b34a00", "c2": "#b06c00", "n1": "#00697a", "n2": "#2a8d9c"}       # the same hues, dark enough for text
LIM = {(1, 1): "c1", (2, 1): "n1", (2, 2): "c2"}                                  # the nutrient that limits each species


def draw():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "savefig.bbox": "standard"})
    W, H = 3.95, 3.05
    fig = plt.figure(figsize=(W, H)); X0, WD = 0.50, 2.93
    ax1 = fig.add_axes([X0 / W, 1.74 / H, WD / W, 1.10 / H]); ax2 = fig.add_axes([X0 / W, 0.36 / H, WD / W, 1.24 / H])
    for ax in (ax1, ax2):
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
        ax.axvline(T, color=MUTED, lw=0.8, zorder=1); ax.set_xlim(0, 2 * T); ax.set_xticks([0, 4, 8, 12, 16])
        for cyc in range(NCYC):
            for s, k in LIM.items(): ax.axvline(tau[s] + cyc * T, color=LINE[k], lw=0.8, ls=(0, (2, 2)), zorder=0)
    for cyc in range(NCYC):
        for k, y in (("n2", NN[2][cyc]), ("c2", CC[2][cyc]), ("n1", NN[1][cyc]), ("c1", CC[1][cyc])): ax1.plot(tt[cyc], y, color=LINE[k], lw=1.5, solid_capstyle="butt", zorder=3)
        for s, k in LIM.items(): ax1.plot([tau[s] + cyc * T], [0], "o", ms=4.2, mfc=LINE[k], mec="white", mew=0.6, clip_on=False, zorder=6)
        ax1.text((cyc + 0.5) * T, 1.03, "growth cycle %d" % (cyc + 1), transform=ax1.get_xaxis_transform(), ha="center", va="bottom", fontsize=8, color=INK)
    ax1.set_ylim(0, 1.38); ax1.set_yticks([0, 0.5, 1]); ax1.set_xticklabels([]); ax1.set_ylabel("nutrient conc.")
    # nutrients are named at the start of the first cycle; the ones that run out also where they do, in the second cycle
    for k, y in (("n2", 1.30), ("c1", 1.085), ("n1", 0.895), ("c2", 0.47)):
        ax1.text(0.25, y, "$%s_%s$" % (k[0], k[1]), color=TEXT[k], fontsize=8.5, fontweight="bold", ha="left", va="center", zorder=7)
    ax1.text(2 * T + 0.25, NN[2][-1][-1], "$n_2$ is\nleft over", color=TEXT["n2"], fontsize=7, ha="left", va="center", linespacing=1.1, clip_on=False)
    for cyc in range(NCYC):
        for s, k in LIM.items(): ax2.plot(tt[cyc], BB[s][cyc], color=LINE[k], lw=1.5, zorder=3)
        ax2.plot(tt[cyc], BB[invader][cyc], color="0.45", lw=1.2, ls=(0, (4, 2)), zorder=2)
    ax2.set_yscale("log"); ax2.set_ylim(4e-6, 1.6); ax2.set_yticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]); ax2.minorticks_off()
    ax2.set_yticklabels(["$10^{-5}$", "", "$10^{-3}$", "", "$10^{-1}$", ""]); ax2.set_ylabel("population density"); ax2.set_xlabel("time (h)", labelpad=1.5)
    for s, y in (((1, 1), 0.62), ((2, 2), 0.185), ((2, 1), 0.052)):
        ax2.text(2 * T + 0.25, y, "$(%d,%d)$" % s, color=TEXT[LIM[s]], fontsize=8, ha="left", va="center", clip_on=False)
    ax2.text(2 * T + 0.25, BB[invader][-1][-1], "$(1,2)$\nwashed\nout", color="0.35", fontsize=7, ha="left", va="center", linespacing=1.1, clip_on=False)
    ax2.text(1.15, 1.35e-5, "$(1,2)$ grows\nonly 40-fold", color="0.35", fontsize=7, ha="left", va="center", linespacing=1.15, zorder=5)
    for ax in (ax1, ax2): ax.yaxis.set_label_coords(-0.125, 0.5)
    return fig


save(draw(), "figS4_growth_cycles")
