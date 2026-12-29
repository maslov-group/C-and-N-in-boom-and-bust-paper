"""Figure 5: irregular booms and busts. (a) biomass in one random sequence, computed here; (b) two species: data/irregular_two_species.json (compute/irregular_two_species.py);
(c) generalists: data/irregular_communities.json (compute/irregular_communities.py). Lines: regular dilution, in (c) from the larger of the samples of Figure 3c and of the same program."""
from common import data, save, plt, letter, SHADE
import numpy as np
from boombust import two_species as ts
fig = plt.figure(figsize=(7.2, 4.7)); gs = fig.add_gridspec(2, 2, height_ratios=[0.6, 1], hspace=0.42, wspace=0.27, left=0.09, right=0.985, top=0.93, bottom=0.1); a = fig.add_subplot(gs[0, :]); b = fig.add_subplot(gs[1, 0]); c = fig.add_subplot(gs[1, 1])
# a: one random sequence, biomass on a logarithmic scale
r = np.random.default_rng(4); t, X, T, Y = 0.0, 1.0, [0.0], [1.0]; q = []; peaks = []; g = 6.0
while t < 30:
    t += r.exponential(0.75) + 0.12; T += [t]; Y += [X]
    if r.random() < 0.5: X /= np.exp(r.exponential(1.6)); T += [t]; Y += [X]
    else: d = np.exp(0.7 * r.standard_normal() - .25); n = X + d; qq = np.log(n / X); q.append(qq); peaks.append((t, X, t + qq / g, n)); T += [t + qq / g]; Y += [n]; t += qq / g; X = n
q = np.array(q); D = ts.effective_D(q); A0 = np.exp(q.mean()); print("panel a: booms %d, average growth %.1f-fold, D_eff %.1f" % (len(q), A0, D))
a.plot(T, Y, color="#1f5aa6", lw=1.3); 
for u in peaks: a.plot([u[0], u[2]], [u[1], u[3]], color="#e07b00", lw=2.4, solid_capstyle="round", zorder=3)
w = max(peaks, key=lambda u: u[3] / u[1]); a.annotate("", (w[2] + 0.35, w[3]), (w[2] + 0.35, w[1]), arrowprops=dict(arrowstyle="<->", color="#b35f00", lw=1)); a.text(w[2] + 0.55, np.sqrt(w[1] * w[3]) * 0.8, "q", color="#b35f00", fontsize=9, va="center"); a.set_yscale("log"); a.set_xlim(0, 30); a.set_xticks([]); a.set_xlabel("Time"); a.set_ylabel("Total biomass\n(log scale)"); a.set_yticks([]); a.minorticks_off(); a.set_title("An irregular environment: booms (orange) and busts of random strength, in random order")
S = data("irregular_two_species.json"); x = np.array(S["D"]) - 1; COL = {30.0: "#8cc7a1", 300.0: "#2e8b57", 3000.0: "#0b4a2b"}
for i, C in enumerate(S["C"]):
    ch = S["chemostat"][i]; y = 100 * np.array(S["regular"][i]) / ch; b.plot(x, y, color=COL[C], lw=1.4, zorder=2); b.plot([p["D"] - 1 for p in S["points"]], [100 * p["share"][i] / ch for p in S["points"]], "s", ms=3.4, mfc=COL[C], mec="white", mew=0.4, zorder=3)
b.text(0.9, 42, "C/k$_0$ = 30", color="#5da97a", fontsize=8); b.text(0.135, 25.5, "300", color=COL[300.0], fontsize=8); b.text(0.11, 9, "3000", color=COL[3000.0], fontsize=8, ha="right")
b.set_title("Two species"); b.set_ylabel("Media with two or more\nstates, % of chemostat")
S5 = data("irregular_communities.json"); REG = {(r["K"], r["D"]): (r["two"], r["samples"]) for r in data("share_of_media.json")["cells"] if (r["kind"], r["C"]) == ("gen", 300)}; CH = {K: 100 * REG[K, 0][0] / REG[K, 0][1] for K in (2, 3)}
for s in S5:
    if s["kind"] == "reg" and s["media"] > REG[s["K"], s["D"]][1]: REG[s["K"], s["D"]] = (s["two_or_more"], s["media"])
for K in (2, 3):
    d = sorted((float(D), k / n) for (q, D), (k, n) in REG.items() if q == K and D > 1); c.plot([D - 1 for D, v in d], [1e4 * v / CH[K] for D, v in d], color=SHADE[K], lw=1.4)
    for s in S5:
        if s["kind"] == "env" and s["K"] == K: v = 1e4 * s["two_or_more"] / s["media"] / CH[K]; lo, hi = [1e4 * u / CH[K] for u in s["ci"]]; c.errorbar(s["D"] - 1, v, yerr=[[v - lo], [hi - v]], fmt="s", ms=4.4, mfc=SHADE[K], mec="white", mew=0.4, ecolor=SHADE[K], elinewidth=0.8, zorder=3)
c.text(0.13, 62, "K = 2", color=SHADE[2], fontsize=8); c.text(0.06, 33, "K = 3", color=SHADE[3], fontsize=8, ha="right")
c.set_title("Communities of generalists (C/k$_0$ = 300)")
for z in (b, c):
    z.set_xscale("log"); z.set_yscale("log"); z.set_xlim(7e-3, 400); z.set_ylim(1, 130); z.set_xticks([.01, .1, .5, 2, 9, 99]); z.set_xticklabels(["1.01", "1.1", "1.5", "3", "10", "100"]); z.set_yticks([1, 3, 10, 30, 100]); z.set_yticklabels(["1", "3", "10", "30", "100"]); z.minorticks_off(); z.set_xlabel("Effective bust strength (D$_{\\rm eff}$)"); z.axhline(100, color="0.45", lw=0.7, ls=":")
letter(a, "a", -0.075); letter(b, "b", -0.17); letter(c, "c", -0.13); save(fig, "fig5")
