"""Figure 1: founder control gives way to coexistence as the dilution factor and the richness of the medium grow.
(a) growth rates of the two species during one boom, computed here; (b) who is there, and stability landscapes: data/fig1_landscapes.json;
(c) width of the window of media with alternative stable states: data/fig1_map.json (both files: compute/fig1_data.py)."""
from common import data, save, plt
import numpy as np
import matplotlib.patheffects as pe
from matplotlib.colors import ListedColormap, Normalize
from scipy.optimize import brentq
from boombust import example_pair as ep, two_species as ts

INK, MUTED, GREY = "#0b0b0b", "#52514e", "#b9b8b3"
FCOL, SCOL, FSH, SSH = "#c0392b", "#2a78d6", "#f4b6ac", "#a9cdf2"        # species F and S: lines and areas
GREEN, PURPLE = "#1f7a4d", "#7b2d8e"                                     # alternative stable states and coexistence
MAP_NEG = [[0.30, 0.08, 0.42], [0.55, 0.33, 0.68], [0.78, 0.66, 0.86], [0.95, 0.91, 0.97]]
MAP_POS = [[0.94, 0.98, 0.95], [0.66, 0.86, 0.73], [0.25, 0.62, 0.42], [0.05, 0.33, 0.19]]
DS = (1.05, 1.3, 4.0)                                                    # dilution factors of the three columns


def draw():
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED, "axes.linewidth": 0.6,
                         "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "xtick.minor.size": 1.5, "ytick.minor.size": 1.5, "xtick.minor.width": 0.4, "ytick.minor.width": 0.4, "savefig.bbox": "standard", "axes.titlelocation": "center"})
    halo = [pe.Stroke(linewidth=2.0, foreground="white"), pe.Normal()]; thin = [pe.Stroke(linewidth=1.6, foreground="white"), pe.Normal()]
    def clean(ax, left=True):
        for s_ in ("top", "right") + (() if left else ("left",)): ax.spines[s_].set_visible(False)
    NX = 60.0                                                            # nitrogen of the closing medium, N = rho_F C, in units of k

    # ---------------- layout, in inches; vertical positions are measured from the top edge ----------------
    W, H = 6.5, 5.06
    XL0, WL = 0.66, 1.85                       # left column: left edge and width of its two plots
    XM, WM, GM = 3.66, 0.83, 0.155             # 3 x 3 block: left edge of the first column, width of a column, gap
    R1, H1 = 0.62, 1.15                        # row 1: growth rates during one boom
    RN = 0.33                                  # top edge of the plot against nitrogen (same bottom edge as row 1)
    R2, H2 = 2.59, 1.00                        # row 2: who is there
    R3, H3 = 4.15, 0.55                        # row 3: landscape
    MT, MH = 2.82, 1.88                        # map of panel (c): top edge and height
    TT = 2.17                                  # top of the titles of (b) and (c)
    fig = plt.figure(figsize=(W, H))
    A = lambda x, top, w, h: fig.add_axes([x / W, 1 - (top + h) / H, w / W, h / H])
    T = lambda x, top, s, **kw: fig.text(x / W, 1 - top / H, s, **kw)
    TIT = dict(fontsize=9, fontweight="bold", color=INK, ha="left", va="top")
    col_x = [XM + j * (WM + GM) for j in range(3)]

    # ---------------- (a) growth rates against nitrogen (left) and during one boom (right, row 1 of the block) ----------------
    out = {D: ep.boom(D, 300.0, NX) for D in DS}; Dc = ep.critical_D(300.0); g = ep.rates()
    xs = np.logspace(-2.3, np.log10(200), 600); cS = 288 + xs / 5; muS, muF = ep.mu_one(ep.S, cS, xs, g), ep.mu_one(ep.F, cS, xs, g)
    xc = brentq(lambda n: ep.mu_one(ep.F, 288 + n / 5, n, g) - ep.mu_one(ep.S, 288 + n / 5, n, g), 0.5, 50)      # nitrogen level at which both grow equally fast
    T(0.08, 0.05, "(a)  Why nutrient booms favor the fast species", **TIT)
    ax = A(XL0, RN, WL, R1 + H1 - RN)
    ax.axvspan(xs[0], xc, color=SSH, alpha=0.40, lw=0); ax.axvspan(xc, xs[-1], color=FSH, alpha=0.50, lw=0)
    ax.plot(xs, muS, color=SCOL, lw=1.4); ax.plot(xs, muF, color=FCOL, lw=1.4)
    ax.text(0.14, 0.88, "S", color=SCOL, fontsize=9, fontweight="bold"); ax.text(0.62, 0.20, "F", color=FCOL, fontsize=9, fontweight="bold")
    ax.text(0.2, 1.35, "S grows faster", color=SCOL, fontsize=7, ha="center", va="center"); ax.text(np.sqrt(xc * xs[-1]), 1.35, "F grows\nfaster", color=FCOL, fontsize=7, ha="center", va="center", linespacing=1.0)
    ax.set_xscale("log"); ax.set_xlim(xs[0], xs[-1]); ax.set_ylim(0, 1.55); ax.set_yticks([0, 0.5, 1])
    ax.set_xticks([0.01, 0.1, 1, 10, 100]); ax.set_xticklabels(["0.01", "0.1", "1", "10", "100"])
    ax.set_xlabel("nitrogen (units of $k$)"); ax.set_ylabel("growth rate (units of $g_S$)", fontsize=7.5); clean(ax)
    first = []                                                           # first plot of each row of the block, for its row label
    for j, D in enumerate(DS):
        r = out[D]; t = r["t"]; gain = float(r["gain"]); ax = A(col_x[j], R1, WM, H1)
        ax.fill_between(t, r["muS"], r["muF"], where=r["muF"] >= r["muS"], color=FSH, lw=0)
        ax.fill_between(t, r["muS"], r["muF"], where=r["muS"] >= r["muF"], color=SSH, lw=0)
        ax.plot(t, r["muS"], color=SCOL, lw=1.3); ax.plot(t, r["muF"], color=FCOL, lw=1.3)
        ticks = {1.05: [0, 0.04, 0.08], 1.3: [0, 0.1, 0.2, 0.3], 4.0: [0, 0.5, 1, 1.5]}[D]
        ax.set_xlim(0, t[-1] * 1.13); ax.set_xticks(ticks); ax.set_xticklabels(["%g" % v for v in ticks])
        ax.set_ylim(0, 1.55); ax.set_yticks([0, 0.5, 1]); clean(ax)
        if j: ax.set_yticklabels([])
        else: ax.set_ylabel("growth rate", fontsize=8); first.append(ax)
        ax.set_title("D = %g" % D, fontsize=8, color=INK, pad=4, linespacing=1.15)
        pct = abs(np.expm1(gain)) * 100                                  # F multiplies e^gain times more than S during one cycle
        verdict = "F %s %s%%\nper cycle" % ("gains" if gain > 0 else "loses", ("%.1f" if pct < 3 else "%.0f") % pct)
        ax.text(0.5, 1.37, verdict, transform=ax.get_yaxis_transform(), fontsize=7, color=INK, ha="center", va="center", fontweight="bold", linespacing=1.1)
    T(col_x[1] + WM / 2, R1 + H1 + 0.31, "time since the transfer (units of $1/g_S$)", fontsize=8, color=INK, ha="center", va="center")

    # ---------------- (b) who is there and the landscape, rows 2 and 3 of the block ----------------
    R = {r["D"]: r for r in data("fig1_landscapes.json")}
    def landscape(r):
        pts = [(r["fstar"], 0.0)]
        for F, V in r["paths"]: pts += list(zip(F, V))
        pts = np.array(sorted(pts)); f, v = pts[:, 0], pts[:, 1]; keep = np.r_[True, np.diff(f) > 1e-9]; f, v = f[keep], v[keep]
        sa = r.get("s0", v[0] / (f[0] * (1 - f[0]))) if not r["bist"] else v[0] / (f[0] * (1 - f[0])); sb = v[-1] / (f[-1] * (1 - f[-1]))
        gg = np.linspace(0, 1, 4001); vv = np.interp(gg, f, v)
        vv = np.where(gg < f[0], gg * (1 - gg) * sa, vv); vv = np.where(gg > f[-1], gg * (1 - gg) * sb, vv)
        return gg, -np.concatenate([[0], np.cumsum(0.5 * (vv[1:] + vv[:-1]) * np.diff(gg))])
    T(XM - 0.50, TT, "(b)  Founder control fades\n       as the dilution factor grows", linespacing=1.25, **TIT)
    XL = (-1.75, 1.25)
    for j, D in enumerate(DS):
        r = R[D]; x1, x2, bi = r["x1"], r["x2"], r["bist"]; lo, hi = min(x1, x2), max(x1, x2); col = GREEN if bi else PURPLE
        ax = A(col_x[j], R2, WM, H2); ax.axvspan(lo, hi, color=col, alpha=0.16 if bi else 0.32, lw=0)
        ax.plot([XL[0], x1], [0, 0], color=INK, lw=1.4, solid_capstyle="butt"); ax.plot([x2, XL[1]], [1, 1], color=INK, lw=1.4, solid_capstyle="butt")
        fs, xm = np.array(r["fs"], float), np.array(r["xs"], float); ok = np.isfinite(fs); xb = np.r_[x2, xm[ok], x1] if bi else np.r_[x1, xm[ok], x2]; fb = np.r_[1.0, fs[ok], 0.0] if bi else np.r_[0.0, fs[ok], 1.0]
        ax.plot(xb, fb, color=col, lw=1.3, ls=(0, (3, 2)) if bi else "-")
        if bi:
            ax.annotate("", xy=(x1, 0.94), xytext=(x1, 0.06), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.7, mutation_scale=7))
            ax.annotate("", xy=(x2, 0.06), xytext=(x2, 0.94), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.7, mutation_scale=7))
        w = hi - lo
        if bi: ax.text(0.5 * (XL[0] + XL[1]), 1.13, "either S or F:\n%.1f decades" % w, ha="center", fontsize=7, color=col, va="bottom", linespacing=1.1)
        else: ax.text(hi + 0.12, 0.47, "S and F\ncoexist:\n%.2f\ndecades" % w, ha="left", fontsize=7, color=col, va="center", linespacing=1.1)
        ax.plot([r["xh"]], [-0.2], marker="^", ms=4, color=INK, clip_on=False, zorder=10); ax.tick_params(axis="x", pad=7)
        ax.set_xlim(*XL); ax.set_ylim(-0.12, 1.62); ax.set_xticks([-1, 0, 1]); ax.set_xticklabels(["0.1", "1", "10"])
        ax.set_yticks([0, 1]); ax.set_yticklabels(["S", "F"] if j == 0 else ["", ""], fontsize=8); clean(ax)
        ax.set_xlabel("medium N:C", fontsize=7.5, labelpad=1.5)
        if j == 0: ax.set_ylabel("who is there", fontsize=8); first.append(ax)
        ax = A(col_x[j], R3, WM, H3); gg, U = landscape(r); span = np.ptp(U); V = (U - U.min()) / span * 0.60 + 0.07
        ax.plot(gg, V, color=INK, lw=1.3); ax.fill_between(gg, V, 0, color=GREY, alpha=0.35, lw=0)
        if bi:
            ax.plot([0.05], [V[0] + 0.11], "o", ms=6, color=SCOL, mec="white", mew=0.6, clip_on=False); ax.plot([0.95], [V[-1] + 0.11], "o", ms=6, color=FCOL, mec="white", mew=0.6, clip_on=False)
        else:
            kk = np.argmin(U); ax.plot([gg[kk]], [V[kk] + 0.11], marker="o", ms=6, fillstyle="left", color=SCOL, markerfacecoloralt=FCOL, mec="white", mew=0.6, ls="none")
        ax.text(0.5, 1.0, "N:C = %.2g" % 10 ** r["xh"], transform=ax.transAxes, ha="center", va="bottom", fontsize=7, color=MUTED)
        ax.set_xlim(-0.03, 1.03); ax.set_ylim(0, 1.0); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["S", "50:50", "F"]); ax.set_yticks([]); clean(ax, left=False)
        ax.set_xlabel("share of F", fontsize=7.5, labelpad=1.5)
        if j == 0: ax.set_ylabel("landscape", fontsize=8); first.append(ax)
    for ax in first: ax.yaxis.set_label_coords(-0.40, 0.5)             # the three row labels on one vertical line

    # ---------------- (c) window width in the plane of Fig. 2: dilution factor (bust) against the richness of the medium ----------------
    G = data("fig1_map.json"); Wd, CG, DM1 = np.array(G["width"], float), np.array(G["C"]), np.array(G["D_minus_1"]); dk, dg, rhoF = 0.9, 0.1, 0.2
    wpos, wneg, ncol = 1.4, 0.3, 255
    def ramp(a, m): tt = np.linspace(0, 1, len(a)); return np.column_stack([np.interp(np.linspace(0, 1, m), tt, np.array(a)[:, q]) for q in range(3)])
    nb = round(ncol * wneg / (wneg + wpos))
    cmap = ListedColormap(np.vstack([ramp(MAP_NEG, nb), ramp(MAP_POS, ncol - nb)]))
    cmap.set_bad("#eeeeea"); norm = Normalize(-wneg, wpos)
    def edges(v):
        l = np.log10(v); e = np.concatenate([[l[0] - (l[1] - l[0]) / 2], (l[1:] + l[:-1]) / 2, [l[-1] + (l[-1] - l[-2]) / 2]]); return 10 ** e
    MT2, MH2, LINE = 2.72, 1.98, "#111111"                               # the map: top edge and height; color of the critical line and of D_crit
    T(0.08, TT, "(c)  Where founder control survives", **TIT)
    T(0.38, TT + 0.17, "for $\\Delta k/k=0.9$ and $\\Delta g/g=0.1$", fontsize=8, color=INK, ha="left", va="top")
    axc = A(XL0, MT2, WL, MH2)
    m = axc.pcolormesh(edges(DM1), edges(CG), np.ma.masked_invalid(Wd), cmap=cmap, norm=norm, shading="flat", rasterized=True)
    xl, yl = (0.003, 1000.0), (3.0, 3000.0)
    def crit(D): return brentq(lambda X: ts.scarcity(X, D) - dg / dk, 1e-6, 1e7) / rhoF        # C/k at which Eq. 5 holds with equality (nitrogen, X = rho_F C)
    Dl = 1 + np.logspace(np.log10(0.002), np.log10(1500), 300); axc.plot(Dl - 1, [crit(D) for D in Dl], color=LINE, lw=1.7, path_effects=halo, zorder=5)
    axc.set_xscale("log"); axc.set_yscale("log"); axc.set_xlim(*xl); axc.set_ylim(*yl)
    for D in DS: axc.plot(D - 1, 300.0, "o", ms=4.5, mfc="white", mec=INK, mew=0.9, zorder=8)                         # the three columns of the block
    axc.plot(Dc - 1, 300.0, "D", ms=5, mfc=LINE, mec="white", mew=0.8, zorder=9)
    axc.text((Dc - 1) * 0.80, 300.0 * 0.80, "$D_{\\rm crit}$", color=LINE, fontsize=8, fontweight="bold", ha="right", va="top", path_effects=thin, zorder=9)
    LABELS_C = [(0.12, 17.0, "ALTERNATIVE\nSTABLE STATES", dict(color="white", ha="center", va="center", path_effects=[pe.Stroke(linewidth=1.4, foreground="#0d5533"), pe.Normal()])),
                (12.0, 1000.0, "UNIQUE COMMUNITY\nSTATE IN WHICH TWO\nSPECIES COEXIST", dict(ha="center", va="center", color="white", path_effects=[pe.Stroke(linewidth=1.0, foreground="#4a1a5c"), pe.Normal()]))]
    for (tx, ty, s, kw) in LABELS_C:
        axc.text(tx, ty, s, **{**dict(fontsize=7, fontweight="bold", linespacing=1.2, zorder=7), **kw})
    Dt = [1.01, 1.1, 2, 10, 100, 1000]; yt = [3, 10, 30, 100, 300, 1000, 3000]        # ticks labeled with D itself, placed at D - 1 on the logarithmic axis
    axc.set_xticks([d - 1 for d in Dt]); axc.set_xticklabels(["%g" % d for d in Dt]); axc.set_yticks(yt); axc.set_yticklabels(["%g" % t for t in yt]); axc.minorticks_off()
    axc.set_xlabel("dilution factor $D$  (log scale of $D-1$)", labelpad=1.5); axc.set_ylabel("richness of the medium,  $C/k$", labelpad=1.0)
    cax = A(XL0 + WL + 0.07, MT2, 0.09, MH2); cb = fig.colorbar(m, cax=cax); cb.ax.tick_params(labelsize=7, width=0.6, length=2.5); cb.outline.set_linewidth(0.6)
    cb.set_ticks([-0.3, 0, 0.5, 1.0, 1.4]); cb.set_ticklabels(["0.3", "0", "0.5", "1.0", "1.4"])
    cb.set_label("width of the N:C window (decades)", fontsize=7, labelpad=3)
    return fig


save(draw(), "fig1")
