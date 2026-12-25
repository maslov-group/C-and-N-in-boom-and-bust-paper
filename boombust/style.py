"""Common look of the figures drawn with matplotlib."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SHADE = {1: "#93c0e3", 2: "#4f8fcd", 3: "#1f5aa6", 4: "#0c2450"}      # K: number of sources of each element

def use(base=9, annotation=8, ticks=7):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": base, "axes.labelsize": base, "axes.titlesize": base, "axes.titlelocation": "left", "axes.titleweight": "normal",
                         "legend.fontsize": annotation, "legend.frameon": False, "xtick.labelsize": ticks, "ytick.labelsize": ticks, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.8, "xtick.direction": "out", "ytick.direction": "out", "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42})
    return plt

def letter(ax, s, dx=-0.18, dy=1.02):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=plt.rcParams["font.size"] + 1, fontweight="bold", ha="left", va="bottom")

def marker(kind, K):
    """generalists (and two species): filled squares, solid lines; specialists: open circles, dashed lines; color by K"""
    c = SHADE[K]
    if kind == "spec": return dict(marker="o", ms=5.6, mfc="white", mec=c, mew=1.5, ls=(0, (4, 2)), color=c, lw=1.3)
    return dict(marker="s", ms=5.0, mfc=c, mec=c, mew=0.8, ls="-", color=c, lw=1.3)
