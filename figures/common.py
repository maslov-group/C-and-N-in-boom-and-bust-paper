"""Shared by all figure scripts: style, data folder, output folder."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, ".."))
from boombust.style import use, letter, marker, SHADE
plt = use()
BUST, BOOM = "Bust strength (dilution factor D)", "Boom strength, C/k$_0$"          # names of the two axes in all figures
def data(name): return json.load(open(os.path.join(HERE, "..", "data", name)))
def save(fig, name):
    out = os.path.join(HERE, "output"); os.makedirs(out, exist_ok=True)
    for ext in ("pdf", "png"): fig.savefig(os.path.join(out, "%s.%s" % (name, ext)))
    plt.close(fig); print("saved figures/output/%s.pdf and .png" % name)
