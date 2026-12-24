"""Shared look of the figures."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, GREEN, GREY = "#1f5fa8", "#c8540a", "#2a7f62", "#5a5a5a"
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Latin Modern Roman", "DejaVu Serif"],
    "mathtext.fontset": "cm", "font.size": 12, "axes.spines.top": False,
    "axes.spines.right": False, "axes.edgecolor": GREY, "legend.frameon": False,
    "axes.unicode_minus": False, "savefig.dpi": 220,
})
