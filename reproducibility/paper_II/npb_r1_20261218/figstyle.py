"""Common style for the figures of the article (vector PDF, one file per panel)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE = "#1f6fd0", "#dd5a1c"      # color-blind-safe pair, also distinguished by line style
INK, GREY = "#1a1a1a", "#6b6b6b"


def setup():
    plt.rcParams.update({
        "font.family": "cmr10",                 # Computer Modern, bundled with Matplotlib
        "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
        "font.size": 10, "axes.labelsize": 10, "legend.fontsize": 9,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.linewidth": 0.7, "axes.edgecolor": INK, "axes.labelcolor": INK,
        "xtick.color": INK, "ytick.color": INK, "text.color": INK,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.major.size": 3.5, "ytick.major.size": 3.5,
        "xtick.minor.size": 2.0, "ytick.minor.size": 2.0,
        "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
        "xtick.top": True, "ytick.right": True,
        "legend.frameon": False, "pdf.fonttype": 42,
    })
    return plt


def panel(width=3.35, height=2.55):
    plt = setup()
    fig, ax = plt.subplots(figsize=(width, height))
    fig.subplots_adjust(left=0.17, right=0.965, bottom=0.175, top=0.965)
    return fig, ax


def save(fig, name):
    fig.savefig(name, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)
