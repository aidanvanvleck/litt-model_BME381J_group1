"""Shared figure style: validated colors, recessive axes, one surface."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

INK = "#1f1f1e"
INK_2 = "#5f5e5a"
GRID = "#e4e3de"
SURFACE = "#fcfcfb"

# Categorical slots 1-2 (validated pair, light mode).
BLUE = "#2a78d6"
ORANGE = "#eb6834"
NEUTRAL = "#8a8983"
WAVELENGTH = {1064: BLUE, 980: ORANGE}

# Ordinal blue steps for ordered series (e.g. probe radii, near -> far).
ORDINAL_BLUE = ["#104281", "#2a78d6", "#86b6ef"]

# One-hue sequential ramps.
SEQ_BLUE = LinearSegmentedColormap.from_list(
    "blue_seq", ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5",
                 "#256abf", "#184f95", "#0d366b"])
SEQ_ORANGE = LinearSegmentedColormap.from_list(
    "orange_seq", ["#fde6db", "#f9c3aa", "#f39b76", "#eb6834",
                   "#c8501f", "#9c3d15", "#6e2a0c"])


def apply():
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "axes.edgecolor": GRID, "axes.labelcolor": INK_2,
        "xtick.color": INK_2, "ytick.color": INK_2, "text.color": INK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
        "font.size": 11, "axes.titlesize": 12, "axes.titleweight": "regular",
        "axes.titlecolor": INK, "axes.titlelocation": "left",
        "lines.linewidth": 2, "legend.frameon": False,
    })
