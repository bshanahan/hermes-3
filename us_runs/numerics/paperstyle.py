"""Shared figure style for the paper: TeX typesetting in Computer Modern (the
font MathJax uses for TeX), thin marks, categorical colours in a fixed order,
each series also told apart by marker and line style.

Colours: the MIT Plasma Science and Fusion Center palette, in its order of
precedence: black, plasma pink, hydrogen periwinkle, aurora green, MIT red.
Periwinkle and aurora green are light, so lines in them are drawn wider and on
a thin darker casing of the same hue (`plot`, `handle`, `legend`), and every
series also has its own line style. Dash patterns are in points (not scaled
with the line width), so that a line and its casing break at the same places. Sequential colour maps built from the same hues are registered
as "paper_cool" (black to aurora green) and "paper_warm" (black, MIT red,
plasma pink, periwinkle); "paper_div" runs from MIT red through white to green.

Slides with a black background: with PAPERSTYLE=dark in the environment every script
that uses this module draws the same figure white-on-black. What is black or dark grey
on paper (measurements, axes, ticks, text, the first series) becomes white or light grey,
the palette colours and the colour maps are unchanged, and the background is
transparent. The names keep their paper meaning: BLACK and INK are then white, and
PAPER, the colour of the page (open symbols, the halo round a marker and the box behind
a label take it), is black. us_runs/make_talk_figs.sh draws the whole set."""
import os

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DARK = os.environ.get("PAPERSTYLE", "") == "dark"
PAPER = "#000000" if DARK else "#ffffff"
BLACK, PINK, PERIWINKLE, GREEN, MITRED = "#ffffff" if DARK else "#000000", "#DF1AD2", "#BFB3FF", "#9DFC7E", "#750014"
SERIES = (BLACK, PINK, PERIWINKLE, GREEN, MITRED)
# darker shade of the same hue, for the casing of lines in the two light colours. On a black
# background they hold on their own and it is the dark MIT red that needs one, in a lighter shade.
CASING = {MITRED: "#d9455f"} if DARK else {PERIWINKLE: "#7b6fd6", GREEN: "#3fae2a"}
# names used by the earlier figure scripts
BLUE, ORANGE, AQUA, YELLOW = BLACK, PINK, PERIWINKLE, MITRED
INDIGO, RASPBERRY, TEAL, GOLD = BLACK, PINK, PERIWINKLE, MITRED
if DARK:
    INK, SECONDARY, MUTED, RULE = "#ffffff", "#c9c8c2", "#a09e98", "#55544f"
    BAND = "#2e2d2a"         # a shaded region behind the data
else:
    INK, SECONDARY, MUTED, RULE = "#000000", "#52514e", "#898781", "#c3c2b7"
    BAND = "#e8e7e1"
WIDTH = 7.0      # inches, full text width


def plot(ax, x, y, color, ls="-", lw=1.3, marker=None, ms=4.0, zorder=3, **kw):
    """A line in a palette colour. The two light colours are drawn a little wider on a
    thin darker casing of the same hue, so that they hold against white."""
    edge = CASING.get(color, color)
    if color in CASING:
        ax.plot(x, y, color=edge, ls=ls, lw=lw + 1.0, zorder=zorder - 0.01, solid_capstyle="butt",
                dash_capstyle="butt")
        lw = lw + 0.4
    return ax.plot(x, y, color=color, ls=ls, lw=lw, marker=marker, ms=ms, mec=edge, mew=0.6, zorder=zorder,
                   solid_capstyle="butt", dash_capstyle="butt", **kw)


def handle(color, ls="-", lw=1.3, marker=None, ms=4.0):
    """Legend handle matching `plot` (a pair of lines for the light colours: use `legend`)"""
    from matplotlib.lines import Line2D
    edge = CASING.get(color, color)
    if color in CASING:
        return (Line2D([], [], color=edge, ls=ls, lw=lw + 1.0, solid_capstyle="butt", dash_capstyle="butt"),
                Line2D([], [], color=color, ls=ls, lw=lw + 0.4, marker=marker, ms=ms, mec=edge, mew=0.6,
                       solid_capstyle="butt", dash_capstyle="butt"))
    return Line2D([], [], color=color, ls=ls, lw=lw, marker=marker, ms=ms, mec=edge, mew=0.6)


def legend(target, entries, **kw):
    """target.legend for a list of (handle, label), with the pairs of `handle` overlaid"""
    from matplotlib.legend_handler import HandlerTuple
    return target.legend([h for h, _ in entries], [l for _, l in entries],
                         handler_map={tuple: HandlerTuple(ndivide=1, pad=0)}, **kw)


def _register_maps():
    from matplotlib.colors import LinearSegmentedColormap
    maps = {"paper_cool": ["#000000", "#0e2a14", "#1f5a2a", "#3f9a3c", "#6fd457", "#9DFC7E", "#eefee6"],
            "paper_warm": ["#000000", "#3a000a", "#750014", "#b00d75", "#DF1AD2", "#cf7fee", "#BFB3FF", "#f3f0ff"],
            "paper_div": ["#3a000a", "#750014", "#DF1AD2", "#f0a6ec", "#ffffff", "#c9fdb8", "#9DFC7E", "#3f9a3c", "#0e2a14"]}
    for name, cols in maps.items():
        for nm, cc in ((name, cols), (name + "_r", cols[::-1])):
            if nm not in mpl.colormaps:
                mpl.colormaps.register(LinearSegmentedColormap.from_list(nm, cc, N=256))


def setup():
    _register_maps()
    mpl.rcParams.update({
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{amsmath}\usepackage{amssymb}",
        "font.family": "serif",
        "font.serif": ["Computer Modern Roman"],
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "legend.fontsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.edgecolor": SECONDARY,
        "axes.labelcolor": INK,
        "axes.linewidth": 0.6,
        "xtick.color": SECONDARY,
        "ytick.color": SECONDARY,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.4,
        "ytick.minor.width": 0.4,
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "xtick.minor.size": 2,
        "ytick.minor.size": 2,
        "lines.linewidth": 1.3,
        "lines.scale_dashes": False,
        "lines.dashed_pattern": [5.0, 2.2],
        "lines.dashdot_pattern": [6.5, 2.0, 1.6, 2.0],
        "lines.dotted_pattern": [1.6, 1.6],
        "lines.markersize": 4.5,
        "lines.markeredgewidth": 0.0,
        "legend.frameon": False,
        "legend.handlelength": 2.4,
        "axes.spines.top": True,
        "axes.spines.right": True,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
    })
    if DARK:
        mpl.rcParams.update({
            "text.color": INK,
            "axes.edgecolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "patch.edgecolor": INK,
            "hatch.color": INK,
            "grid.color": RULE,
            "figure.facecolor": "none",
            "axes.facecolor": "none",
            "savefig.facecolor": "none",
            "savefig.transparent": True,
        })


def panel_label(ax, text, x=0.03, y=0.95):
    ax.text(x, y, text, transform=ax.transAxes, ha="left", va="top", fontsize=9, color=INK)


def slope_triangle(ax, x0, y0, order, width=0.45, label=None, flip=False):
    """Reference slope on log axes: a short line of the given order from (x0, y0),
    spanning `width` decades in x, with its order written beside it."""
    import numpy as np
    x1 = x0 * 10**width
    y1 = y0 * (x1 / x0)**order
    ax.plot([x0, x1], [y0, y1], color=MUTED, lw=0.8, ls="-", zorder=1)
    xm = np.sqrt(x0 * x1)
    ym = np.sqrt(y0 * y1)
    ax.text(xm, ym * (0.62 if not flip else 1.55), label or r"$\propto h^{%d}$" % order,
            fontsize=7.5, color=SECONDARY, ha="center", va="center")


def save(fig, stem):
    """Save as PDF (for the paper) and PNG (for viewing)"""
    fig.savefig(stem + ".pdf")
    fig.savefig(stem + ".png")
