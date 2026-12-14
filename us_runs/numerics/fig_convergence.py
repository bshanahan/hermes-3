"""Figure: convergence of the cross-field flow on skewed annuli.

usage (from us_runs/numerics): python fig_convergence.py <out stem>
Reads op_convergence.json (face flows, numpy reference operators) and
mms2/mms2_errors.json (Hermes-3 v18 runs: the bound as used, "new").
Only the scheme used in the runs is drawn; the version with the two-point flux and the
unbounded correction as controls is fig_convergence_with_controls.py.
Errors: (a, b) RMS over interior faces of the flow error, as a fraction of the largest
|grad u| on those faces; (c, d) volume-weighted RMS of n - n_exact, as a fraction of the
range of n_exact.
"""
import json
import sys

import numpy as np
from matplotlib.lines import Line2D

import paperstyle as ps

ps.setup()
plt = ps.plt

ops = json.load(open("op_convergence.json"))
mms = json.load(open("mms2/mms2_errors.json"))

SCHEMES = [("bounded", ps.BLACK, "with skew correction (as used)")]
GRIDS = [("quadrilaterals", "quad", "o", "-", "skewed quadrilaterals"),
         ("triangles", "tri", "^", "--", "triangles")]
MMS_KEY = {"bounded": "new"}
STYLE = {}

fig, axs = plt.subplots(2, 2, figsize=(ps.WIDTH, 5.4), sharex=True)
for col, field in enumerate(("smooth", "steep")):
    ax = axs[0, col]
    for key, color, _ in SCHEMES:
        for gname, _, marker, ls, _ in GRIDS:
            rows = ops[gname]
            h = np.array([r["h"] for r in rows]) * 1e3
            e = np.array([r[field][key] for r in rows])
            kw = dict(ls=ls, marker=marker, ms=4.5 if marker == "o" else 5)
            kw.update(STYLE.get(key, {}))
            if key == "corrected":
                kw["mec"] = color
            ax.plot(h, e, color=color, **kw)
    ax = axs[1, col]
    for key, color, _ in SCHEMES:
        for _, gtag, marker, ls, _ in GRIDS:
            rows = sorted([r for r in mms if r["grid"] == gtag and r["solution"] == field
                           and r["setting"] == MMS_KEY[key]], key=lambda r: r["h"])
            if not rows:
                continue
            h = np.array([r["h"] for r in rows]) * 1e3
            e = np.array([r["l2"] for r in rows])
            kw = dict(ls=ls, marker=marker, ms=4.5 if marker == "o" else 5)
            kw.update(STYLE.get(key, {}))
            if key == "corrected":
                kw["mec"] = color
            ax.plot(h, e, color=color, **kw)

for ax in axs.flat:
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(3, 110)
axs[0, 0].set_ylim(5e-5, 2)
axs[0, 1].set_ylim(5e-5, 2)
axs[1, 0].set_ylim(5e-5, 0.4)
axs[1, 1].set_ylim(5e-5, 0.4)
for ax in axs[1]:
    ax.set_xlabel(r"mean cell size $h$ [mm]")
axs[0, 0].set_ylabel(r"relative error of the face flows")
axs[1, 0].set_ylabel(r"relative error of $n$")

ps.slope_triangle(axs[0, 0], 6, 2.2e-4, 2)
ps.slope_triangle(axs[0, 1], 6, 7e-5, 2)
ps.slope_triangle(axs[1, 0], 6, 6e-5, 2)
ps.slope_triangle(axs[1, 1], 6, 3.5e-4, 2)

titles = [r"(a) Face flows, smooth field", r"(b) Face flows, exponential, $\lambda = 3$\,cm",
          r"(c) Hermes-3, manufactured, smooth", r"(d) Hermes-3, manufactured, exponential"]
for ax, t in zip(axs.flat, titles):
    ax.set_title(t, loc="left", fontsize=9, pad=4)

fig.tight_layout(h_pad=1.2, w_pad=1.5, rect=(0, 0, 1, 0.955))
handles = [Line2D([], [], color=ps.BLACK, ls=ls, marker=m, ms=4.5, label=l) for _, _, m, ls, l in GRIDS]
fig.legend(handles=handles, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.0), columnspacing=1.8)
ps.save(fig, sys.argv[1])
print("wrote", sys.argv[1] + ".pdf/.png")
