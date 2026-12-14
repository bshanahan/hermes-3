"""Figure: what each assumption costs. One row per run, the first one the reference and each of
the others the reference with ONE input changed; the horizontal position is the distance d to the
TCV-X21 measurements of one field direction (root-mean-square deviation in units of the
measurement uncertainty, per observable, then averaged): the mean over all twelve observables
and the means over the three places they are measured at.

usage (from us_runs/):
  python tcvx21/one_change_fig.py <out stem> [--field forward|reversed] "<label>=<run>" ...
(runs as for paperfigs.py). Also writes <out stem>.json with d of every observable.
"""
import json
import sys

sys.path.insert(0, "../tools/unstructured")
sys.path.insert(0, "tcvx21")
sys.path.insert(0, "numerics")
import numpy as np  # noqa: E402
import paperstyle as ps  # noqa: E402
import compare as c  # noqa: E402

ps.setup()
plt = ps.plt
GROUPS = [("upstream", [("FHRP", "density"), ("FHRP", "electron_temp"), ("FHRP", "jsat"), ("TS", "density"), ("TS", "electron_temp")]),
          ("outer target", [("LFS-LP", "density"), ("LFS-LP", "electron_temp"), ("LFS-LP", "jsat"), ("LFS-IR", "q_parallel")]),
          ("inner target", [("HFS-LP", "density"), ("HFS-LP", "electron_temp"), ("HFS-LP", "jsat")])]
STYLE = [(ps.PINK, "s"), (ps.PERIWINKLE, "^"), (ps.GREEN, "v")]

args = sys.argv[1:]
field = "forward"
if "--field" in args:
    k = args.index("--field"); field = args[k+1]; del args[k:k+2]
stem, runs = args[0], [a.rsplit("=", 1) for a in args[1:]]

rows, out = [], {}
for lab, path in runs:
    d = c.load_any(path)
    per = {}
    for _, obs in GROUPS:
        for dg, ob in obs:
            per["%s %s" % (dg, ob)] = c.distance(*c.sim_profile(d, dg, ob), *c.exp_profile(field, dg, ob))[0]
    groups = [float(np.nanmean([per["%s %s" % o] for o in obs])) for _, obs in GROUPS]
    mean = float(np.nanmean(list(per.values())))
    rows.append((lab, mean, groups))
    out[lab] = dict(run=path, mean=mean, **{g: v for (g, _), v in zip(GROUPS, groups)}, observables=per)
    print("%-44s d %.2f | %s" % (lab, mean, "  ".join("%s %.2f" % (g, v) for (g, _), v in zip(GROUPS, groups))), flush=True)

n = len(rows)
fig, ax = plt.subplots(figsize=(ps.WIDTH, 0.62 + 0.3*n))
y = np.arange(n)[::-1]
for (lab, mean, groups), yy in zip(rows, y):
    ax.plot([min(groups + [mean]), max(groups + [mean])], [yy, yy], color=ps.RULE, lw=0.7, zorder=1)
    for v, (col, mk) in zip(groups, STYLE):
        ax.plot([v], [yy], ls="none", marker=mk, ms=5.2, color=col, mec=ps.CASING.get(col, col), mew=0.6, zorder=3)
    ax.plot([mean], [yy], ls="none", marker="o", ms=6.2, color=ps.BLACK, mec=ps.PAPER, mew=0.7, zorder=4)
# the reference values, carried down the figure
ax.axvline(rows[0][1], color=ps.MUTED, lw=0.7, ls=":", zorder=0)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=8.5)
ax.tick_params(axis="y", length=0)
ax.set_ylim(-0.6, n - 0.4)
ax.set_xlim(0, None)
ax.set_xlabel(r"distance to the %s-field measurements, $d$ [measurement uncertainties]" % field)
from matplotlib.lines import Line2D  # noqa: E402
h = [Line2D([], [], ls="none", marker="o", ms=6.2, color=ps.BLACK, mec=ps.PAPER, mew=0.7)]
h += [Line2D([], [], ls="none", marker=mk, ms=5.2, color=col, mec=ps.CASING.get(col, col), mew=0.6) for col, mk in STYLE]
fig.tight_layout(rect=(0, 0, 1, 1 - 0.3/(0.62 + 0.3*n)))
fig.legend(h, ["all observables"] + [g for g, _ in GROUPS], loc="upper center", ncol=4, fontsize=8, handletextpad=0.3,
           columnspacing=1.6)
ps.save(fig, stem)
with open(stem + ".json", "w") as f:
    json.dump(dict(field=field, runs=out), f, indent=1)
print("wrote", stem + ".pdf/.png/.json")
