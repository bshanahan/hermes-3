"""Figure: convergence of the parallel operators on the analytic annulus (numerics/par_convergence.py).

usage (from us_runs/): python t57_audit/par_fig.py numerics/par_convergence.json <out stem>
(a) conduction flow through a face, smooth field: two-point form (open markers) and the form of the
grid file (filled); (b) cell values of b.grad u and B b.grad(u/B); (c) steady anisotropic conduction with
a manufactured solution, k_par/k_perp = 1, 1e2, 1e4. Solid: quadrilaterals, dashed: triangles,
dotted: a fifth of the quadrilaterals split into triangles.
"""
import json
import sys

sys.path.insert(0, "numerics")
import numpy as np  # noqa: E402
import paperstyle as ps  # noqa: E402

ps.setup()
plt = ps.plt
res = json.load(open(sys.argv[1]))
stem = sys.argv[2]
LS = {"quadrilaterals": "-", "triangles": "--", "mixed": ":"}
fig, axs = plt.subplots(1, 3, figsize=(ps.WIDTH, 2.7))
for kind, ls in LS.items():
    rows = res[kind]
    h = np.array([r["h"] for r in rows])
    get = lambda *keys: np.array([__import__("functools").reduce(lambda a, k: a[k], keys, r) for r in rows])  # noqa: E731
    a = axs[0]
    a.loglog(h, get("smooth", "flow_two_point"), ls=ls, color=ps.MUTED, marker="o", mfc="none", ms=3.5, lw=1.0)
    ps.plot(a, h, get("smooth", "flow_grid"), ps.PINK, ls, marker="o", ms=3.5)
    a = axs[1]
    ps.plot(a, h, get("smooth", "grad_par"), ps.BLACK, ls, marker="s", ms=3.2)
    ps.plot(a, h, get("smooth", "div_par"), ps.PERIWINKLE, ls, marker="^", ms=3.5)
    a = axs[2]
    for ratio, col in (("1", ps.BLACK), ("100", ps.PINK), ("10000", ps.PERIWINKLE)):
        ps.plot(a, h, get("solve", ratio), col, ls, marker="o", ms=3.2)
for a, title in zip(axs, ("(a) conduction flow through a face", "(b) parallel gradient and divergence", "(c) steady conduction, solution")):
    a.set_xscale("log"); a.set_yscale("log")
    a.set_title(title, loc="left", fontsize=8.5, pad=4)
    a.set_xlabel(r"mean cell size $h$ [m]")
    a.tick_params(labelsize=7.5)
    lo, hi = a.get_xlim()
    y0 = a.get_ylim()[0]
    hh = np.array([lo * 1.3, hi / 1.3])
    a.plot(hh, 3 * y0 * (hh / hh[0])**2, color=ps.RULE, lw=0.9, zorder=1)
axs[0].set_ylabel("relative error")
fig.tight_layout(w_pad=0.8)
kw = dict(fontsize=7, handlelength=2.2, loc="lower right", frameon=False, borderaxespad=0.3, labelspacing=0.3)
ps.legend(axs[0], [(ps.handle(ps.MUTED, "-", marker="o"), "two-point"), (ps.handle(ps.PINK, "-", marker="o"), "as in the code")], **kw)
ps.legend(axs[1], [(ps.handle(ps.BLACK, "-", marker="s"), r"$\mathbf{b}\cdot\nabla u$"),
                   (ps.handle(ps.PERIWINKLE, "-", marker="^"), r"$B\,\mathbf{b}\cdot\nabla(u/B)$")], **kw)
ps.legend(axs[2], [(ps.handle(ps.BLACK, "-", marker="o"), r"$k_\parallel/k_\perp = 1$"), (ps.handle(ps.PINK, "-", marker="o"), r"$10^2$"),
                   (ps.handle(ps.PERIWINKLE, "-", marker="o"), r"$10^4$")], **kw)
ps.save(fig, stem)
print("wrote", stem)
