"""State of chosen cells at every output of a run, and where the state moves most.

usage (from us_runs/): python t59_trim/cell_history.py <run> <cell> [<cell> ...]
Cells are numbered as failure_points.py prints them. Per output: n_e [1e18 m^-3], T_e, T_i [eV], phi [V],
neutral density [1e18 m^-3] and neutral temperature [eV] of each cell; then, between the first and the last
output, the cells with the largest change of phi and of T_e.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

run = sys.argv[1]
cells = [int(a) for a in sys.argv[2:]]
d = c.load(run)
r, n, g = d["r"], d["n"], d["g"]
psin = d["psin"]
t = 1e3 * r.t
ne, te, ti, phi, nd = r("Ne"), r("Te"), r("Td+"), r("phi"), r("Nd")
td = r("Td") if r.has("Td") else np.full_like(nd, np.nan)
print("%s: %d outputs, t - t0 = %s ms" % (run, len(t), " ".join("%.3f" % (x - t[0]) for x in t)))
for j in cells:
    print("cell %d  R %.3f Z %+.3f psiN %.3f" % (j, g["R"][j], g["Z"][j], psin[j]))
    for name, a, f in (("n_e", ne, 1e-18), ("T_e", te, 1), ("T_i", ti, 1), ("phi", phi, 1), ("n_n", nd, 1e-18), ("T_n", td, 1)):
        print("   %-4s" % name + " ".join("%8.3f" % (a[k][j] * f) for k in range(len(t))))
for name, a in (("phi [V]", phi), ("T_e [eV]", te)):
    ch = a[-1] - a[0]
    print("largest change of %s between the first and the last output:" % name)
    for j in np.argsort(-np.abs(ch))[:6]:
        print("   cell %4d R %.3f Z %+.3f psiN %.3f: %9.3f -> %9.3f   (n_e %.2e)" % (
            j, g["R"][j], g["Z"][j], psin[j], a[0][j], a[-1][j], ne[-1][j]))
