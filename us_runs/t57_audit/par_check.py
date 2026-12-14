"""C++ cell-centred parallel gradient against the numpy reference (tools/unstructured/usops.py), cell by cell.

usage (from us_runs/): python t57_audit/par_check.py <run dir> [grid file]

Every run saves E<species>_VgradP = V b.Grad(P) (evolve_pressure; on flat cells Unstructured::Grad_par).
It is rebuilt here from the velocity and pressure of the same output. Cells at the wall or the core boundary
are listed separately: there the operator uses the boundary value of the pressure that the sheath or core
component sets during the step, which need not be the ghost value in the output.
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run = sys.argv[1]
grid = sys.argv[2] if len(sys.argv) > 2 else "grids/tcvx21_goat_drifts.grd.nc"
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, kind = g["face_L"], g["face_kind"]
edge = np.zeros(n, bool); edge[L[kind != 0]] = True
w = g["vol"][:n]
print("%s: %d cells, %d of them at the wall or the core boundary" % (run, n, edge.sum()))
for sp in ("d+", "e"):
    if not (r.has("E%s_VgradP" % sp) and r.has("V%s" % sp)):
        print("   %s: no saved V b.Grad(P) or velocity" % sp)
        continue
    out = r("E%s_VgradP" % sp, True)[-1][:n]
    P = r("P%s" % sp, True)[-1]; V = r("V%s" % sp, True)[-1][:n]
    mine = V * usops.grad_par(g, P)[:n]
    d = mine - out
    L2 = lambda m: np.sqrt((w * d**2)[m].sum() / (w * out**2)[m].sum())   # noqa: E731
    print("   %-3s V b.Grad(P): relative L2 difference, interior cells %.1e, cells at a boundary %.1e; largest difference / largest value (interior) %.1e"
          % (sp, L2(~edge), L2(edge), np.abs(d[~edge]).max() / np.abs(out[~edge]).max()))
