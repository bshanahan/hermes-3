"""At how many faces does the bound of the geometric reconstruction act (state kept between the two cell values)?
usage (from us_runs/): python t57_audit/clamp_count.py <run dir> [grid file]"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run = sys.argv[1]
grid = sys.argv[2] if len(sys.argv) > 2 else "grids/tcvx21_goat_drifts_geom.grd.nc"
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, R = g["face_L"], g["face_R"]
sL, sR = g["face_side_L"], g["face_side_R"]
q = usops.par_geometry(g)
irregular = q["par_irregular"] > 0
inner = g["face_kind"] == 0
ghosts = usops.tube_ghosts(g)
dens = r("Nd+", True)[-1]
print("%s: %d interior faces, %d with an irregular cell on at least one side" % (run, inner.sum(), (inner & (irregular[L] | irregular[R])).sum()))
for name in ("Nd+", "Pd+", "Pe", "Vd+", "Ve", "Nd", "Pd", "NVd"):
    try:
        f = r(name, True)[-1]
    except Exception:
        continue
    fm, fp = usops.reconstruct(g, f, ghosts, usops.limiter_van_albada, True)
    gm, gp = usops.reconstruct_geometric(g, f, usops.limiter_van_albada, q)
    fm, fp = np.where(irregular, gm, fm), np.where(irregular, gp, fp)
    fL, fR = usops._edge(sL, f[L], fm[L], fp[L]), usops._edge(sR, f[R], fm[R], fp[R])
    lo, hi = np.minimum(f[L], f[R]), np.maximum(f[L], f[R])
    span = np.maximum(hi - lo, 1e-300)
    total, act, dense = 0, 0, 0
    worst = 0.0
    for state, cell in ((fL, L), (fR, R)):
        m = inner & irregular[cell]
        out = np.maximum(lo - state, state - hi)
        a = m & (out > 1e-12 * np.maximum(np.abs(hi), np.abs(lo)))
        total += m.sum(); act += a.sum()
        dense += (a & (dens[L] > 1e18) & (dens[R] > 1e18)).sum()
        if a.any():
            worst = max(worst, float(np.median(out[a] / span[a])))
    print("   %-5s bound acts on %4d of %d face states (%2.0f %%), %d of them between cells above 1e18 m^-3; median overshoot %.2g of the difference of the two cells"
          % (name, act, total, 100.0 * act / total, dense, worst))
