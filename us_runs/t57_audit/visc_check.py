"""C++ parallel ion viscosity against a numpy reference, cell by cell.

usage (from us_runs/): python t57_audit/visc_check.py <run dir> [grid file] [limit alpha] [density floor] [output]

Needs a run made with a binary that saves eta_par_<species> and SNV<species>_visc, the viscosity
coefficient and the momentum source of the parallel viscosity on flat cells (bin/v32 and later, with
diagnose on in [braginskii_ion_viscosity]). The reference is written out here and uses nothing of the C++:

  K = eta / B,  f = sqrt(B) V
  flow into L through an interior face = 0.5 (K_L + K_R) * (kparn (f_R - f_L) + vpar (f_v2 - f_v1))
  flow into L through a wall face       = K_L * kpar * (f_face - f_L)      (wall_flux = true; f_face is the ghost value)
  source = sqrt(B) * (sum of the flows into the cell) / volume

With a flux limit each flow is multiplied by q_max / (q_max + |q|), q the flux density through the face;
interior faces: q_max the harmonic mean of alpha n T / sqrt(B) of the two cells, n floored;
wall faces: q_max = alpha n T / sqrt(B) of the cell, without floor.
Output 0 of a run is the state it started from, where the code computes the factor from that very state.
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops
import flatgrid

arg = lambda i, default: sys.argv[i] if len(sys.argv) > i and sys.argv[i] else default   # noqa: E731
run = sys.argv[1]
grid = arg(2, "grids/tcvx21_goat_drifts.grd.nc")
alpha = float(arg(3, 0.0))
floor = float(arg(4, 1e17))
it = int(arg(5, -1))
wall_flux = arg(6, "wall") == "wall"
sp = "d+"
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
interior, wall = kind == flatgrid.KIND_INTERIOR, kind == flatgrid.KIND_WALL
edge = np.zeros(n, bool); edge[L[~interior]] = True
atwall = np.zeros(n, bool); atwall[L[wall & (g["face_kpar"] != 0.0)]] = True
w = g["vol"][:n]
qe = 1.602176634e-19
# Magnetic field as the code has it (cell centres; ghost cells hold the value at the face)
m = r.myg
B = np.concatenate([np.asarray(f["Bxy"][0, m:f["Bxy"].shape[1] - m]) for f in r.files])[g["storage_index"]] * float(r.d["Bnorm"][...])
print("%s, output %d: %d cells, %d at a wall face the field crosses; flux limit %s; B of the run against the grid reader: %.1e"
      % (run, it, n, atwall.sum(), alpha or "none", np.abs(B / g["B"] - 1).max()))
out = r("SNV%s_visc" % sp, True)[it][:n]
eta = r("eta_par_%s" % sp, True)[it]     # Pa s
V = r("V%s" % sp, True)[it]
T = r("T%s" % sp, True)[it]
N = r("N%s" % sp, True)[it]
K, f = eta / B, np.sqrt(B) * V
flow = 0.5 * (K[L] + K[R]) * (g["face_kparn"] * (f[R] - f[L]) + g["face_vpar"] * usops.vertex_difference(g, f))
flow[~interior] = 0.0
flow_wall = np.where(wall, K[L] * g["face_kpar"] * (f[R] - f[L]), 0.0) if wall_flux else np.zeros(len(L))
factor = np.ones(len(L))
if alpha > 0:
    Tp = np.maximum(T, 0.0)
    qfl = alpha * np.maximum(N, floor) * qe * Tp / np.sqrt(B)
    qfl_wall = alpha * np.maximum(N, 0.0) * qe * Tp / np.sqrt(B)
    area = g["face_flux"] / g["face_B"]
    ok = interior & (area != 0.0)
    qmax = 2.0 * qfl[L] * qfl[R] / np.maximum(qfl[L] + qfl[R], 1e-300)
    factor[ok] = qmax[ok] / (qmax[ok] + np.abs(flow[ok] / area[ok]) + 1e-300)
    okw = wall & (area != 0.0) & wall_flux
    factor[okw] = qfl_wall[L][okw] / (qfl_wall[L][okw] + np.abs(flow_wall[okw] / area[okw]) + 1e-300)


def source(interior_flow, wall_flow):
    res = usops._scatter(g, interior_flow)
    np.add.at(res, L, wall_flow / g["vol"][L])
    res[n:] = 0.0
    return (np.sqrt(B) * res)[:n]


mine = source(factor * flow, factor * flow_wall)
every = np.ones(n, bool)
L2 = lambda mask, ref=mine: np.sqrt((w * (ref - out)**2)[mask].sum() / (w * out**2)[mask].sum())   # noqa: E731
print("   %s viscous momentum source: relative L2 difference, cells away from the boundary %.1e, cells at such a wall face %.1e, all %.1e;"
      " largest difference / largest value %.1e" % (sp, L2(~edge), L2(atwall), L2(every), np.abs(mine - out).max() / np.abs(out).max()))
print("       for scale, over all cells: without the wall-face term %.1e, without the limit %.1e, without the vertex term %.1e;"
      " interior faces limited below 0.9: %d of %d, wall faces: %d of %d (smallest factor %.1e)"
      % (L2(every, source(factor * flow, 0.0 * flow_wall)), L2(every, source(flow, flow_wall)),
         L2(every, source(factor * 0.5 * (K[L] + K[R]) * np.where(interior, g["face_kpar"] * (f[R] - f[L]), 0.0), factor * flow_wall)),
         int((factor[interior] < 0.9).sum()), int(interior.sum()),
         int((factor[wall & (g["face_kpar"] != 0.0)] < 0.9).sum()), int((wall & (g["face_kpar"] != 0.0)).sum()),
         factor[wall & (g["face_kpar"] != 0.0)].min()))
