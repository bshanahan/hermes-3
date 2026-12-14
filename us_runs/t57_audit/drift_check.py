"""C++ drift operators against the numpy reference (tools/unstructured/usops.py), cell by cell.

usage (from us_runs/): python t57_audit/drift_check.py <run dir> <field sign: 1 or -1> [grid file]

As numerics/drift_agreement.py (23 Nov), for the code as it is now: the E x B drift carries no plasma through
wall faces that the field crosses (drifts:exb_into_targets = false, the default since December); through the
other wall faces it does, faded below exb_wall_density. The run must use first-order drift fluxes
(unstructured:drift_second_order=false drifts:second_order_exb=false) and drifts:diagnose=true.
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run, sign = sys.argv[1], float(sys.argv[2])
grid = sys.argv[3] if len(sys.argv) > 3 else "grids/tcvx21_goat_drifts.grd.nc"
r = usdata.Run(run, grid)
g, n = dict(r.g), r.n
g["face_drift"], g["face_curl"] = sign * g["face_drift"], sign * g["face_curl"]
phi, ne, Te = (r(k, True)[-1] for k in ("phi", "Nd+", "Te"))
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
wall, core = kind == 2, kind == 1
target = wall & (g["face_up"] >= 0)          # as the C++: wall faces at the end of a flux tube
nL, nR = np.maximum(ne[L], 0), np.maximum(ne[R], 0)
fade = np.where(kind == 0, 2 * nL * nR / (nL + nR + 1e-300), nL)
fade = fade / (fade + 1e17)
w = g["vol"][:n]
wallcell = np.zeros(n, bool); wallcell[L[wall]] = True


def compare(label, out, mine):
    d = mine - out
    print("%-30s relative L2 difference %.1e (cells at the wall %.1e, others %.1e), largest difference / largest value %.1e"
          % (label, np.sqrt((w * d**2).sum() / (w * out**2).sum()), np.sqrt((w * d**2)[wallcell].sum() / (w * out**2)[wallcell].sum()),
             np.sqrt((w * d**2)[~wallcell].sum() / (w * out**2)[~wallcell].sum()), np.abs(d).max() / np.abs(out).max()))


print("%s: %d cells, %d wall faces of which %d end a flux tube (targets)" % (run, n, wall.sum(), target.sum()))
flow = usops.flow_exb(g, phi, through_wall=True, phi_width=0.05) * fade
flow[wall] *= nL[wall] / (nL[wall] + 1e16)
flow[target] = 0.0
compare("E x B electron source", r("Se_exb", True)[-1][:n], -usops.div_f_flow(g, ne, flow, phi_width=0.05, second_order=False)[:n])
Tcore = (g["face_area"][core] * Te[R[core]]).sum() / g["face_area"][core].sum()
mflow = np.where(wall, 0.0, np.where(core, Tcore, 0.5 * (Te[L] + Te[R])) * g["face_curl"] / (-1.0)) * fade
compare("magnetic-drift electron source", r("Se_magdrift", True)[-1][:n],
        -usops.div_f_flow(g, ne, mflow, phi_width=0.05, second_order=False)[:n])
