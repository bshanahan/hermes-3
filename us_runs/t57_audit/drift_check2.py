"""C++ drift operators WITH SECOND-ORDER FACE VALUES against the numpy reference, cell by cell.

usage (from us_runs/): python t57_audit/drift_check2.py <run dir> <field sign: 1 or -1> [grid file]

As t57_audit/drift_check.py, for a run with unstructured:drift_second_order=true and drifts:second_order_exb=true
(the paper's runs). The face value is the upwind one plus w * (limited second-order - upwind), where
w = n_f/(n_f + 1e17 m^-3) between two cells of closed flux tubes and 0 elsewhere (Unstructured::secondOrderWeight
with drift_second_order_closed_only = true, drift_second_order_density = 1e17).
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
target = wall & (g["face_up"] >= 0)
nL, nR = np.maximum(ne[L], 0), np.maximum(ne[R], 0)
nf = 2 * nL * nR / (nL + nR + 1e-300)
fade = np.where(kind == 0, nf, nL)
fade = fade / (fade + 1e17)
w = g["vol"][:n]
wallcell = np.zeros(n, bool); wallcell[L[wall]] = True

# closed flux tubes: every cell of the tube has a neighbour on both sides (as the C++)
tube, prev, nxt, ckind = (np.asarray(g[k]).astype(int) for k in ("tube", "prev", "next", "kind"))   # logical order, as the faces
tube_closed = np.ones(tube.max() + 1, bool)
open_end = (ckind == 0) & ((prev < 0) | (nxt < 0))
tube_closed[tube[open_end]] = False
closed = (ckind == 0) & (tube >= 0) & tube_closed[np.maximum(tube, 0)]
weight = np.where(closed[L] & closed[R], nf / (nf + 1e17), 0.0)
print("%s: %d cells, %d in closed flux tubes; second-order weight > 0.5 on %d of %d interior faces"
      % (run, n, closed[:n].sum(), (weight[kind == 0] > 0.5).sum(), (kind == 0).sum()))


def div(f, flow):
    up = usops.drift_face_values(g, f, flow, 0.05, False)
    so = usops.drift_face_values(g, f, flow, 0.05, True)
    value = np.where(kind == 0, up + weight * (so - up), up)
    out = np.zeros(len(g["vol"]))
    np.add.at(out, L, flow * value); np.add.at(out, R, -flow * value)
    return (out / g["vol"])[:n]


def compare(label, out, mine, first):
    d = mine - out
    print("%-30s relative L2 difference %.1e (cells at the wall %.1e, others %.1e), largest difference / largest value %.1e | for scale, upwind values instead: %.1e"
          % (label, np.sqrt((w * d**2).sum() / (w * out**2).sum()), np.sqrt((w * d**2)[wallcell].sum() / (w * out**2)[wallcell].sum()),
             np.sqrt((w * d**2)[~wallcell].sum() / (w * out**2)[~wallcell].sum()), np.abs(d).max() / np.abs(out).max(),
             np.sqrt((w * (first - out)**2).sum() / (w * out**2).sum())))


flow = usops.flow_exb(g, phi, through_wall=True, phi_width=0.05) * fade
flow[wall] *= nL[wall] / (nL[wall] + 1e16)
flow[target] = 0.0
compare("E x B electron source", r("Se_exb", True)[-1][:n], -div(ne, flow), -usops.div_f_flow(g, ne, flow, phi_width=0.05, second_order=False)[:n])
Tcore = (g["face_area"][core] * Te[R[core]]).sum() / g["face_area"][core].sum()
mflow = np.where(wall, 0.0, np.where(core, Tcore, 0.5 * (Te[L] + Te[R])) * g["face_curl"] / (-1.0)) * fade
compare("magnetic-drift electron source", r("Se_magdrift", True)[-1][:n], -div(ne, mflow), -usops.div_f_flow(g, ne, mflow, phi_width=0.05, second_order=False)[:n])
