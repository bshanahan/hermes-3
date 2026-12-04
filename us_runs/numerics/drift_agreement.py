"""Do the C++ drift operators of Hermes-3 equal the numpy reference (tools/unstructured/usops.py)
that numerics/drift_mms.py tests against exact solutions?

usage (from us_runs/): python numerics/drift_agreement.py <run dir> <field sign: 1 or -1> [grid file]

The run must use first-order drift fluxes (unstructured:drift_second_order=false, the first
stage of a drift run) and drifts:diagnose=true. Its last output holds the electron particle
sources of the E x B and of the magnetic drift; both are rebuilt here from the potential,
density and temperature of the same output, with the fades of the drift flows that the run
uses (drift_density 1e17, exb_wall_density 1e16 m^-3) and compared cell by cell.
Result on the TCV-X21 grid, 8 processes, both field directions (2026-11-23): 1e-14.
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
nL, nR = np.maximum(ne[L], 0), np.maximum(ne[R], 0)
fade = np.where(kind == 0, 2 * nL * nR / (nL + nR + 1e-300), nL)
fade = fade / (fade + 1e17)
w = g["vol"][:n]


def compare(label, out, mine):
    print("%-28s relative L2 difference %.1e, largest difference / largest value %.1e"
          % (label, np.sqrt((w * (mine - out)**2).sum() / (w * out**2).sum()), np.abs(mine - out).max() / np.abs(out).max()))


flow = usops.flow_exb(g, phi, through_wall=True, phi_width=0.05) * fade
flow[wall] *= nL[wall] / (nL[wall] + 1e16)
compare("E x B electron source", r("Se_exb", True)[-1][:n], -usops.div_f_flow(g, ne, flow, phi_width=0.05, second_order=False)[:n])
Tcore = (g["face_area"][core] * Te[R[core]]).sum() / g["face_area"][core].sum()
mflow = np.where(wall, 0.0, np.where(core, Tcore, 0.5 * (Te[L] + Te[R])) * g["face_curl"] / (-1.0)) * fade
compare("magnetic-drift electron source", r("Se_magdrift", True)[-1][:n],
        -usops.div_f_flow(g, ne, mflow, phi_width=0.05, second_order=False)[:n])
