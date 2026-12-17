"""Where does the density floor of the parallel flux limits act, and how much does it matter? (flat cells, one output)

usage (from us_runs/): python t60_visc/floor_census.py <run dir> <viscosity alpha> [output, default last]

Static census at one state of a finished run, with the face formulas of t57_audit/cond_check.py and
visc_check.py (checked against the C++ to 1e-12 / 1e-13): every interior face carries
  flow = 0.5 (K_L + K_R) (kparn (f_R - f_L) + vpar (f_v2 - f_v1)),   limited by q_max / (q_max + |q|),
q the flux density through the face, q_max the harmonic mean over the two cells of
  conduction: alpha n T sqrt(T/m)   (alpha_e 0.2, alpha_i 10),   viscosity: alpha n T / sqrt(B),
with n floored. The floor changes a face only if one of its cells is below it. Reported for floor 1e17
(what the runs use), 1e16 and none (n itself): faces touched, the share of the conducted heat (and of the
viscous momentum flow) through them, the change of the face flows, and the change of the net conduction
source summed over the cells at or above 1e17 m^-3 (the plasma). Viscous flux through wall faces has no
floor in the code and is not part of this census. Kept for one time step in the code; recomputed here from
the output state (at a steady state the difference is negligible).
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops
import flatgrid

run, eta_alpha = sys.argv[1], float(sys.argv[2])
it = int(sys.argv[3]) if len(sys.argv) > 3 else -1
grid = "grids/tcvx21_goat_drifts.grd.nc"
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
interior = kind == flatgrid.KIND_INTERIOR
w = g["vol"][:n]
qe = 1.602176634e-19
AA = {"e": 1.0 / 1836, "d+": 2.0}
ALPHA = {"e": 0.2, "d+": 10.0}
Cs0, Tnorm = float(r.d["Cs0"][...]), float(r.d["Tnorm"][...])
area = g["face_flux"] / g["face_B"]
ok = interior & (area != 0.0)
FLOORS = [("1e17", 1e17), ("1e16", 1e16), ("none", 0.0)]
P = 1e17

Ne = r("Ne", True)[it]
low = Ne[:n] < P
print("%s, output %d: %d cells; below 1e17 m^-3: %d cells (%.1f %% of cells, %.2f %% of the volume); below 1e16: %d; below 1e15: %d"
      % (run, it, n, low.sum(), 100 * low.mean(), 100 * w[low].sum() / w.sum(), (Ne[:n] < 1e16).sum(), (Ne[:n] < 1e15).sum()))


def factors(flow, qfl_of_floor):
    out = {}
    for name, fl in FLOORS:
        qfl = qfl_of_floor(fl)
        qmax = 2.0 * qfl[L] * qfl[R] / np.maximum(qfl[L] + qfl[R], 1e-300)
        fac = np.ones(len(L))
        fac[ok] = qmax[ok] / (qmax[ok] + np.abs(flow[ok] / area[ok]) + 1e-300)
        out[name] = fac
    return out


for sp in ("e", "d+"):
    K = r("kappa_par_%s" % sp, True)[it]
    T = r("T%s" % sp, True)[it]
    N = r("N%s" % sp, True)[it]
    flow = 0.5 * (K[L] + K[R]) * (g["face_kparn"] * (T[R] - T[L]) + g["face_vpar"] * usops.vertex_difference(g, T))
    flow[~interior] = 0.0
    Tp = np.maximum(T, 0.0)
    fac = factors(flow, lambda fl: ALPHA[sp] * np.maximum(N, fl) * qe * Tp * Cs0 * np.sqrt(Tp / (Tnorm * AA[sp])))
    touched = ok & ((N[L] < P) | (N[R] < P))
    F = {k: fac[k] * flow for k in fac}
    gross = 2 * np.pi * np.abs(F["1e17"][ok]).sum()
    print("  %s conduction (alpha %g): faces %d, touched by the floor %d; heat moved through all faces %.1f kW, through touched faces %.3f kW (%.2f %%)"
          % (sp, ALPHA[sp], ok.sum(), touched.sum(), gross / 1e3, 2 * np.pi * np.abs(F["1e17"][touched]).sum() / 1e3,
             100 * np.abs(F["1e17"][touched]).sum() / np.abs(F["1e17"][ok]).sum()))
    if touched.any():
        print("      limiter factor on touched faces: median %.3g with floor 1e17, %.3g with 1e16, %.3g without floor"
              % tuple(np.median(fac[k][touched]) for k, _ in FLOORS))
    src17 = usops._scatter(g, F["1e17"])[:n]
    for k in ("1e16", "none"):
        dflow = 2 * np.pi * np.abs(F[k] - F["1e17"])[ok].sum()
        dsrc = usops._scatter(g, F[k])[:n] - src17
        plasma = 2 * np.pi * (w * np.abs(dsrc))[~low].sum()
        print("      floor %-4s: face flows change by %.3f kW in total (%.3f %% of the heat moved); net conduction source of the"
              " cells >= 1e17 changes by %.3f kW (sum of |change|)" % (k, dflow / 1e3, 100 * dflow / gross, plasma / 1e3))

# viscosity (D+), interior faces
m = r.myg
B = np.concatenate([np.asarray(f["Bxy"][0, m:f["Bxy"].shape[1] - m]) for f in r.files])[g["storage_index"]] * float(r.d["Bnorm"][...])
eta = r("eta_par_d+", True)[it]
V, T, N = r("Vd+", True)[it], r("Td+", True)[it], r("Nd+", True)[it]
K, f = eta / B, np.sqrt(B) * V
flow = 0.5 * (K[L] + K[R]) * (g["face_kparn"] * (f[R] - f[L]) + g["face_vpar"] * usops.vertex_difference(g, f))
flow[~interior] = 0.0
Tp = np.maximum(T, 0.0)
fac = factors(flow, lambda fl: eta_alpha * np.maximum(N, fl) * qe * Tp / np.sqrt(B))
touched = ok & ((N[L] < P) | (N[R] < P))
F = {k: fac[k] * flow for k in fac}
tot = np.abs(F["1e17"][ok]).sum()
print("  d+ viscosity (alpha %g): faces touched by the floor %d; share of the viscous momentum flow through them %.2f %%"
      % (eta_alpha, touched.sum(), 100 * np.abs(F["1e17"][touched]).sum() / tot))
for k in ("1e16", "none"):
    print("      floor %-4s: face flows change by %.3f %% of the total" % (k, 100 * np.abs(F[k] - F["1e17"])[ok].sum() / tot))
