"""C++ parallel heat conduction against a numpy reference, cell by cell.

usage (from us_runs/): python t57_audit/cond_check.py <run dir> [grid file] [limit: e=0.2,d+=10] [density floor]

Needs a run made with a binary that saves E<species>_cond, the divergence of the conducted
heat flux on flat cells (bin/v31 and later, with diagnose on). The reference is written out
here and uses nothing of the C++:

  flow into L through an interior face = 0.5 (K_L + K_R) * (kparn (T_R - T_L) + vpar (T_v2 - T_v1))

with the conductivity K and temperature T of the same output, the two face coefficients of the
grid file and the vertex difference of tools/unstructured/usops.py. No conduction through
boundary faces (the sheath sets that heat flux). With a flux limit the flow of each face is
multiplied by q_max / (q_max + |q|), q the flux density through the face and q_max the harmonic
mean of alpha n T sqrt(T / m) of the two cells, n floored (m from the mass numbers of the input file).
The code keeps this factor for one time step; output 0 of a run is the state it started from, where the
factor is computed from that very state (fifth argument 0).
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run = sys.argv[1]
grid = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] else "grids/tcvx21_goat_drifts.grd.nc"
alpha = dict(kv.split("=") for kv in sys.argv[3].split(",")) if len(sys.argv) > 3 and sys.argv[3] else {}
floor = float(sys.argv[4]) if len(sys.argv) > 4 and sys.argv[4] else 1e17
it = int(sys.argv[5]) if len(sys.argv) > 5 else -1      # output to use; 0 = the state the run started from
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
interior = kind == 0
edge = np.zeros(n, bool); edge[L[~interior]] = True
w = g["vol"][:n]
qe = 1.602176634e-19
AA = {"e": 1.0 / 1836, "d+": 2.0}      # mass numbers as in the input file (the electron one is not the true ratio)
Cs0, Tnorm = float(r.d["Cs0"][...]), float(r.d["Tnorm"][...])     # sqrt(e Tnorm / m_p) of the run
print("%s, output %d: %d cells, %d of them at the wall or the core boundary; flux limit %s" % (run, it, n, edge.sum(), alpha or "none"))
for sp in ("e", "d+"):
    if not r.has("E%s_cond" % sp):
        print("   %s: no saved conduction source (needs bin/v31 or later and diagnose)" % sp)
        continue
    out = r("E%s_cond" % sp, True)[it][:n]
    K = r("kappa_par_%s" % sp, True)[it]        # W / m / eV
    T = r("T%s" % sp, True)[it]                 # eV
    grad = g["face_kparn"] * (T[R] - T[L]) + g["face_vpar"] * usops.vertex_difference(g, T)
    flow = 0.5 * (K[L] + K[R]) * grad
    flow[~interior] = 0.0
    factor = np.ones(len(L))
    if sp in alpha:
        N = np.maximum(r("N%s" % sp, True)[it], floor)
        Tp = np.maximum(T, 0.0)
        qfl = float(alpha[sp]) * N * qe * Tp * Cs0 * np.sqrt(Tp / (Tnorm * AA[sp]))     # W / m^2
        area = g["face_flux"] / g["face_B"]                                    # flux / B, m^2 per radian
        ok = interior & (area != 0.0)
        q = np.zeros(len(L)); q[ok] = np.abs(flow[ok] / area[ok])
        qmax = 2.0 * qfl[L] * qfl[R] / np.maximum(qfl[L] + qfl[R], 1e-300)
        factor[ok] = qmax[ok] / (qmax[ok] + q[ok] + 1e-300)
    mine = usops._scatter(g, factor * flow)[:n]
    plain = usops._scatter(g, 0.5 * (K[L] + K[R]) * np.where(interior, g["face_kpar"] * (T[R] - T[L]), 0.0))[:n]
    d = mine - out
    L2 = lambda m, dd=d: np.sqrt((w * dd**2)[m].sum() / (w * out**2)[m].sum())   # noqa: E731
    print("   %-3s conduction source: relative L2 difference, interior cells %.1e, cells at a boundary %.1e, all %.1e;"
          " largest difference / largest value %.1e" % (sp, L2(~edge), L2(edge), L2(np.ones(n, bool)), np.abs(d).max() / np.abs(out).max()))
    print("       for scale: without the vertex term %.1e, without the limit %.1e; faces limited below 0.9: %d of %d, smallest factor %.3f"
          % (L2(np.ones(n, bool), plain - out),
             L2(np.ones(n, bool), usops._scatter(g, flow)[:n] - out), int((factor[interior] < 0.9).sum()), int(interior.sum()),
             factor[interior].min()))
    print("       volume integral: output %.4e W, reference %.4e W (conduction moves heat, the integral is round-off of %.1e W)"
          % (r.volume_integral(out), r.volume_integral(mine), 2 * np.pi * (w * np.abs(out)).sum()))
