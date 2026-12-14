"""Face by face: the energy that the Lax dissipation of the electron pressure equation carries (reference run).

usage (from us_runs/): python t57_audit/lax_faces.py <run dir> [grid file]
Flow through a face [kW] = 5/2 * 1/2 * a * (P_L - P_R) * (magnetic flux / B) * 2 pi, with the two states of the
numpy reference (usops.reconstruct) and a = the Lax speed of the run (electron thermal speed, or |v| if larger).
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
Cs0, Tnorm = (float(r.d[k][...]) for k in ("Cs0", "Tnorm"))
get = lambda name: r(name, True)[-1]   # noqa: E731
N, Te, Pe, Ve = (get(k) for k in ("Nd+", "Te", "Pe", "Ve"))
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
fb = g["face_flux"] / g["face_B"]
a = Cs0 * np.sqrt(np.maximum(Te, 0.0) * 1836 / Tnorm)
ghosts = usops.tube_ghosts(g)
pm, pp = usops.reconstruct(g, Pe, ghosts)
sL, sR = g["face_side_L"], g["face_side_R"]
pL, pR = usops._edge(sL, Pe[L], pm[L], pp[L]), usops._edge(sR, Pe[R], pm[R], pp[R])
amax = np.maximum(np.maximum(a[L], a[R]), np.maximum(np.abs(Ve[L]), np.abs(Ve[R])))
inner = kind == 0
flow = np.where(inner, 2.5 * 0.5 * amax * (pL - pR) * np.abs(fb) * 2 * np.pi, 0.0) * 1e-3     # kW
central = np.where(inner, 2.5 * 0.5 * (pL * Ve[L] + pR * Ve[R]) * fb * 2 * np.pi, 0.0) * 1e-3
nv = (np.asarray(g["cell_vertices"]) >= 0).sum(1)
tri = np.zeros(len(g["vol"]), bool); tri[:n] = nv[:n] == 3
psi = g["psi"]
# width of the flux tube in psi: spread of psi over the faces of a cell that carry no flux is not stored; use the
# difference of psi between tube neighbours relative to the psi difference to the nearest cell of another tube
dpsi = np.abs(psi[L] - psi[R])
cross = np.zeros(len(g["vol"]))                # per cell: smallest |psi difference| to a cell of another tube
cross[:] = np.inf
tube = g["tube"]
other = inner & (tube[L] != tube[R])
np.minimum.at(cross, L[other], dpsi[other]); np.minimum.at(cross, R[other], dpsi[other])
same_tube = inner & (tube[L] == tube[R])
rel = np.where(same_tube, dpsi / np.minimum(cross[L], cross[R]), np.nan)      # offset in tube widths
has_tri = tri[L] | tri[R]
side0 = inner & ((sL == 0) | (sR == 0)) & (fb != 0)
A = np.abs(flow)
tot = A.sum()
print("%s: Lax dissipation of the electron pressure, sum over the %d interior faces of |energy flow| %.0f kW; of the central flux %.0f kW"
      % (run, inner.sum(), tot, np.abs(central).sum()))
for label, m in (("faces between tube neighbours, two quadrilaterals, same psi (offset < 0.01 tube widths)", same_tube & ~has_tri & (rel < 0.01)),
                 ("faces between tube neighbours, two quadrilaterals, offset >= 0.01", same_tube & ~has_tri & ~(rel < 0.01)),
                 ("faces between tube neighbours, a triangle on one side", same_tube & has_tri),
                 ("faces between cells of different tubes that carry magnetic flux", inner & ~same_tube & (fb != 0)),
                 ("   of these, neither cell sees the other as tube neighbour (centre values used)", side0 & ~same_tube)):
    print("   %-98s %5d faces  %8.0f kW (%4.1f %%)  median |P_L - P_R| / P %.3f" % (label, m.sum(), A[m].sum(), 100 * A[m].sum() / tot,
          np.median((np.abs(pL - pR) / (0.5 * (Pe[L] + Pe[R]) + 1e-30))[m]) if m.any() else 0.0))
print("the 15 largest:")
for i in np.argsort(-A)[:15]:
    print("   %7.1f kW  R %.3f Z %+.3f  cells %4d (%s, n %.1e, Te %5.1f) | %4d (%s, n %.1e, Te %5.1f)  same tube %d  sides %+d %+d  jump/P %.2f  psi offset %.2f tube widths"
          % (flow[i], g["face_Rmid"][i], g["face_Zmid"][i], L[i], "tri " if tri[L[i]] else "quad", N[L[i]], Te[L[i]], R[i], "tri " if tri[R[i]] else "quad",
             N[R[i]], Te[R[i]], same_tube[i], sL[i], sR[i], abs(pL[i] - pR[i]) / (0.5 * (Pe[L[i]] + Pe[R[i]])), rel[i] if same_tube[i] else np.nan))
