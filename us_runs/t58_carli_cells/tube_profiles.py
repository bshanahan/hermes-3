"""Hermes-3 on Carli's cells against his solution along one flux tube of the outer leg (X-point to target).

usage (from us_runs/): python t58_carli_cells/tube_profiles.py <Hermes-3 run> <flat grid> <SOLPS run> <b2fgmtry> [radial index from the private edge ...]
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np
from scipy.spatial import cKDTree
import usdata
import solps

EV, MP = solps.EV, solps.MP
run, grid, srun, geometry = sys.argv[1:5]
rows = [int(a) for a in sys.argv[5:]] or [8, 10, 14]
r = usdata.Run(run, grid); g = r.g; n = r.n
geo, st = solps.load(srun, geometry)
b2 = solps.read_b2(geometry); s = solps.read_b2(srun + "/b2fplasmf")
nCi, nCv, nFc = geo["nCi"], geo["nCv"], geo["nFc"]
dist, j = cKDTree(np.stack([geo["R"][:nCi], geo["Z"][:nCi]], 1)).query(np.stack([g["R"][:n], g["Z"][:n]], 1))
mine = np.empty(nCi, int); mine[j] = np.arange(n)
F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
ns = s["na"].size // nCv
ua = F(s["ua"], nCv, ns)[:, 1]
fcCv = F(b2["fcCv"], nFc, 2) - 1; lbl = b2["fcLbl"]
f = np.flatnonzero(lbl == -34)
c = np.where(fcCv[f, 0] < nCi, fcCv[f, 0], fcCv[f, 1]); c = c[np.argsort(c)]
nx = int(c[1] - c[0]); print("cells per flux tube in his numbering:", nx, "; outer-target cells", c[:3], "...")
it = -1
H = dict(ne=r("Ne")[it], te=r("Te")[it], ti=r("Td+")[it], nn=r("Nd")[it], tn=r("Td")[it], v=r("Vd+")[it])
vnorm = 1.0
for iy in rows:
    tube = c[iy] - np.arange(nx)[::-1]          # his cells of this tube, ending at the outer target
    tube = tube[-22:]
    R, Z = geo["R"][tube], geo["Z"][tube]
    d = np.concatenate([[0], np.cumsum(np.hypot(np.diff(R), np.diff(Z)))]); d = d[-1] - d
    m = mine[tube]
    print("\nflux tube %d from the private edge (R, Z at the target cell %.3f, %.3f): columns Hermes-3 / SOLPS-ITER" % (iy, R[-1], Z[-1]))
    print("  pol. dist  Z        n_e [1e18]      T_e [eV]       T_i [eV]      n_n [1e17]     T_n [eV]    p_e+p_i [Pa]     |v_par| [km/s]")
    for k in range(len(tube)):
        a, b = m[k], tube[k]
        ph = H["ne"][a] * (H["te"][a] + H["ti"][a]) * EV; ps = st["ne"][b] * (st["te"][b] + st["ti"][b]) * EV
        print("  %6.1f cm %6.3f  %6.2f/%6.2f  %6.1f/%6.1f  %6.1f/%6.1f  %6.2f/%6.2f  %5.1f/%5.1f  %6.1f/%6.1f  %6.1f/%6.1f" % (
            100 * d[k], Z[k], H["ne"][a] / 1e18, st["ne"][b] / 1e18, H["te"][a], st["te"][b], H["ti"][a], st["ti"][b],
            H["nn"][a] / 1e17, st["na"][b, 0] / 1e17, H["tn"][a], st["ti"][b], ph, ps, abs(H["v"][a]) / 1e3, abs(ua[b]) / 1e3))
