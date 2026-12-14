"""Second look at the per-cell coefficients of Carli's runs: grid ordering, separatrix position on his grid,
chi = hce0/ne, hci0/ni, the poloidal factor against R and B.
usage (from us_runs/): python -I t57_audit/carli_coeff_inspect2.py <run dir> <b2fgmtry>
"""
import sys
import numpy as np
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import compare as c
import solps

run, geometry = sys.argv[1:3]
g = solps.read_b2(geometry)
for k in ("nCi,nCg,nCv,nFc,nVx,nFs,nFt", "isClassicalGrid", "nx,ny,nncut"):
    print(k, g[k])
print("other fields:", " ".join("%s[%d]" % (k, np.size(v)) for k, v in list(g.items())[19:] if not isinstance(v, str)))
geo, st = solps.load(run, geometry)
nCi, nCv = geo["nCi"], geo["nCv"]
R, Z = geo["R"], geo["Z"]
nx, ny = (int(v) for v in g["nx,ny,nncut"][:2])
print("nx*ny =", nx*ny, "nCi", nCi)
psin = c.psin_RZ(R, Z)
x = c.rsep_of_psin(psin)
# classical ordering? try index = ix + nx*iy
P = psin[:nCi].reshape(ny, nx)
print("spread of psin within a row (ordering ix + nx*iy): median %.2e, max %.2e" % (np.median(P.std(1)), P.std(1).max()))
RR, ZZ = R[:nCi].reshape(ny, nx), Z[:nCi].reshape(ny, nx)
# X-point: vertices shared by 8 cells
vxCvP = np.asarray(g["vxCvP"]).reshape(-1, 2, order="F")
xv = np.flatnonzero(vxCvP[:, 1] == 8)
for v in xv:
    pv = c.psin_RZ(np.array([geo["vxR"][v]]), np.array([geo["vxZ"][v]]))[0]
    print("vertex shared by 8 cells: R %.4f Z %.4f psin %.5f = %.3f cm from the separatrix of the TCV-X21 equilibrium" % (geo["vxR"][v], geo["vxZ"][v], pv, c.rsep_of_psin(pv)))
ne, ni = st["ne"], st["na"][:, 1]
D, ke, ki = st["dna0"][:, 1], st["hce0"]/ne, st["hci0"]/ni
bb = None
for k in g:
    if k.lower() in ("cvbb", "bb", "cvb"):
        bb = np.asarray(g[k]).reshape(nCv, -1, order="F"); print("field strength from", k, bb.shape)
polys = solps.cell_polygons(geo)
omp = np.array([k for k, p in enumerate(polys) if p[:, 1].min() <= 0.0 < p[:, 1].max() and R[k] > c.q["rmagx"]])
omp = omp[np.argsort(R[omp])]
print("\noutboard midplane: cell, (ix, iy), R, r[cm] by psi, row psin mean, D, chi_e = hce0/ne, chi_i = hci0/ni, |B|")
for k in omp:
    iy, ix = divmod(k, nx)
    print("  %5d (%3d,%2d) %.4f %6.2f %.4f  %7.4f %8.4f %8.4f %s" % (k, ix, iy, R[k], x[k], P[iy].mean(), D[k], ke[k], ki[k], "" if bb is None else "%.4f" % bb[k, -1]))
ixo = omp[0] % nx
print("\nrow by row (iy): cells, psin range, D min..max, D*R^-a spread for a = fitted exponent")
for iy in range(ny):
    m = np.arange(nx) + nx*iy
    a = np.polyfit(np.log(R[m]), np.log(D[m]), 1)[0]
    print("  iy %2d psin %.4f..%.4f  D %.4f..%.4f  d lnD/d lnR %.4f  chi_e %.3f..%.3f (%.4f)  chi_i %.3f..%.3f (%.4f)" % (
        iy, psin[m].min(), psin[m].max(), D[m].min(), D[m].max(), a, ke[m].min(), ke[m].max(), np.polyfit(np.log(R[m]), np.log(ke[m]), 1)[0],
        ki[m].min(), ki[m].max(), np.polyfit(np.log(R[m]), np.log(ki[m]), 1)[0]))
