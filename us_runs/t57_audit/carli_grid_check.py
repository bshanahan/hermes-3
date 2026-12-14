"""Where the separatrix of Carli's SOLPS-ITER grid lies in the TCV-X21 equilibrium used for all our mappings:
rows of his grid (classical ordering ix + nx*iy) against psi_N of the equilibrium, row by row.
usage (from us_runs/): python -I t57_audit/carli_grid_check.py <b2fgmtry>
"""
import sys
import numpy as np
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import compare as c
import solps

g = solps.read_b2(sys.argv[1])
nCi, nCg, nCv, nFc, nVx = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:5])
nx, ny = (int(v) for v in g["nx,ny,nncut"][:2])
R, Z = g["cvX"], g["cvY"]
fcCv = np.asarray(g["fcCv"]).reshape(nFc, 2, order="F") - 1
pairs = set()
for a, b in fcCv:
    if a < nCi and b < nCi:
        pairs.add((min(a, b), max(a, b)))
# rows that are broken (private flux region joins the core row): neighbours (ix, iy), (ix+1, iy) without a common face
brk = {}
for iy in range(ny):
    brk[iy] = [ix for ix in range(nx - 1) if (ix + nx*iy, ix + 1 + nx*iy) not in pairs]
nsep = max(iy for iy in range(ny) if brk[iy]) + 1
print("rows 0..%d are cut (core + private flux), breaks after ix = %s; rows %d..%d are scrape-off layer" % (nsep - 1, brk[0], nsep, ny - 1))
cut = brk[0]
psin = c.psin_RZ(R, Z)
r = c.rsep_of_psin(psin)
P, RR, ZZ, X = (a[:nCi].reshape(ny, nx) for a in (psin, R, Z, r))
ixo = int(np.argmin(np.abs(ZZ[ny - 1]) + 10*(RR[ny - 1] < c.q["rmagx"])))
print("outboard midplane column ix = %d (R %.4f, Z %.4f in the outermost row)" % (ixo, RR[-1, ixo], ZZ[-1, ixo]))
# separatrix position at the midplane on his grid: the middle between the cell centres of rows nsep-1 and nsep
Rs = 0.5*(RR[nsep - 1, ixo] + RR[nsep, ixo]); Zs = 0.5*(ZZ[nsep - 1, ixo] + ZZ[nsep, ixo])
ps = c.psin_RZ(np.array([Rs]), np.array([Zs]))[0]
print("his separatrix at the midplane: R = %.4f m (between the cell centres %.4f and %.4f); psi_N of the TCV-X21 equilibrium there %.4f = %.2f cm"
      % (Rs, RR[nsep - 1, ixo], RR[nsep, ixo], ps, c.rsep_of_psin(ps)))
print("TCV-X21 equilibrium: magnetic axis R %.4f, separatrix at the outboard midplane R = %.4f" % (c.q["rmagx"], np.interp(0.0, X[:, ixo], RR[:, ixo])))
core = slice(cut[0] + 1, cut[1] + 1)
print("\nrow: r [cm] by psi_N at  inner-target cell | outer-target cell | midplane cell | min..max along the main part of the row")
for iy in range(ny):
    main = X[iy, core] if iy < nsep else X[iy]
    print("  iy %2d %s  %6.2f | %6.2f | %6.2f | %6.2f..%6.2f  (psi_N at the midplane %.4f, spread along the row %.4f)" % (
        iy, "cut" if iy < nsep else "sol", X[iy, 0], X[iy, -1], X[iy, ixo], main.min(), main.max(), P[iy, ixo],
        (P[iy, core] if iy < nsep else P[iy]).std()))
# the faces of the separatrix: vertices on it
