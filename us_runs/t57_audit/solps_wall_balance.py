"""Particle flow of neutrals (species 0) and D+ (species 1) through the boundary faces of a SOLPS-ITER run,
grouped by the boundary label of the grid, to see whether the walls absorb neutrals.

usage (from us_runs/): python t57_audit/solps_wall_balance.py <run dir> <b2fgmtry>
If the neutral flow through a boundary is exactly -recyc times the ion flow, that boundary returns the ions as
neutrals and takes no neutrals out."""
import sys
sys.path.insert(0, "tcvx21")
import numpy as np
import solps

run, geom = sys.argv[1:3]
geo, st = solps.load(run, geom)
nCi = geo["nCi"]
cv = geo["fcCv"]                                    # the two cells of each face
bnd = (cv[:, 0] >= nCi) ^ (cv[:, 1] >= nCi)         # one of them is a guard cell
out = np.where(cv[:, 1] >= nCi, 1.0, -1.0)          # flow counted positive out of the plasma
fna = st["fna"].sum(1)                              # both parts of the flow through the face [1/s]
lbl = np.asarray(geo["fcLbl"]).astype(int)
print("%-8s %6s %14s %14s %10s" % ("label", "faces", "D+ out [1/s]", "D0 out [1/s]", "D0 / D+"))
for l in np.unique(lbl[bnd]):
    m = bnd & (lbl == l)
    gi = (out[m] * fna[m, 1]).sum(); gn = (out[m] * fna[m, 0]).sum()
    print("%-8d %6d %14.4e %14.4e %10.4f" % (l, m.sum(), gi, gn, gn / gi if gi else float("nan")))
gi = (out[bnd] * fna[bnd, 1]).sum(); gn = (out[bnd] * fna[bnd, 0]).sum()
print("%-8s %6d %14.4e %14.4e %10.4f" % ("all", bnd.sum(), gi, gn, gn / gi))
