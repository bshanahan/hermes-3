"""Is the psi_N map used for all comparisons (compare.psin_RZ) consistent with our own grids, and how does
psi_N vary along one flux surface of Carli's grid?
usage (from us_runs/): python -I t57_audit/carli_grid_check2.py <b2fgmtry> <flat grid>
"""
import sys
import numpy as np
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import compare as c
import flatgrid
import solps

g = flatgrid.read(sys.argv[2])
n = g["nreal"]
print("flat grid keys:", " ".join(sorted(k for k in g if not k.startswith("_")))[:600])
pg = 1 + np.asarray(g["psi"][:n])*2*np.pi/c.q["simagx"]
Rc = np.asarray(g["R"][:n]) if "R" in g else np.asarray(g["Rxy"][:n]); Zc = np.asarray(g["Z"][:n]) if "Z" in g else np.asarray(g["Zxy"][:n])
pm = c.psin_RZ(Rc, Zc)
d = pm - pg
print("our flat grid, %d cells: psi_N of the map at the cell centres minus psi_N stored in the grid: mean %.2e, rms %.2e, largest %.2e"
      % (n, d.mean(), np.sqrt((d**2).mean()), np.abs(d).max()))
for name, m in (("midplane (|Z| < 0.03, R > axis)", (np.abs(Zc) < 0.03) & (Rc > c.q["rmagx"])), ("below Z = -0.45", Zc < -0.45)):
    print("   %-34s %4d cells: mean %.2e, largest %.2e  (in cm at the midplane: %.3f)" % (name, m.sum(), d[m].mean(), np.abs(d[m]).max(),
          np.abs(c.rsep_of_psin(1 + np.abs(d[m]).max()) - c.rsep_of_psin(1.0))))

s = solps.read_b2(sys.argv[1])
nCi = int(s["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][0]); nx, ny = (int(v) for v in s["nx,ny,nncut"][:2])
R, Z = s["cvX"][:nCi].reshape(ny, nx), s["cvY"][:nCi].reshape(ny, nx)
P = c.psin_RZ(s["cvX"], s["cvY"])[:nCi].reshape(ny, nx)
print("\nCarli's grid, first scrape-off-layer row (iy 8) and row iy 16: ix, R, Z, psi_N of the map, r [cm]")
for iy in (8, 16):
    print(" iy", iy)
    for ix in range(0, nx, 3):
        print("   %2d  %.4f %8.4f  %.4f  %6.2f" % (ix, R[iy, ix], Z[iy, ix], P[iy, ix], c.rsep_of_psin(P[iy, ix])))
