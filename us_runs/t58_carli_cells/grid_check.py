"""Checks of the flat-cell grid made from Carli's geometry file against the file itself and against
our wall-conforming grid (sign conventions).

usage: python t58_carli_cells/grid_check.py <flat grid> <b2fgmtry> <our flat grid>
"""
import sys
import numpy as np
import netCDF4
from scipy.spatial import cKDTree
sys.path.insert(0, "tcvx21")
import solps

flat, geometry, ours = sys.argv[1:4]
g = solps.read_b2(geometry)
nCi, nCg, nCv, nFc, nVx = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:5])
F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
d = netCDF4.Dataset(flat)
kind = d["us_kind"][:]
real = np.flatnonzero(kind == 0) if "us_kind" in d.variables else None
R, Z, vol, B, Bp, Bt = (np.asarray(d["us_" + k][:]) for k in ("R", "Z", "vol", "B", "Bp", "Bt"))
print("cell kinds in the flat grid:", dict(zip(*np.unique(kind, return_counts=True))))
# match flat cells to his cells by position of the centre
tree = cKDTree(np.stack([R[real], Z[real]], 1))
dist, j = tree.query(np.stack([g["cvX"][:nCi], g["cvY"][:nCi]], 1))
print("his cell centres against the centroids of our polygons: largest distance %.2e m, median %.2e m; all matched once: %s"
      % (dist.max(), np.median(dist), np.unique(j).size == nCi))
c = real[j]
bb = F(g["cvBb"], nCv, 4)[:nCi]
print("volume: flat grid total %.6f m^3 (2 pi * sum), his file %.6f m^3; largest relative difference per cell %.2e"
      % (2 * np.pi * vol[c].sum(), g["cvVol"][:nCi].sum(), np.abs(2 * np.pi * vol[c] / g["cvVol"][:nCi] - 1).max()))
print("|B| at the cells: largest relative difference %.2e; poloidal field: largest %.2e, median %.2e; toroidal: %.2e"
      % (np.abs(B[c] / bb[:, 3] - 1).max(), np.abs(Bp[c] / np.abs(bb[:, 0]) - 1).max(), np.median(np.abs(Bp[c] / np.abs(bb[:, 0]) - 1)),
         np.abs(np.abs(Bt[c]) / np.abs(bb[:, 2]) - 1).max()))
# face areas: his fcS against ours (2 pi R length)
fa = 2 * np.pi * np.asarray(d["us_face_area"][:])
print("face areas: sum of ours %.5f m^2, his %.5f m^2; largest relative difference %.2e"
      % (fa.sum(), g["fcS"].sum(), np.abs(fa / g["fcS"] - 1).max()))
lbl = np.asarray(d["us_face_label"][:]); fk = np.asarray(d["us_face_kind"][:])
for l in np.unique(lbl):
    if l != 0:
        s = lbl == l
        print("  label %4d: %3d faces, kind %s, area %.4f m^2, |flux|/B %.5f m^2" % (l, s.sum(), np.unique(fk[s]), fa[s].sum(),
              2 * np.pi * np.abs(np.asarray(d["us_face_flux"][:])[s] / np.asarray(d["us_face_B"][:])[s]).sum()))
# sign conventions against our grid: direction of b and of the toroidal field at the same places
o = netCDF4.Dataset(ours)
ok = np.asarray(o["us_kind"][:]) == 0
Ro, Zo = np.asarray(o["us_R"][:])[ok], np.asarray(o["us_Z"][:])[ok]
t2 = cKDTree(np.stack([Ro, Zo], 1))
dist, k = t2.query(np.stack([R[real], Z[real]], 1))
near = dist < 0.01
for name in ("bR", "bZ", "Bt", "psi", "B", "Bp"):
    a = np.asarray(d["us_" + name][:])[real][near]
    b = np.asarray(o["us_" + name][:])[ok][k[near]]
    if name == "psi":
        print("  psi: ours = %.4f * theirs %+.5f (correlation %.5f)" % (*np.polyfit(a, b, 1), np.corrcoef(a, b)[0, 1]))
    else:
        print("  %-3s same sign at %5.1f %% of %d cells within 1 cm; median ratio %.4f" % (name, 100 * np.mean(np.sign(a) == np.sign(b)), near.sum(), np.median(a / b)))
