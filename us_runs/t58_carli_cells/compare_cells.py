"""Hermes-3 on the cells of Carli's SOLPS-ITER run against his solution, cell by cell, and the two balances.

usage (from us_runs/): python t58_carli_cells/compare_cells.py <Hermes-3 run dir> <flat grid> <SOLPS run dir> <b2fgmtry>
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np
from scipy.spatial import cKDTree
import usdata
import solps

EV = solps.EV
run, grid, srun, geometry = sys.argv[1:5]
r = usdata.Run(run, grid); g = r.g; n = r.n
geo, st = solps.load(srun, geometry)
b2 = solps.read_b2(geometry); s = solps.read_b2(srun + "/b2fplasmf")
nCi, nCv, nFc = geo["nCi"], geo["nCv"], geo["nFc"]
dist, j = cKDTree(np.stack([geo["R"][:nCi], geo["Z"][:nCi]], 1)).query(np.stack([g["R"][:n], g["Z"][:n]], 1))
assert np.unique(j).size == nCi and dist.max() < 0.01, "cells do not match"
it = -1
H = dict(ne=r("Ne")[it], te=r("Te")[it], ti=r("Td+")[it], nn=r("Nd")[it], tn=r("Td")[it])
S = dict(ne=st["ne"][j], te=st["te"][j], ti=st["ti"][j], nn=st["na"][j, 0], tn=st["ti"][j])
print("%s: t = %.0f ms, %d cells matched to %s (largest centre distance %.1f mm)" % (run, 1e3 * r.t[it], n, srun, 1e3 * dist.max()))

psi = g["psi"][:n]; tube = g["tube"][:n]
closed = np.array([g["closed"][t] if "closed" in g else False for t in tube]) if "closed" in g else None
# regions from his file: cvReg of the matched cell
reg = b2["cvReg"][:nCi][j]
names = {}
for k in np.unique(reg):
    m = reg == k
    names[k] = "region %d (%d cells, Z from %.2f to %.2f, psi %+.4f to %+.4f)" % (k, m.sum(), g["Z"][:n][m].min(), g["Z"][:n][m].max(), psi[m].min(), psi[m].max())
print("\nratio Hermes-3 / SOLPS-ITER per cell: median [10 %, 90 %]; cells with n_e > 1e17 in both")
ok = (H["ne"] > 1e17) & (S["ne"] > 1e17)
for k in np.unique(reg):
    m = (reg == k) & ok
    line = "  " + names[k] + "\n     "
    for q, lab in (("ne", "n_e"), ("te", "T_e"), ("ti", "T_i"), ("nn", "n_n")):
        x = H[q][m] / S[q][m]
        line += " %s %.2f [%.2f, %.2f]" % (lab, np.median(x), np.percentile(x, 10), np.percentile(x, 90))
    print(line)
vol = 2 * np.pi * g["vol"][:n]
print("\ntotals:                     Hermes-3      SOLPS-ITER")
print("  ions in the grid        %10.3e   %10.3e" % ((H["ne"] * vol).sum(), (st["na"][j, 1] * vol).sum()))
print("  neutrals in the grid    %10.3e   %10.3e" % ((H["nn"] * vol).sum(), (S["nn"] * vol).sum()))
print("  electron thermal energy %10.1f   %10.1f  J" % ((1.5 * H["ne"] * H["te"] * EV * vol).sum(), (1.5 * S["ne"] * S["te"] * EV * vol).sum()))
print("  ion thermal energy      %10.1f   %10.1f  J" % ((1.5 * H["ne"] * H["ti"] * EV * vol).sum(), (1.5 * S["ne"] * S["ti"] * EV * vol).sum()))

# the two target rows and the outboard midplane row, cell by cell
F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
fcCv = F(b2["fcCv"], nFc, 2) - 1; lbl = b2["fcLbl"]
his_to_mine = np.empty(nCi, int); his_to_mine[j] = np.arange(n)
def row(label):
    f = np.flatnonzero(lbl == label)
    c = np.where(fcCv[f, 0] < nCi, fcCv[f, 0], fcCv[f, 1])
    return c[np.argsort(c)]
for label, name in ((-34, "outer target"), (-13, "inner target")):
    c = row(label); m = his_to_mine[c]
    print("\n%s, cell next to the target, from the private region outwards: T_e [eV] and n_e [1e18] Hermes-3 / SOLPS-ITER" % name)
    print("   " + "  ".join("%4.1f/%4.1f" % (H["te"][a], st["te"][b]) for a, b in zip(m, c)))
    print("   " + "  ".join("%4.2f/%4.2f" % (H["ne"][a] / 1e18, st["ne"][b] / 1e18) for a, b in zip(m, c)))
    print("   peak T_e %.1f / %.1f eV; peak n_e %.2f / %.2f e18; neutral density, row mean %.2e / %.2e" % (
        H["te"][m].max(), st["te"][c].max(), H["ne"][m].max() / 1e18, st["ne"][c].max() / 1e18, H["nn"][m].mean(), st["na"][c, 0].mean()))

# balances of the Hermes-3 run [kW, 1/s]: volume integrals of the saved sources
def tot(name, scale=1.0):
    return float((r(name)[it] * vol).sum()) * scale if r.has(name) else float("nan")
print("\nHermes-3 balance (volume integrals; negative = loss)")
for name in ("Ee_sheath", "Ei_sheath", "Ee_leak", "Ed+_leak", "Rd+_ex", "Rd+_rec", "Ed_target_refl", "Ed_wall_refl", "Ed_target_recycle", "Ed_pump", "Edd+_cx", "Ed+_iz", "E_exb_wall"):
    print("  %-18s %9.2f kW" % (name, tot(name, 1e-3)))
for name in ("Sd+_leak", "Sd_target_recycle", "Sd_pump", "Sd+_iz", "Sd+_rec", "Si_sheath", "Si_exb_wall"):
    print("  %-18s %10.3e /s" % (name, tot(name)))
