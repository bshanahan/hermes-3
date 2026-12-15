"""Hermes-3's terms evaluated at Carli's solution on his cells (a run of one very short step from the state
written by solps_to_restart.py): source totals, and the time derivatives the state has in Hermes-3, integrated
over regions. A state that is steady in SOLPS-ITER and not in Hermes-3 shows where the two models differ.

usage (from us_runs/): python t58_carli_cells/state_terms.py <run> <flat grid> <b2fgmtry> [<steady Hermes-3 run on the same cells>]
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np
from scipy.spatial import cKDTree
import usdata
import solps

EV = solps.EV
run, grid, geometry = sys.argv[1:4]
other = sys.argv[4] if len(sys.argv) > 4 else None
b2 = solps.read_b2(geometry)
nCi = 1440


def load(path):
    r = usdata.Run(path, grid); g = r.g; n = r.n
    d = r.d
    Nn, Tn, Om = float(d["Nnorm"][...]), float(d["Tnorm"][...]), float(d["Omega_ci"][...])
    vol = 2 * np.pi * g["vol"][:n]
    out = dict(r=r, g=g, n=n, vol=vol, t=r.t[-1])
    def conv(name, scale):
        v = d[name]
        a = r.raw(name)[-1][:n]
        return a * (v.getncattr("conversion") if "conversion" in v.ncattrs() else scale)
    out["dN"] = conv("ddt(Nd+)", Nn * Om)                       # 1/m3/s
    out["dPe"] = 1.5 * conv("ddt(Pe)", EV * Nn * Tn * Om)       # W/m3
    out["dPi"] = 1.5 * conv("ddt(Pd+)", EV * Nn * Tn * Om)
    for k in ("Sd+_iz", "Rd+_ex", "Ee_sheath", "Ei_sheath", "Si_sheath", "Ed_wall_refl", "Ed_target_refl", "Ed_target_recycle",
              "Edd+_cx", "Ed+_iz", "Ee_cond", "Ed+_cond", "Ee_VgradP", "Ed+_VgradP", "Sd_target_recycle", "Sd_pump", "Sd+_leak", "Ee_leak", "Ed+_leak"):
        out[k] = r(k)[-1] if r.has(k) else None
    for k in ("Ne", "Te", "Td+", "Nd", "Td"):
        out[k] = r(k)[-1]
    return out


a = load(run); g = a["g"]; n = a["n"]; vol = a["vol"]
geo = dict(R=np.asarray(b2["cvX"]) if "cvX" in b2 else None)
gs, st = solps.load("tcvx21/solps_carli2026/calibration/Model_1", geometry)
dist, j = cKDTree(np.stack([gs["R"][:nCi], gs["Z"][:nCi]], 1)).query(np.stack([g["R"][:n], g["Z"][:n]], 1))
reg = np.asarray(b2["cvReg"])[:nCi][j]
R, Z = g["R"][:n], g["Z"][:n]
zx = Z[reg == 3].max() if (reg == 3).any() else -0.4
regions = [("inside the separatrix", reg == 1), ("scrape-off layer above the X-point", reg == 2),
           ("region 3 of his file", reg == 3), ("region 4 of his file, R < 0.75", (reg == 4) & (R < 0.75)), ("region 4 of his file, R > 0.75", (reg == 4) & (R >= 0.75)),
           ("all cells", np.ones(n, bool))]
print("%s at t = %.3g s after the start from his state" % (run, a["t"]))
print("check that the state is his: median |n_e / his - 1| = %.1e, |T_e / his - 1| = %.1e" % (
    np.median(np.abs(a["Ne"] / st["ne"][j] - 1)), np.median(np.abs(a["Te"] / st["te"][j] - 1))))
runs = [("at his state", a)] + ([("steady Hermes-3 run", load(other))] if other else [])
for label, d in runs:
    print("\n== Hermes-3 terms %s" % label)
    print("%-38s %10s %10s %10s | %12s %12s %12s %12s" % ("region", "dNi/dt", "dWe/dt", "dWi/dt", "ionisation", "radiation", "Ee_cond", "Ei_cond"))
    print("%-38s %10s %10s %10s | %12s %12s %12s %12s" % ("", "[1e20/s]", "[kW]", "[kW]", "[1e20/s]", "[kW]", "[kW]", "[kW]"))
    for name, m in regions:
        f = lambda k, s=1.0: (d[k][m] * d["vol"][m]).sum() * s if d[k] is not None else float("nan")
        print("%-38s %10.2f %10.2f %10.2f | %12.2f %12.2f %12.2f %12.2f" % (name, f("dN", 1e-20), f("dPe", 1e-3), f("dPi", 1e-3), f("Sd+_iz", 1e-20), f("Rd+_ex", 1e-3), f("Ee_cond", 1e-3), f("Ed+_cond", 1e-3)))
    print("totals: " + "  ".join("%s %.3g" % (k, (d[k] * d["vol"]).sum() * (1e-3 if k[0] in "ER" else 1.0)) for k in (
        "Si_sheath", "Sd+_iz", "Sd_target_recycle", "Sd_pump", "Sd+_leak", "Ee_sheath", "Ei_sheath", "Rd+_ex", "Ed_wall_refl", "Ed_target_refl", "Ed_target_recycle", "Edd+_cx", "Ed+_iz", "Ee_leak", "Ed+_leak") if d[k] is not None))
