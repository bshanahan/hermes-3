"""How much of the grid is near-vacuum? Counts the real cells of a run by plasma density (last output).

usage (from us_runs/): python t57_audit/vacuum.py <run dir> [...]
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

for run in sys.argv[1:]:
    d = c.load(run)
    r, n, g = d["r"], d["n"], d["g"]
    psin = d["psin"][:n]
    ne = r("Ne")[-1][:n]
    nn = r("Nd")[-1][:n]
    te = r("Te")[-1][:n]
    vol = np.asarray(g["vol"])[:n] if "vol" in g else np.ones(n)
    print("== %s: %d cells, n_e from %.2e to %.2e m^-3" % (run, n, ne.min(), ne.max()))
    for lim in (1e13, 1e14, 1e15, 1e16, 1e17, 1e18):
        m = ne < lim
        print("   n_e < %.0e: %4d cells (%4.1f %%), %4.1f %% of the volume; median neutral density there %.1e, median T_e %.2f eV, psi_N %.2f to %.2f"
              % (lim, m.sum(), 100 * m.mean(), 100 * vol[m].sum() / vol.sum(),
                 np.median(nn[m]) if m.any() else np.nan, np.median(te[m]) if m.any() else np.nan,
                 psin[m].min() if m.any() else np.nan, psin[m].max() if m.any() else np.nan))
