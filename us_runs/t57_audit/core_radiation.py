"""Share of the fixed-fraction impurity radiation that comes from closed flux tubes (flat-cell runs, last output).

usage (from us_runs/): python t57_audit/core_radiation.py <run dir>[@@<grid file>] [...]

Closed flux tubes as in the code (src/unstructured.cxx): every cell of the tube has a tube neighbour on
both sides. The switch `no_core_radiation` (default true) is meant to remove the radiation there; until
bin/v35 (14 Dec 2026) it did nothing on flat cells.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

for run in sys.argv[1:]:
    d = c.load(run)
    r, g, n = d["r"], d["g"], d["n"]
    tube, prev, nxt = g["tube"][:n], g["prev"][:n], g["next"][:n]
    is_open = np.zeros(tube.max() + 1, bool)
    np.logical_or.at(is_open, tube, (prev < 0) | (nxt < 0))
    closed = ~is_open[tube]
    psin_in = d["grid_psin"][:n] < 1.0
    vol = 2 * np.pi * g["vol"][:n]
    names = [v for v in ("Rc", "Rne", "Rn", "Rar") if r.has(v)]
    print("%-28s cells %d, closed %d (grid psiN < 1: %d; closed with psiN >= 1: %d)"
          % (run, n, closed.sum(), psin_in.sum(), (closed & ~psin_in).sum()))
    for nm in names:
        R = r(nm)[-1][:n]
        tot = 1e-3 * (R * vol).sum(); core = 1e-3 * (R * vol)[closed].sum()
        print("    %-4s total %8.2f kW   closed flux tubes %8.2f kW (%.1f %%)   open %8.2f kW"
              % (nm, tot, core, 100 * core / tot if tot else float("nan"), tot - core))
    for nm in ("Rd+_ex", "Rd+_rec"):
        if r.has(nm):
            R = r(nm)[-1][:n]
            print("    %-8s total %8.2f kW   closed %8.2f kW" % (nm, 1e-3 * (R * vol).sum(), 1e-3 * (R * vol)[closed].sum()))
