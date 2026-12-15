"""Parallel energy and particle flows from the scrape-off layer into the divertor regions (regions 3 and 4 of
Carli's file) in a Hermes-3 run on his cells, from the saved flows through the lower face of each cell.

usage (from us_runs/): python t58_carli_cells/leg_flows.py <flat grid> <b2fgmtry> <run> [<run> ...]
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np
from scipy.spatial import cKDTree
import usdata
import solps

grid, geometry = sys.argv[1:3]
b2 = solps.read_b2(geometry)
gs, st = solps.load("tcvx21/solps_carli2026/calibration/Model_1", geometry)
nCi = 1440
for run in sys.argv[3:]:
    r = usdata.Run(run, grid); g = r.g; n = r.n
    dist, j = cKDTree(np.stack([gs["R"][:nCi], gs["Z"][:nCi]], 1)).query(np.stack([g["R"][:n], g["Z"][:n]], 1))
    reg = np.asarray(b2["cvReg"])[:nCi][j]
    tube = g["tube"][:n]
    i = np.arange(1, n)
    same = tube[i] == tube[i - 1]
    down = i[same & (reg[i - 1] == 2) & np.isin(reg[i], (3, 4))]      # leaving the scrape-off layer in +y
    up = i[same & np.isin(reg[i - 1], (3, 4)) & (reg[i] == 2)]        # entering it in +y
    print("%s: %d + %d faces between the scrape-off layer and regions 3, 4" % (run, len(down), len(up)))
    for name in ("efe_tot_ylow", "efe_cond_ylow", "efe_adv_ylow", "efd+_tot_ylow", "efd+_cond_ylow", "efd+_adv_ylow", "pfd+_tot_ylow"):
        if not r.has(name):
            continue
        a = r(name)[-1]
        v = r.d[name]
        units = v.getncattr("units") if "units" in v.ncattrs() else "?"
        tot = a[down].sum() - a[up].sum()
        print("   %-16s out of the scrape-off layer: %12.4e %s  (to the +y end %11.4e, to the -y end %11.4e)" % (name, tot, units, a[down].sum(), -a[up].sum()))
