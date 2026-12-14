"""Density and temperatures on the core boundary of a structured-grid TCV-X21 run.

usage (from us_runs/): python tcvx21/struct_core.py <run dir> <grid file> [--value]
Flux-surface means (volume weighted) of the two innermost cell layers, extrapolated
linearly to the boundary. --value prints only the boundary density [m^-3].
"""
import glob
import sys

import netCDF4
import numpy as np

run, gridfile = sys.argv[1], sys.argv[2]
files = sorted(glob.glob(run + "/BOUT.dmp.*.nc"), key=lambda f: int(f.split(".")[-2]))
with netCDF4.Dataset(gridfile) as gf:
    j1, j2 = int(gf["jyseps1_1"][...]), int(gf["jyseps2_2"][...])
out = {}
w = []
for name in ("Nd+", "Te", "Td+", "J", "dy"):
    parts = []
    for f in files:
        with netCDF4.Dataset(f) as d:
            v = d[name]
            myg, mxg = int(d["MYG"][...]), int(d["MXG"][...])
            a = np.asarray(v[-1] if v.ndim == 4 else v[:])
            a = a[..., 0] if a.ndim == 3 else a
            parts.append(a[:, myg:-myg] * (v.getncattr("conversion") if "conversion" in v.ncattrs() else 1.0))
    out[name] = np.concatenate(parts, 1)
core = slice(j1 + 1, j2 + 1)
wgt = (out["J"] * out["dy"])[:, core]
mean = lambda a, ix: float((a[ix, core] * wgt[ix]).sum() / wgt[ix].sum())
vals = {k: (mean(out[k], mxg), mean(out[k], mxg + 1)) for k in ("Nd+", "Te", "Td+")}
bnd = {k: 1.5 * v[0] - 0.5 * v[1] for k, v in vals.items()}
if "--value" in sys.argv:
    print("%.6e" % bnd["Nd+"])
else:
    print("%s: core boundary n %.3e m^-3 (first layer %.3e), Te %.1f eV, Ti %.1f eV" % (run, bnd["Nd+"], vals["Nd+"][0], bnd["Te"], bnd["Td+"]))
