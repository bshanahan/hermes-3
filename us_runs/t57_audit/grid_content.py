"""What the two grids hold: volume, plasma and neutral content, whole grid and below the X-point.

usage (from us_runs/):
    python t57_audit/grid_content.py <flat-cell run on the wall-conforming grid> <structured run> <flat recast of the structured grid>

The structured run is read with the cell volumes of the flat recast of its grid (same cells).
"""
import sys
from pathlib import Path

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import netCDF4
import numpy as np
import compare as c
import flatgrid

flat, spath, recast = sys.argv[1:4]
ZX = -0.43      # below the X-point (Z of the X-point of this equilibrium is about -0.43 m)


def structured(name, it=-1):
    files = sorted(Path(spath).glob("BOUT.dmp.*.nc"), key=lambda p: int(p.name.split(".")[2]))
    with netCDF4.Dataset(str(files[0])) as d:
        nx, ny = int(d["nx"][...]), int(d["ny"][...])
        mxg, myg = int(d["MXG"][...]), int(d["MYG"][...])
        nxpe = int(d["NXPE"][...])
    a = np.full((nx, ny), np.nan)
    for p in files:
        with netCDF4.Dataset(str(p)) as d:
            v = d[name]
            loc = np.asarray(v[it, :, :, 0])
            if "conversion" in v.ncattrs():
                loc = loc * v.getncattr("conversion")
            mxsub, mysub = int(d["MXSUB"][...]), int(d["MYSUB"][...])
            px, py = int(d["PE_XIND"][...]), int(d["PE_YIND"][...])
            xs = 0 if px == 0 else mxg
            xe = mxsub + 2 * mxg if px == nxpe - 1 else mxsub + mxg
            a[px * mxsub + xs:px * mxsub + xe, py * mysub:(py + 1) * mysub] = loc[xs:xe, myg:myg + mysub]
    return a


def report(label, vol, Z, ne, nn, te):
    div = Z < ZX
    print("== %s: %d cells" % (label, len(vol)))
    for name, m in (("whole grid", np.ones(len(vol), bool)), ("below the X-point", div)):
        v = vol[m].sum()
        print("   %-18s volume %.4f (grid units)  neutrals %.3e  plasma %.3e  mean neutral density %.3e m^-3  mean n_e %.3e m^-3  "
              "median T_e %.1f eV" % (name, v, (nn[m] * vol[m]).sum(), (ne[m] * vol[m]).sum(), (nn[m] * vol[m]).sum() / v,
                                      (ne[m] * vol[m]).sum() / v, np.median(te[m])))
    return vol[div].sum(), (nn[div] * vol[div]).sum()


d = c.load(flat)
r, n, g = d["r"], d["n"], d["g"]
a = report("wall-conforming grid, %s" % flat, np.asarray(g["vol"])[:n], np.asarray(g["Z"])[:n],
           r("Nd+")[-1][:n], r("Nd")[-1][:n], r("Te")[-1][:n])

gs = flatgrid.read(recast)
ns = int(gs["nreal"])
xi = np.asarray(gs["structured_x"]).astype(int)[:ns]
yj = np.asarray(gs["structured_y"]).astype(int)[:ns]
b = report("orthogonal grid, %s" % spath, np.asarray(gs["vol"])[:ns], np.asarray(gs["Z"])[:ns],
           structured("Nd+")[xi, yj], structured("Nd")[xi, yj], structured("Te")[xi, yj])
print("below the X-point: volume ratio (wall-conforming / orthogonal) %.2f, neutral content ratio %.2f, "
      "mean neutral density ratio (orthogonal / wall-conforming) %.2f" % (a[0] / b[0], a[1] / b[1], (b[1] / b[0]) / (a[1] / a[0])))
