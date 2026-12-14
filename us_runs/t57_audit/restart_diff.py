"""How far apart are the restart files of two runs? For each evolving variable: the largest absolute difference
relative to the largest value of the field, and the largest relative difference in cells with Nd+ above 1e17 m^-3
(8 ranks; the plain largest relative difference is dominated by near-empty cells and values that cross zero).

usage: python t57_audit/restart_diff.py <run a> <run b>"""
import sys
import netCDF4
import numpy as np

a, b = sys.argv[1:3]
out = {}
for i in range(8):
    with netCDF4.Dataset("%s/BOUT.restart.%d.nc" % (a, i)) as A, netCDF4.Dataset("%s/BOUT.restart.%d.nc" % (b, i)) as B:
        nd = np.asarray(B["Nd+"][...]) * float(np.asarray(B["Nnorm"][...])) if "Nnorm" in B.variables else np.asarray(B["Nd+"][...])
        dense = nd > (1e17 if "Nnorm" in B.variables else 1e17 / 1e20)
        for k in ("Nd+", "Pd+", "Pe", "NVd+", "Nd", "Pd", "NVd", "phi"):
            if k not in A.variables:
                continue
            x, y = np.asarray(A[k][...]), np.asarray(B[k][...])
            o = out.setdefault(k, [0.0, 0.0, 0.0])
            o[0] = max(o[0], float(np.abs(x - y).max())); o[1] = max(o[1], float(np.abs(y).max()))
            if dense.any():
                o[2] = max(o[2], float((np.abs(x - y)[dense] / (np.abs(y)[dense] + 1e-300)).max()))
print("%s against %s" % (a, b))
for k, (d, m, r) in out.items():
    print("  %-5s largest difference / largest value %.1e   largest relative difference where Nd+ > 1e17: %.1e" % (k, d / m, r))
