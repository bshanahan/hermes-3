"""Copy a flat-cell grid file and scale its core particle source Nd+_src to a wanted total.

usage (from us_runs/): python t57_audit/scale_source.py <grid in> <grid out> <ions per second>
"""
import shutil
import sys

sys.path.insert(0, "../tools/unstructured")
import netCDF4
import numpy as np
import flatgrid

src, dst, total = sys.argv[1], sys.argv[2], float(sys.argv[3])
g = flatgrid.read(src)
n = g["nreal"]
shutil.copy(src, dst)
with netCDF4.Dataset(dst, "a") as f:
    v = f["Nd+_src"]
    a = np.asarray(v[:])
    logical = a[0, :][g["storage_index"][:n]]
    old = 2 * np.pi * float((logical * g["vol"][:n]).sum())
    v[:] = a * (total / old)
print("%s: source %.6e /s -> %.6e /s (factor %.4f) in %s" % (src, old, total, total / old, dst))
