"""Are the restart files of two runs the same, array by array? (cmp fails on the run identifiers they hold.)

usage: python t57_audit/restart_same.py <run a> <run b> [<run a> <run b> ...]     (8 ranks)"""
import sys
import netCDF4
import numpy as np


def compare(a, b, nproc=8):
    same, diff, big = 0, set(), 0.0
    for i in range(nproc):
        with netCDF4.Dataset("%s/BOUT.restart.%d.nc" % (a, i)) as A, netCDF4.Dataset("%s/BOUT.restart.%d.nc" % (b, i)) as B:
            for k, v in A.variables.items():
                if v.dtype is str or np.dtype(v.dtype).kind not in "fiu" or k not in B.variables:
                    continue
                x, y = np.asarray(v[...]), np.asarray(B.variables[k][...])
                if x.shape == y.shape and np.array_equal(x, y, equal_nan=True):
                    same += 1
                else:
                    diff.add(k)
                    if x.shape == y.shape and x.dtype.kind == "f":
                        big = max(big, float(np.nanmax(np.abs(x - y) / (np.abs(y) + 1e-300))))
    return same, sorted(diff), big


for a, b in zip(sys.argv[1::2], sys.argv[2::2]):
    s, d, big = compare(a, b)
    print("%s against %s: %d numeric arrays identical; different: %s%s" % (a, b, s, d if d else "none", " (largest relative difference %.1e)" % big if d else ""))
