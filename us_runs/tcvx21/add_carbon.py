"""Add trace carbon to restart files of a deuterium run, to start a carbon charge-state run
from a converged deuterium state.

usage: python tcvx21/add_carbon.py <directory with BOUT.restart.*.nc> [highest charge state, default 4]
Every carbon species starts at 1e13 m^-3 (1e-6 in the units of the run) and at rest; the
ions at the deuterium ion temperature, the atoms at 1 eV (0.02 of the 50 eV unit).
"""
import glob
import sys
import netCDF4

zmax = int(sys.argv[2]) if len(sys.argv) > 2 else 4
ions = ["c+"] + ["c+%d" % z for z in range(2, zmax + 1)]
for path in sorted(glob.glob(sys.argv[1] + "/BOUT.restart.*.nc")):
    with netCDF4.Dataset(path, "a") as d:
        ref = d["Pd+"]
        ti = d["Pd+"][:] / d["Nd+"][:]

        def put(name, values):
            v = d[name] if name in d.variables else d.createVariable(name, ref.dtype, ref.dimensions)
            for a in ref.ncattrs():
                v.setncattr(a, ref.getncattr(a))
            v[:] = values

        put("Nc", 1e-6 + 0*ti); put("Pc", 1e-6*0.02 + 0*ti); put("NVc", 0*ti)
        for s in ions:
            put("N" + s, 1e-6 + 0*ti); put("NV" + s, 0*ti); put("P" + s, 1e-6*ti)
    print(path, "carbon added")
