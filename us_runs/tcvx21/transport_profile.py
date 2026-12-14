"""Radially varying anomalous diffusivities for a TCV-X21 run on a flat (GOAT) grid.

usage (from us_runs/):
    python tcvx21/transport_profile.py <grid in> <grid out> D=<core>,<sol> chi_e=<core>,<sol> chi_i=<core>,<sol>
        [centre=<psiN, default 1.0>] [width=<psiN, default 0.01>]

Writes a copy of the grid file with per-cell D_d+, D_e, chi_d+, chi_e [m^2/s], which
Hermes-3 (anomalous_diffusion) reads when anomalous_D / anomalous_chi are NOT set in the
input. Each coefficient is
    X(psiN) = X_core + (X_sol - X_core) * (1 + tanh((psiN - centre)/width))/2
on closed flux tubes, and X_sol on open ones (scrape-off layer and private flux region).
A single value (D=0.2) gives a uniform coefficient.
"""
import shutil
import sys

import netCDF4
import numpy as np

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import flatgrid
import compare as c


def main(grid_in, grid_out, coef, centre=1.0, width=0.01):
    g = flatgrid.read(grid_in)
    n, ntot = g["nreal"], g["nreal"] + g["nghost"]
    psin = 1 + g["psi"][:ntot]*2*np.pi/c.q["simagx"]
    tube = g["tube"][:n]
    closed_tube = np.array([(g["prev"][:n][tube == t] >= 0).all() and (g["next"][:n][tube == t] >= 0).all()
                            for t in range(tube.max() + 1)])
    closed = np.zeros(ntot, bool)
    closed[:n] = closed_tube[tube]
    bnd = g["face_R"] >= n                       # boundary faces: the ghost takes its cell's region
    closed[g["face_R"][bnd]] = closed[g["face_L"][bnd]]
    shape = 0.5*(1 + np.tanh((psin - centre)/width))
    shutil.copyfile(grid_in, grid_out)
    s_of_l = g["storage_index"]
    names = {"D": ("D_d+", "D_e"), "chi_e": ("chi_e",), "chi_i": ("chi_d+",)}
    with netCDF4.Dataset(grid_out, "a") as d:
        N = len(d.dimensions["y"])
        for key, (core, sol) in coef.items():
            val = np.where(closed, core + (sol - core)*shape, sol)
            a = np.full(N, sol)
            a[s_of_l[:ntot]] = val
            for name in names[key]:
                v = d.variables[name] if name in d.variables else d.createVariable(name, "f8", ("x", "y"))
                v[0, :] = a
                v.units = "m^2/s"
            print("%-6s core %.3g, scrape-off layer %.3g m^2/s (cells: min %.3g, max %.3g)" % (key, core, sol, val[:n].min(), val[:n].max()))
        d.setncattr("transport_profile", "transport_profile.py: %s, centre psiN %.3f, width %.3f"
                    % (", ".join("%s %g/%g" % (k, *v) for k, v in coef.items()), centre, width))
    print("wrote", grid_out, "(step at psiN %.3f = %.1f mm from the separatrix at the midplane, width %.3f = %.1f mm)"
          % (centre, 10*c.rsep_of_psin(centre), width, 10*(c.rsep_of_psin(1 + width) - c.rsep_of_psin(1.0))))


if __name__ == "__main__":
    kw = dict(a.split("=") for a in sys.argv[3:])
    coef = {}
    for k in ("D", "chi_e", "chi_i"):
        v = [float(x) for x in kw[k].split(",")]
        coef[k] = (v[0], v[-1])
    main(sys.argv[1], sys.argv[2], coef, float(kw.get("centre", 1.0)), float(kw.get("width", 0.01)))
