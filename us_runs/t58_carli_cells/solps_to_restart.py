"""Write Carli's SOLPS-ITER solution into the restart files of a Hermes-3 run on the same cells.

usage (from us_runs/): python t58_carli_cells/solps_to_restart.py <Hermes-3 run dir with restart + dump files> <flat grid> <SOLPS run dir> <b2fgmtry>

Real cells take his n_e, T_e, T_i, parallel ion and neutral velocity, neutral density (neutral temperature =
T_i as in his model) and potential; ghost cells are left as they are (the boundary conditions set them).
The sign of the parallel velocity and of the potential is taken from the existing Hermes-3 state.
"""
import glob
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import netCDF4
import numpy as np
from scipy.spatial import cKDTree
import flatgrid
import solps

EV, MP = solps.EV, solps.MP
run, grid, srun, geometry = sys.argv[1:5]
g = flatgrid.read(grid); n = g["nreal"]
geo, st = solps.load(srun, geometry)
s = solps.read_b2(srun + "/b2fplasmf")
nCi, nCv = geo["nCi"], geo["nCv"]
dist, j = cKDTree(np.stack([geo["R"][:nCi], geo["Z"][:nCi]], 1)).query(np.stack([g["R"][:n], g["Z"][:n]], 1))
assert np.unique(j).size == nCi and dist.max() < 0.01
F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
ns = s["na"].size // nCv
ua = F(s["ua"], nCv, ns)
with netCDF4.Dataset(sorted(glob.glob(run + "/BOUT.dmp.*.nc"))[0]) as dm:
    Nnorm, Tnorm, Cs0 = (float(dm[k][...]) for k in ("Nnorm", "Tnorm", "Cs0"))
AA = 2.0
ne, te, ti, nn = st["ne"][j], st["te"][j], st["ti"][j], st["na"][j, 0]
vi, vn, po = ua[j, 1], ua[j, 0], s["po"][j]

files = sorted(glob.glob(run + "/BOUT.restart.*.nc"), key=lambda f: int(f.split(".")[-2]))
nlocal = g["nstorage"] // len(files)
logical_of_storage = -np.ones(g["nstorage"], int)
logical_of_storage[g["storage_index"]] = np.arange(len(g["storage_index"]))

def read(name):
    parts = []
    for path in files:
        with netCDF4.Dataset(path) as f:
            myg = int(f["MYG"][...])
            parts.append(np.asarray(f[name][0, :, 0])[myg:myg + nlocal])
    return np.concatenate(parts)[g["storage_index"]]

old = {k: read(k) for k in ("Nd+", "NVd+", "phi", "Pe")}
v_old = old["NVd+"][:n] / (AA * old["Nd+"][:n]) * Cs0
big = np.abs(vi) > 0.3 * np.abs(vi).max()
sign_v = np.sign(np.sum(np.sign(v_old[big] * vi[big])))
print("parallel velocity: his and the Hermes-3 state have the same sign in %.1f %% of the fast cells -> factor %+d" % (100 * np.mean(v_old[big] * vi[big] > 0), sign_v))
phi_old = old["phi"][:n] * Tnorm
cc = np.corrcoef(phi_old, po)[0, 1]
print("potential: correlation of his with the Hermes-3 state %.3f; medians %.1f V (his) and %.1f V; his - ours: median %.1f V" % (cc, np.median(po), np.median(phi_old), np.median(po - phi_old)))
assert sign_v != 0 and cc > 0.5

new = {
    "Nd+": ne / Nnorm, "Pe": ne * te / (Nnorm * Tnorm), "Pd+": ne * ti / (Nnorm * Tnorm),
    "NVd+": AA * ne * sign_v * vi / (Nnorm * Cs0),
    "Nd": nn / Nnorm, "Pd": nn * ti / (Nnorm * Tnorm), "NVd": AA * nn * sign_v * vn / (Nnorm * Cs0),
    "phi": po / Tnorm,
}
for rank, path in enumerate(files):
    with netCDF4.Dataset(path, "a") as f:
        myg = int(f["MYG"][...])
        logical = logical_of_storage[rank * nlocal:(rank + 1) * nlocal]
        real = (logical >= 0) & (logical < n)
        for name, values in new.items():
            v = f[name]
            a = np.asarray(v[0, :, 0])
            block = a[myg:myg + nlocal]
            block[real] = values[logical[real]]
            a[myg:myg + nlocal] = block
            v[0, :, 0] = a
print("wrote", ", ".join(new), "into", len(files), "restart files of", run)
