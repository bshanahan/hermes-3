"""Core boundary density from the upstream density measurements: edge Thomson scattering
(core dataset, between the core boundary and the separatrix) and the midplane reciprocating
probe, both mapped to the outboard midplane.

usage (from us_runs/): python tcvx21/upstream_density.py <n_core>=<run> [<n_core>=<run> ...]
chi^2 of every run against the measurements (per diagnostic and field direction), and the
core density that minimises it: the midplane density profile of a run is interpolated
linearly in n_core between the runs given.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
from scipy.io import loadmat
import compare as c

CORE = "tcvx21/data/1.experimental_data_reference_scenario_dataset_TCV_CORE.mat"
meas = loadmat(CORE, squeeze_me=True, struct_as_record=False)["dataset_TCV_CORE"]
r_core = c.rsep_of_psin(0.9)
sets = {}
for fld, field in (("Forw", "forward"), ("Rev", "reversed")):
    x = getattr(meas, fld).ne
    m = (x.r >= r_core) & (x.r <= 0)
    sets["Thomson", field] = (x.r[m], x.val[m], x.err[m])
    sets["probe", field] = c.exp_profile(field, "FHRP", "density")

runs = sorted((float(a.split("=")[0]), a.split("=")[1]) for a in sys.argv[1:])
nc = np.array([n for n, _ in runs])
prof = []
for n, run in runs:
    xs, vs = c.sim_profile(c.load_any(run), "FHRP", "density")
    o = np.argsort(xs)
    prof.append({k: np.interp(x, xs[o], vs[o]) for k, (x, v, e) in sets.items()})


def chi2(n, keys):
    j = int(np.clip(np.searchsorted(nc, n) - 1, 0, len(nc) - 2))
    w = (n - nc[j])/(nc[j + 1] - nc[j])
    return sum((((1 - w)*prof[j][k] + w*prof[j + 1][k] - sets[k][1])**2/sets[k][2]**2).sum() for k in keys)


npts = {k: len(v[0]) for k, v in sets.items()}
print("points:", {"%s %s" % k: v for k, v in npts.items()})
print("%-10s" % "n_core" + "".join("%18s" % ("%s %s" % k) for k in sets) + "%10s" % "all")
for n in nc:
    print("%-10.3g" % n + "".join("%18.1f" % chi2(n, [k]) for k in sets) + "%10.1f" % chi2(n, list(sets)))
grid = np.linspace(nc[0], nc[-1], 2001)
for name, keys in [("all upstream density data", list(sets)), ("forward field", [k for k in sets if k[1] == "forward"]),
                   ("reversed field", [k for k in sets if k[1] == "reversed"]),
                   ("Thomson only", [k for k in sets if k[0] == "Thomson"]), ("probe only", [k for k in sets if k[0] == "probe"])]:
    v = np.array([chi2(n, keys) for n in grid])
    k = v.argmin()
    ok = grid[v <= v[k] + 1.0]
    edge = " (at the end of the scan)" if k in (0, len(grid) - 1) else ""
    print("%-28s best n_core %.2fe18 (chi^2 %.1f for %d points; chi^2 + 1 from %.2f to %.2fe18)%s" % (
        name, grid[k]/1e18, v[k], sum(npts[q] for q in keys), ok.min()/1e18, ok.max()/1e18, edge))
