"""Flows between the regions of Carli's grid in his own output (b2fplasmf face fluxes), to compare with
Hermes-3's terms at his state (state_terms.py).

usage (from us_runs/): python -I t58_carli_cells/his_region_flows.py <SOLPS run dir> <b2fgmtry>
"""
import sys
sys.path.insert(0, "tcvx21")
import numpy as np
import solps

run, geometry = sys.argv[1:3]
g = solps.read_b2(geometry); s = solps.read_b2(run + "/b2fplasmf")
nCi, nCg, nCv, nFc = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:4])
F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
fcCv = F(g["fcCv"], nFc, 2) - 1
reg = np.zeros(nCv, int); reg[:nCi] = np.asarray(g["cvReg"])[:nCi]
X = np.asarray(g["cvX"])[:nCv] if "cvX" in g else None
ns = s["na"].size // nCv
face_fields = sorted(k for k, v in s.items() if not isinstance(v, str) and v.size in (nFc * 2, nFc * 2 * ns) and k.startswith(("fh", "fn", "fc")))
print("face fields:", face_fields)
a, b = fcCv[:, 0], fcCv[:, 1]
inner = (a < nCi) & (b < nCi)
def flow(field, r_from, r_to, species=None):
    """net flow from the cells of region(s) r_from into those of r_to through their common faces"""
    v = s[field]
    v = F(v, nFc, 2, ns)[:, :, species].sum(1) if v.size == nFc * 2 * ns else F(v, nFc, 2).sum(1)
    fwd = inner & np.isin(reg[a], r_from) & np.isin(reg[b], r_to)
    bwd = inner & np.isin(reg[b], r_from) & np.isin(reg[a], r_to)
    return v[fwd].sum() - v[bwd].sum(), fwd.sum() + bwd.sum()
pairs = [("inside the separatrix -> scrape-off layer", [1], [2]), ("inside the separatrix -> regions 3, 4", [1], [3, 4]),
         ("scrape-off layer -> regions 3, 4", [2], [3, 4]), ("region 3 -> region 4", [3], [4])]
for name, r1, r2 in pairs:
    line = "%-44s" % name
    val, nf = flow("fna", r1, r2, 1); line += " faces %3d | ions %9.3e /s" % (nf, val)
    val, nf = flow("fna", r1, r2, 0); line += " | neutrals %10.3e /s" % val
    for k in ("fhe", "fhi", "fht"):
        if k in s:
            line += " | %s %7.2f kW" % (k, flow(k, r1, r2)[0] / 1e3)
    print(line)
for k in face_fields:
    if k.startswith("fh") and k not in ("fhe", "fhi", "fht"):
        print("  %-8s scrape-off layer -> regions 3, 4: %8.2f kW ; inside -> scrape-off layer: %8.2f kW" % (k, flow(k, [2], [3, 4])[0] / 1e3, flow(k, [1], [2])[0] / 1e3))
