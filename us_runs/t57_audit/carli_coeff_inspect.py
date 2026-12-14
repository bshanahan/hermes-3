"""Per-cell cross-field coefficients in the output of Carli's SOLPS-ITER runs (dna0, hce0, hci0 of
b2fplasmf), printed at the outboard midplane against the six-point profile of b2.transport.inputfile,
and their variation along flux surfaces against the magnetic field strength.

usage (from us_runs/): python -I t57_audit/carli_coeff_inspect.py <run dir> <b2fgmtry>
"""
import re
import sys

import numpy as np

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import compare as c
import solps

run, geometry = sys.argv[1:3]
g = solps.read_b2(geometry)
print("geometry fields:", " ".join("%s[%d]" % (k, np.size(v)) for k, v in g.items() if not isinstance(v, str)))
geo, st = solps.load(run, geometry)
nCi, nCv = geo["nCi"], geo["nCv"]
R, Z = geo["R"], geo["Z"]
psin = c.psin_RZ(R, Z)
x = c.rsep_of_psin(psin)
D, he, hi = st["dna0"][:, 1], st["hce0"], st["hci0"]
print("cells: %d interior, %d with guards; D %.3g..%.3g, chi_e %.3g..%.3g, chi_i %.3g..%.3g (interior)"
      % (nCi, nCv, D[:nCi].min(), D[:nCi].max(), he[:nCi].min(), he[:nCi].max(), hi[:nCi].min(), hi[:nCi].max()))
polys = solps.cell_polygons(geo)
omp = np.array([k for k, p in enumerate(polys) if p[:, 1].min() <= 0.0 < p[:, 1].max() and R[k] > c.q["rmagx"]])
omp = omp[np.argsort(x[omp])]
# the input profile
prof = {}
try:
    txt = open(run + "/b2.transport.inputfile", errors="replace").read()
    for m in re.finditer(r"tdata\(\s*(\d)\s*,\s*(\d+)\s*,\s*(\d+)\s*,\s*(\d+)\s*\)\s*=\s*([-+0-9.eEdD]+)", txt):
        a, j, i, isp, v = int(m[1]), int(m[2]), int(m[3]), int(m[4]), float(m[5].replace("D", "e").replace("d", "e"))
        prof.setdefault((i, isp), {}).setdefault(j, [None, None])[a - 1] = v
except FileNotFoundError:
    pass
tab = {}
for (i, isp), d in sorted(prof.items()):
    pts = np.array([d[j] for j in sorted(d)])
    tab[i] = pts
    print("input profile index %d species %d: %d points, r [cm] %s" % (i, isp, len(pts), np.round(100*pts[:, 0], 2)))
    print("     values %s" % np.array2string(pts[:, 1], precision=3, max_line_width=200))
print("\noutboard midplane cells (Z = 0):")
print("   R [m]   r [cm]      D      chi_e    chi_i  | input profile at r (indices 1, 4, 3), ratio cell/input")
for k in omp:
    line = "  %.4f  %6.2f  %7.3f %8.3f %8.3f |" % (R[k], x[k], D[k], he[k], hi[k])
    for idx, val in ((1, D[k]), (4, he[k]), (3, hi[k])):
        if idx in tab:
            p = np.interp(x[k]/100, tab[idx][:, 0], tab[idx][:, 1])
            line += " %7.3f (%.3f)" % (p, val/p)
    print(line)
# variation along flux surfaces: cells grouped by psin (rounded)
key = np.round(psin[:nCi], 4)
print("\nvariation along flux surfaces (D): psin, cells, r [cm], D min..max, R of min, R of max, ln(Dmax/Dmin)/ln(Rmax/Rmin)")
for p in np.unique(key)[::3]:
    m = np.flatnonzero(key == p)
    if len(m) < 8:
        continue
    lo, hi_ = m[np.argmin(D[m])], m[np.argmax(D[m])]
    expo = np.log(D[hi_]/D[lo])/np.log(R[hi_]/R[lo]) if D[hi_] > D[lo] and R[hi_] != R[lo] else 0.0
    print("  %.4f %3d %6.2f  %.4f..%.4f  R %.3f -> %.3f  exponent %.3f" % (p, len(m), c.rsep_of_psin(p), D[lo], D[hi_], R[lo], R[hi_], expo))
