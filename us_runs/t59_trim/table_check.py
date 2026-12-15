"""Checks of tools/trim_reflection_table.py: the TRIM file as read, against the plain R_N table of the B2.5
repository (dc.rn), the quadrature against a finer one, and other wall materials for contrast."""
import sys
sys.path.insert(0, "../tools")
import numpy as np
import trim_reflection_table as t
T = "/mnt/transfer-disk/hermes-3-unstructured/trim_data/"
s = t.Surface(T + "D_on_C.txt")
print("energies", s.E, "angles", s.angle)
print("R_N at normal incidence:", s.RN[:, 0])
print("mean reflected energy / E0 at normal incidence:", np.round(s.EM[:, 0], 3))
print("R_N at 10 eV by angle:", s.RN[3], " at 100 eV:", s.RN[6])
rows = [l.split() for l in open(T + "dc.rn") if l.strip() and l.split()[0].isdigit()]
ang = np.array([0, 15, 30, 45, 55, 65, 75, 80, 85.0])
worst = 0
for r in rows:
    E = float(r[0]); vals = np.array([float(x) for x in r[1:]])
    if vals.size != ang.size:
        print("  dc.rn row for %g eV has %d values: skipped" % (E, vals.size)); continue
    mine = s.rn(E, np.cos(np.radians(ang)))
    if E in (10, 100, 1000):
        print("  %5.0f eV: dc.rn %s\n            TRIM file, interpolated as here %s" % (E, np.round(vals, 3), np.round(mine, 3)))
    worst = max(worst, np.abs(mine - vals)[[0, 2, 3]].max())
print("largest difference from dc.rn at 0, 30, 45 degrees (angles both tables hold): %.3f" % worst)
worst = 0
for Tn, S, M in ((1, 0, 0), (5, 0, 0), (20, 3, 1), (50, 3, 1.5), (3, 6, 0.5), (200, 0, 0)):
    a = t.averages(s, Tn, S, M); b = t.averages(s, Tn, S, M, n=96, nt=48)
    worst = max(worst, abs(a[0] - b[0]), abs(a[1] - b[1]) / max(b[1], 1e-30))
print("quadrature 32 x 16 x 16 against 96 x 48 x 48: largest difference in R_N %.1e (absolute) or R_E (relative)" % worst)
for name in ("D_on_C.txt", "D_on_C_1.00.txt", "D_on_Mo.txt", "D_on_W.txt"):
    q = t.Surface(T + name)
    a = t.averages(q, 5.0, 0.0, 0.0); b = t.averages(q, 20.0, 3.0, 1.0)
    print("%-16s neutrals at 5 eV: fast %.3f, energy kept by each %.3f | ions at 20 eV, S = 3, M = 1: fast %.3f, energy kept %.3f" % (name, a[0], a[1]/a[2]/a[0], b[0], b[1]/b[2]/b[0]))
# Against the table of the SOLPS-ITER advanced fluid neutral model (dc.fnn.coarse of the public B2.5
# repository), as read by the search agent of 15 Dec at M = 0.05: (T, fast fraction and energy kept by each
# fast neutral for neutrals with S = 0, the same for ions with S = 3)
AFN = [(3, 0.51, 0.66, 0.42, 0.47), (5, 0.57, 0.62, 0.39, 0.44), (10, 0.56, 0.58, 0.31, 0.42), (20, 0.51, 0.54, 0.25, 0.41),
       (30, 0.48, 0.53, 0.24, 0.39), (50, 0.43, 0.51, 0.19, 0.39), (100, 0.37, 0.48, 0.16, 0.36)]
print("\nagainst the SOLPS-ITER table (M = 0.05):   T   neutrals: fast (here / SOLPS), energy kept (here / SOLPS)   ions S = 3: the same")
for Tn, nf, ne, jf, je in AFN:
    a = t.averages(s, Tn, 0.0, 0.05); b = t.averages(s, Tn, 3.0, 0.05)
    print("  %5.0f   %.3f / %.2f   %.3f / %.2f      %.3f / %.2f   %.3f / %.2f" % (Tn, a[0], nf, a[1]/a[2]/a[0], ne, b[0], jf, b[1]/b[2]/b[0], je))
