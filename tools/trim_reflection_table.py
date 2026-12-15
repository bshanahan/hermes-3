"""Reflection of ions and neutrals at a wall, averaged over the incident particles, from a TRIM file.

usage: python trim_reflection_table.py D_on_C.txt out.dat [--plot out.png]

Input: a surface-reflection file of the EIRENE TRIM database (for example D_on_C; 84 tables for
12 impact energies and 7 angles from the surface normal, each with the particle reflection
coefficient and quantiles of the reflected energy). This script reads the particle reflection
coefficient R_N(E, theta) and the mean reflected energy; the angular quantiles are not used.

Output: a table for Hermes-3 (species option reflection_table) of two numbers,
    R_N   fraction of the incident particles that come back as fast neutrals
    R_E   their energy per incident particle, divided by the temperature T
averaged over the particles that reach the wall, as functions of
    T     temperature of the incident species [eV]
    S     potential drop in the sheath over T (0 for neutrals and where the field does not
          cross the wall)
    M     flow speed along the wall over sqrt(2 T / m)
The incident particles are those of a Maxwellian with the flow M along the wall that move
towards the wall; the sheath adds S T to the energy of their motion along the normal and leaves
the motion along the wall unchanged. This is the average of the advanced fluid neutral model of
SOLPS-ITER (Horsten et al., Nucl. Fusion 57 (2017) 116043, section 3.4). The mean energy of an
incident particle is (2 + S + M^2) T.

Between its entries the TRIM file is read as EIRENE reads it: linear in the energy and in the
cosine of the angle, continued linearly outside the tabulated range, R_N kept between 0 and 1.
"""
import sys
import numpy as np

ENERGIES = 12
ANGLES = 7


def read_trim(path):
    """E [eV] (12), angle [deg] (7), R_N[E, angle], mean reflected energy / E [E, angle]"""
    rows = []
    with open(path, errors="replace") as f:
        for line in f:
            if line.lstrip().startswith("*"):
                continue
            try:
                rows.append([float(x) for x in line.split()])
            except ValueError:
                continue   # the title line
    rows = [r for r in rows if r]
    # A table starts with a line of 7 numbers or more (Z1 M1 Z2 M2 E0 angle R_N [R_E n]);
    # the next line holds the quantiles of the reflected energy
    heads = [i for i, r in enumerate(rows) if len(r) >= 7 and r[0] == round(r[0]) and 0 < r[0] < 100 and r[4] >= 1.0
             and len(rows[i + 1]) in (5, 7, 10, 12)]
    if len(heads) != ENERGIES * ANGLES:
        raise SystemExit("%s: %d tables found, expected %d" % (path, len(heads), ENERGIES * ANGLES))
    E = np.zeros((ENERGIES, ANGLES)); A = np.zeros_like(E); RN = np.zeros_like(E); EM = np.zeros_like(E)
    for k, i in enumerate(heads):
        ie, ia = divmod(k, ANGLES)
        head, quant = rows[i], rows[i + 1]
        E[ie, ia], A[ie, ia], RN[ie, ia] = head[4], head[5], head[6]
        nq = 5 if len(quant) in (5, 7) else 10      # newer files append the minimum and maximum
        EM[ie, ia] = np.mean(quant[:nq]) / head[4]
    assert np.all(E == E[:, :1]) and np.all(A == A[:1]), "the tables are not ordered energy by angle"
    assert np.all(np.diff(E[:, 0]) > 0) and np.all(np.diff(A[0]) > 0)
    return E[:, 0], A[0], RN, EM


class Surface:
    """R_N(E, theta) and R_E(E, theta) = reflected energy / incident energy, interpolated as in EIRENE"""

    def __init__(self, path):
        self.E, self.angle, self.RN, self.EM = read_trim(path)
        self.cos = np.cos(np.radians(self.angle))[::-1]       # increasing
        self.RN_c = self.RN[:, ::-1]
        self.RE_c = (self.RN * self.EM)[:, ::-1]

    def _interp(self, table, E, cos):
        E = np.asarray(E, float); cos = np.asarray(cos, float)
        i = np.clip(np.searchsorted(self.E, E) - 1, 0, len(self.E) - 2)
        j = np.clip(np.searchsorted(self.cos, cos) - 1, 0, len(self.cos) - 2)
        u = (E - self.E[i]) / (self.E[i + 1] - self.E[i])          # < 0 or > 1 outside: linear continuation
        w = (cos - self.cos[j]) / (self.cos[j + 1] - self.cos[j])
        return ((1 - u) * (1 - w) * table[i, j] + u * (1 - w) * table[i + 1, j]
                + (1 - u) * w * table[i, j + 1] + u * w * table[i + 1, j + 1])

    def rn(self, E, cos):
        return np.clip(self._interp(self.RN_c, E, cos), 0.0, 1.0)

    def re(self, E, cos):
        """reflected energy per incident particle / incident energy; never more than R_N"""
        return np.clip(self._interp(self.RE_c, E, cos), 0.0, self.rn(E, cos))


def averages(surface, T, S, M, n=32, nt=16):
    """(R_N, R_E / T, mean incident energy / T) for temperature T [eV], sheath drop S T and flow M"""
    # Velocities at the sheath edge in units of sqrt(2 T / m): normal x > 0 with the flux weight
    # x exp(-x^2) dx = exp(-s) ds / 2 (s = x^2), tangential (y, z) Gaussian, y shifted by M
    s, ws = np.polynomial.laguerre.laggauss(n)
    h, wh = np.polynomial.hermite.hermgauss(nt)
    wh = wh / np.sqrt(np.pi)
    en = s[:, None, None] + S                       # energy of the normal motion at the wall / T
    et = (h[None, :, None] + M) ** 2 + h[None, None, :] ** 2
    w = ws[:, None, None] * wh[None, :, None] * wh[None, None, :]
    e = en + et
    cos = np.sqrt(en / e)
    E = e * T
    rn = (w * surface.rn(E, cos)).sum()
    re = (w * surface.re(E, cos) * e).sum()
    return rn, re, (w * e).sum()


T_GRID = np.logspace(-1, 3, 41)                     # 0.1 eV to 1 keV, 10 per decade
S_GRID = np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0])
M_GRID = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0])


def build(path):
    surface = Surface(path)
    rn = np.zeros((len(T_GRID), len(S_GRID), len(M_GRID))); re = np.zeros_like(rn)
    worst = 0.0
    for i, T in enumerate(T_GRID):
        for j, S in enumerate(S_GRID):
            for k, M in enumerate(M_GRID):
                rn[i, j, k], re[i, j, k], e = averages(surface, T, S, M)
                worst = max(worst, abs(e / (2 + S + M * M) - 1))
    print("mean incident energy against (2 + S + M^2) T: largest relative difference %.1e" % worst)
    return surface, rn, re


def write(path, source, rn, re):
    with open(path, "w") as f:
        f.write("# Reflection averaged over the incident particles, from %s (tools/trim_reflection_table.py)\n" % source)
        f.write("# R_N: fast-reflected fraction; R_E: their energy per incident particle / T. Axes: T [eV], S = sheath drop / T, M\n")
        f.write("%d %d %d\n" % rn.shape)
        for axis in (T_GRID, S_GRID, M_GRID):
            f.write(" ".join("%.8e" % v for v in axis) + "\n")
        for table in (rn, re):
            for i in range(rn.shape[0]):
                for j in range(rn.shape[1]):
                    f.write(" ".join("%.8e" % v for v in table[i, j]) + "\n")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    src, out = args[:2]
    surface, rn, re = build(src)
    write(out, src.split("/")[-1], rn, re)
    print("wrote %s: %d x %d x %d" % ((out,) + rn.shape))
    print("\n   T [eV]   neutrals (S = 0, M = 0)          ions, S = 3, M = 1")
    print("            fast   energy kept by each      fast   energy kept by each")
    for T in (1, 3, 5, 10, 20, 30, 50, 100):
        a = averages(surface, T, 0.0, 0.0); b = averages(surface, T, 3.0, 1.0)
        print("  %6.1f   %6.3f   %6.3f                %6.3f   %6.3f" % (T, a[0], a[1] / a[2] / max(a[0], 1e-30), b[0], b[1] / b[2] / max(b[0], 1e-30)))
