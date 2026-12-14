"""The dissipation term of the electron pressure flux at the REGULAR faces, split into a temperature part and a
density part, and binned by the distance from the end of the flux tube (reference run with own wave speeds).

usage (from us_runs/): python t57_audit/lax_split.py <run dir> [grid file with us_face_psi]

At a face, with the two reconstructed states:  P_L - P_R = n (T_L - T_R) + T (n_L - n_R)   (n, T: means of the two)
   energy flow of the dissipation term  5/2 * 1/2 * a_e (P_L - P_R)          a_e: wave speed of the electron pressure equation
   temperature part                     5/2 * 1/2 * a_e n (T_L - T_R)
   density part                         5/2 * 1/2 * a_e T (n_L - n_R)
   of the density part, not matched by the dissipation of the density equation (wave speed a_n):
                                        5/2 * 1/2 * (a_e - a_n) T (n_L - n_R)   "mismatch": heat moved without particles
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run = sys.argv[1]
grid = sys.argv[2] if len(sys.argv) > 2 else "grids/tcvx21_goat_drifts_geom.grd.nc"
r = usdata.Run(run, grid)
g, n = r.g, r.n
Cs0, Tnorm = (float(r.d[k][...]) for k in ("Cs0", "Tnorm"))
get = lambda name: r(name, True)[-1]   # noqa: E731
N, Te, Ti, Pe, Ve, Vi = (get(k) for k in ("Nd+", "Te", "Td+", "Pe", "Ve", "Vd+"))
qe = 1.602176634e-19
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
sL, sR = g["face_side_L"], g["face_side_R"]
fb = g["face_flux"] / g["face_B"]
ae = Cs0 * np.sqrt(np.maximum(Te, 0.0) * 1836 / Tnorm)
ai = Cs0 * np.sqrt(np.maximum(Ti, 0.0) / (2.0 * Tnorm))
ghosts = usops.tube_ghosts(g)


def states(f):
    fm, fp = usops.reconstruct(g, f, ghosts)
    return usops._edge(sL, f[L], fm[L], fp[L]), usops._edge(sR, f[R], fm[R], fp[R])


pL, pR = states(Pe)
nL, nR = states(N)
TL, TR = pL / np.maximum(nL, 1e-300), pR / np.maximum(nR, 1e-300)
nbar, Tbar = 0.5 * (nL + nR), 0.5 * (TL + TR)
amax_e = np.maximum(np.maximum(ae[L], ae[R]), np.maximum(np.abs(Ve[L]), np.abs(Ve[R])))
amax_n = np.maximum(np.maximum(ai[L], ai[R]), np.maximum(np.abs(Vi[L]), np.abs(Vi[R])))
q = usops.par_geometry(g)
irregular = q["par_irregular"] > 0
tube = g["tube"]
inner = kind == 0
regular = inner & (tube[L] == tube[R]) & ~irregular[L] & ~irregular[R] & (fb != 0)
unit = 2.5 * 0.5 * np.abs(fb) * 2 * np.pi * 1e-3      # to kW (pressure in Pa)
total = unit * amax_e * (pL - pR)
tpart = unit * amax_e * nbar * (TL - TR)
npart = unit * amax_e * Tbar * (nL - nR)
mism = unit * (amax_e - amax_n) * Tbar * (nL - nR)

# cells from the nearer end of the flux tube (closed tubes: none)
ncell = len(g["vol"])
big = 10**6


def from_end(link):
    d = np.where(link[:ncell] < 0, 0, big)
    for _ in range(600):
        nxt = np.where(link < 0, 0, d[np.maximum(link, 0)] + 1)
        new = np.minimum(d, nxt)
        if np.array_equal(new, d):
            break
        d = new
    return d


dist = np.minimum(from_end(g["prev"]), from_end(g["next"]))
dist[n:] = big
fd = np.minimum(dist[L], dist[R])
print("%s: %d regular faces between tube neighbours (of %d interior faces)" % (run, regular.sum(), inner.sum()))
print("   electron heating 62 kW; sum of |energy flow| over the faces [kW]")
print("   %-34s %6s %9s %12s %10s %10s   %s" % ("faces", "number", "total", "temperature", "density", "mismatch", "median |n_L - n_R| / n"))
bins = (("touching the last cell of a tube", (fd == 0)), ("one cell further", fd == 1), ("two cells further", fd == 2), ("3 to 5 cells from the end", (fd >= 3) & (fd <= 5)),
        ("6 to 10", (fd >= 6) & (fd <= 10)), ("more than 10, open field lines", (fd > 10) & (fd < big)), ("closed field lines", fd >= big), ("all", fd >= 0))
for label, m in bins:
    m = m & regular
    print("   %-34s %6d %9.1f %12.1f %10.1f %10.1f   %.4f" % (label, m.sum(), np.abs(total[m]).sum(), np.abs(tpart[m]).sum(), np.abs(npart[m]).sum(), np.abs(mism[m]).sum(),
          np.median((np.abs(nL - nR) / np.maximum(nbar, 1e-300))[m]) if m.any() else 0.0))
# heat that the mismatch moves into or out of each cell
src = np.zeros(ncell)
flow = np.where(regular, mism, 0.0)
np.add.at(src, L, -flow)
np.add.at(src, R, flow)
print("   net heat that the mismatch part puts into cells [kW] (positive: heats):")
for label, m in (("last cell of a tube", dist == 0), ("second", dist == 1), ("third", dist == 2), ("4th to 6th", (dist >= 3) & (dist <= 5)), ("further, open field lines", (dist > 5) & (dist < big)), ("closed field lines", dist >= big)):
    m = m[:n] if len(m) > n else m
    s = src[:n][m[:n]]
    print("      %-28s %5d cells  net %+7.2f kW   heating %6.2f kW   cooling %6.2f kW" % (label, m[:n].sum(), s.sum(), s[s > 0].sum(), -s[s < 0].sum()))
