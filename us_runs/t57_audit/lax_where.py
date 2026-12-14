"""Where does the wave speed of the advection flux act? (flat-cell runs, last output)

usage (from us_runs/): python t57_audit/lax_where.py <run dir> [grid file]

On the state of a run, the electron pressure advection -5/3 Div_par(P_e V_e) is evaluated twice with the numpy
reference: with the electron thermal speed in the Lax flux (what the inputs without the sound_speed component
use) and with the ion thermal speed (what the density equation uses). The difference is the power density that the
choice of wave speed moves [W/m^3]. It is summed over classes of cells and compared with the electron heating.
The same for the ion equations evaluated with the electron speed.
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

arg = lambda i, default: sys.argv[i] if len(sys.argv) > i and sys.argv[i] else default   # noqa: E731
run = sys.argv[1]
grid = arg(2, "grids/tcvx21_goat_drifts.grd.nc")
r = usdata.Run(run, grid)
g, n = r.g, r.n
qe = 1.602176634e-19
Cs0, Tnorm, Nnorm, Om = (float(r.d[k][...]) for k in ("Cs0", "Tnorm", "Nnorm", "Omega_ci"))
get = lambda name: r(name, True)[-1]          # noqa: E731
vol = g["vol"][:n] * 2 * np.pi                # m^3 (per radian in the grid)
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]

N, Te, Ti, Pe, Pi, Ve, Vi = (get(k) for k in ("Nd+", "Te", "Td+", "Pe", "Pd+", "Ve", "Vd+"))
a_e = Cs0 * np.sqrt(np.maximum(Te, 0.0) * 1836 / Tnorm)
a_i = Cs0 * np.sqrt(np.maximum(Ti, 0.0) / (Tnorm * 2.0))

# classes of cells
nv = (np.asarray(g["cell_vertices"]) >= 0).sum(1)[:n] if "cell_vertices" in g else None
tri = nv == 3
nb_tri = np.zeros(n, bool)                    # quadrilaterals with a triangle as tube neighbour
for a, b in ((L, R), (R, L)):
    ok = (kind == 0) & (a < n) & (b < n)
    nb_tri[a[ok]] |= tri[b[ok]]
nb_tri &= ~tri
wallc = np.zeros(n, bool); wallc[L[kind == 2]] = True
ghost_prev, ghost_next = usops.tube_ghosts(g)
target = ((ghost_prev[:n] >= 0) | (ghost_next[:n] >= 0)) & wallc   # tube ends at a wall
near_target = target.copy()
for _ in range(3):                            # the three cells next to a target along the tube
    for nb in (g["prev"][:n], g["next"][:n]):
        ok = nb >= 0
        grow = np.zeros(n, bool); grow[ok] = near_target[nb[ok]]
        near_target |= grow
dense = N[:n] > 1e17
classes = (("all cells", np.ones(n, bool)), ("triangles", tri), ("quadrilaterals next to a triangle", nb_tri),
           ("within 3 cells of a target, no triangle", near_target & ~tri & ~nb_tri),
           ("the rest", ~(tri | nb_tri | near_target)),
           ("density below 1e17", ~dense))

heat = r.volume_integral(get("Pe_src")) * 1.5 if r.has("Pe_src") else float("nan")
print("%s: %d cells, %d triangles, %d quadrilaterals next to one, %d within 3 cells of a target; electron heating %.1f kW"
      % (run, n, tri.sum(), nb_tri.sum(), near_target.sum(), 1e-3 * heat))


def table(label, d):
    """d: power density moved [W/m^3]"""
    print(label)
    for name, m in classes:
        p = d[:n] * vol
        print("   %-42s %5d cells  sum |.| %8.2f kW   net %8.2f kW   largest cell %8.2f kW"
              % (name, m.sum(), 1e-3 * np.abs(p[m]).sum(), 1e-3 * p[m].sum(), 1e-3 * np.abs(p[m]).max() if m.any() else 0.0))


# -3/2 * 5/3 Div_par(P V) is the energy source of the advection [W/m^3]
adv = lambda P, V, a: -2.5 * usops.div_par_mod(g, P, V, a)   # noqa: E731
table("electron pressure advection: electron thermal speed minus ion thermal speed in the Lax flux",
      adv(Pe, Ve, a_e) - adv(Pe, Ve, a_i))
table("ion pressure advection: electron thermal speed minus ion thermal speed", adv(Pi, Vi, a_e) - adv(Pi, Vi, a_i))
table("for scale, the electron pressure advection itself (ion thermal speed)", adv(Pe, Ve, a_i))
dn = -(usops.div_par_mod(g, N, Vi, a_e) - usops.div_par_mod(g, N, Vi, a_i))   # m^-3 s^-1
print("ion density advection: electron minus ion thermal speed, particles per second")
src = np.abs(usops.div_par_mod(g, N, Vi, a_i)[:n] * vol)
for name, m in classes:
    print("   %-42s sum |.| %.2e /s   net %+.2e /s   (advection itself: sum |.| %.2e /s)"
          % (name, np.abs(dn[:n] * vol)[m].sum(), (dn[:n] * vol)[m].sum(), src[m].sum()))
