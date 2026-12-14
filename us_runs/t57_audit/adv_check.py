"""C++ parallel advection against a numpy reference, cell by cell, without a special output.

usage (from us_runs/): python t57_audit/adv_check.py <run dir> [grid file] [output] [geometric] [overshoot]

With "geometric" as the fourth argument the reference uses the reconstruction from the cell geometry
in the irregular cells (unstructured:par_geometric = true; the grid file must hold us_face_psi).

Every run with diagnose saves the rate of change of each evolving variable and the sum of its sources.
What remains is the parallel advection, which is rebuilt here from the fields of the same output with
the numpy reference of tools/unstructured/usops.py (reconstruction along the flux tube with the van
Albada limiter of this build, Lax flux):

  ion density     d(N)/dt  = -Div_par(N V)                       + SN
  pressure        d(P)/dt  = -5/3 Div_par(P V) + 2/3 V Grad_par(P) + SP        (ions and electrons)
  ion momentum    d(NV)/dt = -m Div_par(N V V) - Grad_par(P)       + SNV  (+ a correction below the density floor)

The number printed is the residual of each equation relative to the size of its advection term.
Wave speed of the Lax flux: sqrt(T / m) of the species (no sound_speed component in these runs).
"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

arg = lambda i, default: sys.argv[i] if len(sys.argv) > i and sys.argv[i] else default   # noqa: E731
run = sys.argv[1]
grid = arg(2, "grids/tcvx21_goat_drifts.grd.nc")
it = int(arg(3, -1))
geo = arg(4, "") == "geometric"
ov = float(arg(5, 0.0))      # unstructured:par_overshoot of the run
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, kind = g["face_L"], g["face_kind"]
edge = np.zeros(n, bool); edge[L[kind != 0]] = True
w = g["vol"][:n]
every = np.ones(n, bool)
qe = 1.602176634e-19
Cs0, Tnorm, Nnorm, Om = (float(r.d[k][...]) for k in ("Cs0", "Tnorm", "Nnorm", "Omega_ci"))
mp = qe * Tnorm / Cs0**2                      # proton mass of the run
AA = {"e": 1.0 / 1836, "d+": 2.0}             # mass numbers of the input file
floor = 1e-7 * Nnorm                          # density floor of evolve_momentum
get = lambda name: r(name, True)[it]          # noqa: E731
norm = lambda a, m: np.sqrt((w * a**2)[m].sum())   # noqa: E731


def report(label, residual, adv, others=""):
    print("   %-26s residual / advection term (L2): cells away from the boundary %.1e, cells at a boundary %.1e, all %.1e%s"
          % (label, norm(residual, ~edge) / norm(adv, ~edge), norm(residual, edge) / norm(adv, edge), norm(residual, every) / norm(adv, every), others))


print("%s, output %d: %d cells, %d at the wall or the core boundary; reference with the %s reconstruction"
      % (run, it, n, edge.sum(), "geometric" if geo else "tube"))
N, V, T, P = get("Nd+"), get("Vd+"), get("Td+"), get("Pd+")
wave = Cs0 * np.sqrt(np.maximum(T, 0.0) / (Tnorm * AA["d+"]))

adv = usops.div_par_mod(g, N, V, wave, geometric=geo, overshoot=ov)[:n]
res = get("ddt(Nd+)")[:n] + adv - get("SNd+")[:n]
first = usops.div_par_mod(g, N, V, wave, second_order=False)[:n]
mc = usops.div_par_mod(g, N, V, wave, limiter=usops.limiter_mc, geometric=geo, overshoot=ov)[:n]
other = usops.div_par_mod(g, N, V, wave, geometric=not geo)[:n]
report("ion density", res, adv, "; for scale: first-order values instead %.1e, MC limiter instead %.1e, the %s reconstruction instead %.1e"
       % (norm(first - adv, every) / norm(adv, every), norm(mc - adv, every) / norm(adv, every), "tube" if geo else "geometric",
          norm(other - adv, every) / norm(adv, every)))

for sp, vel in (("d+", V), ("e", get("Ve"))):
    Ps, Ts = get("P%s" % sp), get("T%s" % sp)
    ws = Cs0 * np.sqrt(np.maximum(Ts, 0.0) / (Tnorm * AA[sp]))
    adv = (5.0 / 3) * usops.div_par_mod(g, Ps, vel, ws, geometric=geo, overshoot=ov)[:n]
    res = get("ddt(P%s)" % sp)[:n] + adv - (2.0 / 3) * get("E%s_VgradP" % sp)[:n] - get("SP%s" % sp)[:n]
    other = (5.0 / 3) * usops.div_par_mod(g, Ps, vel, ws, geometric=not geo)[:n]
    report("%s pressure" % sp, res, adv, "; for scale: the other reconstruction %.1e" % (norm(other - adv, every) / norm(adv, every)))

Nlim = np.maximum(N, 0.0) + floor * np.exp(-np.maximum(N, 0.0) / floor)
m = AA["d+"] * mp
adv = m * usops.div_par_fvv(g, Nlim, V, wave, geometric=geo, overshoot=ov)[:n]
nv_err = (m * V * (N - Nlim) * Om)[:n]        # momentum recomputed from V and N minus the solver's, per normalised time
res = get("ddt(NVd+)")[:n] + adv + usops.grad_par(g, P)[:n] - get("SNVd+")[:n] - nv_err
fix = m * usops.div_par_fvv(g, Nlim, V, wave, fixflux=True, geometric=geo, overshoot=ov)[:n]
other = m * usops.div_par_fvv(g, Nlim, V, wave, geometric=not geo)[:n]
report("ion momentum", res, adv, "; for scale: boundary flux without the penalty %.1e, the other reconstruction %.1e"
       % (norm(fix - adv, every) / norm(adv, every), norm(other - adv, every) / norm(adv, every)))
dense = N[:n] > 100 * floor
print("   %-26s the same in the %d cells with density above 100 floors: %.1e" % ("", dense.sum(), norm(res, dense) / norm(adv, dense)))
