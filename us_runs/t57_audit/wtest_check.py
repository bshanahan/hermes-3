"""Was the experiment switch active? (unstructured:par_irregular_wave = 0: no wave speed in the dissipation term
at faces with an irregular cell.) The electron and ion pressure equations of a run are rebuilt with numpy twice:
with the wave speed at every face, and without it at the irregular faces. Then: how far the state moved.
usage (from us_runs/): python t57_audit/wtest_check.py <run with the switch> <run it continued> [one]"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

grid = "grids/tcvx21_goat_drifts_geom.grd.nc"
run, base = sys.argv[1], sys.argv[2]
one = len(sys.argv) > 3            # the run has one wave speed for all equations (fastest_wave is saved?)
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
q = usops.par_geometry(g)
irregular = q["par_irregular"] > 0
iface = irregular[L] | irregular[R]
w = g["vol"][:n]
Cs0, Tnorm = (float(r.d[k][...]) for k in ("Cs0", "Tnorm"))
AA = {"e": 1.0 / 1836, "d+": 2.0}
get = lambda name: r(name, True)[-1]          # noqa: E731
norm = lambda a: np.sqrt((w * a**2).sum())    # noqa: E731


def div_par_mod(f, v, wave, factor):
    """usops.div_par_mod with the wave speed times `factor` at the irregular faces"""
    fb = g["face_flux"] / g["face_B"]
    ghosts = usops.tube_ghosts(g)
    fL, fR, fm, fp = usops._face_states(g, f, ghosts, usops.limiter_van_albada, True, False)
    vL, vR, vm, vp = usops._face_states(g, v, ghosts, usops.limiter_van_albada, True, False)
    wf = np.where(iface, factor, 1.0)
    amax = np.maximum(np.maximum(wf * wave[L], wf * wave[R]), np.maximum(np.abs(v[L]), np.abs(v[R])))
    flux = np.where(fb >= 0.0, 0.5 * fL * (vL + amax) + 0.5 * fR * (vR - amax), 0.5 * fR * (vR + amax) + 0.5 * fL * (vL - amax))
    flow = np.where(kind == 0, flux * fb, 0.0)
    out = np.zeros(len(g["vol"]))
    np.add.at(out, L, flow)
    np.add.at(out, R, -flow)
    np.add.at(out, L, np.where(kind != 0, f[R] * v[R] * fb, 0.0))
    out /= g["vol"]
    return out[:n]


print("%s: %d of %d interior faces have an irregular cell" % (run, (iface & (kind == 0)).sum(), (kind == 0).sum()))
if not one:
    for sp, vel in (("d+", get("Vd+")), ("e", get("Ve"))):
        P, T = get("P%s" % sp), get("T%s" % sp)
        wave = Cs0 * np.sqrt(np.maximum(T, 0.0) / (Tnorm * AA[sp]))
        rest = get("ddt(P%s)" % sp)[:n] - (2.0 / 3) * get("E%s_VgradP" % sp)[:n] - get("SP%s" % sp)[:n]
        for label, factor in (("without the wave speed at irregular faces", 0.0), ("with it at every face", 1.0)):
            adv = (5.0 / 3) * div_par_mod(P, vel, wave, factor)
            print("   %-3s pressure, reference %-42s residual / advection term %.1e" % (sp, label + ":", norm(rest + adv) / norm(adv)))
b = usdata.Run(base, grid)
print("   state against %s (relative difference, cells above 1e17 m^-3):" % base)
dens = b("Nd+", True)[-1][:n]
ok = dens > 1e17
for name in ("Nd+", "Te", "Td+"):
    x, y = get(name)[:n], b(name, True)[-1][:n]
    d = np.abs(x - y) / np.maximum(np.abs(y), 1e-300)
    print("      %-4s median %.1e, 99th percentile %.1e, largest %.1e | irregular cells: median %.1e, largest %.1e"
          % (name, np.median(d[ok]), np.percentile(d[ok], 99), d[ok].max(), np.median(d[ok & irregular[:n]]), d[ok & irregular[:n]].max()))
