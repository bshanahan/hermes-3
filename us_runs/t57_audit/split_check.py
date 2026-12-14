"""Was the experiment switch active? (bin/x36, unstructured:par_split_density = true: in the electron pressure
flux the density part of the dissipation term, T (n_L - n_R), uses the wave speed of the ion density equation.)
The electron pressure equation of a run is rebuilt with numpy twice: with that change, and as the standard flux.
usage (from us_runs/): python t57_audit/split_check.py <run with the switch> [grid file]"""
import sys

sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run = sys.argv[1]
grid = sys.argv[2] if len(sys.argv) > 2 else "grids/tcvx21_goat_drifts.grd.nc"
r = usdata.Run(run, grid)
g, n = r.g, r.n
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
w = g["vol"][:n]
Cs0, Tnorm = (float(r.d[k][...]) for k in ("Cs0", "Tnorm"))
get = lambda name: r(name, True)[-1]          # noqa: E731
norm = lambda a: np.sqrt((w * a**2).sum())    # noqa: E731
fb = g["face_flux"] / g["face_B"]
ghosts = usops.tube_ghosts(g)
states = lambda f: usops._face_states(g, f, ghosts, usops.limiter_van_albada, True, False)[:2]   # noqa: E731


def div_par_mod(f, v, wave, dens=None, wave_n=None, v_n=None):
    """usops.div_par_mod; with `dens`, the density part of the dissipation term at the speed of the density equation"""
    fL, fR = states(f)
    vL, vR = states(v)
    amax = np.maximum(np.maximum(wave[L], wave[R]), np.maximum(np.abs(v[L]), np.abs(v[R])))
    less = 0.0
    if dens is not None:
        nL, nR = states(dens)
        amax_n = np.maximum(np.maximum(wave_n[L], wave_n[R]), np.maximum(np.abs(v_n[L]), np.abs(v_n[R])))
        Tbar = 0.5 * (fL / nL + fR / nR)
        less = 0.5 * np.maximum(amax - amax_n, 0.0) * Tbar * (nL - nR)
    flux = np.where(fb >= 0.0, 0.5 * fL * (vL + amax) + 0.5 * fR * (vR - amax) - less, 0.5 * fR * (vR + amax) + 0.5 * fL * (vL - amax) + less)
    flow = np.where(kind == 0, flux * fb, 0.0)
    out = np.zeros(len(g["vol"]))
    np.add.at(out, L, flow)
    np.add.at(out, R, -flow)
    np.add.at(out, L, np.where(kind != 0, f[R] * v[R] * fb, 0.0))
    out /= g["vol"]
    return out[:n]


Pe, Te, Ti, Ve, Vi = (get(k) for k in ("Pe", "Te", "Td+", "Ve", "Vd+"))
wave_e = Cs0 * np.sqrt(np.maximum(Te, 0.0) * 1836 / Tnorm)
wave_i = Cs0 * np.sqrt(np.maximum(Ti, 0.0) / (2.0 * Tnorm))
rest = get("ddt(Pe)")[:n] - (2.0 / 3) * get("Ee_VgradP")[:n] - get("SPe")[:n]
print("%s: electron pressure equation, C++ against numpy (residual / advection term)" % run)
for dname in ("Ne", "Nd+"):
    if not r.has(dname):
        continue
    adv = (5.0 / 3) * div_par_mod(Pe, Ve, wave_e, get(dname), wave_i, Vi)
    print("   density part of the dissipation at the ion speed (density %-3s): %.1e" % (dname, norm(rest + adv) / norm(adv)))
std = (5.0 / 3) * div_par_mod(Pe, Ve, wave_e)
print("   standard flux:                                                  %.1e" % (norm(rest + std) / norm(std)))
print("   the two fluxes differ by %.0f %% of the standard advection term" % (100 * norm(adv - std) / norm(std)))
