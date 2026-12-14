"""Effective cross-field coefficients of the Hermes-3 turbulence simulations of TCV-X21
(Dudson, Kryjak, Muhammed, Omotani, Nucl. Fusion 66 (2026) 036015; data: pull request 14 of
github.com/SPCData/TCV-X21, folder 2.simulation_data/HERMES_2026), from flux balance.

The public data hold time-averaged profiles (outboard midplane, both targets), not the turbulent
fluxes. The fluxes follow from the sources of the simulation, which has no neutrals:
  closed flux surfaces: what crosses a surface is the particle source (3e21 /s) and the heating
                        (60 kW to each species) deposited inside it;
  open flux surfaces:   what crosses a surface is what reaches the two targets outside it
                        (ion flux J_sat / e; heat from the sheath transmission of the simulation's
                        sheath_boundary component).
The coefficient is the one a transport code needs to carry that flux with the gradient at the
outboard midplane, applied over the whole surface (the form of Hermes-3's anomalous_diffusion):
  Gamma = -D grad_perp(n),      Q_s = -(3/2) T_s D grad_perp(n) - n chi_s grad_perp(T_s).

usage (from us_runs/):  python tcvx21/turb_coefficients.py <forward|reversed> [out.npz]
"""
import sys

import netCDF4
import numpy as np

DATA = "tcvx21/hermes3_turb_2026/data/2.simulation_data/HERMES_2026/"
qe, mi = 1.602176634e-19, 2*1.67262192e-27
FLUX, HEAT = 3e21, 60e3            # particle source [1/s], heating per species [W] (the simulation's BOUT.inp)


def main(field="forward", out=None, quiet=False):
    grid = {"forward": "forward_inputs/65402_68x32_revIp_wide_fixBp_curv.nc",
            "reversed": "reversed_inputs/65402_68x32_revIp_wide_fixBp_revBt_curv.nc"}[field]
    g = netCDF4.Dataset(DATA + grid)
    d = netCDF4.Dataset(DATA + "hermes3_%s_field.nc" % field)
    v = lambda k: np.asarray(g[k][...], float)
    R, Z, Bp, B, hthe, dx, dy = v("Rxy"), v("Zxy"), np.abs(v("Bpxy")), v("Bxy"), v("hthe"), v("dx"), v("dy")
    nx, ny = R.shape
    ixs = int(g["ixseps1"][...]); j11 = int(g["jyseps1_1"][...]); j22 = int(g["jyseps2_2"][...])
    core = np.zeros(ny, bool); core[j11 + 1:j22 + 1] = True
    jm = np.flatnonzero(core)[np.argmax(R[ixs, core])]               # outboard midplane row
    ob = lambda diag, name: np.asarray(d[diag + "/observables/" + name + "/value"][...], float)
    x_omp = np.asarray(d["FHRP/observables/density/Rsep_omp"][...], float)*1e-2   # m
    n, te, ti = ob("FHRP", "density"), ob("FHRP", "electron_temp"), ob("FHRP", "ion_temp")
    assert len(n) == nx
    # the dataset's radial points are the grid's: check against the midplane row
    rsep_grid = R[:, jm] - 0.5*(R[ixs - 1, jm] + R[ixs, jm])
    # geometric factor of each radial face i+1/2: flow = D * T * (f_i - f_{i+1}) for a flux function f
    w = 2*np.pi*hthe*R**2*Bp*dy                                       # 2 pi J g^xx dy
    T = np.zeros(nx - 1)
    for i in range(nx - 1):
        rows = core if i + 1 < ixs or i == ixs - 1 else np.ones(ny, bool)
        T[i] = (0.5*(w[i, rows] + w[i + 1, rows])).sum()/(0.5*(dx[i, jm] + dx[i + 1, jm]))
    # what crosses each face
    xin = (np.arange(nx) + 0.5)/nx
    J = hthe/Bp
    src = np.exp(-((xin - 0.05)/0.05)**2)*(J[:, core]*dx[:, core]*dy[:, core]).sum(1)
    src[ixs:] = 0.0
    frac = np.cumsum(src)/src.sum()                                   # of the source inside face i+1/2
    # targets: y = 0 and y = ny - 1; flow of flux tube i = flux density along B * 2 pi dpsi / B
    ends = {"y0": 0, "y1": ny - 1}
    lfs = "y0" if R[ixs + 3, 0] > R[ixs + 3, ny - 1] else "y1"
    tubes = {}
    for diag, end in (("LFS-LP", lfs), ("HFS-LP", "y1" if lfs == "y0" else "y0")):
        j = ends[end]
        area = 2*np.pi*dx[:, j]/B[:, j]                               # m^2 perpendicular to B
        gam = ob(diag, "jsat")/qe
        tet, tit, phi, cur = ob(diag, "electron_temp"), ob(diag, "ion_temp"), ob(diag, "potential"), ob(diag, "current")
        game = gam - cur/qe                                           # electron flux: current = e (ions - electrons)
        qi = (2.5*tit + 0.5*(tet + tit))*qe*gam                       # enthalpy + kinetic energy at the sound speed
        qel = (2.0*tet + np.maximum(phi, 0.0))*qe*game                # 2 T_e + the sheath potential drop, per electron
        tubes[diag] = dict(part=gam*area, qe=qel*area, qi=qi*area, area=area)
    part = tubes["LFS-LP"]["part"] + tubes["HFS-LP"]["part"]
    pe = tubes["LFS-LP"]["qe"] + tubes["HFS-LP"]["qe"]
    pi = tubes["LFS-LP"]["qi"] + tubes["HFS-LP"]["qi"]
    qir = ob("LFS-IR", "q_parallel")
    info = dict(target_particles=part.sum(), target_pe=pe.sum(), target_pi=pi.sum(),
                pfr_particles=part[:ixs].sum(), lfs_heat=(tubes["LFS-LP"]["qe"] + tubes["LFS-LP"]["qi"]).sum(),
                lfs_heat_ir=(qir*tubes["LFS-LP"]["area"]).sum())
    # rescale the target sums to the sources, so that the balance closes (the sums are estimates:
    # time-averaged products, sheath formula)
    fp, fe, fi = FLUX/part.sum(), HEAT/pe.sum(), HEAT/pi.sum()
    Gam, Pe, Pi = np.zeros(nx - 1), np.zeros(nx - 1), np.zeros(nx - 1)
    for i in range(nx - 1):
        if i + 1 < ixs or i == ixs - 1:                               # closed surfaces, and the separatrix from inside
            Gam[i], Pe[i], Pi[i] = FLUX*frac[i], HEAT*frac[i], HEAT*frac[i]
        else:
            Gam[i], Pe[i], Pi[i] = fp*part[i + 1:].sum(), fe*pe[i + 1:].sum(), fi*pi[i + 1:].sum()
    nf, tef, tif = 0.5*(n[:-1] + n[1:]), 0.5*(te[:-1] + te[1:]), 0.5*(ti[:-1] + ti[1:])
    with np.errstate(divide="ignore", invalid="ignore"):
        D = Gam/(T*(n[:-1] - n[1:]))
        chie = (Pe - 1.5*tef*qe*Gam)/(T*nf*qe*(te[:-1] - te[1:]))
        chii = (Pi - 1.5*tif*qe*Gam)/(T*nf*qe*(ti[:-1] - ti[1:]))
    xf = 0.5*(x_omp[:-1] + x_omp[1:])
    res = dict(x=xf, D=D, chi_e=chie, chi_i=chii, Gam=Gam, Pe=Pe, Pi=Pi, frac=frac[:-1], n=n, te=te, ti=ti, x_omp=x_omp, ixs=ixs, info=info)
    if not quiet:
        print("%s field: midplane row %d (R %.3f m); dataset Rsep vs grid: max difference %.2f mm" % (field, jm, R[ixs, jm], 1e3*np.abs(rsep_grid - x_omp).max()))
        print("targets (unscaled): particles %.2e /s (source %.1e; private-flux tubes %.1f %%) | electrons %.1f kW, ions %.1f kW (source 60 each) | outer target %.1f kW, from the dataset's q_par %.1f kW"
              % (info["target_particles"], FLUX, 100*info["pfr_particles"]/info["target_particles"], info["target_pe"]/1e3, info["target_pi"]/1e3, info["lfs_heat"]/1e3, info["lfs_heat_ir"]/1e3))
        print(" Rsep[cm]  frac   Gamma[1e21/s]  Pe,Pi[kW]     n[1e18] Te   Ti      D      chi_e   chi_i  [m^2/s]")
        for i in range(nx - 1):
            print("%7.2f  %5.2f  %8.2f   %6.1f %6.1f   %6.2f %5.1f %5.1f  %7.3f %7.3f %7.3f%s" % (1e2*xf[i], frac[i], Gam[i]/1e21, Pe[i]/1e3, Pi[i]/1e3, nf[i]/1e18, tef[i], tif[i], D[i], chie[i], chii[i], "   <- separatrix" if i == ixs - 1 else ""))
    if out:
        np.savez(out, **{k: v for k, v in res.items() if k != "info"})
    return res


if __name__ == "__main__":
    main(*sys.argv[1:])
