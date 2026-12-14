"""Bohm diffusion for a run on a flat (GOAT) grid: per-cell coefficients from the run's own
electron temperature,
    D_Bohm = T_e / (16 e B)        [m^2/s] = T_e [eV] / (16 B [T]),
written into a copy of the grid file as D_d+, D_e, chi_d+, chi_e, which Hermes-3
(anomalous_diffusion) reads when anomalous_D / anomalous_chi are NOT set in the input.
The coefficients are fixed during a run, so the profile is iterated: run, recompute from
the new T_e, rerun, until it no longer changes (then it is the self-consistent solution).

usage (from us_runs/):
    python tcvx21/bohm_profile.py <run> <its grid file> <grid out> [D=1] [chi_e=1] [chi_i=1]
        [relax=1] [tmin=1] [closed=0] [edge=1] [length=0.25] [width=0.01] [tube=0] [dgyro=0] [ions=c+,c+2,...] [ion_chi=0]
D, chi_e, chi_i   multiples of the coefficient below (1 = no free parameter)
closed            0: Bohm everywhere. 1: GYRO-BOHM on closed flux surfaces,
                      D_gB = (rho_s / length) T_e / (e B),   rho_s = sqrt(m_i T_e) / (e B)
                  (local drift-wave turbulence, scale rho_s) and Bohm on open field lines
                  (scrape-off layer and private flux region: filaments of the size of the
                  layer); the two are blended over `width` in psiN inside the separatrix
edge              the psiN at which Bohm has taken over from gyro-Bohm (closed=1); default 1, the separatrix.
                  0.9: Bohm in the whole domain of the runs with a core boundary, gyro-Bohm inside it
length            the macroscopic length in rho_s / length [m]; 0.25 = the minor radius of TCV
dgyro             1: the PARTICLE diffusivity is gyro-Bohm everywhere, D = D_factor (rho_s / length) T_e / (e B),
                  while chi_e and chi_i stay Bohm (or the closed switch): heat at Bohm, particles at gyro-Bohm
tube              1: one value per flux tube, from the volume-averaged T_e and B of the tube
                  (a radial profile, as transport codes prescribe it), instead of the local T_e
                  of every cell, which makes the coefficient small wherever a cell is cold
relax             new = (1 - relax) * (coefficient in <its grid file>, if it has one) + relax * target
tmin              floor on T_e [eV] in the formula (near-vacuum cells at the wall)
ions              further ion species (impurity charge states) that get the same D as the deuterium
                  ions, written as D_<name>: turbulent transport does not depend on the species
ion_chi           1: these species also get the deuterium chi_i, as chi_<name> (only for species that
                  evolve their own temperature; Hermes-3 applies a chi it finds in the grid file)
Prints the largest and the median relative change of D_Bohm against the grid file's profile.
"""
import shutil
import sys

import netCDF4
import numpy as np

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import flatgrid
import usdata


def main(run, grid_in, grid_out, D=1.0, chi_e=1.0, chi_i=1.0, relax=1.0, tmin=1.0, closed=0, length=0.25, width=0.01, tube=0, dgyro=0, ions=(), ion_chi=0, edge=1.0):
    r = usdata.Run(run, grid_in)
    g = r.g
    n, ntot = g["nreal"], g["nreal"] + g["nghost"]
    te = np.maximum(np.asarray(r("Te"))[-1][:n], tmin)
    B = np.array(g["B"][:n], float)
    if tube:
        tb = g["tube"][:n]
        vol = g["vol"][:n]
        w = np.bincount(tb, vol)
        te = (np.bincount(tb, vol*te)/w)[tb]
        B = (np.bincount(tb, vol*B)/w)[tb]
    bohm = np.zeros(ntot)
    bohm[:n] = te/(16.0*B)
    if closed:
        import compare as c
        rho_s = 1.4451e-4*np.sqrt(te)/B              # deuterium, T_e in eV [m]
        gyro = rho_s/length*te/B
        tube = g["tube"][:n]
        is_closed = np.array([(g["prev"][:n][tube == t] >= 0).all() and (g["next"][:n][tube == t] >= 0).all()
                              for t in range(tube.max() + 1)])[tube]
        psin = 1 + g["psi"][:n]*2*np.pi/c.q["simagx"]
        shape = 0.5*(1 + np.tanh((psin - (edge - 2*width))/width))    # 0 inside, 1 at psiN = edge (the separatrix by default)
        print("gyro-Bohm on %d closed cells: min %.3g, median %.3g, max %.3g m^2/s (rho_s/length median %.4f; Bohm there median %.3g)"
              % (is_closed.sum(), gyro[is_closed].min(), np.median(gyro[is_closed]), gyro[is_closed].max(),
                 np.median(rho_s[is_closed])/length, np.median(bohm[:n][is_closed])))
        bohm[:n] = np.where(is_closed, gyro + (bohm[:n] - gyro)*shape, bohm[:n])
    bnd = g["face_R"] >= n                       # a ghost cell takes the value of its cell
    bohm[g["face_R"][bnd]] = bohm[g["face_L"][bnd]]
    dco = bohm
    if dgyro:
        dco = np.zeros(ntot)
        dco[:n] = 1.4451e-4*np.sqrt(te)/B/length*te/B
        dco[g["face_R"][bnd]] = dco[g["face_L"][bnd]]
        print("particle diffusivity gyro-Bohm: min %.3g, median %.3g, max %.3g m^2/s" % (dco[:n].min(), np.median(dco[:n]), dco[:n].max()))
    s_of_l = g["storage_index"]
    if grid_in != grid_out:
        shutil.copyfile(grid_in, grid_out)
    with netCDF4.Dataset(grid_out, "a") as d:
        N = len(d.dimensions["y"])
        change = None
        for names, factor, base in ((("D_d+", "D_e") + tuple("D_" + s for s in ions), D, dco), (("chi_e",), chi_e, bohm),
                                    (("chi_d+",) + (tuple("chi_" + s for s in ions) if ion_chi else ()), chi_i, bohm)):
            target = factor*base
            for name in names:
                if name in d.variables:
                    old = np.asarray(d[name][0, :])[s_of_l[:ntot]]
                    if name == "D_d+":
                        change = np.abs(target[:n]/old[:n] - 1)
                    val = (1 - relax)*old + relax*target
                    v = d[name]
                else:
                    val = target
                    v = d.createVariable(name, "f8", ("x", "y"))
                a = np.full(N, float(np.median(val[:n])))
                a[s_of_l[:ntot]] = val
                v[0, :] = a
                v.units = "m^2/s"
        d.setncattr("transport_profile", "bohm_profile.py: T_e of %s, D = %g, chi_e = %g, chi_i = %g times T_e/(16 e B), relax %g"
                    % (run, D, chi_e, chi_i, relax))
    print("coefficient of %s: min %.3g, median %.3g, max %.3g m^2/s" % (run, bohm[:n].min(), np.median(bohm[:n]), bohm[:n].max()))
    if change is None:
        print("change: first profile")
    else:
        print("change against the grid's profile: max %.4f median %.4f" % (change.max(), np.median(change)))
    print("wrote", grid_out)


if __name__ == "__main__":
    opts = dict(a.split("=", 1) for a in sys.argv[4:])
    ions = tuple(s for s in opts.pop("ions", "").split(",") if s)
    main(sys.argv[1], sys.argv[2], sys.argv[3], ions=ions, **{k: float(v) for k, v in opts.items()})
