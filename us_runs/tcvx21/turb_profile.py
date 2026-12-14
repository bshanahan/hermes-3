"""Cross-field coefficients from the Hermes-3 turbulence simulations of TCV-X21
(tcvx21/turb_coefficients.py: flux balance on the published time-averaged profiles), written
into a copy of a flat (GOAT) grid file as D_d+, D_e, chi_d+, chi_e, which Hermes-3
(anomalous_diffusion) reads when anomalous_D / anomalous_chi are NOT set in the input.

One value per flux surface, D(r), chi_e(r), chi_i(r), r = distance from the separatrix at the
outboard midplane. Choices made here (all stated in the printout):
  - a 3-point running mean of the flux-balance values;
  - inside r = -rin [cm] (the particle source of the turbulence simulation, and everything
    further in, which that simulation does not cover): the mean of the values between -rin and
    -rin + 0.15 cm;
  - outside r = rout [cm] (where the turbulence profiles sit on their floors): the value at rout;
  - floors (fmin) and a ceiling (fmax) on all three coefficients;
  - private flux region: the value at the separatrix.

usage (from us_runs/):
    python tcvx21/turb_profile.py <forward|reversed|mean> <grid in> <grid out> [rin=0.45] [rout=2.2] [fmin=0.1] [fmax=5]
"mean" averages the forward- and reversed-field profiles.
"""
import shutil
import sys

import netCDF4
import numpy as np

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import compare as c
import flatgrid
import turb_coefficients as tc


def profile(field, rin=0.45, rout=2.2, fmin=0.1, fmax=5.0):
    """r [cm] and the three coefficients, cleaned as described above"""
    if field == "mean":
        a, b = profile("forward", rin, rout, fmin, fmax), profile("reversed", rin, rout, fmin, fmax)
        return a[0], tuple(0.5*(u + w) for u, w in zip(a[1], b[1]))
    res = tc.main(field, quiet=True)
    x = 100*res["x"]
    out = []
    for key in ("D", "chi_e", "chi_i"):
        v = np.array(res[key], float)
        ok = np.isfinite(v) & (x >= -rin) & (x <= rout)
        xs, vs = x[ok], np.clip(v[ok], fmin, fmax)
        vs = np.convolve(np.r_[vs[0], vs, vs[-1]], np.ones(3)/3, "valid")
        inner = vs[xs <= -rin + 0.15].mean()
        full = np.interp(x, xs, vs, left=inner, right=vs[-1])
        full[x < -rin + 0.15] = inner
        out.append(full)
    return x, tuple(out)


def main(field, grid_in, grid_out, rin=0.45, rout=2.2, fmin=0.1, fmax=5.0):
    x, (D, chie, chii) = profile(field, rin, rout, fmin, fmax)
    g = flatgrid.read(grid_in)
    n, ntot = g["nreal"], g["nreal"] + g["nghost"]
    psin = 1 + np.asarray(g["psi"][:n])*2*np.pi/c.q["simagx"]
    r = c.rsep_of_psin(psin)                                   # cm at the outboard midplane
    tube = g["tube"][:n]
    is_closed = np.array([(g["prev"][:n][tube == t] >= 0).all() and (g["next"][:n][tube == t] >= 0).all()
                          for t in range(tube.max() + 1)])[tube]
    pfr = (psin < 1) & ~is_closed
    r = np.where(pfr, 0.0, r)
    vals = {}
    for name, prof in (("D", D), ("chi_e", chie), ("chi_i", chii)):
        a = np.zeros(ntot)
        a[:n] = np.interp(r, x, prof)
        bnd = g["face_R"] >= n
        a[g["face_R"][bnd]] = a[g["face_L"][bnd]]
        vals[name] = a
    s_of_l = g["storage_index"]
    if grid_in != grid_out:
        shutil.copyfile(grid_in, grid_out)
    with netCDF4.Dataset(grid_out, "a") as d:
        N = len(d.dimensions["y"])
        for names, key in ((("D_d+", "D_e"), "D"), (("chi_e",), "chi_e"), (("chi_d+",), "chi_i")):
            for name in names:
                v = d[name] if name in d.variables else d.createVariable(name, "f8", ("x", "y"))
                a = np.full(N, float(np.median(vals[key][:n])))
                a[s_of_l[:ntot]] = vals[key]
                v[0, :] = a
                v.units = "m^2/s"
        d.setncattr("transport_profile", "turb_profile.py: %s field, rin %g, rout %g, fmin %g, fmax %g" % (field, rin, rout, fmin, fmax))
    print("%s field, flux balance on the Hermes-3 turbulence profiles; inside %.2f cm and outside %.2f cm held, floor %.2f, ceiling %.1f m^2/s" % (field, -rin, rout, fmin, fmax))
    print("   r [cm]     D    chi_e  chi_i")
    for rr in (-2.0, -1.0, -0.4, -0.2, 0.0, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0):
        print("  %6.2f  %6.3f %6.3f %6.3f" % (rr, np.interp(rr, x, D), np.interp(rr, x, chie), np.interp(rr, x, chii)))
    print("cells: %d closed, %d private flux, %d scrape-off layer; volume-weighted means D %.3f, chi_e %.3f, chi_i %.3f" % (
        is_closed.sum(), pfr.sum(), n - is_closed.sum() - pfr.sum(), *[np.average(vals[k][:n], weights=g["vol"][:n]) for k in ("D", "chi_e", "chi_i")]))
    print("wrote", grid_out)


if __name__ == "__main__":
    opts = dict(a.split("=", 1) for a in sys.argv[4:])
    main(sys.argv[1], sys.argv[2], sys.argv[3], **{k: float(v) for k, v in opts.items()})
