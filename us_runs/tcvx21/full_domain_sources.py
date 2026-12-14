"""Heating and fuelling sources for a TCV-X21 run on a GOAT grid without a core boundary.

usage (from us_runs/):
    python tcvx21/full_domain_sources.py <grid in> <grid out> <particles per second>
        [power W, default 160e3] [heated inside psiN, default 0.8]
        [fuelled between psiN, default "0.8,0.9"] [efrac=<electron share of the heating, default 0.5>]
        [ohmic=<run dir>[@@<its grid>]] [nprofile=thomson]

With nprofile=thomson the particle source has the shape that makes pure diffusion hold the
measured Thomson density profile, S = -Div(D Grad n_Thomson) (clipped at zero), inside the
outer fuelling limit; its total is still <particles per second>. The model has no particle
pinch, so without this the density is flat inside the fuelled ring, three times too low at
the axis, and electrons and ions exchange too little heat there. The source stands in for
the pinch: the density profile is then an input (measured), not a prediction.

With ohmic=<run> the heating density is proportional to T_e^1.5 of that run (flux-tube
mean), over all closed flux tubes: Ohmic heating with Spitzer resistivity at a uniform
loop voltage and Z_eff. Iterate: the run made with these sources gives the next profile.
An Ohmic plasma is heated through its electrons only (efrac=1); the ions get their heat
from the electrons by collisions.

Writes a copy of the grid file with three per-cell arrays that Hermes-3 reads
as sources (evolve_pressure / evolve_density read P<species>_src [Pa/s] and
N<species>_src [m^-3 s^-1] from the mesh):
    Pd+_src, Pe_src   half of the power each, uniform per volume in the closed
                      flux tubes inside the given psiN
    Nd+_src           the particle source, uniform per volume in the closed
                      flux tubes between the two psiN values
psiN is the flux label of each cell from the grid file (the mean psi of its
vertices), so a flux tube is either wholly in a region or wholly out of it.
The source particles carry no energy: all of the power is in the heating.
"""
import shutil
import sys

import netCDF4
import numpy as np

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import flatgrid
import compare as c


CORE_DATA = "tcvx21/data/1.experimental_data_reference_scenario_dataset_TCV_CORE.mat"


def thomson_source_shape(g, n, psin, inside):
    """-Div(Grad n_T) per cell for the Thomson density profile (both field directions, cubic
    fit against the midplane radius), zero outside `inside`; arbitrary normalisation"""
    from scipy.io import loadmat
    import usops
    m = loadmat(CORE_DATA, squeeze_me=True, struct_as_record=False)["dataset_TCV_CORE"]
    r = np.concatenate([m.Forw.ne.r, m.Rev.ne.r]); v = np.concatenate([m.Forw.ne.val, m.Rev.ne.val])
    fit = np.polyfit(r, v, 3)
    full = np.zeros(len(g["vol"]))
    rc = np.clip(c.rsep_of_psin(np.clip(psin, 0.0, 1.0)), r.min(), 0.0)
    full[:n] = np.polyval(fit, rc)
    full[n:] = full[g["face_L"][g["face_R"] >= n]] if (g["face_R"] >= n).any() else 0.0
    div = usops.div_a_grad_perp(g, np.ones_like(full), full)[:n]
    return np.where(inside, np.maximum(-div, 0.0), 0.0)


def main(grid_in, grid_out, particles, power=160e3, heat_psin=0.8, fuel=(0.8, 0.9), efrac=0.5, ohmic=None,
         nprofile=None):
    g = flatgrid.read(grid_in)
    n = g["nreal"]
    twopi = 2 * np.pi
    psin = 1 + g["psi"][:n] * twopi / c.q["simagx"]     # as compare.load: grid psi in Wb/rad, sign flipped
    tube = g["tube"][:n]
    closed_tube = np.array([(g["prev"][:n][tube == t] >= 0).all() and (g["next"][:n][tube == t] >= 0).all()
                            for t in range(tube.max() + 1)])
    closed = closed_tube[tube]
    vol = twopi * g["vol"][:n]                            # m^3
    heated = closed & (psin < heat_psin)
    fuelled = closed & (psin > fuel[0]) & (psin < fuel[1])
    if not heated.any() or not fuelled.any():
        raise SystemExit("empty source region: heated %d cells, fuelled %d cells" % (heated.sum(), fuelled.sum()))
    Vh, Vf = vol[heated].sum(), vol[fuelled].sum()
    shape = np.where(heated, 1.0 / Vh, 0.0)                         # heating per volume, integral 1
    if ohmic is not None:
        import usdata
        run, rgrid = (ohmic.split("@@") + [grid_in])[:2]
        Te = usdata.Run(run, rgrid)("Te", True)[-1][:n]
        w = np.zeros(n)
        for t in np.flatnonzero(closed_tube):
            m = tube == t
            w[m] = ((Te[m] * vol[m]).sum() / vol[m].sum())**1.5      # flux-tube mean T_e
        shape = w / (w * vol).sum()
        heated = closed
    p_tot = (2.0 / 3.0) * power * shape                              # Pa/s, both species together
    n_src = np.where(fuelled, particles / Vf, 0.0)
    if nprofile == "thomson":
        shape_n = thomson_source_shape(g, n, psin, closed & (psin < fuel[1]))
        n_src = particles * shape_n / (shape_n * vol).sum()
        print("particle source shaped to hold the Thomson density profile inside psiN %.2f: %d cells" % (fuel[1], (n_src > 0).sum()))
    print("heating %.1f kW (%.0f %% to electrons, %s) in %d cells" % (
        power / 1e3, 100 * efrac, "proportional to T_e^1.5 of %s" % ohmic if ohmic else "uniform inside psiN %.2f" % heat_psin,
        heated.sum()))
    print("fuelling %.3e /s in %d cells, %.3f m^3, %.2f < psiN < %.2f" % (particles, fuelled.sum(), Vf, *fuel))
    print("check: power %.1f kW, particles %.3e /s" % (1.5 * (p_tot * vol).sum() / 1e3, (n_src * vol).sum()))

    shutil.copyfile(grid_in, grid_out)
    s_of_l = g["storage_index"]
    with netCDF4.Dataset(grid_out, "a") as d:
        N = len(d.dimensions["y"])
        for name, values, units in (("Pd+_src", (1 - efrac) * p_tot, "Pa/s"), ("Pe_src", efrac * p_tot, "Pa/s"),
                                    ("Nd+_src", n_src, "m^-3 s^-1")):
            a = np.zeros(N)
            a[s_of_l[:n]] = values
            v = d.createVariable(name, "f8", ("x", "y"))
            v[0, :] = a
            v.units = units
        d.setncattr("sources", "full_domain_sources.py: %.1f kW heating (%s, electron share %.2f), %.3e particles/s between psiN %.2f and %.2f"
                    % (power / 1e3, "T_e^1.5 of " + ohmic if ohmic else "uniform inside psiN %.2f" % heat_psin, efrac, particles, *fuel))
    print("wrote", grid_out)


if __name__ == "__main__":
    args = sys.argv[1:]
    kw = dict(a.split("=", 1) for a in args if a.startswith(("efrac=", "ohmic=", "nprofile=")))
    args = [a for a in args if not a.startswith(("efrac=", "ohmic=", "nprofile="))]
    fuel = tuple(float(v) for v in args[5].split(",")) if len(args) > 5 else (0.8, 0.9)
    main(args[0], args[1], float(args[2]), float(args[3]) if len(args) > 3 else 160e3,
         float(args[4]) if len(args) > 4 else 0.8, fuel, float(kw.get("efrac", 0.5)), kw.get("ohmic"), kw.get("nprofile"))
