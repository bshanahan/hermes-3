"""Cross-field coefficients of one of the SOLPS-ITER runs of Carli et al. (models with radial profiles and a
poloidal factor: Model 2, Model 3), written into a copy of a flat (GOAT) grid file as D_d+, D_e, chi_d+,
chi_e, which Hermes-3 (anomalous_diffusion) reads when anomalous_D / anomalous_chi are NOT set in the input.

Taken from the OUTPUT of his run (b2fplasmf), not rebuilt from his input files:
    D = dna0 (ions), chi_e = hce0/n_e, chi_i = hcib (ions)/n_i
In his runs each coefficient is  C(flux surface) * |B|^-a,  a = b2tqna_ballooning of b2mn.dat. This is
checked here cell by cell (printed), and then applied on our grid as
    X(cell) = C(r) / |B(cell)|^a,    r = distance from the separatrix at the outboard midplane
with C(r) linear between his flux surfaces and held outside them. The private flux region has its own
table (his rows below the separatrix continue into it with the same C). Flux labels: his cells by the
mean over their vertices (solps.cell_label_r), ours by the flux-tube label of the grid file.

usage (from us_runs/):
    python tcvx21/carli_profile.py <SOLPS run dir> <b2fgmtry> <grid in> <grid out>
"""
import re
import shutil
import sys

import netCDF4
import numpy as np

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import compare as c
import flatgrid
import solps


def tables(run, geometry):
    g = solps.read_b2(geometry)
    geo, st = solps.load(run, geometry)
    s = solps.read_b2(run + "/b2fplasmf")
    nCi, nCv = geo["nCi"], geo["nCv"]
    nx, ny = (int(v) for v in g["nx,ny,nncut"][:2])
    assert int(g["isClassicalGrid"][0]) == 1 and nx*ny == nCi
    m = re.search(r"'b2tqna_ballooning'\s+'([-+0-9.eEdD]+)'", open(run + "/b2mn.dat", errors="replace").read())
    alpha = float(m[1].replace("D", "e").replace("d", "e")) if m else 0.0
    B = np.asarray(g["cvBb"]).reshape(nCv, 4, order="F")[:, 3]
    ns = st["ns"]
    hcib = np.asarray(s["hcib"]).reshape(nCv, ns, order="F")[:, 1]
    coef = {"D": st["dna0"][:, 1], "chi_e": st["hce0"]/st["ne"], "chi_i": hcib/st["na"][:, 1]}
    r = solps.cell_label_r(geo, c).reshape(ny, nx)
    # rows cut by the private flux region: neighbours (ix, iy), (ix + 1, iy) without a common face
    pairs = {(min(a, b), max(a, b)) for a, b in geo["fcCv"] if a < nCi and b < nCi}
    brk = [[ix for ix in range(nx - 1) if (ix + nx*iy, ix + 1 + nx*iy) not in pairs] for iy in range(ny)]
    nsep = max(iy for iy in range(ny) if brk[iy]) + 1
    lo, hi = brk[0][0] + 1, brk[0][1] + 1                     # main plasma: lo <= ix < hi in the cut rows
    ixo = int(np.argmin(np.abs(geo["Z"][:nCi].reshape(ny, nx)[-1]) + 10*(geo["R"][:nCi].reshape(ny, nx)[-1] < c.q["rmagx"])))
    out = dict(alpha=alpha, nsep=nsep, r_main=r[:, ixo].copy())
    pfr_cols = np.r_[0:lo, hi:nx]
    out["r_pfr"] = r[:nsep][:, pfr_cols].mean(1)
    print("%s: %d x %d cells, rows 0..%d cut by the private flux region (main plasma ix %d..%d), midplane column %d, exponent a = %.4f"
          % (run, nx, ny, nsep - 1, lo, hi - 1, ixo, alpha))
    print("   spread of the flux label along a row: main %.4f cm, private flux %.4f cm (largest standard deviation)"
          % (max(r[iy, lo:hi].std() if iy < nsep else r[iy].std() for iy in range(ny)), r[:nsep][:, pfr_cols].std(1).max()))
    for key, a in coef.items():
        C = (a*B**alpha)[:nCi].reshape(ny, nx)
        Crow = np.median(C, 1)
        dev = np.abs(C/Crow[:, None] - 1).max()
        out[key] = Crow
        out[key + "_omp"] = a[:nCi].reshape(ny, nx)[:, ixo].copy()
        print("   %-5s = C(row) |B|^-a holds in every cell to %.1e (relative); at the midplane %.3g..%.3g m^2/s" % (key, dev, out[key + "_omp"].min(), out[key + "_omp"].max()))
        assert dev < 5e-3, (key, dev)
    out["B_omp"] = B[:nCi].reshape(ny, nx)[:, ixo].copy()
    return out


def main(run, geometry, grid_in, grid_out):
    t = tables(run, geometry)
    g = flatgrid.read(grid_in)
    n, ntot = g["nreal"], g["nreal"] + g["nghost"]
    psin = 1 + np.asarray(g["psi"][:n])*2*np.pi/c.q["simagx"]
    r = c.rsep_of_psin(psin)
    B = np.asarray(g["B"][:n])
    tube = g["tube"][:n]
    is_closed = np.array([(g["prev"][:n][tube == k] >= 0).all() and (g["next"][:n][tube == k] >= 0).all()
                          for k in range(tube.max() + 1)])[tube]
    pfr = (psin < 1) & ~is_closed
    vals = {}
    for key in ("D", "chi_e", "chi_i"):
        Cm = np.interp(r, t["r_main"], t[key])
        Cp = np.interp(r, t["r_pfr"], t[key][:t["nsep"]])
        a = np.zeros(ntot)
        a[:n] = np.where(pfr, Cp, Cm)/B**t["alpha"]
        bnd = g["face_R"] >= n
        a[g["face_R"][bnd]] = a[g["face_L"][bnd]]
        vals[key] = a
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
        d.setncattr("transport_profile", "carli_profile.py: per-cell coefficients of the SOLPS-ITER run %s, exponent %.4f" % (run.rstrip("/").split("/")[-1], t["alpha"]))
    # comparison at the midplane: his cells and ours
    mid = np.flatnonzero((np.abs(np.asarray(g["Z"][:n])) < 0.012) & (np.asarray(g["R"][:n]) > c.q["rmagx"]))
    mid = mid[np.argsort(r[mid])]
    print("our grid: flux label %.2f..%.2f cm (his rows: %.2f..%.2f cm; private flux down to %.2f, his %.2f); |B| at the midplane separatrix: ours %.4f, his %.4f T"
          % (r.min(), r.max(), t["r_main"][0], t["r_main"][-1], r[pfr].min() if pfr.any() else 0, t["r_pfr"][0],
             np.interp(0.0, r[mid], B[mid]), np.interp(0.0, t["r_main"], t["B_omp"])))
    print("at the outboard midplane:   r [cm]      D (his, ours)      chi_e (his, ours)     chi_i (his, ours)")
    for rr in (-0.9, -0.7, -0.5, -0.3, -0.1, 0.05, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 2.5, 2.9):
        print("                          %6.2f  " % rr + "   ".join("%8.3f %8.3f" % (np.interp(rr, t["r_main"], t[k + "_omp"]), np.interp(rr, r[mid], vals[k][mid]))
                                                                    for k in ("D", "chi_e", "chi_i")))
    print("cells: %d closed, %d private flux, %d scrape-off layer; all cells: D %.3g..%.3g, chi_e %.3g..%.3g, chi_i %.3g..%.3g; volume-weighted means %.3f, %.3f, %.3f" % (
        is_closed.sum(), pfr.sum(), n - is_closed.sum() - pfr.sum(), vals["D"][:n].min(), vals["D"][:n].max(), vals["chi_e"][:n].min(), vals["chi_e"][:n].max(),
        vals["chi_i"][:n].min(), vals["chi_i"][:n].max(), *[np.average(vals[k][:n], weights=g["vol"][:n]) for k in ("D", "chi_e", "chi_i")]))
    print("wrote", grid_out)


if __name__ == "__main__":
    main(*sys.argv[1:5])
