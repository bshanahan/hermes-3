"""Convert a SOLPS-ITER geometry file (b2fgmtry of the unstructured B2.5) into a flat-cell grid for Hermes-3.

usage: python b2fgmtry_to_flat.py b2fgmtry equilibrium.geqdsk out.grd.nc [--core LABEL] [--tube-order]

The cells, their flux tubes and the poloidal flux at the vertices are taken from the file
as they are, so Hermes-3 then runs on exactly the cells of the SOLPS-ITER run. Guard cells
are dropped: a face between a cell and a guard cell becomes a boundary face.

  face label --core (default -21)   core boundary
  any other non-zero face label     wall face; the label is kept in the grid file
                                    (us_face_label), so that Hermes-3 options can
                                    address the faces of one SOLPS-ITER boundary

The file holds the flux at the vertices but not its gradient. The direction of the
gradient is taken from the G-EQDSK equilibrium the grid was made from; its size is set
so that the poloidal field at each vertex is the one stored in the file.
"""
import os
import sys
import numpy as np
from scipy.interpolate import RectBivariateSpline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # also when run with python -I
import flatgrid  # noqa: E402
from goat_to_bout import snap_flux_surfaces  # noqa: E402


def read_b2(path):
    """All fields of a b2f* file: name -> array (reals or integers), in file order"""
    out = {}
    with open(path, errors="replace") as f:
        txt = f.read()
    for block in txt.split("*cf:")[1:]:
        head, _, body = block.partition("\n")
        kind, n, name = head.split()[:3]
        n = int(n)
        if kind == "char":
            out[name] = body.strip()
        else:
            a = np.array(body.split(), dtype=int if kind == "int" else float)
            assert a.size == n, (name, a.size, n)
            out[name] = a
    return out


def read_geqdsk_psi(path):
    """psi(R, Z) of a G-EQDSK file as a bicubic spline, and its value at the plasma boundary"""
    from hypnotoad.geqdsk._geqdsk import read as read_geqdsk
    with open(path) as f:
        q = read_geqdsk(f)
    r = q["rleft"] + q["rdim"] * np.arange(q["nx"]) / (q["nx"] - 1)
    z = q["zmid"] - q["zdim"] / 2 + q["zdim"] * np.arange(q["ny"]) / (q["ny"] - 1)
    return RectBivariateSpline(r, z, np.asarray(q["psi"]), kx=3, ky=3), float(q["sibdry"])


def convert(geometry, geqdsk, core_label=-21):
    g = read_b2(geometry)
    nCi, nCg, nCv, nFc, nVx = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:5])
    F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
    twopi = 2 * np.pi
    start, count = F(g["cvVxP"], nCv, 2).T
    cells = [g["cvVx"][s - 1:s - 1 + n] - 1 for s, n in zip(start[:nCi], count[:nCi])]
    face_vx = F(g["fcVx"], nFc, 2) - 1

    # Vertices of the cells; the file can hold unused vertex slots (at R = 0)
    used = np.unique(np.concatenate(cells))
    assert np.all(np.isin(face_vx, used)), "a face uses a vertex that no cell has"
    new_vertex = -np.ones(nVx, int)
    new_vertex[used] = np.arange(used.size)
    cells = [new_vertex[c] for c in cells]
    face_vx = new_vertex[face_vx]
    if used.size < nVx:
        print("%d of %d vertex slots of the file are unused" % (nVx - used.size, nVx))
    vx, vy = g["vxX"][used], g["vxY"][used]
    # The file lists the vertices of a quadrilateral as (lower left, lower right, upper left,
    # upper right); the flat grid wants them in order around the polygon
    cells = [c[np.argsort(np.arctan2(vy[c] - vy[c].mean(), vx[c] - vx[c].mean()))] for c in cells]
    # The file holds psi in Wb and 2 pi R Bt, with the toroidal direction of B2.5, which is
    # opposite to the one of the flat grid ((R, toroidal, Z) right-handed): both change sign.
    # (TCV-X21 forward field, ion grad-B drift towards the lower X-point: 2 pi R Bt > 0 in
    # the file, R Bt < 0 in the flat grid.)
    vpsi = -g["vxFpsi"][used] / twopi
    # Vertices of one flux surface get exactly the same psi (the file has them equal to
    # about 1e-6 of the range, which would let parallel transport through these faces)
    aligned = np.zeros(nFc, bool)
    aligned[g["fsFc"][g["fsFc"] > 0] - 1] = True
    vpsi, spread = snap_flux_surfaces(vpsi, face_vx, aligned)
    print("%d faces on %d flux surfaces; vertices moved onto their flux surface: largest psi change %.2e Wb/rad "
          "(psi range %.4f)" % (aligned.sum(), g["fsPsi"].size, spread, np.ptp(vpsi)))
    ffbz = g["vxFfbz"][used]
    rbt = -float(ffbz[0]) / twopi
    assert np.ptp(ffbz) < 1e-9 * abs(ffbz[0])

    # Gradient of psi at the vertices: direction from the equilibrium, size from the file
    spl, psi_boundary = read_geqdsk_psi(geqdsk)
    eq = spl(vx, vy, grid=False)
    slope, offset = np.polyfit(eq, vpsi, 1)
    resid = np.abs(slope * eq + offset - vpsi).max()
    print("flux at the vertices against the equilibrium: psi_file = %.5f * psi_geqdsk %+.5f Wb/rad, "
          "largest difference %.2e (range of psi %.3f)" % (slope, offset, resid, np.ptp(vpsi)))
    # psi = 0 on the separatrix, as on the grids from GOAT: the flux surface of the file
    # nearest to the plasma boundary of the equilibrium
    values = np.unique(vpsi)
    separatrix = values[np.argmin(np.abs(values - (slope * psi_boundary + offset)))]
    print("separatrix: psi of the file %.6f Wb/rad, of the equilibrium %.6f; difference %.1e of the psi range"
          % (separatrix, slope * psi_boundary + offset, abs(separatrix - slope * psi_boundary - offset) / np.ptp(vpsi)))
    vpsi = vpsi - separatrix
    grad = slope * np.stack([spl(vx, vy, dx=1, grid=False), spl(vx, vy, dy=1, grid=False)], 1)
    bpol_eq = np.hypot(*grad.T) / vx
    bpol_file = np.abs(F(g["vxBb"], nVx, 4)[used, 0])
    ok = bpol_file > 1e-3 * bpol_file.max()   # not at the X-point, where the direction is undefined
    print("poloidal field at the vertices, equilibrium against file: largest relative difference %.2e, median %.2e"
          % (np.abs(bpol_eq[ok] / bpol_file[ok] - 1).max(), np.median(np.abs(bpol_eq[ok] / bpol_file[ok] - 1))))
    grad[ok] *= (bpol_file[ok] / bpol_eq[ok])[:, None]

    # Flux tubes without their guard cells
    tubes = []
    for s, n in F(g["ftCvP"], g["ftCvP"].size // 2, 2):
        t = g["ftCv"][s - 1:s - 1 + n] - 1
        t = t[t < nCi]
        if t.size:
            tubes.append(t)
    covered = np.sort(np.concatenate(tubes))
    assert np.array_equal(covered, np.arange(nCi)), "every cell must lie in exactly one flux tube"

    fc = F(g["fcCv"], nFc, 2) - 1
    interior_first = fc[:, 0] < nCi
    face_cells = np.where(interior_first[:, None], fc, fc[:, ::-1]).copy()
    assert np.all(face_cells[:, 0] < nCi), "a face without a cell"
    face_cells[face_cells[:, 1] >= nCi, 1] = -1
    lbl = g["fcLbl"].astype(int)
    boundary = face_cells[:, 1] < 0
    assert np.all((lbl != 0) == boundary), "face labels and guard cells disagree"
    kind = np.where(~boundary, flatgrid.KIND_INTERIOR,
                    np.where(lbl == core_label, flatgrid.KIND_CORE, flatgrid.KIND_WALL))
    labels, counts = np.unique(lbl[boundary], return_counts=True)
    print("boundary faces by label:", ", ".join("%d: %d" % lc for lc in zip(labels, counts)))
    return flatgrid.build(vx, vy, vpsi, grad, rbt, cells, tubes, face_vx, face_cells, kind, lbl)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    core = int(sys.argv[sys.argv.index("--core") + 1]) if "--core" in sys.argv else -21
    if "--core" in sys.argv:
        args.remove(str(core))
    grid = convert(args[0], args[1], core)
    print("%d cells + %d ghost cells, %d faces" % (grid["nreal"], grid["nghost"], grid["nfaces"]))
    flatgrid.check(grid)
    flatgrid.write(grid, args[2], order="tube" if "--tube-order" in sys.argv else "angle")
    print("wrote", args[2])
