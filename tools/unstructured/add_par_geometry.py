"""Add to a flat-cell grid file what the parallel advection needs where the cells are not
those of a structured grid (triangles, cells next to a triangle).

usage: python add_par_geometry.py <grid file> <new grid file>

The reconstruction along a flux tube (Unstructured::reconstruct) takes the cells of a tube as
evenly spaced and on one flux surface, as on a structured grid. The centre of a triangle lies
off the flux surface of its neighbours and at an uneven distance; there the face values are
then wrong at first order, and the dissipative part of the flux does not converge. With
unstructured:par_geometric = true Hermes-3 uses the actual geometry in those cells. This tool
writes it (usops.par_geometry gives the meaning of each array):

  us_face_psi                         psi at the middle of every face (mean of its two vertices)
  us_par_irregular                    cells that use the geometry
  us_par_s_prev, us_par_s_next        position of the two tube neighbours along the field [m]
  us_par_sf_prev, us_par_sf_next      position of the two tube-side faces [m]
  us_par_dpsi_prev, us_par_dpsi_next  psi of the neighbours minus psi of the cell
  us_par_dpsi_fprev, us_par_dpsi_fnext   psi of the faces minus psi of the cell
  us_par_dptr, us_par_dcell, us_par_dw   df/dpsi of the cell as weights on its neighbours
  us_jac_rowptr, us_jac_cols          the solver's Jacobian pattern, extended by the new dependencies

psi at the vertices is not in the grid file. It is recovered from the magnetic flux through
the faces (the difference of psi between the two vertices of a face) and one boundary value,
and checked against psi of every cell (the mean of its vertices).
"""
import sys
from collections import deque
from pathlib import Path

import netCDF4
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import flatgrid  # noqa: E402
import usops  # noqa: E402


def vertex_psi(g):
    """psi at every vertex from the face fluxes and the ghost value of one boundary face (the mean
    of its two vertices). The stored flux is along the stored normal (from L to R); along the
    normal (t_Z, -t_R) of the face from vertex 1 to vertex 2 it is psi_v1 - psi_v2."""
    v1, v2 = g["face_v1"], g["face_v2"]
    tR, tZ = g["vertex_R"][v2] - g["vertex_R"][v1], g["vertex_Z"][v2] - g["vertex_Z"][v1]
    diff = np.where(tZ * g["face_nR"] - tR * g["face_nZ"] >= 0, 1.0, -1.0) * g["face_flux"]    # psi_v1 - psi_v2
    nv = len(g["vertex_R"])
    nbr = [[] for _ in range(nv)]
    for i in range(len(v1)):
        nbr[v1[i]].append((v2[i], -diff[i]))
        nbr[v2[i]].append((v1[i], diff[i]))
    start = int(np.flatnonzero(g["face_kind"] != 0)[0])
    psi = np.full(nv, np.nan)
    psi[v1[start]] = g["psi"][g["face_R"][start]] + 0.5 * diff[start]
    todo = deque([v1[start]])
    while todo:
        a = todo.popleft()
        for b, d in nbr[a]:
            if np.isnan(psi[b]):
                psi[b] = psi[a] + d
                todo.append(b)
    if np.isnan(psi).any():
        raise SystemExit("%d vertices are not connected to the rest" % np.isnan(psi).sum())
    return psi, diff


def main(src, dst):
    g = flatgrid.read(src)
    nreal = g["nreal"]
    vpsi, diff = vertex_psi(g)
    cv = np.asarray(g["cell_vertices"])
    mean = np.array([vpsi[c[c >= 0]].mean() for c in cv[:nreal]])
    span = np.ptp(g["psi"][:nreal])
    err_cell = np.abs(mean - g["psi"][:nreal]).max() / span
    fpsi = 0.5 * (vpsi[g["face_v1"]] + vpsi[g["face_v2"]])
    bnd = g["face_kind"] != 0
    err_ghost = np.abs(fpsi[bnd] - g["psi"][g["face_R"][bnd]]).max() / span
    err_flux = np.abs(vpsi[g["face_v1"]] - vpsi[g["face_v2"]] - diff).max() / span
    print("psi at the vertices recovered: largest mismatch with the cell values %.1e, the boundary-face values %.1e, "
          "the face fluxes %.1e (of the psi range)" % (err_cell, err_ghost, err_flux))
    exact = max(err_cell, err_ghost, err_flux) < 1e-9
    if not exact:
        # e.g. a structured grid recast as flat cells, whose psi comes from the cell centres
        print("psi at the vertices is not consistent with the grid file: psi of a face taken as the mean of its two cells")
        L, R = g["face_L"], g["face_R"]
        fpsi = np.where(bnd, g["psi"][R], 0.5 * (g["psi"][L] + g["psi"][R]))
    g["face_psi"] = fpsi
    q = usops.par_geometry(g)
    irregular = q["par_irregular"] > 0
    tri = (cv[:nreal] >= 0).sum(1) == 3
    print("%d of %d cells use the geometry: %d triangles (of %d), %d other cells"
          % (irregular.sum(), nreal, (irregular[:nreal] & tri).sum(), tri.sum(), (irregular[:nreal] & ~tri).sum()))
    if irregular.any() and not exact:
        raise SystemExit("irregular cells need psi at the vertices")

    s_of_l, N = g["storage_index"], g["nstorage"]

    def storage(a, dtype):
        out = np.zeros(N, dtype)
        out[s_of_l] = a
        return out

    rows = np.repeat(np.arange(len(g["vol"])), np.diff(q["par_dptr"]))
    order = np.argsort(s_of_l[rows], kind="stable")
    dptr = np.concatenate([[0], np.cumsum(storage(np.diff(q["par_dptr"]), int))])
    dcell_s = s_of_l[q["par_dcell"]][order] if len(order) else np.zeros(1, int)
    dw_s = q["par_dw"][order] if len(order) else np.zeros(1)

    # Pattern of the Jacobian for the solver's preconditioner: the residual of a cell depends on
    # the face states of its two tube neighbours, hence on the cells of their df/dpsi
    with netCDF4.Dataset(src) as a:
        rowptr, cols = np.asarray(a["us_jac_rowptr"][:]), np.asarray(a["us_jac_cols"][:])
        kind_s = np.asarray(a["us_kind"][:])
        prev_s, next_s = np.asarray(a["us_prev"][:]), np.asarray(a["us_next"][:])
    rows = [set(cols[rowptr[c]:rowptr[c + 1]].tolist()) for c in range(N)]
    before = sum(len(r) for r in rows)
    irregular_s = storage(q["par_irregular"], int)
    for c in np.flatnonzero(irregular_s):
        need = [int(j) for j in dcell_s[dptr[c]:dptr[c + 1]] if kind_s[j] == flatgrid.KIND_INTERIOR]
        for r in (c, prev_s[c], next_s[c]):
            if r >= 0 and kind_s[r] == flatgrid.KIND_INTERIOR:
                for j in need:
                    rows[r].add(j)
                    rows[j].add(int(r))
    rows = [sorted(r) for r in rows]
    new_rowptr = np.concatenate([[0], np.cumsum([len(r) for r in rows])])
    new_cols = np.concatenate([np.asarray(r, int) for r in rows])
    print("Jacobian pattern: %d entries, %d added" % (len(new_cols), len(new_cols) - before))

    with netCDF4.Dataset(src) as a, netCDF4.Dataset(dst, "w", format=a.data_model) as d:
        d.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
        for name, dim in a.dimensions.items():
            d.createDimension(name, len(new_cols) if name == "us_jac" else len(dim))
        for name, v in a.variables.items():
            out = d.createVariable(name, v.datatype, v.dimensions)
            out.setncatts({k: v.getncattr(k) for k in v.ncattrs()})
            out[...] = new_rowptr if name == "us_jac_rowptr" else (new_cols if name == "us_jac_cols" else v[...])
        v = d.createVariable("us_face_psi", "f8", ("us_face",))
        v[:] = fpsi
        v = d.createVariable("us_par_irregular", "i4", ("us_cell",))
        v[:] = irregular_s
        for name in ("s_prev", "s_next", "sf_prev", "sf_next", "dpsi_prev", "dpsi_next", "dpsi_fprev", "dpsi_fnext"):
            v = d.createVariable("us_par_" + name, "f8", ("us_cell",))
            v[:] = storage(q["par_" + name], float)
        d.createDimension("us_cellptr", N + 1)
        d.createDimension("us_par_stencil", len(dcell_s))
        v = d.createVariable("us_par_dptr", "i4", ("us_cellptr",))
        v[:] = dptr
        v = d.createVariable("us_par_dcell", "i4", ("us_par_stencil",))
        v[:] = dcell_s
        v = d.createVariable("us_par_dw", "f8", ("us_par_stencil",))
        v[:] = dw_s
    print("wrote", dst)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
