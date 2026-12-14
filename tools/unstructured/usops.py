"""numpy reference implementation of the flat-cell operators (SI units).

Independent of the C++ in src/unstructured.cxx; used to check it.
Fields have one value per cell, ghosts included.
"""
import numpy as np


def _scatter(g, flow, boundary_into_L_only=True):
    """Divergence from face flows L->R: result = -(net outflow)/vol"""
    n = len(g["vol"])
    out = np.zeros(n)
    np.add.at(out, g["face_L"], flow)
    np.add.at(out, g["face_R"], -flow)
    out /= g["vol"]
    out[g["nreal"]:] = 0.0
    return out


def vertex_difference(g, f):
    """Value at vertex 2 minus value at vertex 1 of every face, from the cell stencils"""
    ptr = g["face_sptr"]
    face = np.repeat(np.arange(len(ptr) - 1), np.diff(ptr))
    out = np.zeros(len(ptr) - 1)
    np.add.at(out, face, g["face_sw"] * f[g["face_scell"]])
    return out


def face_gradient(g, f, isotropic=False, skew=False, limit=1.0, smooth=1.0, harmonic=True,
                  power=2.0, scale="positive"):
    """Transmissibility times the difference of f across every face.

    skew: add the vertex correction C, bounded as in the C++
    (Unstructured::correctedGradient): C / (1 + |C/M|^power)^(1/power) with
        M = limit * sqrt(A^2 + (smooth * trans * h)^2),
    A the two-point term and h the harmonic (or arithmetic) mean of |f| in the
    two cells (limit=None: no bound). The defaults are those of the code
    (unstructured:skew_limit, skew_smooth, skew_harmonic_mean, skew_bound_power);
    smooth=0.05, harmonic=False is the bound of the first version.
    scale: what kind of field f is (Unstructured::Scale): "positive" (harmonic
    mean), "log" (h = 1) or "signed" (root mean square); only with harmonic=True.
    """
    L, R = g["face_L"], g["face_R"]
    trans = g["face_tiso"] if isotropic else g["face_tperp"]
    two_point = trans * (f[R] - f[L])
    if not skew:
        return two_point
    corr = (g["face_viso"] if isotropic else g["face_vperp"]) * vertex_difference(g, f)
    if limit is None:
        return two_point + corr
    a, b = np.abs(f[L]), np.abs(f[R])
    if not harmonic:
        h = 0.5 * (a + b)
    elif scale == "positive":
        h = 2 * a * b / (a + b + 1e-300)
    elif scale == "log":
        h = np.ones_like(a)
    elif scale == "signed":
        h = np.sqrt(0.5 * (f[L]**2 + f[R]**2))
    else:
        raise ValueError(scale)
    bound = limit * np.sqrt(two_point**2 + (smooth * h * trans)**2)
    if power == 2.0:
        return two_point + corr * bound / np.sqrt(bound**2 + corr**2 + 1e-300)
    r = np.abs(corr) / (bound + 1e-300)
    return two_point + corr / (1 + r**power)**(1.0 / power)


def div_a_grad_perp_upwind(g, a, f, isotropic=False, skew=False, limit=1.0, smooth=1.0,
                           harmonic=True, power=2.0):
    L, R = g["face_L"], g["face_R"]
    grad = face_gradient(g, f, isotropic, skew, limit, smooth, harmonic, power)
    flow_into_L = grad * np.where(grad > 0, a[R], a[L])
    return _scatter(g, flow_into_L)


def wall_loss(g, a, f, inv_length):
    """Loss through wall faces with a decay length; returns the (negative) source"""
    wall = g["face_kind"] == 2
    L = g["face_L"]
    bn_pol = np.minimum(1.0, np.abs(g["face_flux"]) / (g["face_area"] * np.maximum(g["face_Bp"], 1e-30)))
    out = np.where(wall, a[L] * f[L] * g["face_area"] * np.sqrt(1 - bn_pol**2) * inv_length, 0.0)
    res = np.zeros(len(g["vol"]))
    np.add.at(res, L, -out)
    res /= g["vol"]
    res[g["nreal"]:] = 0.0
    return res


def div_par_k_grad_par(g, K, f):
    L, R = g["face_L"], g["face_R"]
    flow_into_L = 0.5 * (K[L] + K[R]) * g["face_kpar"] * (f[R] - f[L])
    flow_into_L[g["face_kind"] != 0] = 0.0
    return _scatter(g, flow_into_L)


def div_par(g, f):
    L, R = g["face_L"], g["face_R"]
    fb = g["face_flux"] / g["face_B"]
    face = np.where(g["face_kind"] != 0, f[R], 0.5 * (f[L] + f[R]))
    return -_scatter(g, -face * fb) * -1 if False else _scatter(g, face * fb)


def grad_par(g, f):
    L, R = g["face_L"], g["face_R"]
    fb = g["face_flux"] / g["face_B"]
    n = len(g["vol"])
    out = np.zeros(n)
    half = np.where(g["face_kind"] != 0, 1.0, 0.5) * (f[R] - f[L]) * fb
    np.add.at(out, L, half)
    interior = g["face_kind"] == 0
    np.add.at(out, R[interior], half[interior])
    out /= g["vol"]
    out[g["nreal"]:] = 0.0
    return out


def div_a_grad_perp(g, a, f, skew=False, limit=1.0, smooth=1.0, harmonic=True, power=2.0):
    """Div(a Grad_perp f) with the mean coefficient at each face, full grad_perp"""
    L, R = g["face_L"], g["face_R"]
    flow_into_L = 0.5 * (a[L] + a[R]) * face_gradient(g, f, True, skew, limit, smooth, harmonic,
                                                      power)
    return _scatter(g, flow_into_L)


def grad_perp_sq(g, f):
    """|Grad_perp f|^2 at real cells from a Green-Gauss gradient in the poloidal plane"""
    L, R = g["face_L"], g["face_R"]
    n = len(g["vol"])
    boundary = g["face_kind"] != 0
    face = np.where(boundary, f[R], 0.5 * (f[L] + f[R])) * g["face_length"]
    gR, gZ = np.zeros(n), np.zeros(n)
    np.add.at(gR, L, face * g["face_nR"])
    np.add.at(gZ, L, face * g["face_nZ"])
    np.add.at(gR, R[~boundary], -(face * g["face_nR"])[~boundary])
    np.add.at(gZ, R[~boundary], -(face * g["face_nZ"])[~boundary])
    gR, gZ = gR / g["area"], gZ / g["area"]
    par = g["bR"] * gR + g["bZ"] * gZ
    out = np.maximum(gR**2 + gZ**2 - par**2, 0.0)
    out[g["nreal"]:] = 0.0
    return out


def flow_exb(g, phi, through_wall=True, phi_width=0.0):
    """E x B volume flow through every face, from L to R. Through wall faces only
    the flow into the wall is kept (none if `through_wall` is false); with
    `phi_width` [V] that cut-off is smooth, as in Hermes-3 (1e-3 * Tnorm)."""
    flow = g["face_drift"] * vertex_difference(g, phi)
    wall = g["face_kind"] == 2
    width = phi_width * np.abs(g["face_drift"][wall])
    flow[wall] = 0.5 * (flow[wall] + np.sqrt(flow[wall]**2 + width**2)) if through_wall else 0.0
    return flow


def cell_gradient(g, f):
    """Green-Gauss gradient (R, Z) in every real cell, as Unstructured::cellGradient"""
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    n = len(g["vol"])
    bnd = kind != 0
    w = np.where(bnd, f[R], 0.5 * (f[L] + f[R])) * g["face_length"]
    sR, sZ = np.zeros(n), np.zeros(n)
    np.add.at(sR, L, w * g["face_nR"])
    np.add.at(sZ, L, w * g["face_nZ"])
    np.add.at(sR, R[~bnd], -(w * g["face_nR"])[~bnd])
    np.add.at(sZ, R[~bnd], -(w * g["face_nZ"])[~bnd])
    real = np.arange(n) < g["nreal"]
    gR, gZ = np.zeros(n), np.zeros(n)
    gR[real] = sR[real] / g["area"][real]
    gZ[real] = sZ[real] / g["area"][real]
    return gR, gZ


def limited_face_value(fc, fd, two_g_dot_d):
    """Face value from the upwind cell, TVD with a smoothed van Albada limiter
    (as limitedFaceValue in src/unstructured.cxx)"""
    b = fd - fc
    a = two_g_dot_d - b
    scale = 1e-6 * (np.abs(fc) + np.abs(fd)) + 1e-300
    ab = a * b
    positive = 0.5 * (ab + np.sqrt(ab**2 + scale**4))
    return fc + 0.5 * positive * (a + b) / (a**2 + b**2 + scale**2 + 1e-300)


def drift_face_values(g, f, flow, phi_width=0.0, second_order=True, n=None, n_blend=0.0):
    """Value of f carried by a drift flow through every face, as Unstructured::Div_f_flow.
    With a density n and n_blend > 0 the second-order value is blended with the
    upwind one by n_f/(n_f + n_blend), n_f the harmonic mean of the two cells
    (Unstructured::secondOrderWeight)."""
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    core = kind == 1
    fcore = (g["face_area"][core] * f[R[core]]).sum() / g["face_area"][core].sum() if core.any() else 0.0
    width = phi_width * np.abs(g["face_drift"]) if "face_drift" in g else np.zeros_like(flow)
    wL = 0.5 * (1 + flow / np.sqrt(flow**2 + width**2 + 1e-300))
    if second_order:
        gR, gZ = cell_gradient(g, f)
        dR, dZ = g["R"][R] - g["R"][L], g["Z"][R] - g["Z"][L]
        fromL = limited_face_value(f[L], f[R], 2 * (gR[L] * dR + gZ[L] * dZ))
        fromR = limited_face_value(f[R], f[L], -2 * (gR[R] * dR + gZ[R] * dZ))
        inner = wL * fromL + (1 - wL) * fromR
        if n is not None and n_blend > 0:
            nL, nR = np.maximum(n[L], 0), np.maximum(n[R], 0)
            nf = 2 * nL * nR / (nL + nR + 1e-300)
            w = nf / (nf + n_blend)
            inner = (wL * f[L] + (1 - wL) * f[R]) + w * (inner - (wL * f[L] + (1 - wL) * f[R]))
    else:
        inner = wL * f[L] + (1 - wL) * f[R]
    return np.where(core, fcore, np.where(kind == 2, f[L], inner))


def div_f_flow(g, f, flow, phi_width=0.0, second_order=True):
    """Div(f v) for a volume flow through each face (Unstructured::Div_f_flow):
    limited second-order (or upwind) values on interior faces, the
    area-weighted mean of the boundary values on core faces, the value of the
    cell on wall faces."""
    L, R = g["face_L"], g["face_R"]
    value = drift_face_values(g, f, flow, phi_width, second_order)
    out = np.zeros(len(g["vol"]))
    np.add.at(out, L, flow * value)
    np.add.at(out, R, -flow * value)
    out /= g["vol"]
    out[g["nreal"]:] = 0.0
    return out


# ---------------------------------------------------------------------------
# Parallel advection (Unstructured::reconstruct, Div_par_mod, Div_par_fvv)
# ---------------------------------------------------------------------------

def lsq_gradient(g, f):
    """Least-squares gradient (R, Z) in every real cell from the cells and ghost cells across
    its faces, weighted by 1/distance^2. Exact for a linear field on any cell shape."""
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    n = len(g["vol"])
    dR, dZ, df = g["R"][R] - g["R"][L], g["Z"][R] - g["Z"][L], f[R] - f[L]
    w = 1.0 / (dR**2 + dZ**2)
    a11, a12, a22, b1, b2 = (np.zeros(n) for _ in range(5))
    inner = kind == 0
    for cells, sel in ((L, slice(None)), (R[inner], inner)):   # the two signs cancel in every product
        np.add.at(a11, cells, (w * dR * dR)[sel]); np.add.at(a12, cells, (w * dR * dZ)[sel])
        np.add.at(a22, cells, (w * dZ * dZ)[sel])
        np.add.at(b1, cells, (w * dR * df)[sel]); np.add.at(b2, cells, (w * dZ * df)[sel])
    det = a11 * a22 - a12**2
    real = np.arange(n) < g["nreal"]
    gR, gZ = np.zeros(n), np.zeros(n)
    gR[real] = ((a22 * b1 - a12 * b2) / np.where(det != 0, det, 1.0))[real]
    gZ[real] = ((a11 * b2 - a12 * b1) / np.where(det != 0, det, 1.0))[real]
    return gR, gZ


def tube_ghosts(g):
    """Ghost cell that closes the flux tube on the open side of each end cell (-1: none):
    boundary faces crossed by the field, on the side away from the tube neighbour"""
    n = len(g["vol"])
    ghost_prev, ghost_next = np.full(n, -1), np.full(n, -1)
    for f in np.nonzero((g["face_kind"] != 0) & (g["face_up"] >= 0))[0]:
        c, up = g["face_L"][f], g["face_up"][f]
        if up == g["prev"][c] and g["next"][c] < 0:
            ghost_next[c] = g["face_R"][f]
        elif up == g["next"][c] and g["prev"][c] < 0:
            ghost_prev[c] = g["face_R"][f]
    return ghost_prev, ghost_next


def limiter_van_albada(fc, fm, fp):
    """Cell-edge values (towards prev, towards next) with the smoothed van Albada slope"""
    dl, dr = fc - fm, fp - fc
    denom = dl * dl + dr * dr
    eps = 1e-12 * denom + 1e-30
    ab = dl * dr
    ab_pos = 0.5 * (ab + np.sqrt(ab * ab + eps * eps))
    slope = ab_pos * (dl + dr) / (denom + eps)
    return fc - 0.5 * slope, fc + 0.5 * slope


def limiter_mc(fc, fm, fp):
    """Monotonised central slope"""
    dl, dr = fc - fm, fp - fc
    slope = np.where(dl * dr > 0, np.sign(dl) * np.minimum(np.minimum(2 * np.abs(dl), 2 * np.abs(dr)), 0.5 * np.abs(dl + dr)), 0.0)
    return fc - 0.5 * slope, fc + 0.5 * slope


def reconstruct(g, f, ghosts=None, limiter=limiter_van_albada, second_order=True):
    """Values of f at the two tube-side edges of every cell. A ghost cell holds the value at its
    face, so the equivalent guard value is the reflection 2 * ghost - centre.
    The cells of a flux tube are taken as evenly spaced and on one flux surface (as on a
    structured grid): see reconstruct_geometric for cells where that does not hold."""
    ghost_prev, ghost_next = tube_ghosts(g) if ghosts is None else ghosts
    prev, nxt = g["prev"], g["next"]
    ok = (g["kind"] == 0) & ((prev >= 0) | (ghost_prev >= 0)) & ((nxt >= 0) | (ghost_next >= 0))
    if not second_order:
        return f.copy(), f.copy()
    fm = np.where(prev >= 0, f[np.maximum(prev, 0)], 2.0 * f[np.maximum(ghost_prev, 0)] - f)
    fp = np.where(nxt >= 0, f[np.maximum(nxt, 0)], 2.0 * f[np.maximum(ghost_next, 0)] - f)
    lo, hi = limiter(f, fm, fp)
    return np.where(ok, lo, f), np.where(ok, hi, f)


def par_geometry(g, tolerance=0.01, everywhere=False):
    """What the reconstruction along a flux tube needs where the cells are not those of a
    structured grid (Unstructured::reconstruct with unstructured:par_geometric). Per cell:

      par_irregular     1 for a triangle, a cell with a triangle as tube neighbour, or a cell whose
                        tube neighbour lies on another flux surface (psi differs by more than
                        `tolerance` of the psi difference to the neighbouring tube); such a cell
                        must have a neighbour, or the ghost cell that closes the tube, on both sides
      par_s_prev, par_s_next     where the two tube neighbours lie, from the cell centre along the
                        poloidal direction of the field at the cell [m, signed]
      par_sf_prev, par_sf_next   the same for the middle of the two tube-side faces
      par_dpsi_prev, par_dpsi_next     psi of the two neighbours minus psi of the cell
      par_dpsi_fprev, par_dpsi_fnext   psi of the two faces (mean of their vertices) minus psi of the cell
      par_dptr, par_dcell, par_dw      df/dpsi of the cell = sum of dw * (f[dcell] - f[cell]): the
                        least-squares gradient over the cells across its faces, projected on the
                        least-squares gradient of psi (rows of the regular cells are empty)
    """
    key = "_par_geometry_all" if everywhere else "_par_geometry"
    if key in g:
        return g[key]
    n, nreal = len(g["vol"]), g["nreal"]
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    psi, tube = g["psi"], g["tube"]
    if "face_psi" not in g:
        raise ValueError("the grid has no psi at the faces (us_face_psi): tools/unstructured/add_par_geometry.py")
    fpsi = g["face_psi"]
    inner = kind == 0
    ghost_prev, ghost_next = tube_ghosts(g)
    nb_prev = np.where(g["prev"] >= 0, g["prev"], ghost_prev)
    nb_next = np.where(g["next"] >= 0, g["next"], ghost_next)
    face_prev, face_next = np.full(n, -1), np.full(n, -1)
    for cells, side in ((L, g["face_side_L"]), (R, g["face_side_R"])):
        up, down = inner & (side > 0), inner & (side < 0)
        face_next[cells[up]] = np.nonzero(up)[0]
        face_prev[cells[down]] = np.nonzero(down)[0]
    for i in np.nonzero(~inner)[0]:
        if ghost_next[L[i]] == R[i]:
            face_next[L[i]] = i
        elif ghost_prev[L[i]] == R[i]:
            face_prev[L[i]] = i
    t = np.hypot(g["bR"], g["bZ"])
    tR, tZ = g["bR"] / np.where(t > 0, t, 1.0), g["bZ"] / np.where(t > 0, t, 1.0)

    def along(R2, Z2, index):
        i = np.maximum(index, 0)
        return np.where(index >= 0, (R2[i] - g["R"]) * tR + (Z2[i] - g["Z"]) * tZ, 0.0)

    def dpsi(values, index):
        return np.where(index >= 0, values[np.maximum(index, 0)] - psi, 0.0)

    q = dict(par_s_prev=along(g["R"], g["Z"], nb_prev), par_s_next=along(g["R"], g["Z"], nb_next),
             par_sf_prev=along(g["face_Rmid"], g["face_Zmid"], face_prev),
             par_sf_next=along(g["face_Rmid"], g["face_Zmid"], face_next),
             par_dpsi_prev=dpsi(psi, nb_prev), par_dpsi_next=dpsi(psi, nb_next),
             par_dpsi_fprev=dpsi(fpsi, face_prev), par_dpsi_fnext=dpsi(fpsi, face_next))

    # Irregular cells
    tri = np.zeros(n, bool)
    tri[:nreal] = (np.asarray(g["cell_vertices"]) >= 0).sum(1)[:nreal] == 3
    d = np.abs(psi[L] - psi[R])
    width = np.full(n, np.inf)
    other = inner & (tube[L] != tube[R])
    np.minimum.at(width, L[other], d[other]); np.minimum.at(width, R[other], d[other])
    same = inner & (tube[L] == tube[R])
    off = same & (d > tolerance * np.minimum(width[L], width[R]))
    bad = tri.copy()
    for a_, b_ in ((L, R), (R, L)):
        bad[a_[same]] |= tri[b_[same]]
        bad[a_[off]] = True
    if everywhere:
        bad[:] = True
    usable = ((g["kind"] == 0) & (np.arange(n) < nreal) & (nb_prev >= 0) & (nb_next >= 0) & (face_prev >= 0)
              & (face_next >= 0) & (q["par_s_prev"] * q["par_s_next"] < 0))
    bad &= usable
    q["par_irregular"] = bad.astype(int)

    # df/dpsi as weights on the differences to the cells across the faces
    dR, dZ = g["R"][R] - g["R"][L], g["Z"][R] - g["Z"][L]
    w = 1.0 / (dR**2 + dZ**2)
    a11, a12, a22, b1, b2 = (np.zeros(n) for _ in range(5))
    dp = psi[R] - psi[L]
    for cells, sel in ((L, slice(None)), (R[inner], inner)):
        np.add.at(a11, cells, (w * dR * dR)[sel]); np.add.at(a12, cells, (w * dR * dZ)[sel])
        np.add.at(a22, cells, (w * dZ * dZ)[sel])
        np.add.at(b1, cells, (w * dR * dp)[sel]); np.add.at(b2, cells, (w * dZ * dp)[sel])
    det = np.where(bad, a11 * a22 - a12**2, 1.0)
    pR, pZ = (a22 * b1 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det         # gradient of psi
    p2 = np.where(bad, pR**2 + pZ**2, 1.0)
    cR, cZ = (a22 * pR - a12 * pZ) / (det * p2), (a11 * pZ - a12 * pR) / (det * p2)   # A^-1 grad psi / |grad psi|^2
    rows, cols, vals = [], [], []
    for cells, across, sign, sel in ((L, R, 1.0, np.ones(len(L), bool)), (R, L, -1.0, inner)):
        m = sel & bad[cells]
        rows.append(cells[m]); cols.append(across[m])
        vals.append((w * (cR[cells] * sign * dR + cZ[cells] * sign * dZ))[m])
    rows, cols, vals = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    order = np.argsort(rows, kind="stable")
    q["par_dptr"] = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=n))])
    q["par_dcell"], q["par_dw"] = cols[order], vals[order]
    g[key] = q
    return q


def cross_field_derivative(g, f, q=None):
    """df/dpsi in the irregular cells (zero elsewhere), with the weights of par_geometry"""
    q = par_geometry(g) if q is None else q
    rows = np.repeat(np.arange(len(g["vol"])), np.diff(q["par_dptr"]))
    out = np.zeros(len(g["vol"]))
    np.add.at(out, rows, q["par_dw"] * (f[q["par_dcell"]] - f[rows]))
    return out


def reconstruct_geometric(g, f, limiter=limiter_van_albada, q=None):
    """Values of f at the middle of the two tube-side faces of every irregular cell, from the
    actual geometry (elsewhere: the cell value). The two neighbour values are moved onto the
    flux surface of the cell centre, f_nb - df/dpsi (psi_nb - psi); the two one-sided gradients
    along the field are limited against each other; the result is taken to each face along the
    field and then across it, + df/dpsi (psi_face - psi).
    On evenly spaced cells of one flux surface this is reconstruct()."""
    q = par_geometry(g) if q is None else q
    ok = q["par_irregular"] > 0
    ghost_prev, ghost_next = tube_ghosts(g)
    ip = np.maximum(np.where(g["prev"] >= 0, g["prev"], ghost_prev), 0)
    jn = np.maximum(np.where(g["next"] >= 0, g["next"], ghost_next), 0)
    D = cross_field_derivative(g, f, q)
    gl = (f[ip] - D * q["par_dpsi_prev"] - f) / np.where(ok, q["par_s_prev"], 1.0)     # df/ds from the side of prev
    gr = (f[jn] - D * q["par_dpsi_next"] - f) / np.where(ok, q["par_s_next"], 1.0)
    lo, hi = limiter(np.zeros_like(f), -gl, gr)                                         # the limiter's slope for (gl, gr)
    slope = hi - lo
    return (np.where(ok, f + slope * q["par_sf_prev"] + D * q["par_dpsi_fprev"], f),
            np.where(ok, f + slope * q["par_sf_next"] + D * q["par_dpsi_fnext"], f))


def _edge(side, centre, at_prev, at_next):
    return np.where(side > 0, at_next, np.where(side < 0, at_prev, centre))


def _face_states(g, f, ghosts, limiter, second_order, geometric, overshoot=0.0):
    """The two states of f at every face, and the two edge values of every cell.
    geometric = False: reconstruct() everywhere. True: reconstruct_geometric() in the irregular
    cells of par_geometry(g), with the state at an interior face kept between the values of its
    two cells. "all": the same with every cell treated as irregular (for tests).
    overshoot (unstructured:par_overshoot): 0 = that hard bound; > 0 = a smooth bound, an excess e
    beyond the nearer cell value becomes e r / (r + e) with r = overshoot |f_L - f_R|; < 0 = no bound."""
    L, R = g["face_L"], g["face_R"]
    sL, sR = g["face_side_L"], g["face_side_R"]
    fm, fp = reconstruct(g, f, ghosts, limiter, second_order)
    use = second_order and geometric is not False
    if use:
        q = par_geometry(g, everywhere=(geometric == "all"))
        irregular = q["par_irregular"] > 0
        gm, gp = reconstruct_geometric(g, f, limiter, q)
        fm, fp = np.where(irregular, gm, fm), np.where(irregular, gp, fp)
    fL, fR = _edge(sL, f[L], fm[L], fp[L]), _edge(sR, f[R], fm[R], fp[R])
    if use:
        inner = g["face_kind"] == 0
        lo, hi = np.minimum(f[L], f[R]), np.maximum(f[L], f[R])
        room = overshoot * (hi - lo)
        for state, cell in ((fL, L), (fR, R)):
            m = inner & irregular[cell]
            if overshoot < 0.0:
                continue
            up, down = np.maximum(state - hi, 0.0), np.maximum(lo - state, 0.0)
            with np.errstate(invalid="ignore", divide="ignore"):
                soft = np.where(up > 0.0, hi + up * room / (room + up), np.where(down > 0.0, lo - down * room / (room + down), state))
            state[m] = soft[m]
    return fL, fR, fm, fp


def div_par_mod(g, f, v, wave, limiter=limiter_van_albada, second_order=True, geometric=False, overshoot=0.0):
    """Div_par(f v) with reconstructed face values and a Lax flux; boundary faces carry the
    ghost values f v. geometric: see _face_states."""
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    fb = g["face_flux"] / g["face_B"]
    ghosts = tube_ghosts(g)
    fL, fR, fm, fp = _face_states(g, f, ghosts, limiter, second_order, geometric, overshoot)
    vL, vR, vm, vp = _face_states(g, v, ghosts, limiter, second_order, geometric, overshoot)
    amax = np.maximum(np.maximum(wave[L], wave[R]), np.maximum(np.abs(v[L]), np.abs(v[R])))
    flux = np.where(fb >= 0.0, 0.5 * fL * (vL + amax) + 0.5 * fR * (vR - amax),
                    0.5 * fR * (vR + amax) + 0.5 * fL * (vL - amax))
    flow = np.where(kind == 0, flux * fb, 0.0)                 # from L to R
    out = np.zeros(len(g["vol"]))
    np.add.at(out, L, flow)
    np.add.at(out, R, -flow)
    np.add.at(out, L, np.where(kind != 0, f[R] * v[R] * fb, 0.0))
    out /= g["vol"]
    out[g["nreal"]:] = 0.0
    return out


def div_par_fvv(g, f, v, wave, fixflux=False, limiter=limiter_van_albada, second_order=True, geometric=False, overshoot=0.0):
    """Div_par(f v v), as div_par_mod; at a tube end the flux is built from the cell-edge values
    with a penalty on the velocity difference to the boundary value"""
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    fb = g["face_flux"] / g["face_B"]
    ghost_prev, ghost_next = ghosts = tube_ghosts(g)
    fL, fR, fm, fp = _face_states(g, f, ghosts, limiter, second_order, geometric, overshoot)
    vL, vR, vm, vp = _face_states(g, v, ghosts, limiter, second_order, geometric, overshoot)
    amax = np.maximum(np.maximum(wave[L], wave[R]), np.maximum(np.abs(v[L]), np.abs(v[R])))
    flux = np.where(fb >= 0.0, 0.5 * fL * (vL + amax) * vL + 0.5 * fR * (vR - amax) * vR,
                    0.5 * fR * (vR + amax) * vR + 0.5 * fL * (vL - amax) * vL)
    flow = np.where(kind == 0, flux * fb, 0.0)
    # Boundary faces
    nb, vb = f[R], v[R]
    at_next, at_prev = ghost_next[L] == R, ghost_prev[L] == R
    fe = np.where(at_next, fp[L], fm[L])
    ve = np.where(at_next, vp[L], vm[L])
    amax_b = np.maximum(np.maximum(wave[L], np.abs(v[L])), np.abs(2.0 * vb - v[L]))
    penalised = fe * ve * ve + np.where(fb >= 0.0, 1.0, -1.0) * amax_b * nb * (ve - vb)
    bflux = np.where(fixflux | ~(at_next | at_prev), nb * vb * vb, penalised)
    out = np.zeros(len(g["vol"]))
    np.add.at(out, L, flow)
    np.add.at(out, R, -flow)
    np.add.at(out, L, np.where(kind != 0, bflux * fb, 0.0))
    out /= g["vol"]
    out[g["nreal"]:] = 0.0
    return out
