"""Manufactured-solution test of the drift operators of the flat-cell code.

usage (from us_runs/numerics): python drift_mms.py drift_mms.json [resolutions, default 8,16,32,64,128]

On the analytic annulus (circular flux surfaces, psi = PSI0 r^2/2, R Bt = RBT), skewed
quadrilaterals and triangles, with a manufactured potential phi, density n and
temperature T, the reference operators of tools/unstructured/usops.py (which the C++
operators reproduce) are compared with the exact values:

  exb_flow   E x B volume flow through every face,  int (R Bt / B^2) dphi along the face
  exb_div    Div(n v_E) per cell, first-order (upwind) and second-order face values
  mag_div    Div(n T curl(b/B)) per cell (the magnetic-drift flux and current)
  surface    net E x B particle flow through each flux surface, error relative to the
             gross flow through it (sum of |flow| over its faces)
  solution   the steady density of  Div(n v_E) - Div(D grad_perp n) = S  (D = 1 m^2/s, cell
             Peclet number about 1 to 10) against the manufactured one: upwind fluxes
             solved directly, second-order (limited) fluxes by defect correction. This is
             the test that decides: on triangles the upwind divergence applied to the exact
             field does not converge (a known property of finite volumes on such cells),
             and only the solution error tells whether the scheme does.

Exact cell values come from the divergence theorem, with Gauss quadrature of the exact
flux on every edge. The fields are flux functions on both boundaries, so that the core
boundary condition (one value per surface) and the wall (no E x B flow along it) are
consistent with them. Errors are L2 norms over all cells (faces), relative to the norm of
the exact field.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools" / "unstructured"))
import annuli  # noqa: E402
import flatgrid  # noqa: E402
import usops  # noqa: E402

W = annuli.R_OUT - annuli.R_IN
XG, WG = np.polynomial.legendre.leggauss(10)
XG, WG = 0.5 * (XG + 1), 0.5 * WG


def polar(x):
    rad = x - np.array([annuli.R0, 0.0])
    r = np.hypot(*rad.T)
    th = np.arctan2(rad[:, 1], rad[:, 0])
    e_r = rad / r[:, None]
    e_th = np.stack([-e_r[:, 1], e_r[:, 0]], 1)
    return r, th, e_r, e_th


def field(x, radial, dradial, amp, ang, dang):
    """f = radial(s) + amp * 4 s (1 - s) * ang(theta), and its gradient (R, Z)"""
    r, th, e_r, e_th = polar(x)
    s = (r - annuli.R_IN) / W
    env, denv = 4 * s * (1 - s), 4 * (1 - 2 * s) / W
    f = radial(s) + amp * env * ang(th)
    df_dr = dradial(s) / W + amp * denv * ang(th)
    df_dth = amp * env * dang(th)
    return f, df_dr[:, None] * e_r + (df_dth / r)[:, None] * e_th


def phi(x):      # [V]
    return field(x, lambda s: 100.0 * (1 - s), lambda s: -100.0 + 0 * s, 50.0,
                 lambda t: np.cos(t) + 0.5 * np.sin(2 * t), lambda t: -np.sin(t) + np.cos(2 * t))


def dens(x):     # [1e19 m^-3]
    return field(x, lambda s: 1.5 - 0.5 * s, lambda s: -0.5 + 0 * s, 0.3,
                 lambda t: np.cos(t - 0.7), lambda t: -np.sin(t - 0.7))


def temp(x):     # [eV]
    return field(x, lambda s: 100.0 - 50.0 * s, lambda s: -50.0 + 0 * s, 30.0,
                 lambda t: np.sin(t), lambda t: np.cos(t))


def w_drift(x):
    """R Bt / B^2 and its gradient"""
    r, th, e_r, e_th = polar(x)
    R = x[:, 0]
    B2 = (annuli.PSI0 * r)**2 / R**2 + annuli.RBT**2 / R**2
    w = annuli.RBT / B2                                  # = RBT R^2 / (PSI0^2 r^2 + RBT^2)
    den = (annuli.PSI0 * r)**2 + annuli.RBT**2
    dw_dR = annuli.RBT * 2 * R / den
    dw_dr = -annuli.RBT * R**2 * 2 * annuli.PSI0**2 * r / den**2
    grad = dw_dr[:, None] * e_r
    grad[:, 0] += dw_dR
    return w, grad


def exact_face_flows(g):
    """Exact E x B volume flow, E x B particle flow and magnetic-drift flow of n T through
    every face, from cell L to cell R (per radian)"""
    P = np.stack([g["vertex_R"], g["vertex_Z"]], 1)
    v1, v2 = g["face_v1"], g["face_v2"]
    t = P[v2] - P[v1]
    # the stored normal is (t_Z, -t_R) or its opposite: the sign of the stored drift tells
    orient = np.sign(g["face_drift"])
    vol_flow, n_flow, mag_flow = np.zeros(len(v1)), np.zeros(len(v1)), np.zeros(len(v1))
    for s, wq in zip(XG, WG):
        x = P[v1] + s * t
        w, gw = w_drift(x)
        _, gphi = phi(x)
        n, _ = dens(x)
        T, _ = temp(x)
        dphi = np.einsum("ij,ij->i", gphi, t)
        vol_flow += wq * w * dphi
        n_flow += wq * n * w * dphi
        mag_flow += -wq * n * T * np.einsum("ij,ij->i", gw, t)
    return orient * vol_flow, orient * n_flow, orient * mag_flow


def divergence(g, flow):
    out = np.zeros(len(g["vol"]))
    np.add.at(out, g["face_L"], flow)
    np.add.at(out, g["face_R"], -flow)
    return (out / g["vol"])[:g["nreal"]]


def l2(g, num, ex):
    w = g["vol"][:g["nreal"]]
    return float(np.sqrt((w * (num - ex)**2).sum() / (w * ex**2).sum()))


def run(nr, triangles):
    g = annuli.build(nr, 4 * nr, skew=0.4, triangles=triangles)
    nreal = g["nreal"]
    x = np.stack([g["R"], g["Z"]], 1)                    # ghost cells sit at their face mid-points
    f_phi, f_n, f_T = phi(x)[0], dens(x)[0], temp(x)[0]
    ex_vol, ex_n, ex_mag = exact_face_flows(g)
    interior = g["face_kind"] == 0
    flow = usops.flow_exb(g, f_phi)
    out = {"h": float(np.sqrt(np.pi * (annuli.R_OUT**2 - annuli.R_IN**2) / nreal)), "cells": int(nreal)}
    out["exb_flow"] = float(np.sqrt(((flow - ex_vol)[interior]**2).sum() / (ex_vol[interior]**2).sum()))
    ex_div = divergence(g, ex_n)
    for order, second in (("first", False), ("second", True)):
        out["exb_div_" + order] = l2(g, usops.div_f_flow(g, f_n, flow, second_order=second)[:nreal], ex_div)
    # magnetic drift: the flow carries n, at the face temperature, as Unstructured::flowMagneticDrift
    core, wall = g["face_kind"] == 1, g["face_kind"] == 2
    Tcore = (g["face_area"][core] * f_T[g["face_R"][core]]).sum() / g["face_area"][core].sum()
    Tface = np.where(core, Tcore, 0.5 * (f_T[g["face_L"]] + f_T[g["face_R"]]))
    mflow = np.where(wall, 0.0, Tface * g["face_curl"])
    ex_mag = np.where(wall, 0.0, ex_mag)                 # no magnetic drift flow through the wall in the code
    ex_mdiv = divergence(g, ex_mag)
    for order, second in (("first", False), ("second", True)):
        out["mag_div_" + order] = l2(g, usops.div_f_flow(g, f_n, mflow, second_order=second)[:nreal], ex_mdiv)
    # net E x B particle flow through each flux surface (faces with no magnetic flux through them)
    aligned = interior & (np.abs(g["face_flux"]) < 1e-12 * np.abs(g["face_flux"]).max())
    nflow = flow * usops.drift_face_values(g, f_n, flow, second_order=True)
    psi_f = 0.5 * (g["psi"][g["face_L"]] + g["psi"][g["face_R"]])
    worst, worst_exact = 0.0, 0.0
    for p in np.unique(np.round(psi_f[aligned], 9)):
        m = aligned & (np.abs(psi_f - p) < 1e-8)
        sgn = np.sign(g["psi"][g["face_R"][m]] - g["psi"][g["face_L"][m]])      # outward
        worst = max(worst, abs((sgn * (nflow - ex_n)[m]).sum()) / np.abs(ex_n[m]).sum())
    out["surface"] = float(worst)
    out.update(solution(g, flow, ex_n, f_n))
    return out


D_PERP = 1.0


def solution(g, flow, ex_n, n_exact):
    """Steady Div(n v_E) - Div(D grad_perp n) = S with the E x B flows `flow` of the scheme,
    S from the exact fluxes; n fixed on the core boundary, nothing through the wall."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    nreal, ntot = g["nreal"], len(g["vol"])
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    interior, core, wall = kind == 0, kind == 1, kind == 2
    P = np.stack([g["vertex_R"], g["vertex_Z"]], 1)
    t = P[g["face_v2"]] - P[g["face_v1"]]
    nrm = np.stack([g["face_nR"], g["face_nZ"]], 1)
    # exact diffusive outflow L -> R through every face that is not wall
    dif = np.zeros(len(L))
    for sq, wq in zip(XG, WG):
        x = P[g["face_v1"]] + sq * t
        _, gn = dens(x)
        dif += wq * (-D_PERP * np.einsum("ij,ij->i", gn, nrm)) * x[:, 0]
    dif *= g["face_length"]
    dif[wall] = 0.0
    S = np.zeros(ntot)
    np.add.at(S, L, ex_n + dif)
    np.add.at(S, R, -(ex_n + dif))
    known = np.zeros(ntot)
    known[R[core]] = n_exact[R[core]]

    def assemble(upwind_flow):
        rows, cols, vals = [], [], []
        rhs = S[:nreal].copy()

        def add(i, j, v):                 # coefficient of n_j in the outflow from cell i
            if i >= nreal:
                return
            if j < nreal:
                rows.append(i); cols.append(j); vals.append(v)
            else:
                rhs[i] -= v * known[j]
        for f in range(len(L)):
            i, j = L[f], R[f]
            a = upwind_flow[f]
            up = i if (a >= 0 or wall[f]) else j
            add(i, up, a)
            if interior[f]:
                add(j, up, -a)
            if wall[f]:
                continue
            c = D_PERP * g["face_tiso"][f]           # outflow from i: -c (n_j - n_i) - D viso (n_v2 - n_v1)
            add(i, j, -c); add(i, i, c)
            if interior[f]:                          # the same flow enters j
                add(j, j, c); add(j, i, -c)
            for k in range(g["face_sptr"][f], g["face_sptr"][f + 1]):
                v = -D_PERP * g["face_viso"][f] * g["face_sw"][k]
                add(i, g["face_scell"][k], v)
                if interior[f]:
                    add(j, g["face_scell"][k], -v)
        return sp.csr_matrix((vals, (rows, cols)), shape=(nreal, nreal)).tocsc(), rhs

    A, rhs = assemble(flow)
    lu = spla.splu(A)
    n1 = lu.solve(rhs)
    full = known.copy()
    full[:nreal] = n1
    out = {"solution_first": l2(g, n1, n_exact[:nreal])}
    # second-order face values by defect correction on the upwind matrix
    n2 = n1.copy()
    for it in range(200):
        full[:nreal] = n2
        defect = (flow * (usops.drift_face_values(g, full, flow, second_order=True)
                          - usops.drift_face_values(g, full, flow, second_order=False)))
        d = np.zeros(ntot)
        np.add.at(d, L, defect)
        np.add.at(d, R, -defect)
        new = lu.solve(rhs - d[:nreal])
        change = np.abs(new - n2).max() / np.abs(new).max()
        n2 = 0.5 * n2 + 0.5 * new
        if change < 1e-10:
            break
    out["solution_second"] = l2(g, n2, n_exact[:nreal])
    out["defect_iterations"] = it + 1
    return out


if __name__ == "__main__":
    res = [int(v) for v in sys.argv[2].split(",")] if len(sys.argv) > 2 else [8, 16, 32, 64, 128]
    result = {}
    for tri in (False, True):
        name = "triangles" if tri else "quadrilaterals"
        result[name] = []
        for nr in res:
            r = run(nr, tri)
            result[name].append(r)
            print("%-14s nr %3d h %5.1f mm | ExB flow %.2e | Div(n v_E) upwind %.2e second %.2e | Div(n T curl b/B) upwind %.2e second %.2e | surface %.2e | solution upwind %.2e second %.2e (%d it)"
                  % (name, nr, 1e3 * r["h"], r["exb_flow"], r["exb_div_first"], r["exb_div_second"], r["mag_div_first"],
                     r["mag_div_second"], r["surface"], r["solution_first"], r["solution_second"], r["defect_iterations"]), flush=True)
        a, b = result[name][-2], result[name][-1]
        print("   observed order (last two): " + ", ".join(
            "%s %.2f" % (k, np.log(a[k] / b[k]) / np.log(a["h"] / b["h"])) for k in a if k not in ("h", "cells", "defect_iterations")))
    json.dump(result, open(sys.argv[1], "w"), indent=1)
