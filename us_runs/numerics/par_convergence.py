"""Convergence of the parallel operators of the flat-cell grid on the analytic annulus
(numpy reference operators with the coefficients of the grid file, which the C++ reads).

usage: python par_convergence.py out.json

Geometry: annulus of circular flux surfaces, R0 = 1.5 m, r from 0.2 to 0.4 m,
psi = PSI0 r^2 / 2, R B_phi = RBT (tools/unstructured/annulus.py), meshed with skewed
quadrilaterals (skew 0.4), with triangles, or with a fifth of the quadrilaterals split.

Tests, for a smooth field and for an edge-like profile (3 cm decay length), both with
a gradient along the field:
  flow      conduction flow through a face, (Phi/B) b.grad u:
            two-point (centres only) and the form of the grid file (gradient of the
            diamond beside cells that are not quadrilaterals); RMS error over interior
            faces that the field crosses, relative to the largest |b.grad u|
  grad_par  cell value of b.grad u  (usops.grad_par), RMS over cells without a boundary face
  div_par   cell value of B b.grad(u/B)  (usops.div_par), same cells
  solve     steady anisotropic conduction div(k_par b b.grad T + k_perp grad_perp T) + S = 0
            with a manufactured T(r, theta), k_par/k_perp = 1, 1e2, 1e4: RMS error of T
            relative to its range (solution-level test of parallel conduction)
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

sys.path.insert(0, str(Path(__file__).resolve().parent))
import annuli  # noqa: E402
import flatgrid  # noqa: E402
import usops  # noqa: E402

SKEW = 0.4
RES = (4, 8, 16, 32, 64)
RATIOS = (1.0, 1e2, 1e4)
W = annuli.R_OUT - annuli.R_IN


def polar(x):
    rad = x - np.array([annuli.R0, 0.0])
    r = np.hypot(*rad.T)
    th = np.arctan2(rad[:, 1], rad[:, 0])
    e_r = rad / r[:, None]
    e_th = np.stack([-e_r[:, 1], e_r[:, 0]], 1)
    return r, th, e_r, e_th


def fields(name, x):
    """value and gradient (R, Z) of a test field at points x"""
    R, Z = x[:, 0], x[:, 1]
    if name == "smooth":
        k = 9.0
        u = 3.0 + np.sin(k * R) * np.cos(k * Z)
        return u, np.stack([k * np.cos(k * R) * np.cos(k * Z), -k * np.sin(k * R) * np.sin(k * Z)], 1)
    r, th, e_r, e_th = polar(x)
    e = np.exp(-(r - annuli.R_IN) / 0.03)
    a = 1 + 0.2 * np.cos(th)
    u = e * a
    return u, (-u / 0.03)[:, None] * e_r + (e * (-0.2 * np.sin(th)) / r)[:, None] * e_th


def b_dot_grad_lnB(x):
    """b.grad(ln B): B^2 = (PSI0^2 r^2 + RBT^2) / R^2, and b has no radial part"""
    b, _ = annuli.exact_unit_vectors(x)
    return -b[:, 0] / x[:, 0]


def T_exact(x):
    """Manufactured temperature for the conduction problem: varies along the field"""
    r, th, e_r, e_th = polar(x)
    s = (r - annuli.R_IN) / W
    P = 1 + 0.3 * np.cos(th) + 0.2 * np.sin(2 * th)
    dP = -0.3 * np.sin(th) + 0.4 * np.cos(2 * th)
    T = 2.0 + np.cos(np.pi * s) * P
    dT_dr = -np.pi / W * np.sin(np.pi * s) * P
    dT_dth = np.cos(np.pi * s) * dP
    return T, dT_dr[:, None] * e_r + (dT_dth / r)[:, None] * e_th


def exact_inflow(g, kpar, kperp):
    """Exact conductive flow into cell L through every face (per radian), Gauss quadrature"""
    xg, wg = np.polynomial.legendre.leggauss(10)
    P = np.stack([g["vertex_R"], g["vertex_Z"]], 1)
    v1, v2 = g["face_v1"], g["face_v2"]
    n = np.stack([g["face_nR"], g["face_nZ"]], 1)            # from L to R
    flow = np.zeros(len(v1))
    for s, w in zip(0.5 * (xg + 1), 0.5 * wg):
        x = P[v1] + s * (P[v2] - P[v1])
        _, gT = T_exact(x)
        b, _ = annuli.exact_unit_vectors(x)
        bn, bg = np.einsum("ij,ij->i", b, n), np.einsum("ij,ij->i", b, gT)
        flow += w * (kpar * bn * bg + kperp * (np.einsum("ij,ij->i", n, gT) - bn * bg)) * x[:, 0]
    return flow * g["face_length"]


def solve(g, kpar, kperp=1.0, form="grid"):
    """Steady conduction with the coefficients of the grid file (form "grid") or with the
    two-point parallel flow; T held on the inner boundary (ghost cells at the face mid-points
    hold the exact value), no flow through the outer wall (exact for this T).
    Returns the RMS error of T relative to its range."""
    nreal, ntot = g["nreal"], len(g["vol"])
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    x = np.stack([g["R"], g["Z"]], 1)
    interior = kind == flatgrid.KIND_INTERIOR
    known = np.zeros(ntot)
    known[R[~interior]] = T_exact(x[R[~interior]])[0]
    inflow = exact_inflow(g, kpar, kperp)        # into L through each face
    net = np.zeros(ntot)
    np.add.at(net, L, inflow)
    np.add.at(net, R, -inflow)
    rhs = net[:nreal].copy()                     # the discrete net inflow must equal the exact one
    c = kperp * g["face_tiso"] + np.where(interior, kpar * (g["face_kparn"] if form == "grid" else g["face_kpar"]), 0.0)
    v = kperp * g["face_viso"] + np.where(interior & (form == "grid"), kpar * g["face_vpar"], 0.0)
    rows, cols, vals = [], [], []

    def add(i, j, val):                          # coefficient of T_j in the inflow to cell i
        if i >= nreal:
            return
        if j < nreal:
            rows.append(i); cols.append(j); vals.append(val)
        else:
            rhs[i] -= val * known[j]

    ptr, scell, sw = g["face_sptr"], g["face_scell"], g["face_sw"]
    for f in range(len(L)):
        if c[f] == 0 and v[f] == 0:
            continue
        i, j = L[f], R[f]
        add(i, j, c[f]); add(i, i, -c[f])
        if interior[f]:
            add(j, i, c[f]); add(j, j, -c[f])
        if v[f] != 0:
            for k in range(ptr[f], ptr[f + 1]):
                add(i, scell[k], v[f] * sw[k])
                if interior[f]:
                    add(j, scell[k], -v[f] * sw[k])
    A = sp.csr_matrix((vals, (rows, cols)), shape=(nreal, nreal))
    T = spla.spsolve(A.tocsc(), rhs)
    ex = T_exact(x[:nreal])[0]
    w = g["vol"][:nreal]
    return float(np.sqrt(np.sum(w * (T - ex)**2) / np.sum(w)) / (ex.max() - ex.min()))


def run(kind, n):
    t0 = time.time()
    g = annuli.build(n, 4 * n, skew=SKEW, triangles=(kind == "triangles"),
                     mixed=(0.2 if kind == "mixed" else 0.0))
    nreal = g["nreal"]
    L, R = g["face_L"], g["face_R"]
    xm = np.stack([g["face_Rmid"], g["face_Zmid"]], 1)
    x = np.stack([g["R"], g["Z"]], 1)
    bf, _ = annuli.exact_unit_vectors(xm)
    bc, _ = annuli.exact_unit_vectors(x[:nreal])
    interior = g["face_kind"] == flatgrid.KIND_INTERIOR
    fb = g["face_flux"] / g["face_B"]
    crossed = interior & (np.abs(fb) > 1e-12 * np.abs(fb).max())
    # cells none of whose faces is a boundary face (the boundary closure is first order)
    inner = np.ones(len(g["vol"]), bool)
    inner[L[~interior]] = False
    inner = inner[:nreal]
    out = {"n": n, "cells": int(nreal), "h": float(np.sqrt(np.mean(g["area"][:nreal])))}
    for name in ("smooth", "steep"):
        u, _ = fields(name, x)
        ghost = g["face_kind"] != flatgrid.KIND_INTERIOR
        u[R[ghost]] = fields(name, xm[ghost])[0]          # ghost cells hold the face value
        _, gm = fields(name, xm)
        bg = np.einsum("ij,ij->i", bf, gm)
        exact = fb * bg
        scale = np.abs(bg)[crossed].max()
        rms = lambda a: float(np.sqrt(np.mean(((a - exact) / np.abs(fb))[crossed]**2)) / scale)  # noqa: E731
        two = g["face_kpar"] * (u[R] - u[L])
        dia = g["face_kparn"] * (u[R] - u[L]) + g["face_vpar"] * usops.vertex_difference(g, u)
        uc, gc = fields(name, x[:nreal])
        bgc = np.einsum("ij,ij->i", bc, gc)
        gp = usops.grad_par(g, u)[:nreal]
        dp = usops.div_par(g, u)[:nreal]
        dp_exact = bgc - uc * b_dot_grad_lnB(x[:nreal])
        sc = np.abs(bgc).max()
        out[name] = {
            "flow_two_point": rms(two), "flow_grid": rms(dia),
            "grad_par": float(np.sqrt(np.mean((gp - bgc)[inner]**2)) / sc),
            "div_par": float(np.sqrt(np.mean((dp - dp_exact)[inner]**2)) / sc),
        }
    out["solve"] = {"%g" % k: solve(g, k) for k in RATIOS}
    if kind != "quadrilaterals":
        out["solve_two_point"] = {"%g" % k: solve(g, k, form="two_point") for k in RATIOS}
    out["seconds"] = time.time() - t0
    return out


if __name__ == "__main__":
    res = {}
    for kind in ("quadrilaterals", "triangles", "mixed"):
        res[kind] = []
        for n in RES:
            r = run(kind, n)
            res[kind].append(r)
            print(kind, n, r["cells"], "%.1fs" % r["seconds"],
                  {k: {kk: "%.2e" % vv for kk, vv in v.items()} for k, v in r.items() if isinstance(v, dict)},
                  flush=True)
    json.dump(res, open(sys.argv[1], "w"), indent=1)
