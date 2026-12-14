"""Convergence of the parallel advection operators of the flat-cell grid on the analytic annulus.

usage (from us_runs/): python t57_audit/adv_convergence.py out.json

Same geometry and grids as numerics/par_convergence.py (annulus of circular flux surfaces, R0 = 1.5 m,
r from 0.2 to 0.4 m; skewed quadrilaterals, triangles, a fifth of the quadrilaterals split). The numpy
reference of tools/unstructured/usops.py, which the C++ reproduces to round-off on the TCV grid
(t57_audit/adv_check.py), is applied to smooth fields f and v:

  div_par_mod   Div_par(f v)   = B b.grad(f v / B)      density and pressure equations
  div_par_fvv   Div_par(f v v) = B b.grad(f v v / B)    momentum equation

with the van Albada limiter of this build, the MC limiter (the Hermes-3 default) and first-order face
values. Wave speed of the Lax flux: 1.5 times the largest |v|. Error: RMS over the cells without a
boundary face, relative to the largest exact value. The flux surfaces of the annulus are closed, so the
closure at a tube end (target) is not exercised here.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "numerics"))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / "tools" / "unstructured"))
import annuli  # noqa: E402
import flatgrid  # noqa: E402
import usops  # noqa: E402
import par_convergence as pc  # noqa: E402


def velocity(x):
    R, Z = x[:, 0], x[:, 1]
    a, c = 7.0, 5.0
    v = 0.7 + 0.3 * np.sin(a * R + 2.0) * np.cos(c * Z)
    return v, np.stack([0.3 * a * np.cos(a * R + 2.0) * np.cos(c * Z), -0.3 * c * np.sin(a * R + 2.0) * np.sin(c * Z)], 1)


def run(kind, n):
    g = annuli.build(n, 4 * n, skew=pc.SKEW, triangles=(kind == "triangles"), mixed=(0.2 if kind == "mixed" else 0.0))
    nreal = g["nreal"]
    L, R = g["face_L"], g["face_R"]
    xm = np.stack([g["face_Rmid"], g["face_Zmid"]], 1)
    x = np.stack([g["R"], g["Z"]], 1)
    ghost = g["face_kind"] != flatgrid.KIND_INTERIOR
    inner = np.ones(len(g["vol"]), bool)
    inner[L[ghost]] = False
    inner = inner[:nreal]
    f, _ = pc.fields("smooth", x)
    v, _ = velocity(x)
    f[R[ghost]] = pc.fields("smooth", xm[ghost])[0]          # ghost cells hold the face value
    v[R[ghost]] = velocity(xm[ghost])[0]
    fc, gf = pc.fields("smooth", x[:nreal])
    vc, gv = velocity(x[:nreal])
    b, _ = annuli.exact_unit_vectors(x[:nreal])
    bgf, bgv = np.einsum("ij,ij->i", b, gf), np.einsum("ij,ij->i", b, gv)
    lnB = pc.b_dot_grad_lnB(x[:nreal])
    exact = {"div_par_mod": vc * bgf + fc * bgv - fc * vc * lnB,
             "div_par_fvv": vc * vc * bgf + 2 * fc * vc * bgv - fc * vc * vc * lnB}
    wave = np.full(len(g["vol"]), 1.5 * np.abs(v).max())
    tubes = float(((g["prev"][:nreal] >= 0) & (g["next"][:nreal] >= 0)).mean())
    out = {"n": n, "cells": int(nreal), "h": float(np.sqrt(np.mean(g["area"][:nreal]))), "cells_with_two_tube_neighbours": tubes}
    for op in ("div_par_mod", "div_par_fvv"):
        for label, kw in (("van_albada", {}), ("mc", {"limiter": usops.limiter_mc}), ("first_order", {"second_order": False})):
            num = getattr(usops, op)(g, f, v, wave, **kw)[:nreal]
            out["%s_%s" % (op, label)] = float(np.sqrt(np.mean((num - exact[op])[inner]**2)) / np.abs(exact[op]).max())
    return out


if __name__ == "__main__":
    res = {}
    for kind in ("quadrilaterals", "triangles", "mixed"):
        res[kind] = [run(kind, n) for n in pc.RES]
        print(kind, "(share of cells with two tube neighbours: %.2f)" % res[kind][-1]["cells_with_two_tube_neighbours"])
        keys = [k for k in res[kind][0] if k.startswith("div_")]
        for k in keys:
            e = [r[k] for r in res[kind]]
            h = [r["h"] for r in res[kind]]
            order = [np.log(e[i] / e[i + 1]) / np.log(h[i] / h[i + 1]) for i in range(len(e) - 1)]
            print("   %-24s error %s   order %s" % (k, " ".join("%.2e" % a for a in e), " ".join("%.2f" % o for o in order)), flush=True)
    json.dump(res, open(sys.argv[1], "w"), indent=1)
