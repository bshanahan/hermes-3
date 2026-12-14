"""Parallel advection on triangles with the reconstruction from the actual geometry (numpy operators of
tools/unstructured/usops.py).

usage (from us_runs/): python t57_audit/adv_shift.py [out.json]

Same manufactured test as adv_convergence.py (annulus; quadrilaterals, triangles, mixed; n = 4 ... 64), for
  old                  the operator as it was: the cells of a flux tube taken as evenly spaced and on one
                       flux surface, as on a structured grid
  geometric            usops.reconstruct_geometric in the irregular cells (triangles and their tube neighbours):
                       actual distances along the field, values moved across it with the cell's df/dpsi
  geometric, all cells the same in every cell (test; the code keeps the old reconstruction in regular cells)
  ..., MC limiter      with the monotonised-central limiter instead of van Albada
Error: rms over the cells without a boundary face, relative to the largest exact value; "max": the largest.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adv_convergence as ac  # noqa: E402  (sets the paths)
import annuli  # noqa: E402
import flatgrid  # noqa: E402
import usops  # noqa: E402
import par_convergence as pc  # noqa: E402

VARIANTS = (("old", {}),
            ("geometric", {"geometric": True}),
            ("geometric, all cells", {"geometric": "all"}),
            ("geometric, MC limiter", {"geometric": True, "limiter": usops.limiter_mc}))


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
    v, _ = ac.velocity(x)
    f[R[ghost]] = pc.fields("smooth", xm[ghost])[0]
    v[R[ghost]] = ac.velocity(xm[ghost])[0]
    fc, gf = pc.fields("smooth", x[:nreal])
    vc, gv = ac.velocity(x[:nreal])
    b, _ = annuli.exact_unit_vectors(x[:nreal])
    bgf, bgv = np.einsum("ij,ij->i", b, gf), np.einsum("ij,ij->i", b, gv)
    lnB = pc.b_dot_grad_lnB(x[:nreal])
    exact = {"div_par_mod": vc * bgf + fc * bgv - fc * vc * lnB,
             "div_par_fvv": vc * vc * bgf + 2 * fc * vc * bgv - fc * vc * vc * lnB}
    wave = np.full(len(g["vol"]), 1.5 * np.abs(v).max())
    out = {"n": n, "cells": int(nreal), "h": float(np.sqrt(np.mean(g["area"][:nreal]))),
           "irregular": int(usops.par_geometry(g)["par_irregular"].sum())}
    for op in ("div_par_mod", "div_par_fvv"):
        for label, kw in VARIANTS:
            num = getattr(usops, op)(g, f, v, wave, **kw)[:nreal]
            e = (num - exact[op])[inner]
            out["%s | %s" % (op, label)] = float(np.sqrt(np.mean(e**2)) / np.abs(exact[op]).max())
            out["%s | %s | max" % (op, label)] = float(np.abs(e).max() / np.abs(exact[op]).max())
    return out


if __name__ == "__main__":
    res = {}
    for kind in ("quadrilaterals", "triangles", "mixed"):
        res[kind] = [run(kind, n) for n in pc.RES]
        print(kind)
        for k in [k for k in res[kind][0] if k.startswith("div_")]:
            e = [r[k] for r in res[kind]]
            h = [r["h"] for r in res[kind]]
            order = [np.log(e[i] / e[i + 1]) / np.log(h[i] / h[i + 1]) for i in range(len(e) - 1)]
            print("   %-50s error %s   order %s" % (k, " ".join("%.2e" % a for a in e), " ".join("%5.2f" % o for o in order)), flush=True)
    if len(sys.argv) > 1:
        json.dump(res, open(sys.argv[1], "w"), indent=1)
