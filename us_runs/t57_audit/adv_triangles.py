"""Why the cell values of parallel advection do not converge on triangles (companion of adv_convergence.py).

usage (from us_runs/): python t57_audit/adv_triangles.py

For the triangle and mixed annulus grids (n = 8, 16, 32, 64): error of the cell values with the Lax flux, the same
averaged over each cell and its next neighbour along the flux tube (volume weighted), with a wave speed of zero
(the dissipation then uses |v| only), and with the central flux alone (no dissipation term).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import adv_convergence as ac  # noqa: E402  (sets the paths)
import annuli  # noqa: E402
import usops  # noqa: E402
import par_convergence as pc  # noqa: E402


def case(kind, n):
    g = annuli.build(n, 4 * n, skew=pc.SKEW, triangles=(kind == "triangles"), mixed=(0.2 if kind == "mixed" else 0.0))
    nreal = g["nreal"]
    L, R = g["face_L"], g["face_R"]
    xm = np.stack([g["face_Rmid"], g["face_Zmid"]], 1)
    x = np.stack([g["R"], g["Z"]], 1)
    ghost = g["face_kind"] != 0
    inner = np.ones(len(g["vol"]), bool); inner[L[ghost]] = False; inner = inner[:nreal]
    f, _ = pc.fields("smooth", x); v, _ = ac.velocity(x)
    f[R[ghost]] = pc.fields("smooth", xm[ghost])[0]; v[R[ghost]] = ac.velocity(xm[ghost])[0]
    fc, gf = pc.fields("smooth", x[:nreal]); vc, gv = ac.velocity(x[:nreal])
    b, _ = annuli.exact_unit_vectors(x[:nreal])
    bgf, bgv = np.einsum("ij,ij->i", b, gf), np.einsum("ij,ij->i", b, gv)
    exact = vc * bgf + fc * bgv - fc * vc * pc.b_dot_grad_lnB(x[:nreal])
    rms = lambda e: float(np.sqrt(np.mean(e[inner]**2)) / np.abs(exact).max())   # noqa: E731
    nxt, w = g["next"][:nreal], g["vol"][:nreal]
    j = np.maximum(nxt, 0)
    out = {}
    for label, a in (("Lax flux, wave speed 1.5 max|v|", 1.5 * np.abs(v).max()), ("Lax flux, wave speed 0", 0.0)):
        e = usops.div_par_mod(g, f, v, np.full(len(g["vol"]), a))[:nreal] - exact
        out[label] = (rms(e), rms(np.where(nxt >= 0, (w * e + w[j] * e[j]) / (w + w[j]), e)))
    fb = g["face_flux"] / g["face_B"]
    flow = np.where(g["face_kind"] == 0, 0.5 * (f[L] * v[L] + f[R] * v[R]) * fb, 0.0)
    num = np.zeros(len(g["vol"])); np.add.at(num, L, flow); np.add.at(num, R, -flow)
    e = (num / g["vol"])[:nreal] - exact
    out["central flux, no dissipation"] = (rms(e), rms(np.where(nxt >= 0, (w * e + w[j] * e[j]) / (w + w[j]), e)))
    return out


if __name__ == "__main__":
    for kind in ("triangles", "mixed"):
        res = [case(kind, n) for n in (8, 16, 32, 64)]
        print(kind, "(n = 8, 16, 32, 64)")
        for k in res[0]:
            print("   %-32s cell values %s | averaged with the tube neighbour %s"
                  % (k, " ".join("%.2e" % r[k][0] for r in res), " ".join("%.2e" % r[k][1] for r in res)))
