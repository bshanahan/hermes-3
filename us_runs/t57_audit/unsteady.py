"""Where and how much does a run still change from output to output?

usage (from us_runs/): python t57_audit/unsteady.py <run dir> [...]
Per run: particle and energy content at every 4th output; then, between the last outputs, the largest
relative change of n_e and T_e (cells with n_e > 1e17 m^-3) and the largest change of phi, each with the
place of the cell (R, Z, psi_N) and the share of such cells that change by more than 1 %.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

for run in sys.argv[1:]:
    d = c.load(run)
    r, n, g = d["r"], d["n"], d["g"]
    psin = d["psin"][:n]
    t = 1e3 * r.t
    ne, te, ti = r("Ne"), r("Te"), r("Td+")
    phi = r("phi") if r.has("phi") else None
    qe = 1.602e-19
    N = r.volume_integral(ne)
    W = r.volume_integral(1.5 * qe * ne * (te + ti))
    print("== %s: %d outputs, t %.1f to %.1f ms" % (run, len(t), t[0], t[-1]))
    print("   content: " + " ".join("%.1fms N=%.3e W=%.2fJ" % (t[k], N[k], W[k]) for k in range(0, len(t), 4)))
    dense = ne[-1] > 1e17
    idx = np.flatnonzero(dense)
    for k in range(max(1, len(t) - 6), len(t)):
        out = "   %.1f->%.1f ms:" % (t[k - 1], t[k])
        for name, a in (("n", ne), ("Te", te)):
            ch = np.abs(a[k][dense] / a[k - 1][dense] - 1)
            j = idx[np.argmax(ch)]
            out += " %s max %.1e at R %.3f Z %.3f psiN %.3f (%.0f %% of cells > 1 %%);" % (
                name, ch.max(), g["R"][j], g["Z"][j], psin[j], 100 * np.mean(ch > 0.01))
        if phi is not None:
            ch = np.abs(phi[k] - phi[k - 1])
            j = np.argmax(ch)
            out += " phi max %.1f V at R %.3f Z %.3f psiN %.3f" % (ch[j], g["R"][j], g["Z"][j], psin[j])
        print(out)
