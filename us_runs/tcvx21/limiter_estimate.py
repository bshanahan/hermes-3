"""How far is the conducted parallel heat flux from the free-streaming flux?

usage (from us_runs/): python tcvx21/limiter_estimate.py <run dir> [grid file]

For the last output of a flat-cell run: r = |kappa_par grad_par T| / (n T v_t), v_t = sqrt(T/m),
for electrons and ions, in every cell. A flux limiter alpha (SOLPS-ITER: 0.2 for electrons,
10 for ions) multiplies the conductivity by 1 / (1 + r / alpha). Reported: quantiles of r
over the cells of the scrape-off layer and private region, the same weighted by the
conducted heat flux |q| V, and the factor 1 / (1 + r / alpha).
"""
import sys
sys.path.insert(0, "../tools/unstructured")
import numpy as np
import usdata
import usops

run = sys.argv[1]
grid = sys.argv[2] if len(sys.argv) > 2 else "grids/tcvx21_goat_drifts.grd.nc"
r = usdata.Run(run, grid)
g, n = r.g, r.n
rho = float(r.d["rho_s0"][...])
psin = (g["psi"] - g["psi_axis"]) / (g["psi_sep"] - g["psi_axis"]) if "psi_sep" in g else None
for sp, AA, alpha in (("e", 1 / 1836.15, 0.2), ("d+", 2.0, 10.0)):
    T = r.raw("T" + sp)[-1]
    N = r.raw("N" + ("e" if sp == "e" else sp))[-1]
    K = r.raw("kappa_par_" + sp)[-1][:n]
    gT = usops.grad_par(g, T)[:n] * rho               # per rho_s0
    ratio = np.abs(K * gT) / (N[:n] * T[:n] * np.sqrt(T[:n] / AA))
    w = np.abs(K * gT) * g["vol"][:n]
    order = np.argsort(ratio)
    cw = np.cumsum(w[order]) / w.sum()
    q = lambda p: float(ratio[order][np.searchsorted(cw, p)])            # noqa: E731
    fac = 1 / (1 + ratio / alpha)
    print("%-3s r = q_cond / (n T v_t): median %.3f, 90%% %.3f, 99%% %.3f, max %.3f | weighted by |q|V: median %.3f, 90%% %.3f"
          % (sp, np.median(ratio), np.percentile(ratio, 90), np.percentile(ratio, 99), ratio.max(), q(0.5), q(0.9)))
    print("    limiter alpha = %g would multiply kappa by: median %.2f, 10%% lowest %.2f, lowest %.2f | |q|V-weighted mean %.2f; cells with factor < 0.5: %.1f %%"
          % (alpha, np.median(fac), np.percentile(fac, 10), fac.min(), float((fac * w).sum() / w.sum()), 100 * np.mean(fac < 0.5)))
