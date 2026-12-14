"""Power fall-off length of TCV-X21 runs and of the infrared measurements.

usage (from us_runs/): python tcvx21/lambda_q.py [<label>=<run> ...]

Fit of the outer-target parallel heat flux against the distance from the separatrix
mapped to the outboard midplane, s = R^u - R^u_sep (Eich et al. 2011):
    q(s) = q0/2 exp((S/(2 lam))^2 - (s - s0)/lam) erfc(S/(2 lam) - (s - s0)/S) + q_bg
lam = lambda_q (fall-off length), S = spreading in the divertor, both at the midplane.
Also the decay lengths of n_e and T_e at the outboard midplane over the first 1.5 cm.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import erfc
import compare as c


def eich(s, q0, lam, S, s0, qbg):
    x = s - s0
    return 0.5*q0*np.exp((S/(2*lam))**2 - x/lam)*erfc(S/(2*lam) - x/S) + qbg


def fit(x, v, err=None, background=True):
    """x [cm], v [W/m^2] -> lambda_q [mm], S [mm], and their standard errors"""
    k = np.argmax(v)
    p0 = [2*v.max(), 0.4, 0.15, x[k] - 0.1, 0.0]
    lo = [0, 0.02, 0.005, -2, 0 if background else -1e-30]
    hi = [np.inf, 5, 3, 2, np.inf if background else 1e-30]
    p, cov = curve_fit(eich, x, v, p0=p0, sigma=err, bounds=(lo, hi), maxfev=20000)
    e = np.sqrt(np.diag(cov))
    return 10*p[1], 10*p[2], 10*e[1], 10*e[2], p


def decay(x, v, lo=0.0, hi=1.5):
    m = (x > lo) & (x < hi) & (v > 0)
    return -10/np.polyfit(x[m], np.log(v[m]), 1)[0] if m.sum() > 2 else np.nan


if __name__ == "__main__":
    for field in ("forward", "reversed"):
        xe, ve, ee = c.exp_profile(field, "LFS-IR", "q_parallel")
        lam, S, dl, dS, p = fit(xe, ve)          # unweighted, as in Oliveira et al. 2022 (table 4: 5.5 and 4.0 mm)
        xn, vn, _ = c.exp_profile(field, "FHRP", "density"); xt, vt, _ = c.exp_profile(field, "FHRP", "electron_temp")
        print("measured, %-8s field: lambda_q %.2f +- %.2f mm, S %.2f +- %.2f mm, peak %.2f MW/m^2, background %.2f | midplane decay lengths n_e %.1f mm, T_e %.1f mm"
              % (field, lam, dl, S, dS, ve.max()/1e6, p[4]/1e6, decay(xn, vn), decay(xt, vt)))
    for a in sys.argv[1:]:
        lab, path = a.split("=", 1)
        d = c.load_any(path)
        x, v = c.sim_profile(d, "LFS-IR", "q_parallel")
        m = (x > -3) & (x < 4)
        lam, S, dl, dS, p = fit(x[m], v[m])
        xn, vn = c.sim_profile(d, "FHRP", "density"); xt, vt = c.sim_profile(d, "FHRP", "electron_temp")
        print("%-28s lambda_q %.2f mm, S %.2f mm, peak %.2f MW/m^2 | midplane decay lengths n_e %.1f mm, T_e %.1f mm | separatrix n_e %.2e, T_e %.1f eV | 1 cm inside: n_e %.2e, T_e %.1f eV (Thomson: 1.07e19, 68 eV)"
              % (lab + ":", lam, S, v[m].max()/1e6, decay(xn, vn), decay(xt, vt), np.interp(0, xn, vn), np.interp(0, xt, vt),
                 np.interp(-1.0, xn, vn), np.interp(-1.0, xt, vt)))
