"""One line per run: mean distance d to the TCV-X21 profile measurements (forward, reversed
data), separatrix and outer-target values, wall flows and synthetic gauge pressures.

usage (from us_runs/): python tcvx21/summary.py <label>=<run> [...]      (runs as for paperfigs.py)
Gauge ports as drawn in Wang et al. 2024, fig. 1: p_div on the floor at R = 0.68-0.76 m (private
flux side of the outer strike point), p_tmp on the outer wall at Z = -0.57..-0.35 m.
Measured: p_div 6.4 / 3.8 mPa (forward / reversed), p_tmp 5.3 / 3.8 mPa.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

OBS = [("FHRP", "density"), ("FHRP", "electron_temp"), ("FHRP", "jsat"), ("TS", "density"), ("TS", "electron_temp"),
       ("LFS-LP", "density"), ("LFS-LP", "electron_temp"), ("LFS-LP", "jsat"), ("LFS-IR", "q_parallel"),
       ("HFS-LP", "density"), ("HFS-LP", "electron_temp"), ("HFS-LP", "jsat")]
qe, mp, kB = 1.602e-19, 1.6726e-27, 1.380649e-23


def gauges(d):
    r, g = d["r"], d["g"]
    Nn = r("Nd", True)[-1]; Tn = r("Td", True)[-1]; Ni = r("Nd+", True)[-1]; Vi = r("Vd+", True)[-1]
    L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
    wall = np.flatnonzero(kind == 2); cell = L[wall]
    area = 2*np.pi*g["face_area"][wall]
    gam = Nn[cell]*0.25*np.sqrt(8*qe*np.maximum(Tn[cell], 0)/(np.pi*2*mp))
    p = 2*gam*kB*300/np.sqrt(8*kB*300/(np.pi*4*mp))
    fb = g["face_flux"]/g["face_B"]; sign = np.where(fb >= 0, 1.0, -1.0)
    ion = 2*np.pi*(Ni[R]*np.maximum(sign*Vi[R], 0)*np.abs(fb))[wall]
    Rf, Zf = g["face_Rmid"][wall], g["face_Zmid"][wall]
    pdiv = (Zf < -0.74) & (Rf > 0.68) & (Rf < 0.76)
    ptmp = (Rf > 1.1) & (Zf > -0.57) & (Zf < -0.35)
    mean = lambda m: 1e3*(p*area)[m].sum()/area[m].sum()
    return dict(pdiv=mean(pdiv), ptmp=mean(ptmp), ions=ion.sum(), ions_floor=ion[Zf < -0.74].sum(), atoms=(gam*area).sum())


def row(label, path):
    d = c.load_any(path)
    dist = []
    for dg, ob in OBS:
        xs, vs = c.sim_profile(d, dg, ob)
        dist.append([c.distance(xs, vs, *c.exp_profile(f, dg, ob))[0] for f in ("forward", "reversed")])
    m = np.nanmean(np.array(dist), axis=0)
    at0 = lambda dg, ob: float(np.interp(0.0, *(lambda x, v: (x[np.argsort(x)], v[np.argsort(x)]))(*c.sim_profile(d, dg, ob))))
    xt, nt = c.sim_profile(d, "LFS-LP", "density"); _, tt = c.sim_profile(d, "LFS-LP", "electron_temp")
    _, jt = c.sim_profile(d, "LFS-LP", "jsat"); k = np.argmax(nt)
    s = "%-34s d %.2f / %.2f | sep n %.2f T %4.1f | outer target n %5.2f at %4.1f eV, max T %4.1f, Jsat %5.1f" % (
        label, m[0], m[1], at0("FHRP", "density")/1e18, at0("FHRP", "electron_temp"), nt[k]/1e18, tt[k], tt.max(), jt.max()/1e3)
    if isinstance(d, dict) and "g" in d and "r" in d:
        try:
            q = gauges(d)
            s += " | ions %.2e (floor %.2e) atoms %.2e /s | p_div %5.1f p_tmp %4.1f mPa" % (q["ions"], q["ions_floor"], q["atoms"], q["pdiv"], q["ptmp"])
        except Exception as e:      # structured or SOLPS runs have no flat-grid wall faces
            s += " | (%s)" % type(e).__name__
    print(s, flush=True)
    return m


if __name__ == "__main__":
    for a in sys.argv[1:]:
        row(*a.rsplit("=", 1))
