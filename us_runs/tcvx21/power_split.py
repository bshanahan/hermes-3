"""How the heat crossing the closed flux surfaces of a flat-grid run divides between electrons
and ions (conduction plus the heat carried by the anomalous particle flux, 3/2 T per particle,
with the operator the code uses).

usage (from us_runs/): python tcvx21/power_split.py <run dir>[@@<grid file>] [...] [chi_e=2.142] [chi_i=0.9885] [D=0.388]
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np
import usdata
import usops
import compare as c

args = sys.argv[1:]
kw = dict(a.split("=", 1) for a in args if a.split("=", 1)[0] in ("chi_e", "chi_i", "D"))
runs = [a for a in args if a.split("=", 1)[0] not in ("chi_e", "chi_i", "D")]
CHE, CHI, D = float(kw.get("chi_e", 2.142)), float(kw.get("chi_i", 0.9885)), float(kw.get("D", 0.388))
qe = c.qe


def split(arg):
    """list of (psiN, electron power kW, ion power kW) for the surfaces between closed tubes"""
    run, grid = (arg.split("@@") + ["grids/tcvx21_goat_drifts.grd.nc"])[:2]
    r = usdata.Run(run, grid); g = r.g; n = r.n
    Ne, Te, Ti = (r(k, True)[-1] for k in ("Nd+", "Te", "Td+"))
    tube = g["tube"]; L, R = g["face_L"], g["face_R"]
    closed = [t for t in np.unique(tube[:n]) if (g["prev"][:n][tube[:n] == t] >= 0).all() and (g["next"][:n][tube[:n] == t] >= 0).all()]
    psin = c.psin_RZ(g["R"][:n], g["Z"][:n])
    mp = {t: psin[tube[:n] == t].mean() for t in closed}
    order = sorted(closed, key=lambda t: mp[t])
    grad = {k: usops.face_gradient(g, f, isotropic=True, skew=True, limit=1.0, smooth=0.05, harmonic=False)
            for k, f in (("Te", Te), ("Ti", Ti), ("N", Ne))}
    out = []
    for a, b in zip(order[:-1], order[1:]):
        f = np.flatnonzero((g["face_kind"] == 0) & (((tube[L] == a) & (tube[R] == b)) | ((tube[L] == b) & (tube[R] == a))))
        sgn = np.where(tube[L[f]] == a, 1.0, -1.0)
        up = lambda gr, coef: -gr*np.where(gr > 0, coef[R[f]], coef[L[f]])      # flow L -> R, coefficient from the cell it leaves
        pe = ((CHE*up(grad["Te"][f], Ne) + up(grad["N"][f], 1.5*D*Te))*sgn).sum()*qe*2*np.pi/1e3
        pi = ((CHI*up(grad["Ti"][f], Ne) + up(grad["N"][f], 1.5*D*Ti))*sgn).sum()*qe*2*np.pi/1e3
        out.append((0.5*(mp[a] + mp[b]), pe, pi))
    return out


if __name__ == "__main__":
    for arg in runs:
        rows = split(arg)
        print(arg)
        ps = np.array([r[0] for r in rows])
        for p0 in (0.3, 0.5, 0.7, 0.8, 0.85, 0.90, 0.95, 0.99):
            if p0 < ps.min() - 0.02:
                continue
            k = int(np.argmin(np.abs(ps - p0)))
            p, pe, pi = rows[k]
            print("   psiN %.3f: electrons %6.1f kW, ions %6.1f kW, total %6.1f kW, electron share %.2f" % (p, pe, pi, pe + pi, pe/(pe + pi)))
