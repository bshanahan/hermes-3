"""Recover B2.5's flux-limit coefficients from Carli's own solution.
Electron:  fllim_ke = 1/(1 + kappa_e |dT/ds| / (c n T sqrt(T/m_e)))   -> fit c (expect cflme = 0.2)
Viscosity: fllimvisc = 1 + eta0 |dV/ds| / (c n T_i)                    -> fit c (expect cflmv = 0.5 if
           eta0 = 0.96 n T tau_i is compared without the 4/3; 0.375 if with it)
s = parallel distance between the two cell centres of a poloidal (x) face.
16 Dec 2026. usage (from us_runs/): python -I t60_visc/b25_limit_fit.py <run dir with b2fplasmf> <b2fgmtry>"""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tcvx21"))
from solps import read_b2
run, geom = sys.argv[1], sys.argv[2]
s = read_b2(run + "/b2fplasmf"); g = read_b2(geom)
nCi, nCg, nCv, nFc = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:4])
F = lambda a, *sh: np.asarray(a).reshape(sh, order="F")
me, e, eps0, mp = 9.1093837e-31, 1.602176634e-19, 8.8541878128e-12, 1.67262192e-27
mD = 2.01410178 * 1.66053907e-27
fcCv = F(g["fcCv"], nFc, 2) - 1; fcBb = F(g["fcBb"], nFc, 4); fcHc = F(g["fcHc"], nFc, 2)
ns = s["na"].size // nCv
na = F(s["na"], nCv, ns); ua = F(s["ua"], nCv, ns)
te, ti, ne = s["te"], s["ti"], s["ne"]
ni = na[:, 1]
xf = np.unique((g["imapFcx"] - 1)[(g["imapFcx"] >= 1) & (g["imapFcx"] <= nFc)])
c1, c2 = fcCv[xf, 0], fcCv[xf, 1]
ok = (c1 >= 0) & (c2 >= 0) & (c1 < nCv) & (c2 < nCv)
f, c1, c2 = xf[ok], c1[ok], c2[ok]
bx = np.abs(fcBb[f, 0] / fcBb[f, 3])
dpar = (fcHc[f, 0] + fcHc[f, 1]) / bx           # parallel distance between the two centres
av = lambda a: 0.5 * (a[c1] + a[c2])
Te, Ti, Ne, Ni = av(te), av(ti), av(ne), av(ni)
TeV, TiV = Te / e, Ti / e
lnl = {
  "NRL e-e": 30.4 - 0.5*np.log(Ne) + 1.25*np.log(TeV) - np.sqrt(1e-5 + (np.log(TeV) - 2)**2/16),
  "B2 Braginskii": np.maximum(5, np.where(TeV <= 50, 23.4 - 1.15*np.log10(Ne/1e6) + 3.45*np.log10(TeV),
                                                    25.3 - 1.15*np.log10(Ne/1e6) + 2.30*np.log10(TeV))),
  "12": np.full_like(Te, 12.0)}
lnl_i = {"Wesson i-i": np.maximum(5, 17.3 - 0.5*np.log(Ne/1e20) + 1.5*np.log(TiV/1e3)), "12": np.full_like(Te, 12.0),
         "B2 Braginskii": lnl["B2 Braginskii"]}
fke = (3.9 + 2.3) / (0.31 + 1.2 + 0.41)          # Zhdanov fit at zeff = 1 (default b2tqce_fke_Zhdanov = 1)
gradTe = np.abs(te[c2] - te[c1]) / dpar
gradV = np.abs(ua[c2, 1] - ua[c1, 1]) / dpar
# electron
fl = s["fllim_ke"][f]
R = 1 / fl - 1
for name, L in lnl.items():
    tau_e = 6*np.sqrt(2)*np.pi**1.5*eps0**2*np.sqrt(me)*Te**1.5/(e**4*Ne*L)
    X = fke * Ne * Te * tau_e / me * gradTe / (Ne * Te * np.sqrt(Te/me))
    m = (fl < 0.9) & (Ne > 1e17)
    c = X[m] / R[m]
    print("electron  lnL %-14s faces %4d  fitted coefficient: median %.4f  16-84%% %.4f..%.4f" % (name, m.sum(), np.median(c), *np.percentile(c, [16, 84])))
# viscosity, D+ (species 1)
fv = F(s["fllimvisc"], nFc, ns)[f, 1]
Rv = fv - 1
for name, L in lnl_i.items():
    tau_i = 12*np.pi**1.5*eps0**2*np.sqrt(mD)*Ti**1.5/(e**4*Ni*L)
    eta0 = 0.96 * Ni * Ti * tau_i
    Xv = eta0 * gradV / (Ni * Ti)
    m = (Rv > 0.1) & (Ne > 1e17) & (Rv < 1e3)
    c = Xv[m] / Rv[m]
    print("viscosity lnL %-14s faces %4d  fitted coefficient: median %.4f  16-84%% %.4f..%.4f" % (name, m.sum(), np.median(c), *np.percentile(c, [16, 84])))
