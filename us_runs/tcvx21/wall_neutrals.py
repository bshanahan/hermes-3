"""Atom flux onto the wall of a flat-grid TCV-X21 run, and the baratron pressures it
would give (0D gauge model as in Wang et al. 2024: atoms entering the gauge tube leave
it as molecules at wall temperature, so p = 2 Gamma k T_w / vbar_D2).

usage (from us_runs/): python tcvx21/wall_neutrals.py <run dir>[@@grid]
Measured (Wang et al. 2024, fig. 4): p_div 6.4 (forward) / 3.8 (reversed) mPa,
p_tmp 5.3 / 3.8 mPa; SOLPS-ITER standard case 5.6 and 3.4 mPa.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21")
import numpy as np, usdata
import compare as c

arg = sys.argv[1].split("@@")
r = usdata.Run(arg[0], arg[1] if len(arg) > 1 else c.GRID); g = r.g; n = r.n; it = -1
qe, mp, kB = 1.602e-19, 1.6726e-27, 1.380649e-23
Nn = r("Nd", True)[it]; Tn = r("Td", True)[it]; Ni = r("Nd+", True)[it]; Vi = r("Vd+", True)[it]
L, R, kind = g["face_L"], g["face_R"], g["face_kind"]
wall = np.flatnonzero(kind == 2)
cell = L[wall]
area = 2*np.pi*g["face_area"][wall]            # m^2 (geometry is per radian)
gam = Nn[cell]*0.25*np.sqrt(8*qe*np.maximum(Tn[cell], 0)/(np.pi*2*mp))   # atoms / m^2 / s
vbar = np.sqrt(8*kB*300/(np.pi*4*mp))
p = 2*gam*kB*300/vbar                           # Pa in a gauge tube
fb = g["face_flux"]/g["face_B"]; sign = np.where(fb >= 0, 1.0, -1.0)
ion = 2*np.pi*(Ni[R]*np.maximum(sign*Vi[R], 0)*np.abs(fb))[wall]
# face centres from the vertices
Rf, Zf = g["face_Rmid"][wall], g["face_Zmid"][wall]
tot = (gam*area).sum()
print("wall area %.2f m^2 | atom flow onto the wall %.3e /s (mean %.2e /m^2/s = %.1f mPa) | ion flow %.3e /s | atom wall hits per ion %.1f"
      % (area.sum(), tot, tot/area.sum(), 1e3*(p*area).sum()/area.sum(), ion.sum(), tot/ion.sum()))
if r.has("Sd_pump"):
    print("absorbed atoms (diagnostic) %.3e /s" % abs(r.volume_integral(r("Sd_pump", True)[it])))
reg = {"floor (Z < -0.74)": Zf < -0.74, "inner wall, Z < 0": (Rf < 0.63) & (Zf < 0) & (Zf > -0.74),
       "inner wall, Z > 0": (Rf < 0.63) & (Zf >= 0), "outer wall, Z < 0": (Rf > 1.1) & (Zf < 0) & (Zf > -0.74),
       "outer wall, Z > 0": (Rf > 1.1) & (Zf >= 0), "top and corners": ((Rf >= 0.63) & (Rf <= 1.1) & (Zf > -0.74))}
for k, m in reg.items():
    if m.any():
        print("  %-20s area %5.2f m^2  atoms %.2e /s (%4.1f%%)  mean %5.1f mPa  T_atom %4.1f eV  ions %.2e /s"
              % (k, area[m].sum(), (gam*area)[m].sum(), 100*(gam*area)[m].sum()/tot, 1e3*(p*area)[m].sum()/area[m].sum(),
                 (Tn[cell]*gam*area)[m].sum()/(gam*area)[m].sum(), ion[m].sum()))
ports = {"p_div (floor, R 0.70-0.80)": (Zf < -0.74) & (Rf > 0.70) & (Rf < 0.80),
         "p_tmp (outer wall, Z -0.55..-0.35)": (Rf > 1.1) & (Zf > -0.55) & (Zf < -0.35)}
for k, m in ports.items():
    print("  gauge %-36s %5.1f mPa  (%d faces, atom T %.1f eV, atom density %.2e m^-3)"
          % (k, 1e3*(p*area)[m].sum()/area[m].sum(), m.sum(), Tn[cell][m].mean(), Nn[cell][m].mean()))
