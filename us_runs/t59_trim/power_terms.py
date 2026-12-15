"""Volume integrals of every saved energy source of a run, to see which of them make up the heating.

usage (from us_runs/, one core): python -I t59_trim/power_terms.py <run dir> [...]
Prints the heating (1.5 x the pressure sources), then every saved variable whose name starts with E or R and
that has the shape of a cell field, integrated over the grid at the last output, in kW. Nothing is selected by
hand, so a term that the fixed list of t57_audit/steady.py lacks shows up here.
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

for run in sys.argv[1:]:
    d = c.load(run)
    r = d["r"]
    ref = r("Ne")[-1]
    kW = lambda name: 1e-3 * float(r.volume_integral(r(name)[-1]))  # noqa: E731
    src = 1.5 * (kW("Pe_src") + kW("Pd+_src"))
    print("== %s, t = %.1f ms: heating %.2f kW" % (run, 1e3 * r.t[-1], src))
    total = 0.0
    for name in sorted(r.d.variables):
        if name[0] not in "ER" or name in ("R", "Rxy"):
            continue
        try:
            a = r(name)
            if np.shape(a[-1]) != np.shape(ref):
                continue
            v = kW(name)
        except Exception:
            continue
        if abs(v) < 5e-4:
            continue
        print("   %-22s %9.2f kW" % (name, v))
        total += v
    # terms that take energy out of (or bring it into) the plasma-neutral system; the others move it between species
    edge = ("Ee_sheath", "Ei_sheath", "Rd+_ex", "Rd+_rec", "Ed_target_refl", "Ed_wall_refl", "Ed_target_recycle",
            "Ed_pump", "E_exb_wall", "Ee_leak", "Ed+_leak")
    s = sum(kW(nm) for nm in edge if r.has(nm))
    print("   boundary and radiation terms (%s): %.2f kW; heating + these: %.2f kW"
          % (", ".join(nm for nm in edge if r.has(nm)), s, src + s))
