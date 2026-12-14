"""Is each run steady, and where does the power go? (flat-cell runs, last output)

usage (from us_runs/): python t57_audit/steady.py <run dir> [...]
change: largest relative change of n_e, T_e, T_i over the last 5 outputs, over cells with n_e > 1e17 m^-3.
Power [kW]: volume integrals of the sources the run saves (negative = loss).
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

for run in sys.argv[1:]:
    d = c.load(run)
    r, n = d["r"], d["n"]
    t = r.t
    k = min(5, len(t) - 1)
    ne = r("Ne")
    dense = ne[-1] > 1e17
    ch = [float(np.abs(r(v)[-1][dense] / r(v)[-1 - k][dense] - 1).max()) for v in ("Ne", "Te", "Td+")]
    kW = lambda name: (1e-3 * r.volume_integral(r(name)[-1]) if r.has(name) else float("nan"))  # noqa: E731
    src = kW("Pe_src") * 1.5 + kW("Pd+_src") * 1.5
    names = ("Ee_sheath", "Ei_sheath", "Rd+_ex", "Rd+_rec", "E_exb_wall", "Ed_target_recycle", "Ed_target_refl")
    print("%-22s t %.0f ms (%d outputs) | change over last %.0f ms: n %.1e Te %.1e Ti %.1e | heating %.1f kW | "
          % (run, 1e3 * t[-1], len(t), 1e3 * (t[-1] - t[-1 - k]), *ch, src)
          + " ".join("%s %.1f" % (nm, kW(nm)) for nm in names))
