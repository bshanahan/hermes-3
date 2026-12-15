"""Electron temperature and density at the separatrix (outboard midplane) of the reference runs with TRIM wall
reflection, next to the earlier states and SOLPS-ITER Model 1. Same method as t57_audit/results/separatrix_te.txt
(the midplane profile interpolated to R - R_sep = 0).

usage (from us_runs/, one core): python -I t59_trim/separatrix_reference.py > t59_trim/results/separatrix_reference.txt
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

S = "tcvx21/solps_carli2026"


def at0(d, obs):
    x, v = c.sim_profile(d, "FHRP", obs)[:2]
    o = np.argsort(x)
    return float(np.interp(0.0, np.asarray(x)[o], np.asarray(v)[o]))


rows = [("SOLPS-ITER Model 1, forward", "solps:%s/calibration/Model_1::%s/baserun/b2fgmtry" % (S, S)),
        ("Hermes-3 baseline, forward", "t57_audit/limw_fwd"),
        ("Hermes-3 reference of 14 Dec, forward", "t57_audit/pumpw2"),
        ("Hermes-3 reference (TRIM), forward", "t59_trim/trim_fwd"),
        ("SOLPS-ITER Model 1, reversed", "solps:%s/reversed_field/Model_1::%s/baserun/b2fgmtry_rev" % (S, S)),
        ("Hermes-3 baseline, reversed", "t57_audit/limw_rev"),
        ("Hermes-3 reference of 14 Dec, reversed", "t57_audit/pumpw_rev"),
        ("Hermes-3 reference (TRIM), reversed", "t59_trim/trim_rev")]
rows += [(a, b) for a, b in (x.split("=", 1) for x in sys.argv[1:])]
print("Electron temperature and density at the separatrix, outboard midplane (profile interpolated to R - R_sep = 0)")
for lab, path in rows:
    try:
        d = c.load_any(path)
        print("  %-40s Te %5.1f eV   ne %.2e m^-3" % (lab, at0(d, "electron_temp"), at0(d, "density")))
    except Exception as e:
        print("  %-40s failed: %s" % (lab, e))
