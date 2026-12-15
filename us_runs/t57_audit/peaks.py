"""Peak values of the target profiles of several runs, as a check on what the figures show.

usage: python t57_audit/peaks.py "label=<run>" ...   (run as for tcvx21/dtable.py, without the field)
"""
import sys
import numpy as np
sys.path.insert(0, "tcvx21")
import compare as c

OBS = [("LFS-LP", "electron_temp", "outer-target Te [eV]"), ("HFS-LP", "electron_temp", "inner-target Te [eV]"),
       ("LFS-IR", "q_parallel", "outer-target q_par [MW/m2]"), ("LFS-LP", "density", "outer-target n [1e18]"),
       ("HFS-LP", "density", "inner-target n [1e18]")]
print("%-52s" % "" + "".join("%28s" % o[2] for o in OBS))
for a in sys.argv[1:]:
    label, path = a.split("=", 1)
    d = c.load_any(path)
    row = "%-52s" % label
    for dg, ob, _ in OBS:
        x, v = c.sim_profile(d, dg, ob)
        v = np.asarray(v, float)
        scale = 1e-18 if ob == "density" else (1e-6 if ob == "q_parallel" else 1.0)
        i = int(np.nanargmax(v))
        row += "%18.2f at %5.2f cm" % (v[i] * scale, x[i])
    print(row)
