"""Distance d to the TCV-X21 measurements per observable, for a set of runs.

d = root mean square over the measurement points of (simulation - measurement) / uncertainty
(Oliveira et al. 2022, without the sensitivity weighting), per observable; the last rows are
means over the 12 profile observables and over the 6 observables that respond to the field
direction (potential, Mach number, current).

usage (from us_runs/):
    python tcvx21/dtable.py [json=out.json] <label>=<run>:<forward|reversed> [...]
<run> as for paperfigs.py ('dir', 'dir@@grid', 'dir::grid', 'solps:<dir>::<b2fgmtry>').
"""
import json
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

PROFILE = [("FHRP", "density"), ("FHRP", "electron_temp"), ("FHRP", "jsat"), ("TS", "density"), ("TS", "electron_temp"),
           ("LFS-LP", "density"), ("LFS-LP", "electron_temp"), ("LFS-LP", "jsat"), ("LFS-IR", "q_parallel"),
           ("HFS-LP", "density"), ("HFS-LP", "electron_temp"), ("HFS-LP", "jsat")]
DRIFT = [("FHRP", "potential"), ("FHRP", "mach_number"), ("LFS-LP", "potential"), ("HFS-LP", "potential"),
         ("LFS-LP", "current"), ("HFS-LP", "current")]


def distances(path, field):
    d = c.load_any(path)
    out = {}
    for dg, ob in PROFILE + DRIFT:
        try:
            xs, vs = c.sim_profile(d, dg, ob)
            out["%s %s" % (dg, ob)] = c.distance(xs, vs, *c.exp_profile(field, dg, ob))[0]
        except Exception:
            out["%s %s" % (dg, ob)] = float("nan")
    out["mean of 12 profiles"] = float(np.nanmean([out["%s %s" % k] for k in PROFILE]))
    out["mean of 6 drift observables"] = float(np.nanmean([out["%s %s" % k] for k in DRIFT]))
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    jout = None
    if args and args[0].startswith("json="):
        jout = args.pop(0)[5:]
    cols = {}
    for a in args:
        label, rest = a.split("=", 1)
        path, field = rest.rsplit(":", 1)
        cols[label] = distances(path, field)
    labels = list(cols)
    print("%-28s" % "" + "".join("%12s" % l[:11] for l in labels))
    for key in list(cols[labels[0]]):
        print("%-28s" % key + "".join("%12.2f" % cols[l][key] for l in labels))
    if jout:
        json.dump(cols, open(jout, "w"), indent=1)
