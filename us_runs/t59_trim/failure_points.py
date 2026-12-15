"""Where does the non-linear solver fail?

usage (from us_runs/): python t59_trim/failure_points.py <leg run with solver:diagnose_failures=true> <finished run on the same grid and ranks>

The leg's BOUT.log.N hold, per failed non-linear solve and per rank, the largest residual entries as
(local index, point, variable, value). The point is the cell's place in that rank's part of the stored
order, so the finished run (same grid, same number of ranks) gives the cell: its position and its state.
Prints the largest entries per failed solve over all ranks, and a tally per (cell, variable).
"""
import sys, glob, re, collections
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

leg, ref = sys.argv[1], sys.argv[2]
d = c.load(ref)
r, n, g = d["r"], d["n"], d["g"]
psin = d["psin"]
m = r.myg
sizes = [f["Ne"].shape[2] - 2 * m for f in r.files]
offs = np.concatenate([[0], np.cumsum(sizes)])
logical_of_storage = np.full(offs[-1], -1)
logical_of_storage[g["storage_index"]] = np.arange(len(g["storage_index"]))
print("cells per rank:", sizes, " real cells:", n, " stored:", offs[-1])

# variable order = order of the per-variable range lines printed after each report
names = []
logs = sorted(glob.glob(leg + "/BOUT.log.*"), key=lambda f: int(f.split(".")[-1]))
events = collections.defaultdict(list)          # event number -> [(|value|, rank, point, var, value)]
for rank, log in enumerate(logs):
    k = -1
    lines = open(log, errors="replace").read().split("\n")
    i = 0
    while i < len(lines):
        if lines[i].startswith("Largest residual entries"):
            k += 1
            i += 1
            while i < len(lines) and re.match(r"^\s+\d+ \d+ \d+ \S+$", lines[i]):
                _, p, v, val = lines[i].split()
                events[k].append((abs(float(val)), rank, int(p), int(v), float(val)))
                i += 1
            if not names:
                while i < len(lines) and " : (" in lines[i]:
                    names.append(lines[i].split(" : ")[0])
                    i += 1
            continue
        i += 1
print("variables:", names)

ne, te, ti, phi = r("Ne", ghosts=True)[-1], r("Te", ghosts=True)[-1], r("Td+", ghosts=True)[-1], r("phi", ghosts=True)[-1]
nd = r("Nd", ghosts=True)[-1]
vol = g["vol"]


def place(rank, p):
    j = logical_of_storage[offs[rank] + p]
    return j, "%s cell %4d R %.3f Z %+.3f psiN %.3f vol %.1e | ne %.2e Te %6.2f Ti %6.2f nd %.2e phi %7.1f" % (
        "real " if j < n else "GHOST", j, g["R"][j], g["Z"][j], psin[j] if j < len(psin) else np.nan,
        vol[j], ne[j], te[j], ti[j], nd[j], phi[j])


tally = collections.defaultdict(lambda: [0, 0.0])
for k in sorted(events):
    ev = sorted(events[k], reverse=True)
    print("failed solve %d:" % k)
    for a, rank, p, v, val in ev[:4]:
        j, txt = place(rank, p)
        print("   %-5s %+.3e  rank %d point %3d  %s" % (names[v], val, rank, p, txt))
    for a, rank, p, v, val in ev[:8]:
        j, _ = place(rank, p)
        t = tally[(j, v, rank, p)]
        t[0] += 1
        t[1] = max(t[1], a)
print("tally over the 8 largest entries of each failed solve (count, largest |value|):")
for (j, v, rank, p), (cnt, a) in sorted(tally.items(), key=lambda kv: -kv[1][0])[:16]:
    print("   %2d x %-5s max %.2e  %s" % (cnt, names[v], a, place(rank, p)[1]))
