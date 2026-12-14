"""Do two runs end in the same state? Largest relative difference of n_e, T_e, T_i (cells with n_e > 1e17)
and largest difference of phi between the last outputs of two runs on the same grid.

usage (from us_runs/): python t57_audit/same_state.py <run A> <run B>
"""
import sys
sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np
import compare as c

a, b = c.load(sys.argv[1]), c.load(sys.argv[2])
n = a["n"]
ra, rb = a["r"], b["r"]
dense = ra("Ne")[-1][:n] > 1e17
out = "%s vs %s (%d cells with n_e > 1e17):" % (sys.argv[1], sys.argv[2], dense.sum())
for name in ("Ne", "Te", "Td+", "Nd"):
    x, y = ra(name)[-1][:n], rb(name)[-1][:n]
    out += " %s max %.1e median %.1e;" % (name, np.abs(y[dense] / x[dense] - 1).max(), np.median(np.abs(y[dense] / x[dense] - 1)))
if ra.has("phi"):
    out += " phi max %.2e V" % np.abs(rb("phi")[-1][:n] - ra("phi")[-1][:n]).max()
print(out)

# where the largest differences are (added 14 Dec 03:20)
g = a["g"]; psin = a["psin"][:n]
R, Z = np.asarray(g["R"])[:n], np.asarray(g["Z"])[:n]
ne = ra("Ne")[-1][:n]
for name in ("Ne", "Te"):
    x, y = ra(name)[-1][:n], rb(name)[-1][:n]
    d = np.where(dense, np.abs(y / x - 1), 0.0)
    worst = np.argsort(d)[::-1][:5]
    print("   %s: cells with a difference > 1 %%: %d, > 5 %%: %d of %d; the five largest: %s" % (
        name, (d > 0.01).sum(), (d > 0.05).sum(), dense.sum(),
        "; ".join("%.0f %% at R %.3f Z %.3f psiN %.3f n_e %.1e" % (100 * d[k], R[k], Z[k], psin[k], ne[k]) for k in worst)))
if ra.has("phi"):
    dp = np.abs(rb("phi")[-1][:n] - ra("phi")[-1][:n])
    worst = np.argsort(dp)[::-1][:3]
    print("   phi: cells with a difference > 2 V: %d of %d (all cells); the three largest: %s" % (
        (dp > 2).sum(), n, "; ".join("%.1f V at R %.3f Z %.3f psiN %.3f n_e %.1e" % (dp[k], R[k], Z[k], psin[k], ne[k]) for k in worst)))
