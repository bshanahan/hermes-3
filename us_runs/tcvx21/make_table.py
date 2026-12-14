"""LaTeX table of the distances d per observable for the main cases of the paper.

usage (from us_runs/): python tcvx21/make_table.py > ../paper/table_distances.tex
Reads the json files written by make_paper_figs.sh (figs/fig_tcv_*.json).
"""
import json

base = json.load(open("figs/fig_tcv_base_profiles.json"))
wang = json.load(open("figs/fig_tcv_wang_profiles.json"))
fwd = json.load(open("figs/fig_tcv_drift_forward.json"))
rev = json.load(open("figs/fig_tcv_drift_reversed.json"))
SOLPS_W = "SOLPS-ITER standard (Wang et al. 2024)"
# (heading, source dict, key, which data: "both" = column pair forward/reversed data,
#  0 = forward run against forward data, 1 = reversed run against reversed data)
cols = [("unstructured", wang, "unstructured grid"), ("orthogonal", wang, "orthogonal grid"), ("SOLPS-ITER", wang, SOLPS_W),
        ("unstructured", base, "Hermes-3, unstructured"), ("orthogonal", base, "Hermes-3, orthogonal")]
drift = [("Hermes-3", fwd["Hermes-3, forward field"], rev["Hermes-3, reversed field"]),
         ("SOLPS-ITER", fwd["SOLPS-ITER, forward field"], rev["SOLPS-ITER, reversed field"])]
names = {"FHRP density": r"midplane $n_e$", "FHRP electron_temp": r"midplane $T_e$", "FHRP jsat": r"midplane $J_\mathrm{sat}$",
         "TS density": r"divertor entrance $n_e$", "TS electron_temp": r"divertor entrance $T_e$",
         "LFS-LP density": r"outer target $n_e$", "LFS-LP electron_temp": r"outer target $T_e$", "LFS-LP jsat": r"outer target $J_\mathrm{sat}$",
         "LFS-IR q_parallel": r"outer target $q_\parallel$",
         "HFS-LP density": r"inner target $n_e$", "HFS-LP electron_temp": r"inner target $T_e$", "HFS-LP jsat": r"inner target $J_\mathrm{sat}$"}
pair = lambda v: "%.1f / %.1f" % (v[0], v[1])
print(r"% written by us_runs/tcvx21/make_table.py")
print(r"\begin{tabular}{l" + "c"*(len(cols) + len(drift)) + "}")
print(r" & \multicolumn{3}{c}{Wang settings, no drifts} & \multicolumn{2}{c}{Carli settings, no drifts} & \multicolumn{2}{c}{Carli settings, drifts} \\")
print("Observable & " + " & ".join(c[0] for c in cols) + " & " + " & ".join(d[0] for d in drift) + r" \\[3pt]")
for key, lab in names.items():
    row = [pair(src[k]["d"][key]) for _, src, k in cols]
    row += ["%.1f / %.1f" % (f["d"][key][0], r["d"][key][1]) for _, f, r in drift]
    print(lab + " & " + " & ".join(row) + r" \\")
row = [pair(src[k]["mean"]) for _, src, k in cols] + ["%.1f / %.1f" % (f["mean"][0], r["mean"][1]) for _, f, r in drift]
print(r"\textbf{mean} & " + " & ".join(row) + r" \\")
print(r"\end{tabular}")
