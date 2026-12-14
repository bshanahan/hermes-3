"""Figure: the cross-field diffusivities of the Bohm case against the uniform ones of the base case,
across the outboard midplane.

usage (from us_runs/):
  python tcvx21/bohm_coefficients_fig.py <out stem> <Bohm run> <the grid file that run used>

The Bohm case has one value per flux tube (bohm_profile.py, tube=1), stored in its grid file as
chi_e, chi_d+ and D_d+; the base case has the uniform values of Carli et al. (BASE below).
Colours as in the profile figures: base case first (pink, solid), Bohm case second (periwinkle, dashed).
"""
import sys

sys.path.insert(0, "../tools/unstructured")
sys.path.insert(0, "tcvx21")
sys.path.insert(0, "numerics")
import numpy as np  # noqa: E402
import netCDF4  # noqa: E402
import paperstyle as ps  # noqa: E402
import compare as c  # noqa: E402

ps.setup()
plt = ps.plt
BASE = {"chi_e": 2.142, "chi_i": 0.9885, "D": 0.388}      # m^2/s, Carli et al., Model 1

stem, run, grid = sys.argv[1:4]
d = c.load(run + "@@" + grid)
g, n = d["g"], d["n"]
sel = c.midplane_cells(g, n)
x = c.rsep_of_psin(d["psin"][sel])
o = np.argsort(x)
sel, x = sel[o], x[o]
with netCDF4.Dataset(grid) as f:
    cell = lambda name: np.asarray(f[name][0, :])[g["storage_index"][:n]][sel]
    chi_e, chi_i, D = cell("chi_e"), cell("chi_d+"), cell("D_d+")
assert np.allclose(chi_e, chi_i), "chi_e and chi_i differ: draw them separately"

fig, axs = plt.subplots(1, 2, figsize=(ps.WIDTH, 2.55), sharex=True)
(base_col, base_ls), (bohm_col, bohm_ls) = (ps.PINK, "-"), (ps.PERIWINKLE, "--")
a = axs[0]
for key, lab in (("chi_e", r"$\chi_e$"), ("chi_i", r"$\chi_i$")):
    ps.plot(a, x[[0, -1]], [BASE[key]]*2, base_col, base_ls)
    a.annotate(lab, (x[-1], BASE[key]), xytext=(-3, 3), textcoords="offset points", ha="right", va="bottom", fontsize=8.5)
ps.plot(a, x, chi_e, bohm_col, bohm_ls)
a.set_ylabel(r"heat diffusivity [m$^2$ s$^{-1}$]")
a.set_title(r"(a) $\chi_e$, $\chi_i$", loc="left", fontsize=9, pad=4)
a = axs[1]
ps.plot(a, x[[0, -1]], [BASE["D"]]*2, base_col, base_ls)
ps.plot(a, x, D, bohm_col, bohm_ls)
a.set_ylabel(r"particle diffusivity [m$^2$ s$^{-1}$]")
a.set_title(r"(b) $D_\perp$", loc="left", fontsize=9, pad=4)
for a in axs:
    a.set_xlabel(r"$R^u - R^u_\mathrm{sep}$ [cm]")
    a.set_xlim(x[0], x[-1])
    a.set_ylim(0, None)
    a.axvline(0, color=ps.RULE, lw=0.6, zorder=1)
    a.tick_params(labelsize=7.5)
fig.tight_layout(w_pad=1.6, rect=(0, 0, 1, 0.9))
ps.legend(fig, [(ps.handle(base_col, base_ls), "Carli case (uniform)"),
                (ps.handle(bohm_col, bohm_ls), r"Bohm case, $\chi = T_e/16eB$, $D_\perp = 0.1\,\chi$")],
          loc="upper center", ncol=2, fontsize=8, handlelength=3.0, columnspacing=1.8)
ps.save(fig, stem)
i0 = np.argmin(np.abs(x))
print("midplane tubes: %d from %.2f to %.2f cm" % (len(x), x[0], x[-1]))
print("Bohm chi: %.2f at the core boundary, %.2f at the separatrix, %.2f at +1 cm, %.2f at +2 cm, %.2f at the wall [m^2/s]"
      % (chi_e[0], chi_e[i0], np.interp(1, x, chi_e), np.interp(2, x, chi_e), chi_e[-1]))
print("D = %.3f of chi (median); D at the separatrix %.3f m^2/s" % (np.median(D/chi_e), D[i0]))
print("wrote", stem + ".pdf/.png")
