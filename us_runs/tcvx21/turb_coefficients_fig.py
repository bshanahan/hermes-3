"""Figure: cross-field coefficients from the Hermes-3 turbulence simulations of TCV-X21 (flux
balance on the published profiles, tcvx21/turb_coefficients.py; cleaned as in turb_profile.py)
against the uniform values of the SOLPS-ITER case.

usage (from us_runs/): python tcvx21/turb_coefficients_fig.py <out stem>
Lines: the profiles the runs use (forward solid, reversed dashed); small markers: the raw
flux-balance values; grey: uniform values of Carli et al. (Model 1); shaded: where the profile is
held constant (inside the particle source of the turbulence run, and outside 2.2 cm).
"""
import sys

sys.path.insert(0, "../tools/unstructured"); sys.path.insert(0, "tcvx21"); sys.path.insert(0, "numerics")
import numpy as np  # noqa: E402
import paperstyle as ps  # noqa: E402
import turb_coefficients as tc  # noqa: E402
import turb_profile as tp  # noqa: E402

ps.setup()
plt = ps.plt
BASE = {"D": 0.388, "chi_e": 2.142, "chi_i": 0.9885}      # m^2/s, Carli et al., Model 1
RIN, ROUT = 0.45, 2.2
stem = sys.argv[1]
fig, axs = plt.subplots(1, 3, figsize=(ps.WIDTH, 2.6), sharex=True)
style = {"forward": (ps.PINK, "-", "o"), "reversed": (ps.PERIWINKLE, "--", "s")}
for field, (col, ls, mk) in style.items():
    raw = tc.main(field, quiet=True)
    x, (D, ce, ci) = tp.profile(field, RIN, ROUT)
    xr = 100*np.asarray(raw["x"])
    for a, key, clean in zip(axs, ("D", "chi_e", "chi_i"), (D, ce, ci)):
        v = np.asarray(raw[key], float)
        ok = np.isfinite(v) & (xr >= -RIN) & (xr <= ROUT)
        a.plot(xr[ok], v[ok], mk, ms=2.6, mfc="none", mec=ps.CASING.get(col, col), mew=0.7, zorder=2)
        ps.plot(a, x, clean, col, ls)
    print(field, "D, chi_e, chi_i at the separatrix: %.2f %.2f %.2f; at +1 cm: %.2f %.2f %.2f"
          % (*(np.interp(0, x, q) for q in (D, ce, ci)), *(np.interp(1, x, q) for q in (D, ce, ci))))
for a, key, title in zip(axs, ("D", "chi_e", "chi_i"), (r"(a) $D_\perp$", r"(b) $\chi_e$", r"(c) $\chi_i$")):
    a.axhline(BASE[key], color=ps.MUTED, lw=1.3, zorder=1)
    a.axvspan(x.min(), -RIN + 0.15, color=ps.BAND, zorder=0, lw=0)
    a.axvspan(ROUT, x.max(), color=ps.BAND, zorder=0, lw=0)
    a.axvline(0, color=ps.RULE, lw=0.6, zorder=1)
    a.set_title(title, loc="left", fontsize=9, pad=4)
    a.set_xlabel(r"$R^u - R^u_\mathrm{sep}$ [cm]")
    a.set_xlim(x.min(), x.max())
    a.set_ylim(0, None)
    a.tick_params(labelsize=7.5)
axs[0].set_ylabel(r"diffusivity [m$^2$ s$^{-1}$]")
fig.tight_layout(w_pad=1.0, rect=(0, 0, 1, 0.9))
ps.legend(fig, [(ps.handle(ps.PINK, "-"), "from turbulence, forward field"),
                (ps.handle(ps.PERIWINKLE, "--"), "from turbulence, reversed field"),
                (ps.handle(ps.MUTED, "-"), "SOLPS-ITER case (uniform)")],
          loc="upper center", ncol=3, fontsize=8, handlelength=2.8, columnspacing=1.6)
ps.save(fig, stem)
print("wrote", stem + ".pdf/.png")
