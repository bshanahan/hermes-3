"""Write the inputs of the standard TCV-X21 set-up of the paper into a directory, from the
earlier inputs (so that the solver sections stay identical):

usage (from us_runs/): python tcvx21/make_std_inputs.py <out dir> <neutral flux limiter>
           [gradient floor of the limiter, 1/m, default 10] [electron share of the power, default 0.5]
           [core density m^-3, default 9.42e18]

Standard of the paper (2026-11-23):  python tcvx21/make_std_inputs.py t38_standard 1.0 0.1 0.75 1.1e19
  limiter 1: the diffusive neutral flux is at most the one-sided free-streaming flux n vbar/4;
  gradient floor 0.1 /m: below about 0.3 /m the result no longer depends on it (the default
  10 /m also caps the neutral mean free path at 7.5 cm);
  electron share 0.75: what an Ohmic plasma gives at psiN 0.9 (whole-device runs t36_full/ohmic*);
  core density 1.1e19: Thomson scattering at psiN 0.9, the same in both field directions.

Standard set-up (2026-11-23), as close to the SOLPS-ITER case of Carli et al.
(arXiv:2609.27435, "Model 1") as the model allows:
  D = 0.388, chi_e = 2.142, chi_i = 0.9885 m^2/s, viscosity 0.2 m^2/s, uniform
  125 kW through the core boundary, half to each of ions and electrons
  core-boundary density 9.42e18 m^-3 (forward field); their reversed-field run uses 7.8e18
  sheath: 5.3 T_e per electron with secondary emission 0.5; 2.5 T_i per ion plus its
  kinetic energy (gamma_i = 3.5 in Hermes-3's convention), read off their output
  every wall returns 99 % of the ions and of the atoms that reach it
  atom flux limiter: the fraction of the one-sided free-streaming flux n vbar/4 that the
  diffusive atom flux may reach (Hermes-3 default 0.2); set here by the second argument
Not taken over: their electron heat-flux limiter 0.2 (it holds the time step of this grid
near a microsecond; on the orthogonal grid it changes the result by less than 1 %).
"""
import re
import sys
from pathlib import Path

SOURCES = {"goat.inp": "t26_base/goat.inp", "goat_drifts.inp": "t28_drifts/goat_drifts.inp",
           "puff.inp": "t24_fuelling/puff.inp", "goat_profile.inp": "t29_transport/goat_profile.inp",
           "struct.inp": "t26_base/struct.inp", "carbon_fraction.inp": "t27_carbon/carbon_fraction.inp",
           "carbon_own.inp": "t27_carbon/carbon_own.inp", "carbon_shared.inp": "t27_carbon/carbon_shared.inp",
           "full.inp": "t30_full/full.inp"}
HEAD = {"goat.inp": "wall-conforming (GOAT) grid, deuterium, fluid atoms, no drifts",
        "goat_drifts.inp": "wall-conforming grid WITH DRIFTS (drifts_unstructured). field = 1: forward field, -1: reversed.\n"
                           "# Start from a state without drifts with phi added to the restart files (tcvx21/add_phi.py)",
        "puff.inp": "wall-conforming grid, fuelled by the gas valve at the top (puff_rate atoms/s); no density is held",
        "goat_profile.inp": "wall-conforming grid, anomalous coefficients per cell from the grid file\n"
                            "# (tcvx21/transport_profile.py; pass mesh:file=...)",
        "struct.inp": "ORTHOGONAL hypnotoad grid 32x128. Zero-gradient core boundary; particles (core_flux, tuned by\n"
                      "# struct_case.sh to the wanted boundary density) and power enter in the first cell layer",
        "carbon_fraction.inp": "wall-conforming grid, carbon as a fixed fraction of the electron density (OpenADAS cooling curve)",
        "carbon_own.inp": "wall-conforming grid, carbon charge states with their own temperatures",
        "carbon_shared.inp": "wall-conforming grid, carbon charge states at the deuterium ion temperature",
        "full.inp": "wall-conforming grid of the WHOLE plasma (no core boundary): the edge cells of the standard grid plus\n"
                    "# 581 core cells to the magnetic axis; heating and fuelling are volume sources in the grid file\n"
                    "# (tcvx21/full_domain_sources.py; pass mesh:file=...)"}


def convert(name, text, limiter, floor="10", eshare="0.5", ncore="9.42e18"):
    lines = text.split("\n")
    k = 0
    while k < len(lines) and (lines[k].startswith("#") or not lines[k].strip()):
        k += 1                                   # drop the old leading comment
    body = "\n".join(lines[k:])
    count = {}

    def sub(pattern, repl, minimum=1, flags=re.M):
        nonlocal body
        body, n = re.subn(pattern, repl, body, flags=flags)
        count[pattern] = n
        assert n >= minimum, (name, pattern, n)

    sub(r"^D_perp = \S+.*$", "D_perp = 0.388         # m^2/s", 0)
    sub(r"^chi_e = \S+.*$", "chi_e = 2.142          # m^2/s", 0)
    sub(r"^chi_i = \S+.*$", "chi_i = 0.9885         # m^2/s", 0)
    sub(r"^n_core = \S+.*$", "n_core = %s       # m^-3, held on the core boundary (psiN = 0.90)" % ncore, 0)
    sub(r"^power_core = \S+.*$", "power_core = 125e3     # W", 0 if name == "full.inp" else 1)
    sub(r"^gamma_i = 2.5$", "gamma_i = 3.5          # 2.5 T_i and the kinetic energy of the ion")
    sub(r"^gamma_e = 4.5$", "gamma_e = 5.3\nsecondary_electron_coef = 0.5")
    sub(r"^flux_limit = 0.2$", "flux_limit = neutral_limiter\nlimiter_gradient_floor = %s" % floor)
    # the two species' shares of the power: electrons first in none of the inputs, so by section
    parts = re.split(r"(?m)^(\[[^\]]+\])$", body)
    for k in range(1, len(parts), 2):
        share = {"[e]": "electron_share", "[d+]": "(1 - electron_share)", "[Pe]": "electron_share",
                 "[Pd+]": "(1 - electron_share)"}.get(parts[k])
        if share:
            parts[k + 1] = parts[k + 1].replace("core_power = 0.5 * power_core", "core_power = %s * power_core" % share)
            parts[k + 1] = parts[k + 1].replace("source = 0.5 * power_core", "source = %s * power_core" % share)
    body = "".join(parts)
    assert "0.5 * power_core" not in body or name == "full.inp", name
    sub(r"^(recycle_as = d)$", r"\1\nanomalous_nu = 0.2", 1)
    if name == "struct.inp":
        # Neutrals meet the targets over their surface area, as the wall faces of the
        # wall-conforming grid do (the default of the structured code is the area
        # perpendicular to B, 18 times smaller here). Needs bin/v22 or later.
        sub(r"^(neutral_boundary_pfr = true)$", r"\1\nneutral_boundary_target_surface_area = true")
        sub(r"^(\[recycling\])$", r"\1\npump_target_surface_area = true")
    if name == "puff.inp":                       # coefficients are written out in this input
        sub(r"^anomalous_D = 0.2$", "anomalous_D = 0.388", 2)
        parts = body.split("anomalous_chi = 1.0")
        assert len(parts) == 3, len(parts)
        body = parts[0] + "anomalous_chi = 0.9885" + parts[1] + "anomalous_chi = 2.142" + parts[2]
    if name == "full.inp":
        sub(r"^anomalous_D = 0.2$", "anomalous_D = 0.388", 2)
    if name == "goat_profile.inp":
        assert "anomalous_D" not in body and "anomalous_chi" not in body
    head = ("# TCV-X21 (TCV discharge 65402, lower single null Ohmic L-mode), standard set-up of the paper\n"
            "# (tcvx21/make_std_inputs.py; settings after the SOLPS-ITER case of Carli et al., arXiv:2609.27435):\n"
            "# %s\n"
            "neutral_limiter = %s    # diffusive neutral flux at most this fraction of n vbar/4\n"
            "electron_share = %s    # of the power through the core boundary\n" % (HEAD[name], limiter, eshare))
    if name == "full.inp":                      # heated by sources in the grid file: no share to set here
        head = "\n".join(l for l in head.split("\n") if not l.startswith("electron_share")) 
    return head + body


if __name__ == "__main__":
    out, limiter = Path(sys.argv[1]), sys.argv[2]
    extra = sys.argv[3:6]
    out.mkdir(parents=True, exist_ok=True)
    for name, src in SOURCES.items():
        (out / name).write_text(convert(name, Path(src).read_text(), limiter, *extra))
        print("wrote", out / name)
