"""Paper figures of TCV-X21 runs: profiles against the measurements, and cross-sections.

usage (from us_runs/):
  python tcvx21/paperfigs.py profiles <out stem> <label>=<run> [<label>=<run> ...] [--field forward|reversed]
  python tcvx21/paperfigs.py fields   <out stem> <label>=<run> [<label>=<run> ...] [--q ne,te,nn]

<run> is a flat-cell run directory, '<dir>@@<grid file>' for a flat grid other than the
standard one, or '<dir>::<grid file>' for a structured (hypnotoad) grid.
`profiles` also writes <out stem>.json with the distance d_j of every observable.
"""
import glob
import json
import sys

sys.path.insert(0, "../tools/unstructured")
sys.path.insert(0, "tcvx21")
sys.path.insert(0, "numerics")
import numpy as np  # noqa: E402
import netCDF4  # noqa: E402
import paperstyle as ps  # noqa: E402
import compare as c  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402
from matplotlib.colors import LogNorm, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

ps.setup()
plt = ps.plt
WALL = np.array([(0.671, 0.750), (0.624, 0.700), (0.624, -0.700), (0.671, -0.750), (0.965, -0.750),
                 (1.136, -0.543), (1.136, 0.543), (0.965, 0.750), (0.671, 0.750)])
# measurements are black; the simulations take the other palette colours in order
STYLES = [(ps.PINK, "-"), (ps.PERIWINKLE, "--"), (ps.GREEN, "-."), (ps.MITRED, ":"),
          (ps.SECONDARY, (0, (5, 1.5, 1.5, 1.5, 1.5, 1.5)))]
EXP = {"forward": dict(color=ps.BLACK, marker="o", mfc=ps.BLACK),
       "reversed": dict(color=ps.BLACK, marker="s", mfc=ps.PAPER)}

SOLPS_GREY, SOLPS_GREY_LIGHT = "#7d7d7d", "#b9b9b9"     # SOLPS-ITER curves; the light one where both field directions share a panel


def solps_ls(lab):
    """Line style of a SOLPS-ITER curve: dashed with fluid neutrals, dotted if the label contains
    'kinetic', dash-dotted if it also contains 'finer' (the kinetic run on the finer grid)"""
    if "kinetic" not in lab:
        return "--"
    return (0, (4, 1.2, 1, 1.2)) if "finer" in lab else (0, (1, 1.2))


# Profile figure: one column per location, one row per quantity. The divertor entrance has no
# J_sat, so its column is the last one and its cell in the last row takes the heat flux at the
# outer target (with its own title).
COLS = [("Outboard midplane", "FHRP"), ("Outer target", "LFS-LP"), ("Inner target", "HFS-LP"), ("Divertor entrance", "TS")]
PANELS = [[(dg, "density") for _, dg in COLS], [(dg, "electron_temp") for _, dg in COLS],
          [("FHRP", "jsat"), ("LFS-LP", "jsat"), ("HFS-LP", "jsat"), ("LFS-IR", "q_parallel")]]
QUANT = {"density": (r"$n_e$ [$10^{18}$ m$^{-3}$]", 1e-18), "electron_temp": (r"$T_e$ [eV]", 1.0),
         "jsat": (r"$J_\mathrm{sat}$ [kA m$^{-2}$]", 1e-3), "q_parallel": (r"$q_\parallel$ [MW m$^{-2}$]", 1e-6)}


def load(path):
    return c.load_any(path)


def profiles(stem, runs, field=None):
    """field: 'forward' or 'reversed' draws the measurements of that field direction only
    (runs with drifts: their own field; runs without drifts: forward); None draws both."""
    data = [(lab, load(path)) for lab, path in runs]
    shown = [field] if field else list(EXP)
    # Hermes-3 runs take the palette in order; a run whose label contains 'SOLPS' is grey (solps_ls)
    own = iter(STYLES)
    styles = [(SOLPS_GREY, solps_ls(lab)) if "SOLPS" in lab else next(own) for lab, _ in data]
    fig, axes = plt.subplots(3, 4, figsize=(ps.WIDTH, 5.9))
    dist = {lab: {} for lab, _ in data}
    for i, row in enumerate(PANELS):
        for j, (dg, ob) in enumerate(row):
            a = axes[i, j]
            label, scale = QUANT[ob]
            xmin, xmax, ytop = np.inf, -np.inf, 0.0
            exp = {}
            for f, st in EXP.items():
                xe, ve, ee = c.exp_profile(f, dg, ob)
                exp[f] = (xe, ve, ee)
                if f not in shown:
                    continue
                a.errorbar(xe, ve*scale, ee*scale, fmt=st["marker"], ms=2.2, color=st["color"], mfc=st["mfc"],
                           mew=0.5, mec=st["color"], lw=0.45, capsize=0, zorder=2)
                xmin, xmax = min(xmin, xe.min()), max(xmax, xe.max())
                ytop = max(ytop, np.nanmax((ve + ee)*scale))
            pad = 0.08*(xmax - xmin)
            for (lab, d), (col, ls) in zip(data, styles):
                xs, vs = c.sim_profile(d, dg, ob)
                ps.plot(a, xs, vs*scale, col, ls)
                inside = (xs > xmin - pad) & (xs < xmax + pad)
                if inside.any():
                    ytop = max(ytop, np.nanmax(vs[inside]*scale))
                dist[lab]["%s %s" % (dg, ob)] = [c.distance(xs, vs, *exp[f])[0] for f in ("forward", "reversed")]
            a.set_xlim(xmin - pad, xmax + pad)
            a.set_ylim(0, 1.06*ytop)
            a.axvline(0, color=ps.RULE, lw=0.6, zorder=1)
            if i == 0:
                a.set_title(COLS[j][0], fontsize=9, pad=5)
            if ob == "q_parallel":            # the one cell that is not its column's location
                a.set_title(r"Outer target $q_\parallel$ [MW m$^{-2}$]", fontsize=8.5, pad=3)
            if j == 0:
                a.set_ylabel(label, fontsize=9)
            a.tick_params(labelsize=7.5)
    for a in axes[-1]:
        a.set_xlabel(r"$R^u - R^u_\mathrm{sep}$ [cm]")
    entries = [(Line2D([], [], color=EXP[f]["color"], marker=EXP[f]["marker"], mfc=EXP[f]["mfc"], mec=EXP[f]["color"],
                       mew=0.5, ms=3, lw=0.5), "measured, %s field" % f) for f in shown]
    entries += [(ps.handle(col, ls), lab) for (lab, _), (col, ls) in zip(data, styles)]
    # legend above the panels: one row if it fits, else rows of equal length
    chars = sum(len(lab) for _, lab in entries)
    ncol = len(entries) if (len(entries) <= 3 or (len(entries) == 4 and chars <= 90)) else (2 if len(entries) == 4 else 3)
    nrow = -(-len(entries)//ncol)
    fig.tight_layout(h_pad=0.7, w_pad=0.5, rect=(0, 0, 1, 1 - 0.031*nrow - 0.012))
    ps.legend(fig, entries, loc="upper center", ncol=ncol, fontsize=7.5, handlelength=3.0, columnspacing=1.6,
              labelspacing=0.45)
    # the mean distance d to the measurements is not drawn: it goes to <stem>.json and the terminal
    ps.save(fig, stem)
    out = {lab: {"mean": [float(v) for v in np.nanmean(np.array(list(dd.values())), axis=0)], "d": dd} for lab, dd in dist.items()}
    out["SOLPS-ITER standard (Wang et al. 2024)"] = {"mean": [float(v) for v in np.mean(np.array(list(c.SOLPS.values())), axis=0)],
                                                     "d": {"%s %s" % k: list(v) for k, v in c.SOLPS.items()}}
    json.dump(out, open(stem + ".json", "w"), indent=1)
    for lab, o in out.items():
        print("%-40s mean d: forward %.2f, reversed %.2f" % (lab, *o["mean"]))


# ---------------------------------------------------------------- cross-sections
FIELDS = {  # label, norm, colour map: viridis for densities, plasma for temperatures, inferno for radiation,
    # RdBu_r centred on zero (red positive) for signed quantities
    "ne": (r"$n_e$ [m$^{-3}$]", LogNorm(1e16, 2e19), "viridis"),
    "te": (r"$T_e$ [eV]", LogNorm(1, 150), "plasma"),
    "ti": (r"$T_i$ [eV]", LogNorm(1, 150), "plasma"),
    "nn": (r"neutral density [m$^{-3}$]", LogNorm(1e15, 1e19), "viridis"),
    "phi": (r"potential [V]", Normalize(-100, 100), "RdBu_r"),
    "nc": (r"carbon ion density [m$^{-3}$]", LogNorm(1e14, 1e18), "viridis"),
    "zeff": (r"$Z_\mathrm{eff}$", Normalize(1, 3), "viridis"),
    "mach": (r"parallel Mach number", Normalize(-1, 1), "RdBu_r"),
    "rad": (r"carbon radiation [W m$^{-3}$]", LogNorm(1e2, 1e6), "inferno"),
}
CARBON = ["c+"] + ["c+%d" % z for z in range(2, 7)]


def _adas(kind):
    d = json.load(open("json_database/%s96_c.json" % kind))
    lt, ln, co = np.array(d["log_temperature"]), np.array(d["log_density"]), np.array(d["log_coeff"])

    def f(level, te, n_e):
        x = np.clip(np.log10(np.maximum(te, 1e-30)), lt[0], lt[-1])
        y = np.clip(np.log10(np.maximum(n_e, 1.0)), ln[0], ln[-1])
        i = np.clip(np.searchsorted(lt, x), 1, len(lt) - 1)
        j = np.clip(np.searchsorted(ln, y), 1, len(ln) - 1)
        wx = (x - lt[i - 1])/(lt[i] - lt[i - 1])
        wy = (y - ln[j - 1])/(ln[j] - ln[j - 1])
        t = co[level]
        return 10**(t[i - 1, j - 1]*(1 - wx)*(1 - wy) + t[i, j - 1]*wx*(1 - wy) + t[i - 1, j]*(1 - wx)*wy + t[i, j]*wx*wy)
    return f


def carbon_radiation(r, n, te, ne):
    """Carbon radiation [W/m^3] rebuilt from the output with the OpenADAS tables the run
    uses: line radiation of C..C5+, recombination and bremsstrahlung onto C+..C6+"""
    plt_c, prb_c = _adas("plt"), _adas("prb")
    states = ["c"] + [k for k in CARBON if r.has("N" + k)]
    N = {k: r("N" + k, True)[-1][:n] for k in states if r.has("N" + k)}
    prad = np.zeros(n)
    for k in range(len(states) - 1):
        if states[k] in N:
            prad += ne*N[states[k]]*plt_c(k, te, ne)
        prad += ne*N[states[k + 1]]*prb_c(k, te, ne)
    return prad


def flat_fields(path):
    d = c.load(path)
    r, g, n = d["r"], d["g"], d["n"]
    polys = [np.stack([g["vertex_R"][v[v >= 0]], g["vertex_Z"][v[v >= 0]]], 1) for v in g["cell_vertices"]][:n]
    out = {"ne": d["Ne"][:n], "te": d["Te"][:n], "ti": d["Ti"][:n], "nn": r("Nd", True)[-1][:n]}
    if r.has("phi"):
        out["phi"] = r("phi", True)[-1][:n]
    cs = np.sqrt(c.qe*(d["Te"][:n] + d["Ti"][:n])/(2*1.67262192e-27))
    out["mach"] = r("Vd+", True)[-1][:n]/cs
    nz = [(k + 1, r("N" + s, True)[-1][:n]) for k, s in enumerate(CARBON) if r.has("N" + s)]
    if nz:
        ni = r("Nd+", True)[-1][:n]
        out["nc"] = sum(v for _, v in nz)
        out["zeff"] = (ni + sum(z*z*v for z, v in nz))/(ni + sum(z*v for z, v in nz))
        out["rad"] = carbon_radiation(r, n, out["te"], out["ne"])
    return polys, out


def struct_fields(path):
    run, gridfile = path.split("::")
    with netCDF4.Dataset(gridfile) as gf:
        cor = [np.stack([np.asarray(gf["Rxy" + s][:]), np.asarray(gf["Zxy" + s][:])], -1)
               for s in ("_corners", "_lower_right_corners", "_upper_right_corners", "_upper_left_corners")]
    P = np.stack(cor, 2)
    files = sorted(glob.glob(run + "/BOUT.dmp.*.nc"), key=lambda f: int(f.split(".")[-2]))

    def sget(name):
        parts = []
        for f in files:
            with netCDF4.Dataset(f) as dd:
                if name not in dd.variables:
                    return None
                v = dd[name]
                myg = int(dd["MYG"][...])
                parts.append(np.asarray(v[-1, :, myg:-myg, 0])*(v.getncattr("conversion") if "conversion" in v.ncattrs() else 1.0))
        return np.concatenate(parts, 1)
    mxg = 2
    polys = P[mxg:-mxg].reshape(-1, 4, 2)
    out = {}
    for key, name in (("ne", "Nd+"), ("te", "Te"), ("ti", "Td+"), ("nn", "Nd"), ("phi", "phi")):
        a = sget(name)
        if a is not None:
            out[key] = a[mxg:-mxg].ravel()
    v = sget("Vd+")
    if v is not None:
        out["mach"] = v[mxg:-mxg].ravel()/np.sqrt(c.qe*(out["te"] + out["ti"])/(2*1.67262192e-27))
    return polys, out


_RR, _ZZ = np.meshgrid(np.linspace(c.er[0], c.er[-1], 300), np.linspace(c.ez[0], c.ez[-1], 600), indexing="ij")
_PSN = c.psin_RZ(_RR, _ZZ)


def frame(a, zoom=None):
    a.plot(WALL[:, 0], WALL[:, 1], color=ps.INK, lw=0.9, zorder=5)
    a.contour(_RR, _ZZ, _PSN, levels=[1.0], colors=[ps.PAPER], linewidths=1.3, zorder=4)
    a.contour(_RR, _ZZ, _PSN, levels=[1.0], colors=[ps.INK], linewidths=0.6, linestyles="--", zorder=4.1)
    a.set_aspect("equal")
    x0, x1, y0, y1 = zoom or (0.60, 1.16, -0.77, 0.77)
    a.set_xlim(x0, x1)
    a.set_ylim(y0, y1)
    a.set_xticks([0.7, 0.9, 1.1])
    a.tick_params(labelsize=7.5, top=False, right=False)
    for s in a.spines.values():
        s.set_visible(False)


def fields(stem, runs, quantities=("ne", "te", "nn"), zoom=None):
    loaded = [(lab, struct_fields(path) if "::" in path else flat_fields(path)) for lab, path in runs]
    nr, nq = len(loaded), len(quantities)
    height = 3.9 if zoom is None else 3.0
    fig, axes = plt.subplots(1, nr*nq, figsize=(ps.WIDTH, height), squeeze=False)
    axes = axes[0]
    for k, key in enumerate(quantities):
        label, norm, cmap = FIELDS[key]
        group = axes[k*nr:(k + 1)*nr]
        for a, (lab, (polys, vals)) in zip(group, loaded):
            frame(a, zoom)
            if key in vals:
                v = np.clip(vals[key], norm.vmin, None) if isinstance(norm, LogNorm) else vals[key]
                if key in ("phi", "mach", "zeff"):      # not meaningful in near-vacuum cells
                    v = np.ma.masked_where(vals["ne"] < 1e17, v)
                pc = PolyCollection(polys, array=v, norm=norm, cmap=cmap, edgecolors="face", linewidths=0.15, rasterized=True)
                a.add_collection(pc)
            if nr > 1:
                a.set_title(lab, fontsize=8, pad=3)
            if a is not axes[0]:
                a.set_yticklabels([])
            a.set_xlabel(r"$R$ [m]", fontsize=8.5)
        cb = fig.colorbar(pc, ax=list(group), orientation="horizontal", fraction=0.035 if zoom is None else 0.06,
                          pad=0.13 if zoom is None else 0.2, aspect=18 if nr == 1 else 28)
        if not isinstance(norm, LogNorm):
            from matplotlib.ticker import MaxNLocator
            cb.locator = MaxNLocator(5)
            cb.update_ticks()
        cb.set_label(label, fontsize=8.5)
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=7.5, top=False)
        fig.canvas.draw()                      # labels at the two ends inwards: neighbouring bars do not collide
        lo_, hi_ = sorted(cb.ax.get_xlim())
        for t in cb.ax.get_xticklabels():
            x = t.get_position()[0]
            if t.get_text() and abs(x - lo_) <= 1e-6*abs(lo_):
                t.set_ha("left")
            elif t.get_text() and abs(x - hi_) <= 1e-6*abs(hi_):
                t.set_ha("right")
    axes[0].set_ylabel(r"$Z$ [m]")
    ps.save(fig, stem)


DRIFT_PANELS = [("FHRP", "potential", r"midplane $V_\mathrm{pl}$ [V]", 1.0), ("FHRP", "mach_number", r"midplane $M_\parallel$", 1.0),
                ("LFS-LP", "potential", r"outer target $V_\mathrm{pl}$ [V]", 1.0), ("HFS-LP", "potential", r"inner target $V_\mathrm{pl}$ [V]", 1.0),
                ("LFS-LP", "current", r"outer target $J_\parallel$ [kA m$^{-2}$]", 1e-3), ("HFS-LP", "current", r"inner target $J_\parallel$ [kA m$^{-2}$]", 1e-3)]


def drift_profiles(stem, runs, only=None):
    """Observables that respond to the field direction: plasma potential, parallel Mach
    number at the midplane (positive: towards the outer target) and the current density
    into the targets. One panel per observable with both field directions: measurements
    in black (filled: forward, open: reversed). Hermes-3 is drawn solid, pink (forward) and
    periwinkle (reversed); a run whose label contains 'SOLPS' grey (forward) and light grey
    (reversed), with the line style of solps_ls. A label containing 'reversed' marks the
    reversed field.
    only = 'forward' or 'reversed': one field direction (all runs are of that direction), its
    measurements only, and the Hermes-3 runs take the palette in order as in profiles() (a scan).
    The midplane Mach number leaves out cells that touch the wall (compare.sim_profile); its
    panel is shaded where the flux surfaces of the model are cut by the outboard wall.
    Distances are printed over the whole range of each run and over the range that all runs
    of a field direction cover ('common')."""

    own = iter(STYLES)
    scan = {lab: (SOLPS_GREY, solps_ls(lab)) if "SOLPS" in lab else next(own) for lab, _ in runs} if only else {}

    def style(lab):
        if only:
            return scan[lab]
        rev = "reversed" in lab
        if "SOLPS" in lab:
            return (SOLPS_GREY_LIGHT if rev else SOLPS_GREY), solps_ls(lab)
        return (ps.PERIWINKLE if rev else ps.PINK), "-"

    shown = {only: EXP[only]} if only else EXP
    data = [(lab, load(path)) for lab, path in runs]
    fig, axes = plt.subplots(3, 2, figsize=(ps.WIDTH, 7.0))
    dist = {lab: {} for lab, _ in data}
    for a, (dg, ob, label, scale) in zip(axes.ravel(), DRIFT_PANELS):
        lo, hi, xmin, xmax = np.inf, -np.inf, np.inf, -np.inf
        exp = {}
        for field, st in shown.items():
            xe, ve, ee = c.exp_profile(field, dg, ob)
            exp[field] = (xe, ve, ee)
            a.errorbar(xe, ve*scale, ee*scale, fmt=st["marker"], ms=2.6, color=st["color"], mfc=st["mfc"], mew=0.5,
                       mec=st["color"], lw=0.45, capsize=0, zorder=4)
            lo, hi = min(lo, np.nanmin((ve - ee)*scale)), max(hi, np.nanmax((ve + ee)*scale))
            xmin, xmax = min(xmin, xe.min()), max(xmax, xe.max())
        pad = 0.06*(xmax - xmin)
        prof = []
        for lab, d in data:
            field = only or ("reversed" if "reversed" in lab else "forward")
            xs, vs = c.sim_profile(d, dg, ob)
            if len(xs) == 0:
                continue
            ps.plot(a, xs, vs*scale, *style(lab))
            inside = (xs > xmin - pad) & (xs < xmax + pad)
            if inside.any():
                lo, hi = min(lo, np.nanmin(vs[inside]*scale)), max(hi, np.nanmax(vs[inside]*scale))
            dist[lab]["%s %s %s" % (dg, ob, field)] = c.distance(xs, vs, *exp[field])[0]
            prof.append((lab, field, xs, vs))
        # the same measurement points for every run of a field direction
        for field in shown:
            same = [p for p in prof if p[1] == field]
            if len(same) > 1:
                x0, x1 = max(p[2].min() for p in same), min(p[2].max() for p in same)
                xe, ve, ee = exp[field]
                m = (xe > x0) & (xe < x1)
                for lab, _, xs, vs in same:
                    dist[lab]["%s %s %s common" % (dg, ob, field)] = float(np.sqrt(np.mean((np.interp(xe[m], xs, vs) - ve[m])**2/ee[m]**2)))
        a.set_xlim(xmin - pad, xmax + pad)
        a.set_ylim(lo - 0.06*(hi - lo), hi + 0.06*(hi - lo))
        if (dg, ob) == ("FHRP", "mach_number"):
            # where the outboard wall cuts the flux surfaces of the model: beyond the surface it is tangent to
            zw = np.linspace(WALL[5][1], WALL[6][1], 400)
            xw = float(c.rsep_of_psin(np.array([c.psin_RZ(np.full_like(zw, WALL[5][0]), zw).min()]))[0])
            if xw < xmax + pad:
                a.axvspan(xw, xmax + pad, color=ps.RULE, alpha=0.55, lw=0, zorder=0)
                a.text(0.5*(xw + xmax + pad), hi + 0.03*(hi - lo), "wall shadow", rotation=90, ha="center", va="top",
                       fontsize=6.5, color=ps.SECONDARY)
        a.axvline(0, color=ps.RULE, lw=0.6, zorder=1)
        a.axhline(0, color=ps.RULE, lw=0.6, zorder=1)
        a.tick_params(labelsize=7.5)
        a.set_title(label, fontsize=8.5, pad=3)
    for a in axes[-1]:
        a.set_xlabel(r"$R^u - R^u_\mathrm{sep}$ [cm]")
    entries = [(Line2D([], [], color=EXP[f]["color"], marker=EXP[f]["marker"], mfc=EXP[f]["mfc"], mec=EXP[f]["color"],
                       mew=0.5, ms=3.2, lw=0.5), "measured, %s%s" % (f, " field" if only else "")) for f in shown]
    entries += [(ps.handle(*style(lab)), lab) for lab, _ in data]
    fig.tight_layout(h_pad=0.8, w_pad=1.0, rect=(0, 0, 1, 0.93))
    ps.legend(fig, entries, loc="upper center", ncol=4 if len(entries) in (4, 7, 8) else 3, fontsize=8 if len(entries) < 7 else 7.5, handlelength=3.0, columnspacing=1.6)
    ps.save(fig, stem)
    json.dump(dist, open(stem + ".json", "w"), indent=1)
    for lab, dd in dist.items():
        print("%-40s" % lab, " ".join("%s %.2f" % (k.replace(" ", "/"), v) for k, v in dd.items()))


def neutral_scan(stem, groups, field=None):
    """Outer target and the two gauge pressures against the neutral flux limiter.
    groups: label=<limiter>:<run>,<limiter>:<run>,... ('inf' = none)
    field None (the earlier figure): outer-target peak T_e and n_e, bands between the values
    measured in the two field directions.
    field 'forward' or 'reversed' (runs without drifts are shown against forward data): peak
    T_e, and the ion flux onto the outer target as a fraction of the measured one (J_sat
    integrated over the positions of the probes: the quantity the probes measure, where the
    density they quote depends on the sound speed assumed); measurements of that field
    direction only, with the error bar of the peak T_e point and the summed J_sat errors."""
    import summary
    meas = {"pdiv": (6.4, 3.8), "ptmp": (5.3, 3.8)}        # forward, reversed [mPa]
    fig, axes = plt.subplots(1, 4, figsize=(ps.WIDTH, 2.6))
    entries = []
    finite = [float(item.split(":", 1)[0]) for _, spec in groups for item in spec.split(",") if not item.startswith("inf")]
    xinf = 60.0 if max(finite) > 5 else 12.0
    if field:
        xj, vj, ej = c.exp_profile(field, "LFS-LP", "jsat")
        okj = np.isfinite(vj)
        xj, vj, ej = xj[okj], vj[okj], ej[okj]
    for (lab, spec), (col, ls), mk in zip(groups, [(ps.PINK, "-"), (ps.MITRED, "--"), (ps.PERIWINKLE, "-.")], ("o", "s", "^")):
        xs, rows = [], []
        for item in spec.split(","):
            lim, run = item.split(":", 1)
            d = c.load_any(run)
            _, tt = c.sim_profile(d, "LFS-LP", "electron_temp")
            q = summary.gauges(d)
            if field:
                xt, jt = c.sim_profile(d, "LFS-LP", "jsat")
                second = np.trapz(np.interp(xj, xt, jt), xj)/np.trapz(vj, xj)
            else:
                xt, nt = c.sim_profile(d, "LFS-LP", "density")
                second = nt.max()/1e18
            xs.append(xinf if lim == "inf" else float(lim))
            rows.append((tt.max(), second, q["pdiv"], q["ptmp"]))
        o = np.argsort(xs)
        xs, rows = np.array(xs)[o], np.array(rows)[o]
        for a, k in zip(axes, range(4)):
            ps.plot(a, xs, rows[:, k], col, ls, marker=mk, ms=4)
        entries.append((ps.handle(col, ls, marker=mk), lab))
        print(lab, "| limiter, peak T_e, %s, p_div, p_tmp" % ("ion flux / measured" if field else "peak n_e"))
        for x, r in zip(xs, rows):
            print("   %5s  %6.2f  %6.2f  %6.2f  %6.2f" % ("none" if x == xinf else "%g" % x, *r))
    if field:
        k = ("forward", "reversed").index(field)
        xe, ve, ee = c.exp_profile(field, "LFS-LP", "electron_temp")
        i = int(np.nanargmax(ve))
        fe = np.trapz(ej, xj)/np.trapz(vj, xj)
        bands = [(ve[i] - ee[i], ve[i] + ee[i]), (1 - fe, 1 + fe), (meas["pdiv"][k],)*2, (meas["ptmp"][k],)*2]
        titles = (r"outer target peak $T_e$ [eV]", r"outer target ion flux / measured", r"$p_\mathrm{div}$ [mPa]", r"$p_\mathrm{tmp}$ [mPa]")
    else:
        exp_t = [np.nanmax(c.exp_profile(f, "LFS-LP", "electron_temp")[1]) for f in ("forward", "reversed")]
        exp_n = [np.nanmax(c.exp_profile(f, "LFS-LP", "density")[1])/1e18 for f in ("forward", "reversed")]
        bands = [sorted(exp_t), sorted(exp_n), sorted(meas["pdiv"]), sorted(meas["ptmp"])]
        titles = (r"outer target $T_e$ [eV]", r"outer target $n_e$ [$10^{18}$ m$^{-3}$]", r"$p_\mathrm{div}$ [mPa]", r"$p_\mathrm{tmp}$ [mPa]")
    for a, (lo, hi), title in zip(axes, bands, titles):
        a.axhspan(lo, hi, color=ps.RULE, lw=0, zorder=0)
        for v in (lo, hi):
            a.axhline(v, color=ps.RULE if not field else ps.BLACK, lw=1.2 if not field else 0.6, zorder=0)
        a.set_xscale("log")
        if field:
            top = max(a.get_ylim()[1], hi)
            if title.startswith("$p_") and top > 20*hi:
                # one run far above the measured pressure would flatten all the others: logarithmic axis
                low = min(float(np.min(ln.get_ydata())) for ln in a.lines)
                a.set_yscale("log"); a.set_ylim(0.6*low, 1.6*top)
            else:
                a.set_ylim(0, 1.08*top)
            a.set_xlim(0.14, 17)
            a.set_xticks([0.2, 1, 2, 4, xinf]); a.set_xticklabels(["0.2", "1", "2", "4", "none"])
        else:
            a.set_yscale("log")
            a.set_xlim(0.14, 85)
            a.set_xticks([0.2, 1, 10, xinf]); a.set_xticklabels(["0.2", "1", "10", "none"])
        a.minorticks_off()
        a.set_title(title, fontsize=8.5, pad=3)
        a.set_xlabel("neutral flux limiter", fontsize=8.5)
        a.tick_params(labelsize=7.5)
    if field:
        entries.append((ps.handle(ps.BLACK, "-", lw=0.6), "measured, %s field" % field))
    else:
        entries.append((plt.Rectangle((0, 0), 1, 1, color=ps.RULE, lw=0), "measured, both field directions"))
    fig.tight_layout(w_pad=0.8, rect=(0, 0, 1, 0.9))
    ps.legend(fig, entries, loc="upper center", ncol=len(entries), fontsize=7.5, handlelength=3.0, columnspacing=1.5)
    ps.save(fig, stem)


CORE_DATA = "tcvx21/data/1.experimental_data_reference_scenario_dataset_TCV_CORE.mat"


def core_profiles(stem, runs):
    """Outboard-midplane profiles from the magnetic axis to the separatrix against the core
    measurements of the TCV-X21 dataset (Thomson scattering n_e, T_e in both field
    directions; T_i in reversed field)"""
    from scipy.io import loadmat
    meas = loadmat(CORE_DATA, squeeze_me=True, struct_as_record=False)["dataset_TCV_CORE"]
    data = [(lab, load(path)) for lab, path in runs]
    panels = [("ne", "density", r"$n_e$ [$10^{19}$ m$^{-3}$]", 1e-19), ("Te", "electron_temp", r"$T_e$ [eV]", 1.0),
              ("Ti", "ion_temp", r"$T_i$ [eV]", 1.0)]
    fig, axes = plt.subplots(1, 3, figsize=(ps.WIDTH, 2.7))
    for a, (key, obs, label, scale) in zip(axes, panels):
        top = 0.0
        for fld, field in (("Forw", "forward"), ("Rev", "reversed")):
            m = getattr(meas, fld)
            if not hasattr(m, key):
                continue
            x = getattr(m, key)
            st = EXP[field]
            a.errorbar(x.r, x.val*scale, x.err*scale, fmt=st["marker"], ms=2.2, color=st["color"], mfc=st["mfc"], mew=0.5,
                       mec=st["color"], lw=0.4, capsize=0, zorder=2)
            top = max(top, np.nanmax((x.val + x.err)*scale))
        for (lab, d), (col, ls) in zip(data, STYLES):
            xs, vs = c.sim_profile(d, "FHRP", obs)
            ps.plot(a, xs, vs*scale, col, ls)
            inside = xs < 0.5
            if inside.any():
                top = max(top, np.nanmax(vs[inside]*scale))
        a.set_xlim(-15.5, 1.0)
        a.set_ylim(0, 1.05*top)
        a.axvline(0, color=ps.RULE, lw=0.6, zorder=1)
        a.set_title(label, fontsize=8.5, pad=3)
        a.set_xlabel(r"$R^u - R^u_\mathrm{sep}$ [cm]", fontsize=8.5)
        a.tick_params(labelsize=7.5)
    entries = [(Line2D([], [], color=EXP[f]["color"], marker=EXP[f]["marker"], mfc=EXP[f]["mfc"], mec=EXP[f]["color"],
                       mew=0.5, ms=3, lw=0.5), "measured, %s field" % f) for f in EXP]
    entries += [(ps.handle(col, ls), lab) for (lab, _), (col, ls) in zip(data, STYLES)]
    fig.tight_layout(w_pad=0.9, rect=(0, 0, 1, 0.88))
    ps.legend(fig, entries, loc="upper center", ncol=min(len(entries), 3), fontsize=7.5, handlelength=3.0, columnspacing=1.5)
    ps.save(fig, stem)


def grids(stem, flat_grid, struct_grid):
    """The wall-conforming grid and the orthogonal grid, whole vessel and divertor"""
    import flatgrid
    g = flatgrid.read(flat_grid)
    n = g["nreal"]
    fp = [np.stack([g["vertex_R"][v[v >= 0]], g["vertex_Z"][v[v >= 0]]], 1) for v in g["cell_vertices"]][:n]
    with netCDF4.Dataset(struct_grid) as gf:
        cor = [np.stack([np.asarray(gf["Rxy" + k][:]), np.asarray(gf["Zxy" + k][:])], -1)
               for k in ("_corners", "_lower_right_corners", "_upper_right_corners", "_upper_left_corners")]
    sp = np.stack(cor, 2)[2:-2].reshape(-1, 4, 2)
    fig = plt.figure(figsize=(ps.WIDTH, 4.3))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.5], wspace=0.12, hspace=0.22)
    ax = [fig.add_subplot(gs[:, 0]), fig.add_subplot(gs[:, 1]), fig.add_subplot(gs[0, 2]), fig.add_subplot(gs[1, 2])]
    zoom = (0.60, 1.02, -0.77, -0.33)
    for a, polys, col, title, z in ((ax[0], fp, ps.BLACK, r"(a) wall-conforming" + "\n" + r"\phantom{(a)} %d cells" % n, None),
                                    (ax[1], sp, ps.BLACK, r"(b) orthogonal" + "\n" + r"\phantom{(b)} %d cells" % len(sp), None),
                                    (ax[2], fp, ps.BLACK, r"(c) wall-conforming, divertor", zoom),
                                    (ax[3], sp, ps.BLACK, r"(d) orthogonal, divertor", zoom)):
        a.add_collection(PolyCollection(polys, facecolors="none", edgecolors=col, linewidths=0.22 if z is None else 0.4, rasterized=True))
        a.plot(WALL[:, 0], WALL[:, 1], color=ps.INK, lw=0.9, zorder=5)
        x0, x1, y0, y1 = z or (0.60, 1.16, -0.77, 0.77)
        a.set_xlim(x0, x1); a.set_ylim(y0, y1)
        a.set_box_aspect((y1 - y0)/(x1 - x0))
        a.set_title(title, fontsize=8.5, loc="left", pad=3)
        a.tick_params(labelsize=7.5, top=False, right=False)
        for sp_ in a.spines.values():
            sp_.set_visible(False)
    ax[0].set_ylabel(r"$Z$ [m]"); ax[1].set_yticklabels([])
    for a in (ax[0], ax[1], ax[3]):
        a.set_xlabel(r"$R$ [m]")
    ax[2].set_xticklabels([])
    for a in ax[2:]:
        a.yaxis.tick_right()
        a.yaxis.set_label_position("right")
        a.set_ylabel(r"$Z$ [m]")
    ps.save(fig, stem)


if __name__ == "__main__":
    mode, stem = sys.argv[1], sys.argv[2]
    args = sys.argv[3:]
    quant = ("ne", "te", "nn")
    zoom = None
    if "--q" in args:
        k = args.index("--q")
        quant = tuple(args[k + 1].split(","))
        del args[k:k + 2]
    field = None
    if "--field" in args:
        k = args.index("--field")
        field = args[k + 1]
        assert field in EXP, field
        del args[k:k + 2]
    if "--solps-grey" in args:           # grey is now the only style of the SOLPS-ITER curves
        args.remove("--solps-grey")
    if "--divertor" in args:
        args.remove("--divertor")
        zoom = (0.60, 1.02, -0.77, -0.30)
    runs = [a.rsplit("=", 1) for a in args]     # the label may contain "="
    if mode == "grids":
        grids(stem, args[0], args[1])
    elif mode == "profiles":
        profiles(stem, runs, field)
    elif mode == "drifts":
        drift_profiles(stem, runs, field)
    elif mode == "neutrals":
        neutral_scan(stem, runs, field)
    elif mode == "core":
        core_profiles(stem, runs)
    else:
        fields(stem, runs, quant, zoom)
    print("wrote", stem)
