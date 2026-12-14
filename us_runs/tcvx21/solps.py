"""Reader for SOLPS-ITER (unstructured B2.5) output, for the public TCV-X21 dataset of
Carli, Coosemans, Colandrea and Dekeyser, arXiv:2609.27435 (data: doi 10.48804/YLKIZQ,
CC-BY-NC-SA 4.0; not redistributed here: download into tcvx21/solps_carli2026/).

profiles(run dir, geometry file) returns the observables of compare.py, defined as in the
plotting scripts of that dataset (doi 10.48804/ON6WTK):
  midplane   cells cut by the line Z = 0 on the low-field side
  targets    the cells next to the target faces (face labels -34 outer, -13 inner);
             J_sat = e n_e c_s; q_par = total heat flow through the face / its area
             normal to the field
plotted against the distance from the separatrix at the outboard midplane, mapped with
the poloidal flux of the TCV-X21 equilibrium as for the Hermes-3 runs.

The flux label of a cell is the mean over its VERTICES (cell_label_r), not the value at its
centre: the grid has 24 cells around the confined plasma, so the centre of a cell lies up to
3.6 mm inside the flux surfaces that bound it (chord of a curved cell; at the targets the two
agree to 0.1 mm). CENTRE_MAPPING = True restores the value at the cell centre, which was used
until 14 December 2026 and moved the midplane profiles 3.6 mm inwards.
"""
import numpy as np

EV, MP = 1.602176634e-19, 1.67262192e-27
CENTRE_MAPPING = False


def read_b2(path):
    """All fields of a b2f* file: name -> array (reals or integers), in file order"""
    out = {}
    with open(path, errors="replace") as f:
        txt = f.read()
    for block in txt.split("*cf:")[1:]:
        head, _, body = block.partition("\n")
        kind, n, name = head.split()[:3]
        n = int(n)
        if kind == "char":
            out[name] = body.strip()
        else:
            a = np.array(body.split(), dtype=int if kind == "int" else float)
            assert a.size == n, (name, a.size, n)
            out[name] = a
    return out


def load(run, geometry):
    g = read_b2(geometry)
    s = read_b2(run + "/b2fplasmf")
    nCi, nCg, nCv, nFc, nVx = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:5])
    F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
    geo = dict(nCi=nCi, nCv=nCv, nFc=nFc, R=g["cvX"], Z=g["cvY"], vol=g["cvVol"], fcCv=F(g["fcCv"], nFc, 2) - 1,
               fcVx=F(g["fcVx"], nFc, 2) - 1, vxR=g["vxX"], vxZ=g["vxY"], fcLbl=g["fcLbl"], fcPbs=g["fcPbs"], fcS=g["fcS"],
               cvVxP=F(g["cvVxP"], nCv, 2), cvVx=g["cvVx"] - 1)
    # species: atoms (0) and D+ (1) in the fluid-neutral runs; the runs with kinetic neutrals
    # (EIRENE) and carbon add C0 and C+ .. C6+
    ns = s["na"].size // nCv
    st = dict(ne=s["ne"], te=s["te"]/EV, ti=s["ti"]/EV, na=F(s["na"], nCv, ns), ua=F(s["ua"], nCv, ns),
              fht=F(s["fht"], nFc, 2), fch=F(s["fch"], nFc, 2), po=s["po"], fna=F(s["fna"], nFc, 2, ns), dna0=F(s["dna0"], nCv, ns),
              hce0=s["hce0"], hci0=s["hci0"], ns=ns)
    return geo, st


def cell_polygons(geo):
    start, count = geo["cvVxP"][:, 0] - 1, geo["cvVxP"][:, 1]
    return [np.stack([geo["vxR"][geo["cvVx"][a:a + n]], geo["vxZ"][geo["cvVx"][a:a + n]]], 1)
            for a, n in zip(start[:geo["nCi"]], count[:geo["nCi"]])]


def cell_label_r(geo, compare):
    """distance from the separatrix at the outboard midplane [cm] of each interior cell: the mean over
    the cell's vertices, which lie on the flux surfaces bounding the cell"""
    rv = compare.rsep_of_psin(compare.psin_RZ(geo["vxR"], geo["vxZ"]))
    start, count = geo["cvVxP"][:, 0] - 1, geo["cvVxP"][:, 1]
    return np.array([rv[geo["cvVx"][a:a + n]].mean() for a, n in zip(start[:geo["nCi"]], count[:geo["nCi"]])])


def profiles(run, geometry, compare):
    """dict as returned by compare.load_structured: prof[(diagnostic, observable)] = (x [cm], value)"""
    geo, st = load(run, geometry)
    nCi = geo["nCi"]
    R, Z = geo["R"], geo["Z"]
    psin = compare.psin_RZ(R, Z)
    x_of = lambda p: compare.rsep_of_psin(p)
    xc = x_of(psin[:nCi]) if CENTRE_MAPPING else cell_label_r(geo, compare)
    prof = {}
    # outboard midplane: cells whose polygon straddles Z = 0 on the low-field side
    polys = cell_polygons(geo)
    omp = np.array([k for k, p in enumerate(polys) if p[:, 1].min() <= 0.0 < p[:, 1].max() and R[k] > compare.q["rmagx"]])
    cs = np.sqrt(EV*(st["te"] + st["ti"])/(2*MP))
    xm = xc[omp]
    prof["FHRP", "density"] = (xm, st["ne"][omp])
    prof["FHRP", "electron_temp"] = (xm, st["te"][omp])
    prof["FHRP", "jsat"] = (xm, 0.5*EV*st["ne"][omp]*cs[omp])
    # divertor-entrance Thomson chord, R = 0.9 m below the plasma
    ts = np.array([k for k, p in enumerate(polys) if p[:, 0].min() <= 0.9 < p[:, 0].max() and -0.70 < Z[k] < -0.2])
    xt = xc[ts]
    prof["TS", "density"] = (xt, st["ne"][ts])
    prof["TS", "electron_temp"] = (xt, st["te"][ts])
    for diag, lbl in (("LFS-LP", -34), ("HFS-LP", -13)):
        faces = np.flatnonzero(geo["fcLbl"] == lbl)
        cv = geo["fcCv"][faces].min(1)
        assert np.all(cv < nCi)
        fR, fZ = geo["vxR"][geo["fcVx"][faces]].mean(1), geo["vxZ"][geo["fcVx"][faces]].mean(1)
        xf = x_of(compare.psin_RZ(fR, fZ))
        prof[diag, "density"] = (xf, st["ne"][cv])
        prof[diag, "electron_temp"] = (xf, st["te"][cv])
        prof[diag, "jsat"] = (xf, EV*st["ne"][cv]*cs[cv])
        if diag == "LFS-LP":
            prof["LFS-IR", "q_parallel"] = (xf, np.abs(st["fht"][faces].sum(1)/geo["fcPbs"][faces]))
    # drift observables. Mach number positive towards the outer target (see compare.sim_profile)
    out_faces = np.flatnonzero(geo["fcLbl"] == -34)
    s_out = np.sign(np.median(st["ua"][geo["fcCv"][out_faces].min(1), 1]))     # ions flow into the outer target
    prof["FHRP", "potential"] = (xm, st["po"][omp])
    prof["FHRP", "mach_number"] = (xm, st["ua"][omp, 1]/cs[omp]*s_out)
    for diag, lbl in (("LFS-LP", -34), ("HFS-LP", -13)):
        faces = np.flatnonzero(geo["fcLbl"] == lbl)
        cv = geo["fcCv"][faces].min(1)
        xf = prof[diag, "density"][0]
        outward = np.sign(st["fht"][faces].sum(1))            # heat flows into the target: fixes the face orientation
        prof[diag, "potential"] = (xf, st["po"][cv])
        prof[diag, "current"] = (xf, st["fch"][faces].sum(1)*outward/np.abs(geo["fcPbs"][faces]))
    isep = np.argmin(np.abs(xm))
    print("%s (SOLPS-ITER): %d cells | midplane cell nearest the separatrix (%.2f cm): n_e %.2e m^-3, Te %.1f eV, Ti %.1f eV"
          % (run, nCi, xm[isep], st["ne"][omp][isep], st["te"][omp][isep], st["ti"][omp][isep]))
    return dict(struct=True, prof=prof, t=0.0, geo=geo, st=st)
