"""A GOAT grid with flux tubes split in two across the field: every cell of a chosen
tube is cut along the flux surface half-way (in psi) between the two surfaces that bound
the tube. The cells of the other tubes are untouched, so this refines the grid radially
where GOAT's own options do not reach, and gives grids for a radial-resolution test.

usage: python goat_split.py traduit.out.b2us out.grd.nc all
       python goat_split.py traduit.out.b2us out.grd.nc wider=<metres> [passes=<n>]
       python goat_split.py traduit.out.b2us out.grd.nc tubes=<i,j,...> [passes=<n>]

  all             every tube once (radial resolution doubled everywhere)
  wider=<metres>  tubes that are somewhere wider than this, measured along the faces the
                  field crosses; repeated until none is left (at most `passes` times,
                  default 4)
  tubes=<i,j,..>  these tubes (index in the GOAT file = `tube` in the grid file); with
                  passes=2 their halves are split again, and so on (default 1)

A new vertex sits where the face it lies on meets the half-way flux surface (cubic
interpolation of psi along the face from psi and its gradient at the two ends) and is
given exactly that psi, so the new faces carry no parallel flow.

Where a tube runs along the wall its outer side is the wall and not a flux surface. The
half-way surface is then taken between the two surfaces that bound most of its cells; a
cell that lies wholly inside it stays whole, and the outer half becomes two tubes that
end on the wall. A tube with a cell that the half-way surface cuts in more than two
places, or with a cell wholly outside it, is left as it is and reported.
"""
import sys

import numpy as np
from scipy.optimize import brentq

import flatgrid
from b2us import read_b2us
from goat_to_bout import snap_flux_surfaces


def load(b2us_path):
    g = read_b2us(b2us_path)
    twopi = 2 * np.pi
    vpsi = g["vpsi"] / twopi
    vgrad = np.stack([g["vdpsidx"], g["vdpsidy"]], 1) / twopi
    vpsi, _ = snap_flux_surfaces(vpsi, g["fcVx"], g["fcAligned"])
    fc = -np.ones((g["nFc"], 2), int)
    for c, faces in enumerate(g["cell_faces"]):
        for f in faces:
            fc[f, 0 if fc[f, 0] < 0 else 1] = c
    kind = np.where(g["fcLbl"] == 0, flatgrid.KIND_INTERIOR,
                    np.where(g["fcLbl"] < 0, flatgrid.KIND_CORE, flatgrid.KIND_WALL))
    return dict(vx=np.asarray(g["vx"], float), vy=np.asarray(g["vy"], float), vpsi=vpsi, vgrad=vgrad,
                rbt=g["vffbz"][0] / twopi, cells=[np.asarray(c, int) for c in g["cells"]],
                tubes=[np.asarray(t, int) for t in g["tubes"]], fv=np.asarray(g["fcVx"], int), fc=fc,
                kind=np.asarray(kind, int), label=np.asarray(g["fcLbl"], int))


def crossings(ring, s):
    """positions i of the ring where the edge (i, i + 1) crosses the half-way surface"""
    return [i for i in range(len(ring)) if s[i] * s[(i + 1) % len(ring)] < 0]


def tube_plan(st, t):
    """psi of the half-way surface of tube t, or None with the reason if it cannot be split"""
    cells = st["tubes"][t]
    lo = np.array([st["vpsi"][st["cells"][c]].min() for c in cells])
    hi = np.array([st["vpsi"][st["cells"][c]].max() for c in cells])

    def most(v):        # the value most cells share
        u, n = np.unique(v, return_counts=True)
        return u[n.argmax()]
    mid = 0.5 * (most(lo) + most(hi))
    for c in cells:
        s = st["vpsi"][st["cells"][c]] - mid
        ncut = len(crossings(st["cells"][c], s))
        if np.any(s == 0) or ncut not in (0, 2):
            return None, "a cell is cut in %d places" % ncut
        if ncut == 0 and s[0] > 0:
            return None, "a cell lies wholly outside the half-way surface"
    return mid, ""


def width(st, t):
    """largest width of tube t: the longest face between two of its cells"""
    P = np.stack([st["vx"], st["vy"]], 1)
    member = set(int(c) for c in st["tubes"][t])
    both = [f for f, (a, b) in enumerate(st["fc"]) if a in member and b in member]
    if not both:
        return 0.0
    v = st["fv"][both]
    return float(np.hypot(*(P[v[:, 0]] - P[v[:, 1]]).T).max())


def split(st, select):
    """split the tubes `select` (indices); returns the new state and the tubes left alone"""
    vx, vy, vpsi, vgrad = list(st["vx"]), list(st["vy"]), list(st["vpsi"]), [tuple(g) for g in st["vgrad"]]
    cells = [c.copy() for c in st["cells"]]
    tubes = [t.copy() for t in st["tubes"]]
    fv, fc, kind, label = st["fv"], st["fc"], st["kind"], st["label"]
    face_of = {(min(a, b), max(a, b)): f for f, (a, b) in enumerate(fv)}
    tube_of = np.empty(len(cells), int)
    for t, cs in enumerate(tubes):
        tube_of[cs] = t

    mids, skipped = {}, []
    for t in select:
        mid, why = tube_plan(st, t)
        if mid is None:
            skipped.append((t, why))
        else:
            mids[t] = mid
    # a face that is cut must have the same tube on both sides
    for t in list(mids):
        fine = True
        for c in tubes[t]:
            ring = cells[c]
            for i in crossings(ring, st["vpsi"][ring] - mids[t]):
                f = face_of[tuple(sorted((int(ring[i]), int(ring[(i + 1) % len(ring)]))))]
                other = fc[f, 1] if fc[f, 0] == c else fc[f, 0]
                if other >= 0 and tube_of[other] != t:
                    fine = False
        if not fine:
            skipped.append((t, "a cut face borders another tube"))
            del mids[t]

    mid_vertex = {}          # cut face -> new vertex
    hi_cell = {}             # split cell -> its new (higher psi) half
    chord = []               # (vertex, vertex, low cell, high cell)
    for t, mid in mids.items():
        pieces = [[]]
        for c in tubes[t]:
            ring = cells[c]
            s = st["vpsi"][ring] - mid
            cut = crossings(ring, s)
            if not cut:                  # wholly inside the half-way surface: stays whole
                pieces.append([])
                continue
            new_ring, where = [], []
            for i, v in enumerate(ring):
                new_ring.append(v)
                if i in cut:
                    a, b = v, ring[(i + 1) % len(ring)]
                    f = face_of[(min(a, b), max(a, b))]
                    if f not in mid_vertex:
                        pa, pb = np.array([vx[a], vy[a]]), np.array([vx[b], vy[b]])
                        d = pb - pa
                        ya, yb = vpsi[a] - mid, vpsi[b] - mid
                        da, db = float(np.dot(vgrad[a], d)), float(np.dot(vgrad[b], d))

                        def h(x):       # cubic Hermite of psi - mid along the face
                            return ((2*x**3 - 3*x**2 + 1) * ya + (x**3 - 2*x**2 + x) * da
                                    + (-2*x**3 + 3*x**2) * yb + (x**3 - x**2) * db)
                        x = brentq(h, 0.0, 1.0)
                        x = min(max(x, 0.1), 0.9)         # never a sliver
                        pm = pa + x * d
                        mid_vertex[f] = len(vx)
                        vx.append(pm[0]); vy.append(pm[1]); vpsi.append(mid)
                        vgrad.append(tuple((1 - x) * np.array(vgrad[a]) + x * np.array(vgrad[b])))
                    where.append(len(new_ring))
                    new_ring.append(mid_vertex[f])
            p, q = where
            ring_a = new_ring[p:q + 1]
            ring_b = new_ring[q:] + new_ring[:p + 1]
            sa = vpsi[[v for v in ring_a if v not in (new_ring[p], new_ring[q])][0]] - mid
            ring_lo, ring_hi = (ring_a, ring_b) if sa < 0 else (ring_b, ring_a)
            cells[c] = np.array(ring_lo, int)
            hi_cell[c] = len(cells)
            cells.append(np.array(ring_hi, int))
            pieces[-1].append(hi_cell[c])
            chord.append((new_ring[p], new_ring[q], c, hi_cell[c]))
        # the outer halves form one tube, or several where uncut cells or an uncut face
        # between two neighbours interrupt it
        cutpair = set()
        for f in mid_vertex:
            a, b = fc[f]
            if a in hi_cell and b in hi_cell:
                cutpair.add((hi_cell[a], hi_cell[b])); cutpair.add((hi_cell[b], hi_cell[a]))
        for piece in pieces:
            run = []
            for h_ in piece:
                if run and (run[-1], h_) not in cutpair:
                    tubes.append(np.array(run, int)); run = []
                run.append(h_)
            if run:
                tubes.append(np.array(run, int))

    def half(c, v):
        """the half of cell c that holds vertex v (an original vertex of c)"""
        if c < 0 or c not in hi_cell:
            return c
        return hi_cell[c] if st["vpsi"][v] > mids[tube_of[c]] else c

    nfv, nfc, nk, nl = [], [], [], []
    for f, (a, b) in enumerate(fv):
        if f in mid_vertex:
            m = mid_vertex[f]
            for v in (a, b):
                nfv.append((v, m)); nfc.append((half(fc[f, 0], v), half(fc[f, 1], v)))
                nk.append(kind[f]); nl.append(label[f])
        else:
            for c in fc[f]:
                if c >= 0 and c in hi_cell:
                    sm = mids[tube_of[c]]
                    assert (st["vpsi"][a] - sm) * (st["vpsi"][b] - sm) > 0
            nfv.append((a, b)); nfc.append((half(fc[f, 0], a), half(fc[f, 1], a)))
            nk.append(kind[f]); nl.append(label[f])
    for a, b, lo, hi in chord:
        nfv.append((a, b)); nfc.append((lo, hi)); nk.append(flatgrid.KIND_INTERIOR); nl.append(0)
    new = dict(vx=np.array(vx), vy=np.array(vy), vpsi=np.array(vpsi), vgrad=np.array(vgrad), rbt=st["rbt"],
               cells=cells, tubes=tubes, fv=np.array(nfv, int), fc=np.array(nfc, int), kind=np.array(nk, int),
               label=np.array(nl, int))
    return new, skipped


def area(st):
    tot = 0.0
    for c in st["cells"]:
        x, y = st["vx"][c], st["vy"][c]
        tot += abs(0.5 * (x * np.roll(y, -1) - np.roll(x, -1) * y).sum())
    return tot


if __name__ == "__main__":
    st = load(sys.argv[1])
    opts = dict(a.split("=") for a in sys.argv[4:])
    a0 = area(st)
    print("read %d cells in %d tubes" % (len(st["cells"]), len(st["tubes"])))
    if sys.argv[3] == "all":
        st, skipped = split(st, range(len(st["tubes"])))
        for t, why in skipped:
            print("  tube %d left alone: %s" % (t, why))
    elif sys.argv[3].startswith("tubes="):
        sel = [int(t) for t in sys.argv[3].split("=")[1].split(",")]
        for p in range(int(opts.get("passes", 1))):
            n0 = len(st["tubes"])
            st, skipped = split(st, sel)
            for t, why in skipped:
                print("  tube %d left alone: %s" % (t, why))
            print("pass %d: %d tubes, %d split" % (p + 1, len(sel), len(sel) - len(skipped)))
            sel = sel + list(range(n0, len(st["tubes"])))
    else:
        limit = float(sys.argv[3].split("=")[1])
        never = set()
        for p in range(int(opts.get("passes", 4))):
            sel = [t for t in range(len(st["tubes"])) if t not in never and width(st, t) > limit]
            if not sel:
                break
            st, skipped = split(st, sel)
            for t, why in skipped:
                print("  tube %d left alone: %s" % (t, why))
                never.add(t)
            print("pass %d: %d tubes wider than %g m, %d split" % (p + 1, len(sel), limit, len(sel) - len(skipped)))
    print("now %d cells in %d tubes; total area changed by %.1e of itself" % (
        len(st["cells"]), len(st["tubes"]), area(st) / a0 - 1))
    grid = flatgrid.build(st["vx"], st["vy"], st["vpsi"], st["vgrad"], st["rbt"], st["cells"], st["tubes"], st["fv"],
                          st["fc"], st["kind"], st["label"])
    print("%d cells + %d ghost cells, %d faces" % (grid["nreal"], grid["nghost"], grid["nfaces"]))
    flatgrid.check(grid)
    flatgrid.write(grid, sys.argv[2], order="angle")
    print("wrote", sys.argv[2])
