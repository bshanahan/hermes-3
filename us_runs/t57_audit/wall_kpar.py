"""Give the wall faces that the field crosses a parallel coefficient in a flat-cell grid file whose
converter left it at zero (the recast of a structured grid): kpar = 2 (Phi/B)^2 / V of the cell, i.e.
(Phi/B) over half the parallel length of the cell. On interior faces of such a grid the stored value is
exactly 2 (Phi/B)^2 / (V_L + V_R), so this is the same rule applied between the cell centre and the face.

usage: python wall_kpar.py <grid in> <grid out>
"""
import shutil
import sys

import netCDF4
import numpy as np

src, dst = sys.argv[1:3]
shutil.copy(src, dst)
with netCDF4.Dataset(dst, "a") as d:
    kind = np.asarray(d["us_face_kind"][:]).astype(int)
    kpar = np.asarray(d["us_face_kpar"][:]).copy()
    L = np.asarray(d["us_face_L"][:]).astype(int)
    fb = np.abs(np.asarray(d["us_face_flux"][:]) / np.asarray(d["us_face_B"][:]))
    vol = np.asarray(d["us_vol"][:]).ravel()
    w = (kind == 2) & (fb > 0)
    print("%s: %d wall faces crossed by the field, %d had kpar > 0" % (src, w.sum(), (kpar[w] > 0).sum()))
    kpar[w] = 2 * fb[w]**2 / vol[L[w]]
    d["us_face_kpar"][:] = kpar
    print("wrote", dst, "| wall kpar median %.3e" % np.median(kpar[w]))
