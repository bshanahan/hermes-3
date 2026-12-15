"""Carli's edge conditions read from his output: flows through the faces of each boundary of his grid,
and the leakage factors they correspond to (flow / (n c_s area), heat flow / (n T c_s area)).

usage: python t57_audit/carli_edge.py <SOLPS run dir> <b2fgmtry>
"""
import sys
import numpy as np
sys.path.insert(0, "tcvx21")
import solps

EV, MP = solps.EV, solps.MP
run, geometry = sys.argv[1:3]
g = solps.read_b2(geometry)
s = solps.read_b2(run + "/b2fplasmf")
nCi, nCg, nCv, nFc, nVx = (int(v) for v in g["nCi,nCg,nCv,nFc,nVx,nFs,nFt"][:5])
F = lambda a, *shape: np.asarray(a).reshape(shape, order="F")
fcCv = F(g["fcCv"], nFc, 2) - 1
lbl = g["fcLbl"]
S = g["fcS"]
ns = s["na"].size // nCv
na = F(s["na"], nCv, ns)
ne, te, ti = s["ne"], s["te"], s["ti"]
print("fields with a face dimension:", sorted(k for k, v in s.items() if not isinstance(v, str) and v.size % nFc == 0 and v.size >= nFc and v.size % nCv != 0)[:60])
fna = F(s["fna"], nFc, 2, ns)
fhe = F(s["fhe"], nFc, 2) if "fhe" in s else None
fhi = F(s["fhi"], nFc, 2) if "fhi" in s else None
fht = F(s["fht"], nFc, 2)
for name, sel in (("SOL edge (-44..-42)", (lbl <= -42) & (lbl >= -44)), ("private edge -23", lbl == -23), ("private edge -24", lbl == -24),
                  ("inner target -13", lbl == -13), ("outer target -34", lbl == -34), ("core -21", lbl == -21)):
    f = np.flatnonzero(sel)
    a, b = fcCv[f, 0], fcCv[f, 1]
    inner = np.where(a < nCi, a, b)          # the interior cell of each boundary face
    guard = np.where(a < nCi, b, a)
    print("\n%s: %d faces, area %.3f m2; interior cell is first: %d of %d" % (name, f.size, S[f].sum(), (a < nCi).sum(), f.size))
    for comp in (0, 1):
        ion, atom = fna[f, comp, 1], fna[f, comp, 0]
        line = "  component %d: ions %.3e /s, neutrals %.3e /s" % (comp, ion.sum(), atom.sum())
        if fhe is not None:
            line += ", electron heat %.2f kW, ion heat %.2f kW" % (fhe[f, comp].sum() / 1e3, fhi[f, comp].sum() / 1e3)
        line += ", total heat (fht) %.2f kW" % (fht[f, comp].sum() / 1e3)
        print(line)
    if "edge" in name:
        for where, c in (("interior cell", inner), ("guard cell", guard)):
            cs = np.sqrt((te[c] + ti[c]) / (2 * MP))
            comp = int(np.argmax([abs(fna[f, 0, 1]).sum(), abs(fna[f, 1, 1]).sum()]))
            r = np.abs(fna[f, comp, 1]) / (na[c, 1] * cs * S[f])
            print("  values of the %s: |ion flow| / (n c_s S): min %.3e median %.3e max %.3e" % (where, r.min(), np.median(r), r.max()))
            if fhe is not None:
                re_ = np.abs(fhe[f, comp]) / (ne[c] * te[c] * cs * S[f])
                ri_ = np.abs(fhi[f, comp]) / (na[c, 1] * ti[c] * cs * S[f])
                print("      |electron heat| / (n Te c_s S): min %.3e median %.3e max %.3e ; |ion heat| / (n Ti c_s S): min %.3e median %.3e max %.3e"
                      % (re_.min(), np.median(re_), re_.max(), ri_.min(), np.median(ri_), ri_.max()))
