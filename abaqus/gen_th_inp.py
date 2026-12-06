"""Generate an Abaqus/Standard input deck for the Tvergaard-Hutchinson (1992)
verification case, as an independent cross-check of ssy/ssy_cohesive.py.

Same problem, different implementation:
  * half model y >= 0, plane strain, CPE4 (selectively reduced, B-bar) quads from gmsh
  * bulk: *ELASTIC + *PLASTIC (J2, perfect plasticity for H = 0, linear hardening otherwise)
  * ligament: COH2D4 cohesive elements between the body and a fixed copy of the ligament
    nodes. In the half model the element separation is half the crack opening, so the
    law is written for the half opening: delta_c/2, same sigma_hat, energy Gamma0/2.
    Trapezoidal law = linear elastic up to lam1, then tabular damage giving the plateau
    (lam1..lam2) and linear softening (lam2..1).
  * outer arc: remote mode-I K field, scaled by an amplitude; *STATIC, RIKS so the
    load-proportionality factor (LPF = K/K_ref) can fall when the crack runs.

Units: sigma_Y = 1, Gamma0 = 1 (any consistent set works). No Abaqus is available
where this was written: the deck is untested in Abaqus (2026-12-06).

Usage:  python gen_th_inp.py --shat 2.5 --out TH_s2.5.inp
"""
import argparse
import math

import gmsh
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("--E", type=float, default=300.0)
ap.add_argument("--nu", type=float, default=0.3)
ap.add_argument("--H", type=float, default=0.0)
ap.add_argument("--shat", type=float, default=2.5)
ap.add_argument("--lam1", type=float, default=0.15)
ap.add_argument("--lam2", type=float, default=0.5)
ap.add_argument("--R_over_R0", type=float, default=100.0)
ap.add_argument("--Lg_over_R0", type=float, default=2.5)
ap.add_argument("--h_over_R0", type=float, default=0.04)
ap.add_argument("--band_over_R0", type=float, default=0.8)
ap.add_argument("--Kmax_over_K0", type=float, default=4.0)
ap.add_argument("--out", type=str, required=True)
a = ap.parse_args()

E, nu, shat, l1, l2 = a.E, a.nu, a.shat, a.lam1, a.lam2
Ep = E / (1 - nu**2)
K0 = math.sqrt(Ep)
R0 = Ep / (3 * math.pi)
dc = 2.0 / (shat * (1 - l1 + l2))
R, Lg, h, Hb = a.R_over_R0 * R0, a.Lg_over_R0 * R0, a.h_over_R0 * R0, a.band_over_R0 * R0
mu = E / (2 * (1 + nu))
kappa = 3 - 4 * nu

# ------------------------------------------------------------------ mesh (quads)
gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ
pl, pt, pr, ptop = occ.addPoint(-R, 0, 0), occ.addPoint(0, 0, 0), occ.addPoint(R, 0, 0), occ.addPoint(0, R, 0)
lf, ll = occ.addLine(pl, pt), occ.addLine(pt, pr)
a1, a2 = occ.addCircleArc(pr, pt, ptop), occ.addCircleArc(ptop, pt, pl)
s = occ.addPlaneSurface([occ.addCurveLoop([lf, ll, a1, a2])])
occ.synchronize()
fb = gmsh.model.mesh.field.add("Box")
for k, v in dict(VIn=h, VOut=R / 15, XMin=-2 * Hb, XMax=Lg + 2 * Hb, YMin=0, YMax=Hb, Thickness=40 * Hb).items():
    gmsh.model.mesh.field.setNumber(fb, k, v)
fd = gmsh.model.mesh.field.add("Distance")
gmsh.model.mesh.field.setNumbers(fd, "PointsList", [pt])
fm = gmsh.model.mesh.field.add("MathEval")
gmsh.model.mesh.field.setString(fm, "F", f"{h} + 0.12*F{fd}")
fmin = gmsh.model.mesh.field.add("Min")
gmsh.model.mesh.field.setNumbers(fmin, "FieldsList", [fb, fm])
gmsh.model.mesh.field.setAsBackgroundMesh(fmin)
for k in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
    gmsh.option.setNumber(k, 0)
gmsh.option.setNumber("Mesh.RecombineAll", 1)
gmsh.option.setNumber("Mesh.Algorithm", 8)
gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)
gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 1)  # all quads
gmsh.model.mesh.generate(2)

ntags, ncoords, _ = gmsh.model.mesh.getNodes()
X = ncoords.reshape(-1, 3)[:, :2]
tag2row = {int(t): i for i, t in enumerate(ntags)}
etypes, etags, enodes = gmsh.model.mesh.getElements(2, s)
quads = [np.array(en, dtype=int).reshape(-1, 4) for et, en in zip(etypes, enodes) if et == 3][0]


def curve_nodes(c):
    nt, _, _ = gmsh.model.mesh.getNodes(1, c, includeBoundary=True)
    return sorted(set(int(t) for t in nt))


lig = curve_nodes(ll)
outer = sorted(set(curve_nodes(a1)) | set(curve_nodes(a2)))
gmsh.finalize()

# orient quads counter-clockwise
def ccw(q):
    p = X[[tag2row[t] for t in q]]
    area = 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
    return q if area > 0 else q[::-1]


quads = np.array([ccw(q) for q in quads])

# ligament: sort by x, build cohesive elements to a fixed copy of the nodes
lig = sorted(lig, key=lambda t: X[tag2row[t], 0])
nmax = int(max(ntags))
ghost = {t: nmax + i + 1 for i, t in enumerate(lig)}
coh = []
for i in range(len(lig) - 1):
    n1, n2 = lig[i], lig[i + 1]
    # COH2D4 node order: bottom face (n1', n2'), then top face (n2, n1) counter-clockwise
    coh.append((ghost[n1], ghost[n2], n2, n1))


# remote K field (unit K)
def kfield(x, y):
    r, th = math.hypot(x, y), math.atan2(y, x)
    c = math.sqrt(r / (2 * math.pi)) / (2 * mu)
    return (c * math.cos(th / 2) * (kappa - 1 + 2 * math.sin(th / 2) ** 2),
            c * math.sin(th / 2) * (kappa + 1 - 2 * math.cos(th / 2) ** 2))


# ------------------------------------------------------------------ cohesive law (half opening)
dh = 0.5 * dc                  # half separation at failure
d0 = l1 * dh                   # damage initiation (end of elastic part)
Knn = shat / d0                # penalty stiffness
table = []                     # (D, delta_pl = delta - d0)
for lam in np.linspace(l1, 1.0, 60)[1:]:
    d = lam * dh
    T = shat if lam <= l2 else shat * (1 - lam) / (1 - l2)
    D = min(1.0 - T / (Knn * d), 1.0)
    table.append((max(D, 0.0), d - d0))
table[-1] = (1.0, dh - d0)

# ------------------------------------------------------------------ write deck
Kref = K0
with open(a.out, "w") as f:
    w = f.write
    w(f"*HEADING\nTvergaard-Hutchinson 1992 verification, shat/sY={shat}, E/sY={E}, nu={nu}, H={a.H}\n")
    w(f"** K0={K0:.6g} R0={R0:.6g} dc={dc:.6g} (full opening); cohesive written for half opening\n")
    w("*NODE, NSET=ALLN\n")
    for t in ntags:
        x, y = X[tag2row[int(t)]]
        w(f"{int(t)}, {x:.10g}, {y:.10g}\n")
    w("*NODE, NSET=GHOST\n")
    for t in lig:
        x, y = X[tag2row[t]]
        w(f"{ghost[t]}, {x:.10g}, {y:.10g}\n")
    w("*ELEMENT, TYPE=CPE4, ELSET=BULK\n")
    for i, q in enumerate(quads, 1):
        w(f"{i}, {q[0]}, {q[1]}, {q[2]}, {q[3]}\n")
    e0 = len(quads)
    w("*ELEMENT, TYPE=COH2D4, ELSET=COH\n")
    for i, c in enumerate(coh, 1):
        w(f"{e0 + i}, {c[0]}, {c[1]}, {c[2]}, {c[3]}\n")
    w("*NSET, NSET=LIG\n" + "".join(f"{t},\n" for t in lig))
    w("*NSET, NSET=OUTER\n" + "".join(f"{t},\n" for t in outer))
    w("*SOLID SECTION, ELSET=BULK, MATERIAL=GLASS\n1.0\n")
    w("*COHESIVE SECTION, ELSET=COH, MATERIAL=CZ, RESPONSE=TRACTION SEPARATION, THICKNESS=SPECIFIED\n1.0, 1.0\n")
    w(f"*MATERIAL, NAME=GLASS\n*ELASTIC\n{E}, {nu}\n*PLASTIC\n")
    if a.H == 0:
        w("1.0, 0.0\n")
    else:
        for ep in np.linspace(0, 2.0, 21):
            w(f"{1.0 + a.H * ep:.8g}, {ep:.8g}\n")
    w(f"*MATERIAL, NAME=CZ\n*ELASTIC, TYPE=TRACTION\n{Knn:.8g}, {1e-6 * Knn:.8g}, {1e-6 * Knn:.8g}\n")
    w(f"*DAMAGE INITIATION, CRITERION=MAXS\n{shat:.8g}, {1e6:.8g}, {1e6:.8g}\n")
    w("*DAMAGE EVOLUTION, TYPE=DISPLACEMENT, SOFTENING=TABULAR\n")
    for D, dpl in table:
        w(f"{D:.8g}, {dpl:.8g}\n")
    w("*BOUNDARY\nGHOST, 1, 2, 0.0\n")
    w("*STEP, NLGEOM=NO, INC=5000\n*STATIC, RIKS\n")
    w(f"0.01, 1.0, 1e-8, 0.05, {a.Kmax_over_K0:.4g}\n")
    w("** K-field on the outer arc: u = LPF * K_ref * u_unit, K_ref = K0\n*BOUNDARY\n")
    for t in outer:
        x, y = X[tag2row[t]]
        ux, uy = kfield(x, y)
        w(f"{t}, 1, 1, {Kref * ux:.10g}\n{t}, 2, 2, {Kref * uy:.10g}\n")
    w("*OUTPUT, HISTORY, FREQUENCY=1\n*ENERGY OUTPUT\n")
    w("*OUTPUT, FIELD, FREQUENCY=5\n*NODE OUTPUT\nU, RF\n*ELEMENT OUTPUT, ELSET=BULK\nS, PEEQ\n")
    w("*ELEMENT OUTPUT, ELSET=COH\nSDEG, QUADSCRT, S\n*END STEP\n")
print(f"wrote {a.out}: {len(ntags)} nodes, {len(quads)} CPE4, {len(coh)} COH2D4; K0={K0:.4g} R0={R0:.4g} dc={dc:.4g}")
