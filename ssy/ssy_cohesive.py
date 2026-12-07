"""Small-scale-yielding (SSY) boundary-layer model of mode-I crack growth.

Half model (y >= 0) of a plane-strain crack along y = 0, x < 0. The ligament
x > 0 carries a trapezoidal cohesive law (Tvergaard & Hutchinson 1992). The
outer semicircle r = R carries the remote mode-I K displacement field. The bulk
is J2 elastic-plastic with linear isotropic hardening (H = 0: perfect plasticity),
small strain, integrated by closed-form radial return written in UFL, so the
Jacobian is the consistent tangent.

Units: sigma_Y = 1, Gamma0 = 1. Lengths are in Gamma0/sigma_Y.

This is verification code (step 1 of 13_Prior_Work_Check_and_Computation_Plan).
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path

import numpy as np
import ufl
import basix.ufl
import gmsh
from mpi4py import MPI
from petsc4py import PETSc
from dolfinx import fem, default_scalar_type
from dolfinx.fem.petsc import NonlinearProblem
from dolfinx.io import gmsh as gmshio

LIG, FACE, OUTER = 1, 2, 3


# ----------------------------------------------------------------------------- mesh
def build_mesh(R: float, Lg: float, h: float, H_band: float, comm=MPI.COMM_WORLD):
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("ssy")
    occ = gmsh.model.occ
    p_left = occ.addPoint(-R, 0, 0)
    p_tip = occ.addPoint(0, 0, 0)
    p_right = occ.addPoint(R, 0, 0)
    p_top = occ.addPoint(0, R, 0)
    l_face = occ.addLine(p_left, p_tip)
    l_lig = occ.addLine(p_tip, p_right)
    arc1 = occ.addCircleArc(p_right, p_tip, p_top)
    arc2 = occ.addCircleArc(p_top, p_tip, p_left)
    arc = [arc1, arc2]
    loop = occ.addCurveLoop([l_face, l_lig, arc1, arc2])
    surf = occ.addPlaneSurface([loop])
    occ.synchronize()
    gmsh.model.addPhysicalGroup(2, [surf], 1, name="bulk")
    gmsh.model.addPhysicalGroup(1, [l_lig], LIG, name="ligament")
    gmsh.model.addPhysicalGroup(1, [l_face], FACE, name="crackface")
    gmsh.model.addPhysicalGroup(1, arc, OUTER, name="outer")

    # fine band along the growth region, graded outward
    f_box = gmsh.model.mesh.field.add("Box")
    gmsh.model.mesh.field.setNumber(f_box, "VIn", h)
    gmsh.model.mesh.field.setNumber(f_box, "VOut", R / 15)
    gmsh.model.mesh.field.setNumber(f_box, "XMin", -2 * H_band)
    gmsh.model.mesh.field.setNumber(f_box, "XMax", Lg + 2 * H_band)
    gmsh.model.mesh.field.setNumber(f_box, "YMin", 0.0)
    gmsh.model.mesh.field.setNumber(f_box, "YMax", H_band)
    gmsh.model.mesh.field.setNumber(f_box, "Thickness", 40 * H_band)
    # geometric growth away from the band
    f_dist = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_dist, "PointsList", [p_tip])
    f_th = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.setString(f_th, "F", f"{h} + 0.12*F{f_dist}")
    # outer arc and its two corners with the crack plane: the coarse far-field cells at (-R, 0) produced a
    # mesh-specific spurious strain concentration (Check 5) that holds most of the stored energy without changing
    # the tip field. Cap the size along the outer boundary at R/60.
    f_out = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f_out, "CurvesList", arc)
    gmsh.model.mesh.field.setNumbers(f_out, "PointsList", [p_left, p_right])
    f_oth = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.setString(f_oth, "F", f"{R / 60} + 0.5*F{f_out}")
    f_min = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(f_min, "FieldsList", [f_box, f_th, f_oth])
    gmsh.model.mesh.field.setAsBackgroundMesh(f_min)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(2)
    data = gmshio.model_to_mesh(gmsh.model, comm, 0, gdim=2)
    gmsh.finalize()
    return data.mesh, data.facet_tags


# ----------------------------------------------------------------------------- model
def constitutive(msh, uu, pr, ep_n, p_n, epsn, QT, params, mu, lmbda, E, Hh, mixed, elastic):
    """Bulk constitutive update (small or finite strain J2, optional 8-chain network). Returns the stress for the
    residual, its work-conjugate measure, the history update and helpers. Shared by the SSY model and by
    tests/test_finite_homogeneous.py."""
    def eps3(w):
        e = ufl.sym(ufl.grad(w))
        return ufl.as_tensor([[e[0, 0], e[0, 1], 0], [e[1, 0], e[1, 1], 0], [0, 0, 0]])
    sY_c = None
    dt_c = None
    Jd = None
    I3 = ufl.Identity(3)
    Kb = lmbda + 2 * mu / 3
    finite = params.get("finite", False)
    if finite and not mixed:
        raise ValueError("--finite requires --mixed")
    Fn_hist = fem.Function(QT)  # finite strain: F at the last accepted state (history for the relative gradient)
    if finite:
        for f_ in (ep_n, epsn, Fn_hist):   # be_bar = I, F = I in the reference state
            a_ = f_.x.array.reshape(-1, 9); a_[:] = 0.0; a_[:, [0, 4, 8]] = 1.0

    def grad3(w):
        g = ufl.grad(w)
        return ufl.as_tensor([[g[0, 0], g[0, 1], 0], [g[1, 0], g[1, 1], 0], [0, 0, 0]])

    if finite:
        # Finite-strain J2 plasticity, multiplicative split, Simo (1988) / Simo & Hughes (1998) Box 9.1:
        # isochoric elastic left Cauchy-Green tensor be_bar is the history (stored in ep_n, initial I);
        # Kirchhoff stress tau = J p I + s, s = mu dev(be_bar); mixed pressure p = kappa/2 (J - 1/J).
        # Elastic strains are small (sigma_Y/E = 0.003), so this hyperelastic form and the hypoelastic
        # Jaumann form of T&H (their Eq. 2.1) coincide to O(sigma_Y/E).
        Fd = I3 + grad3(uu)
        Jd = ufl.det(Fd)
        frel = Fd * ufl.inv(Fn_hist)
        fbar = ufl.det(frel) ** (-1.0 / 3.0) * frel
        be_tr = fbar * ep_n * fbar.T
        s_tr = mu * ufl.dev(be_tr)
        mu_eff = mu * ufl.tr(be_tr) / 3
    else:
        eps_e_tr = eps3(uu) - ep_n
        if mixed:
            s_tr = 2 * mu * ufl.dev(eps_e_tr)
        else:
            s_tr = ufl.dev(lmbda * ufl.tr(eps_e_tr) * I3 + 2 * mu * eps_e_tr)
        mu_eff = mu
    q_tr = ufl.sqrt(1.5 * ufl.inner(s_tr, s_tr) + 1e-20)
    if elastic:
        dp = 0 * q_tr
    else:
        sY_c = fem.Constant(msh, default_scalar_type(1e6))  # first step elastic, then sigma_Y
        Nh = params.get("N", 0.0)
        if Nh > 0:
            # Power-law hardening as in Tvergaard & Hutchinson (1992), uniaxial:
            #   eps = sigma/E (sigma <= sigma_Y),  eps = (sigma_Y/E)(sigma/sigma_Y)^(1/N) (sigma > sigma_Y),
            # so the equivalent plastic strain at flow stress s is p(s) = (sY/E)[(s/sY)^(1/N) - s/sY].
            # Radial return: find s with q_tr - s = 3 mu (p(s) - p_n). In w = (s/sY)^(1/N) the residual
            # h(w) = (sY/E)(w - w^N) - p_n - (q_tr - sY w^N)/(3 mu) is increasing and convex for nu < 1/2,
            # so Newton from w0 = (q_tr/sY)^(1/N) converges monotonically. 12 unrolled steps, each written
            # without cancellation of the linear term; tests/test_powerlaw_return.py checks it vs brentq
            # (max relative error 5e-13 for N = 0.05-0.2, q/s_n up to 30). Finite strain: mu -> mu_bar.
            def p_of(sv):
                return (sY_c / E) * ((sv / sY_c) ** (1.0 / Nh) - sv / sY_c)
            qy = ufl.max_value(q_tr, sY_c)
            yielding = ufl.gt(p_of(qy) - p_n, 0.0)
            w = (qy / sY_c) ** (1.0 / Nh)
            for _ in range(12):
                wN = w ** Nh
                dh = (sY_c / E) * (1 - Nh * wN / w) + sY_c * Nh * (wN / w) / (3 * mu_eff)
                w = ((sY_c / E) * (1 - Nh) * wN + p_n + (q_tr - sY_c * (1 - Nh) * wN) / (3 * mu_eff)) / dh
            sv = sY_c * w ** Nh
            dp = ufl.conditional(yielding, (q_tr - sv) / (3 * mu_eff), 0.0)
        elif params.get("vp_m", 0.0) > 0:
            # Rate-dependent (power-law overstress) flow with yield softening, implicit (backward Euler):
            #   dp/dt = edot0 (sigma_e / sigma_f(p))^(1/m),  sigma_f(p) = sY [1 - d (1 - exp(-p/p_s))].
            # Time enters only through Lambda * dt_c, Lambda = edot0 T (T = time per K0 of load in phase A, per dc/2
            # of window opening in the arc phase) and dt_c = the step's load increment in those units.
            # Return: r(z) = q_tr - 3 mu e^z - sigma_f(p_n + e^z) (e^z / (Lambda dt))^m = 0 in z = ln dp; r is
            # monotone decreasing in z when 3 mu exceeds the softening slope, so Newton in z is safe. The rate
            # dependence regularizes softening (a loading-rate-dependent length), the reason it was added (R5-5).
            d_s, p_s, m_v, Lam = params.get("soft", 0.0), params["p_soft"], params["vp_m"], params["vp_Lambda"]
            dt_c = fem.Constant(msh, default_scalar_type(1.0))
            def sf(pv):
                return sY_c * (1 - d_s * (1 - ufl.exp(-pv / p_s)))
            tau_r = Lam * dt_c
            if params.get("vp_law", "power") == "eyring":
                # Ree-Eyring flow (Kutai's choice 2026-12-07 13:24): dp/dt = edot_y sinh(sigma_e/sc) / sinh(sigma_f(p)/sc),
                # sc = kT/Omega (activation stress, here --vp_sc in sigma_Y units); edot_y = rate at which the flow stress
                # equals sigma_f; Lambda = edot_y T. For sigma_f >> sc: sigma_e ~ sigma_f + sc ln(dp/dt / edot_y), so the
                # rate sensitivity is sc per unit ln(rate). Backward Euler in z = ln dp:
                #   r(z) = q_tr - 3 mu e^z - sc asinh(X),  X = (e^z/(Lambda dt)) sinh(sigma_f(p_n + e^z)/sc).
                sc = params["vp_sc"]
                z = ufl.min_value(ufl.ln(tau_r) + (q_tr - sf(p_n)) / sc, ufl.ln(q_tr / (3 * mu_eff)))
                z = ufl.max_value(z, -60.0)
                for _ in range(params.get("vp_its", 8)):
                    ez = ufl.exp(z); pv = p_n + ez
                    sfv = sf(pv); dsf = -sY_c * d_s / p_s * ufl.exp(-pv / p_s)
                    # log-space evaluation (sinh overflows for sigma_f/sc ~ 1e7 in the elastic first step):
                    #   ln X = z - ln(Lambda dt) + a + ln((1 - e^{-2a})/2),  a = sigma_f/sc
                    #   asinh X = ln X + ln(1 + sqrt(1 + X^-2))  (ln X >= 0),  ln(X + sqrt(X^2 + 1))  (ln X < 0)
                    a_ = sfv / sc; e2a = ufl.exp(-2 * a_)
                    lnX = z - ufl.ln(tau_r) + a_ + ufl.ln((1 - e2a) / 2)
                    hi, lo = ufl.max_value(lnX, 0.0), ufl.min_value(lnX, 0.0)
                    Xlo = ufl.exp(lo)
                    ash = ufl.conditional(ufl.ge(lnX, 0.0), hi + ufl.ln(1 + ufl.sqrt(1 + ufl.exp(-2 * hi))),
                                          ufl.ln(Xlo + ufl.sqrt(Xlo * Xlo + 1)))
                    frac = ufl.conditional(ufl.ge(lnX, 0.0), 1 / ufl.sqrt(1 + ufl.exp(-2 * hi)), Xlo / ufl.sqrt(1 + Xlo * Xlo))
                    dlnX = 1 + dsf / sc * (1 + e2a) / (1 - e2a) * ez
                    rr = q_tr - 3 * mu_eff * ez - sc * ash
                    dr = -3 * mu_eff * ez - sc * dlnX * frac
                    z = ufl.min_value(ufl.max_value(z - rr / dr, -60.0), ufl.ln(q_tr / (3 * mu_eff)) + 1e-12)
                dp = ufl.exp(z)
            z = ufl.min_value(ufl.ln(tau_r) + ufl.ln(q_tr / sf(p_n)) / m_v, ufl.ln(q_tr / (3 * mu_eff)))
            z = ufl.max_value(z, -60.0)
            for _ in range(16 if params.get("vp_law", "power") != "eyring" else 0):
                ez = ufl.exp(z)
                ov = (ez / tau_r) ** m_v
                rr = q_tr - 3 * mu_eff * ez - sf(p_n + ez) * ov
                dsf = -sY_c * d_s / p_s * ufl.exp(-(p_n + ez) / p_s)
                dr = -3 * mu_eff * ez - dsf * ez * ov - sf(p_n + ez) * m_v * ov
                z = ufl.max_value(z - rr / dr, -60.0)
            if params.get("vp_law", "power") != "eyring":
                dp = ufl.exp(z)
        elif params.get("soft", 0.0) > 0:
            # Intrinsic yield softening of a glass (yield drop), e.g. Boyce, Parks & Argon (1988) class:
            #   sigma_f(p) = sY [1 - d (1 - exp(-p/p_s))],  d = fractional drop, p_s = softening strain scale.
            # Re-hardening comes from the parallel 8-chain network (--CR, --n_chain). Radial return
            #   r(dp) = q_tr - 3 mu dp - sigma_f(p_n + dp) = 0, r' = -(3 mu - sY d/p_s e^{-p/p_s}) < 0 when
            #   3 mu > sY d/p_s (checked at startup), so Newton from the perfectly plastic guess converges.
            d_s, p_s = params["soft"], params["p_soft"]
            def sf(pv):
                return sY_c * (1 - d_s * (1 - ufl.exp(-pv / p_s)))
            yielding = ufl.gt(q_tr, sf(p_n))
            dpk = ufl.max_value(q_tr - sf(p_n), 0) / (3 * mu_eff)
            for _ in range(10):
                rr = q_tr - 3 * mu_eff * dpk - sf(p_n + dpk)
                dr = 3 * mu_eff - sY_c * d_s / p_s * ufl.exp(-(p_n + dpk) / p_s)
                dpk = dpk + rr / dr
            dp = ufl.conditional(yielding, dpk, 0.0)
        else:
            f_tr = q_tr - (sY_c + Hh * p_n)
            dp = ufl.max_value(f_tr, 0) / (3 * mu_eff + Hh)
    nflow = 1.5 * s_tr / q_tr
    if finite:
        s_new = s_tr - 2 * mu_eff * dp * nflow
        be_new = s_new / mu + ufl.tr(be_tr) / 3 * I3
        tau = Jd * pr * I3 + s_new
        CR = params.get("CR", 0.0)
        if CR > 0:
            # Two-structure glassy model (Level 2 choice; Boyce/Arruda-Boyce class): an 8-chain network spring in
            # parallel with the intersegmental J2 element. Network Kirchhoff stress (Arruda & Boyce 1993):
            #   tau_N = (C_R/3) (sqrt(n)/lam_ch) Linv(lam_ch/sqrt(n)) dev(b_bar),  lam_ch = sqrt(tr(b_bar)/3),
            # C_R = nu k T (strand density), lam_L = sqrt(n) (strand length). b_bar is the total isochoric left
            # Cauchy-Green tensor; elastic strains are O(sigma_Y/E) so it equals the plastic one to that order.
            # Linv: Cohen (1991) Pade approximant x(3 - x^2)/(1 - x^2), argument capped at 0.995.
            ncl = params["n_chain"]
            Fbar_t = Jd ** (-1.0 / 3.0) * Fd
            bbar_t = Fbar_t * Fbar_t.T
            lam_ch = ufl.sqrt(ufl.tr(bbar_t) / 3)
            xr = ufl.min_value(lam_ch / ufl.sqrt(ncl), 0.995)
            beta = xr * (3 - xr ** 2) / (1 - xr ** 2)
            tau = tau + (CR / 3) * (ufl.sqrt(ncl) / lam_ch) * beta * ufl.dev(bbar_t)
        S_res = tau * ufl.inv(Fd).T          # first Piola-Kirchhoff stress P (residual and J-integral)
        meas = Fd                            # work-conjugate measure for the stress-work density
        hist_new = be_new
        sig_cauchy = tau / Jd
    else:
        sig = (s_tr + pr * I3 if mixed else lmbda * ufl.tr(eps_e_tr) * I3 + 2 * mu * eps_e_tr) - 2 * mu * dp * nflow
        S_res = sig
        meas = eps3(uu)
        hist_new = ep_n + dp * nflow
        sig_cauchy = sig
    sig = S_res
    from types import SimpleNamespace
    return SimpleNamespace(I3=I3, Kb=Kb, finite=finite, Fn_hist=Fn_hist, grad3=grad3, Jd=Jd, S_res=S_res, meas=meas,
                           hist_new=hist_new, sig_cauchy=sig_cauchy, dp=dp, sY_c=sY_c, eps3=eps3, dt_c=dt_c)


def run(params: dict, outdir: Path):
    comm = MPI.COMM_WORLD
    E, nu = params["E"], params["nu"]
    sY, Hh = 1.0, params["H"]
    Gam0 = 1.0
    shat = params["shat"]  # sigma_hat / sigma_Y
    l1, l2 = params["lam1"], params["lam2"]
    elastic = params.get("elastic", False)

    mu = E / (2 * (1 + nu))
    lmbda = E * nu / ((1 + nu) * (1 - 2 * nu))
    Ep = E / (1 - nu**2)
    K0 = math.sqrt(Ep * Gam0)
    R0 = Ep * Gam0 / (3 * math.pi * sY**2)  # (1/3pi) E Gamma0 / ((1-nu^2) sigma_Y^2)
    eps_s = params.get("smooth_eps", 0.0)
    # Traction shape s(lam) in [0,1]; with eps_s > 0 the corners at lam1 and lam2 are rounded by a smooth min
    # of width ~eps_s (C-infinity), so Newton does not cycle between active branches (stall diagnosis, R5).
    # dc is rescaled so that Gamma0 = 1/2 shat dc * 2*int_0^1 s dlam stays exactly 1.
    def shape_np(x):
        a, b, c = x / l1, np.ones_like(x), (1 - x) / (1 - l2)
        if eps_s > 0:
            sm = lambda p, q: 0.5 * (p + q - np.sqrt((p - q) ** 2 + eps_s ** 2))
            v = sm(sm(a, b), c)
        else:
            v = np.minimum(np.minimum(a, b), c)
        return np.where(x < 1.0, np.maximum(v, 0.0), 0.0)
    xs_ = np.linspace(0, 1, 200001)
    area = float(np.sum(0.5 * (shape_np(xs_[1:]) + shape_np(xs_[:-1])) * np.diff(xs_)))  # = (1 - l1 + l2)/2 exact
    dc = Gam0 / (shat * area)  # Gamma0 = shat dc int_0^1 s dlam

    R = params["R_over_R0"] * R0
    Lg = params["Lg_over_R0"] * R0
    h = params["h_over_R0"] * R0
    msh, ft = build_mesh(R, Lg, h, H_band=params["band_over_R0"] * R0)
    gdim = 2

    mixed = params.get("mixed", False)
    Ve = basix.ufl.element("Lagrange", msh.basix_cell(), 2, shape=(gdim,))
    if mixed:
        # Taylor-Hood P2-P1 displacement-pressure: locking-free for incompressible plastic flow
        Pe = basix.ufl.element("Lagrange", msh.basix_cell(), 1)
        W = fem.functionspace(msh, basix.ufl.mixed_element([Ve, Pe]))
        WU = W.sub(0)
        u = fem.Function(W, name="w")
        uu, pr = ufl.split(u)
        v, qv = ufl.TestFunctions(W)
    else:
        W = fem.functionspace(msh, Ve)
        WU = W
        u = fem.Function(W, name="u")
        uu = u
        v = ufl.TestFunction(W)
    V = W  # space of the unknown
    Vc, mapU = WU.collapse() if mixed else (W, None)
    V1, map1 = WU.sub(1).collapse()
    map1 = np.asarray(map1, dtype=np.int64).ravel()

    qdeg = 2
    Qe_t = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(3, 3), degree=qdeg)
    Qe_s = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(), degree=qdeg)
    QT, QS = fem.functionspace(msh, Qe_t), fem.functionspace(msh, Qe_s)
    ep_n = fem.Function(QT)  # plastic strain (3x3, plane strain)
    p_n = fem.Function(QS)  # equivalent plastic strain
    W_n = fem.Function(QS)   # REVIEW: accumulated stress work density
    sig_n = fem.Function(QT) # REVIEW: stress at last accepted state
    epsn = fem.Function(QT)  # REVIEW: total strain at last accepted state
    dx = ufl.Measure("dx", domain=msh, metadata={"quadrature_degree": qdeg, "quadrature_scheme": "default"})
    ds = ufl.Measure("ds", domain=msh, subdomain_data=ft, metadata={"quadrature_degree": 6})

    def eps3(w):
        e = ufl.sym(ufl.grad(w))
        return ufl.as_tensor([[e[0, 0], e[0, 1], 0], [e[1, 0], e[1, 1], 0], [0, 0, 0]])

    C_ = constitutive(msh, uu, pr if mixed else None, ep_n, p_n, epsn, QT, params, mu, lmbda, E, Hh, mixed, elastic)
    I3, Kb, finite, Fn_hist, grad3, Jd = C_.I3, C_.Kb, C_.finite, C_.Fn_hist, C_.grad3, C_.Jd
    S_res, meas, hist_new, sig_cauchy, dp, sY_c = C_.S_res, C_.meas, C_.hist_new, C_.sig_cauchy, C_.dp, C_.sY_c
    dt_c = C_.dt_c
    sig = S_res

    # cohesive law on the ligament, opening delta = 2 u_y (half model)
    lam_max = fem.Function(V1)
    lam_max.x.array[:] = 1e-8
    lam = 2 * uu[1] / dc
    lam_e = ufl.max_value(lam, lam_max)

    def T_env(x):
        if eps_s > 0:
            sm = lambda p, q: 0.5 * (p + q - ufl.sqrt((p - q) ** 2 + eps_s ** 2))
            v = sm(sm(x / l1, 1.0), (1 - x) / (1 - l2))
            return ufl.conditional(ufl.lt(x, 1.0), shat * ufl.max_value(v, 0.0), 0.0)
        return ufl.conditional(
            ufl.lt(x, l1), shat * x / l1,
            ufl.conditional(ufl.lt(x, l2), shat,
                            ufl.conditional(ufl.lt(x, 1.0), shat * (1 - x) / (1 - l2), 0.0)))

    T = T_env(lam_e) * lam / lam_e
    if params.get("true_traction") and finite:
        # T&H apply the traction law to true stress: nominal traction = true traction x stretch of the face
        T = T * (1 + ufl.grad(uu)[0, 0])
    F = ufl.inner(S_res, grad3(v)) * dx + T * v[1] * ds(LIG)
    if mixed:
        if finite:
            F = F + (0.5 * (Jd - 1 / Jd) - pr / Kb) * qv * dx
        else:
            F = F + (ufl.tr(eps3(uu)) - pr / Kb) * qv * dx

    # remote K field (unit K)
    kappa = 3 - 4 * nu

    def kfield(x):
        r = np.sqrt(x[0] ** 2 + x[1] ** 2)
        th = np.arctan2(x[1], x[0])
        c = np.sqrt(r / (2 * np.pi)) / (2 * mu)
        ux = c * np.cos(th / 2) * (kappa - 1 + 2 * np.sin(th / 2) ** 2)
        uy = c * np.sin(th / 2) * (kappa + 1 - 2 * np.cos(th / 2) ** 2)
        return np.vstack([ux, uy])

    u_unitV = fem.Function(Vc)
    u_unitV.interpolate(kfield)
    u_unit = fem.Function(W)  # predictor in the full unknown space
    if mixed:
        u_unit.x.array[mapU] = u_unitV.x.array
        Pc, mapP = W.sub(1).collapse()
        ptmp = fem.Function(Pc)
        ptmp.interpolate(fem.Expression(Kb * ufl.div(u_unitV), Pc.element.interpolation_points))
        u_unit.x.array[np.asarray(mapP)] = ptmp.x.array
    else:
        u_unit.x.array[:] = u_unitV.x.array
    u_bc = fem.Function(Vc)
    outer_facets = ft.find(OUTER)
    if mixed:
        dofs_out = fem.locate_dofs_topological((WU, Vc), gdim - 1, outer_facets)
        bc = fem.dirichletbc(u_bc, dofs_out, WU)
    else:
        dofs_out = fem.locate_dofs_topological(W, gdim - 1, outer_facets)
        bc = fem.dirichletbc(u_bc, dofs_out)
    zero_bc = fem.Function(Vc)
    bc0 = fem.dirichletbc(zero_bc, dofs_out, WU) if mixed else fem.dirichletbc(zero_bc, dofs_out)

    opts = {
        "snes_type": "newtonls",
        "snes_linesearch_type": params.get("ls", "bt"),
        "snes_rtol": 1e-9,
        "snes_atol": params.get("atol", 1e-7),
        "snes_max_it": params.get("maxit", 25),
        **({"snes_monitor": None} if params.get("debug") else {}),
        "ksp_type": "preonly",
        "pc_type": "lu",
        "pc_factor_mat_solver_type": "mumps",
    }
    problem = NonlinearProblem(F, u, bcs=[bc], petsc_options_prefix="ssy_", petsc_options=opts)

    # REVIEW: work density update (trapezoid in stress) and J-integral forms
    W_new = fem.Expression(W_n + 0.5 * ufl.inner(sig_n + S_res, meas - epsn), QS.element.interpolation_points)
    sig_newE = fem.Expression(S_res, QT.element.interpolation_points)
    eps_newE = fem.Expression(meas, QT.element.interpolation_points)
    cauchy_n = (sig_n * epsn.T / ufl.det(epsn)) if finite else sig_n   # accepted Cauchy stress for output
    Fhist_newE = fem.Expression(meas, QT.element.interpolation_points) if finite else None
    qf = fem.Function(V1)
    P = ufl.as_vector([sum(sig[i, j] * ufl.grad(uu)[i, 0] for i in range(2)) - (W_n if j == 0 else 0) for j in range(2)])
    r1c = fem.Constant(msh, default_scalar_type(0.0))
    xx = ufl.SpatialCoordinate(msh)
    # J_half(r1) = int_ring P.grad q dA + int_{r1<x<r2} q T u_y,1 dx  (sign checked on the elastic K field)
    J_form = fem.form(ufl.inner(P, ufl.grad(qf)) * dx + ufl.conditional(ufl.gt(xx[0], r1c), 1.0, 0.0) * T * ufl.grad(uu)[1, 0] * qf * ds(LIG))
    _cum = np.concatenate([[0.0], np.cumsum(0.5 * (shape_np(xs_[1:]) + shape_np(xs_[:-1])) * np.diff(xs_))])
    def phi(lm):  # cohesive potential per unit area (full opening), Gamma0 = phi(1); numerical, exact for eps_s = 0
        lm = min(max(lm, 0.0), 1.0)
        return shat * dc * float(np.interp(lm, xs_, _cum))
    def Jrings(tag):
        out = []
        for (r1, r2) in params["rings"]:
            r1 *= R0; r2 *= R0
            r1c.value = r1
            qf.interpolate(lambda x, r1=r1, r2=r2: np.clip((r2 - np.sqrt(x[0]**2 + x[1]**2)) / (r2 - r1), 0, 1))
            Jh = msh.comm.allreduce(fem.assemble_scalar(J_form), op=MPI.SUM)
            if params.get("debug_J"):
                a1 = fem.assemble_scalar(fem.form(-ufl.inner(ufl.as_vector([sum(sig[i, j] * ufl.grad(uu)[i, 0] for i in range(2)) for j in range(2)]), ufl.grad(qf)) * dx))
                a2 = fem.assemble_scalar(fem.form(W_n * qf.dx(0) * dx))
                a3 = fem.assemble_scalar(fem.form(qf * dx))
                print("   dbg", a1, a2, a3, float(np.abs(W_n.x.array).max()), float(np.abs(qf.x.array).max()))
            # opening at r1 on the ligament
            k = np.argmin(np.abs(lig_x - r1)); lam_r1 = 2 * u.x.array[map1][lig_order[k]] / dc
            out.append(dict(tag=tag, K_over_K0=state["K"] / K0, r1_R0=r1 / R0, r2_R0=r2 / R0, J_over_G=2 * Jh / (state["K"]**2 / Ep),
                            J_over_Gam0=2 * Jh / Gam0, phi_r1=phi(lam_r1)))
        lam_t = 2 * u.x.array[map1][lig_order[0]] / dc
        print(f"[J:{tag}] K/K0={state['K']/K0:.4f} lam_tip={lam_t:.3f} phi(tip)/G0={phi(lam_t)/Gam0:.4f} G/G0={(state['K']/K0)**2:.4f}", flush=True)
        for o in out:
            print(f"   ring {o['r1_R0']:6.2f}-{o['r2_R0']:6.2f} R0: J/G={o['J_over_G']:.4f} J/Gam0={o['J_over_Gam0']:.4f} phi(r1)/Gam0={o['phi_r1']:.4f}", flush=True)
        Jlog.extend(out)
    Jlog = []

    # history update expressions
    ep_new = fem.Expression(hist_new, QT.element.interpolation_points)
    p_new = fem.Expression(p_n + dp, QS.element.interpolation_points)

    # ligament dofs of V1 for crack-tip tracking
    xV1 = V1.tabulate_dof_coordinates()
    on_lig = np.where((np.abs(xV1[:, 1]) < 1e-9 * R) & (xV1[:, 0] > -1e-12))[0]

    def tip_positions():
        lm = lam_max.x.array[on_lig]
        xs = xV1[on_lig, 0]
        sep = xs[lm >= 0.99]
        a = sep.max() if sep.size else 0.0
        proc = xs[lm >= l1]
        zone = proc.max() if proc.size else 0.0
        return a, zone

    ncell = msh.topology.index_map(2).size_global
    info = dict(params, K0=K0, R0=R0, dc=dc, R=R, Lg=Lg, h=h, ncells=ncell, ndofs=V.dofmap.index_map.size_global * V.dofmap.index_map_bs)
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "info.json").write_text(json.dumps(info, indent=2))
    print(f"[mesh] cells={ncell} dofs={info['ndofs']} R0={R0:.2f} h={h:.3f} dc={dc:.4f}", flush=True)

    # ---------------- ParaView output (XDMF, P1 point data + DG0 cell data) ----------------
    from dolfinx.io import XDMFFile, VTKFile
    from dolfinx.fem.petsc import assemble_vector as _asm
    p_out = fem.Function(QS)
    V1out = fem.functionspace(msh, ("Lagrange", 1, (gdim,)))
    S1out = fem.functionspace(msh, ("Lagrange", 1))
    D0 = fem.functionspace(msh, ("DG", 0))
    u_o = fem.Function(V1out, name="displacement")
    lam_o = fem.Function(S1out, name="cohesive_lambda_max")
    cell_f = {k: fem.Function(D0, name=k) for k in
              ("eq_plastic_strain", "von_Mises_stress", "sigma_yy", "mean_stress", "stress_work_density")}
    w0 = ufl.TestFunction(D0)
    area = _asm(fem.form(w0 * dx)).array.copy()
    def _vm(S):
        d = S - ufl.tr(S) / 3 * ufl.Identity(3)
        return ufl.sqrt(1.5 * ufl.inner(d, d))
    cell_forms = {
        "eq_plastic_strain": fem.form(p_out * w0 * dx),
        "von_Mises_stress": fem.form(_vm(cauchy_n) * w0 * dx),
        "sigma_yy": fem.form(cauchy_n[1, 1] * w0 * dx),
        "mean_stress": fem.form(ufl.tr(cauchy_n) / 3 * w0 * dx),
        "stress_work_density": fem.form(W_n * w0 * dx),
    }
    fdir = outdir / "paraview"
    fdir.mkdir(parents=True, exist_ok=True)
    xdmf = XDMFFile(msh.comm, str(fdir / "fields.xdmf"), "w")
    xdmf.write_mesh(msh)
    vtk = VTKFile(msh.comm, str(fdir / "fields.pvd"), "w")  # one .vtu per frame, all arrays together
    frames = []

    def write_fields(tag):
        """Write one ParaView frame; time = frame index; frames.csv maps index -> K, da, tag."""
        k = len(frames)
        uc = u.sub(0).collapse() if mixed else u
        u_o.interpolate(uc)
        lam_o.interpolate(lam_max)
        for name, frm in cell_forms.items():
            b = _asm(frm)
            cell_f[name].x.array[:] = b.array / area
            b.destroy()
        for f in [u_o, lam_o, *cell_f.values()]:
            xdmf.write_function(f, float(k))
        vtk.write_function([u_o, lam_o, *cell_f.values()], float(k))
        a, zone = tip_positions()
        frames.append(dict(frame=k, tag=tag, K_over_K0=state["K"] / K0, da_over_R0=a / R0,
                           zone_over_R0=zone / R0))
        with open(fdir / "frames.csv", "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(frames[0].keys()))
            wr.writeheader(); wr.writerows(frames)
        # ligament profile: opening and traction along the crack plane
        xs = lig_x; lam_l = 2 * u.x.array[map1][lig_order] / dc
        lmx = lam_max.x.array[lig_order]
        prof = np.column_stack([xs / R0, lam_l, lmx])
        np.savetxt(fdir / f"ligament_{k:04d}.csv", prof, delimiter=",",
                   header="x_over_R0,lambda,lambda_max", comments="")

    t0 = time.time()
    rows = []
    unconv = []
    nwarm = [0]
    state = dict(K=0.0, du=None, dK=None)
    lig_order = on_lig[np.argsort(xV1[on_lig, 0])]
    lig_x = xV1[lig_order, 0]

    def trial(K_try):
        """Solve at K_try starting from the accepted state; return (ok, its)."""
        K_s = state["K"]
        if state["du"] is None:
            u.x.array[:] = u_state + (K_try - K_s) * u_unit.x.array
        else:
            u.x.array[:] = u_state + (K_try - K_s) / state["dK"] * state["du"]
        u_bc.x.array[:] = K_try * u_unitV.x.array
        try:
            problem.solve()
            reason = problem.solver.getConvergedReason()
            its = problem.solver.getIterationNumber()
        except Exception:
            reason, its = -1, 99
        return reason > 0, its

    # ---------------- energy ledger (review C2) ----------------
    # Half model: W_ext = int W_n dx + C, with int W_n dx = U_el + D_p (W_n: accumulated stress work density,
    # trapezoidal) and C = 1/2 int_LIG [Phi(lam_m) - 1/2 T_env(lam_m) lam_m dc + 1/2 T lam dc] dx (cohesive work on
    # the half body, delta = 2 u_y; unloading to the origin is elastic). W_ext is accumulated from boundary reactions
    # with the trapezoidal rule. Per unit crack advance of the full body: G = 2 dD_p/da + 2 dU_el/da + 2 dC/da.
    def Phi_ufl(x):
        xc_ = ufl.min_value(ufl.max_value(x, 0.0), 1.0)
        return shat * dc * ufl.conditional(
            ufl.lt(xc_, l1), 0.5 * xc_ ** 2 / l1,
            ufl.conditional(ufl.lt(xc_, l2), 0.5 * l1 + (xc_ - l1),
                            0.5 * l1 + (l2 - l1) + (xc_ - l2) - 0.5 * (xc_ - l2) ** 2 / (1 - l2)))
    def _psi(S):
        d = ufl.dev(S); m = ufl.tr(S) / 3
        return ufl.inner(d, d) / (4 * mu) + m ** 2 / (2 * Kb)
    lm_ = ufl.max_value(lam_max, 1e-8)
    T_acc = T_env(lm_) * lam / lm_
    if finite:
        _Jn = ufl.det(epsn)
        _psi_n = 0.5 * mu * (ufl.tr(ep_n) - 3) + 0.25 * Kb * (_Jn ** 2 - 1 - 2 * ufl.ln(_Jn))
        if params.get("CR", 0.0) > 0:
            # 8-chain free energy (Arruda & Boyce 1993): C_R n [x beta + ln(beta / sinh beta)] - value at x0 = 1/sqrt(n)
            _ncl = params["n_chain"]; _CR = params["CR"]
            _Fb = _Jn ** (-1.0 / 3.0) * epsn
            _lc = ufl.sqrt(ufl.tr(_Fb * _Fb.T) / 3)
            def _w8(lc):
                x_ = ufl.min_value(lc / ufl.sqrt(_ncl), 0.995)
                b_ = x_ * (3 - x_ ** 2) / (1 - x_ ** 2)
                return _CR * _ncl * (x_ * b_ + ufl.ln(b_ / ufl.sinh(b_)))
            _psi_n = _psi_n + _w8(_lc) - _w8(ufl.as_ufl(1.0) + 0 * _lc)
    else:
        _psi_n = _psi(sig_n)
    E_forms = dict(Uel=fem.form(_psi_n * dx), Wst=fem.form(W_n * dx),
                   Coh=fem.form(0.5 * (Phi_ufl(lm_) - 0.5 * T_env(lm_) * lm_ * dc + 0.5 * T_acc * lam * dc) * ds(LIG)))
    F_led = fem.form(F)
    bdofs_led = np.asarray(bc.dof_indices()[0], dtype=np.int64)
    led = dict(Wext=0.0, f_prev=np.zeros(bdofs_led.size), u_prev=np.zeros(bdofs_led.size))
    from dolfinx.fem.petsc import assemble_vector as _asmv

    def accept(K_new, its, mode):
        bv = _asmv(F_led); bv.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
        f_new = bv.array[bdofs_led].copy(); bv.destroy()
        u_new_b = u.x.array[bdofs_led].copy()
        led["Wext"] += 0.5 * float((led["f_prev"] + f_new) @ (u_new_b - led["u_prev"]))
        led["f_prev"], led["u_prev"] = f_new, u_new_b
        state["du"] = u.x.array - u_state
        state["dK"] = K_new - state["K"]
        state["K"] = K_new
        W_tmp = fem.Function(QS); W_tmp.interpolate(W_new)
        s_tmp = fem.Function(QT); s_tmp.interpolate(sig_newE)
        e_tmp = fem.Function(QT); e_tmp.interpolate(eps_newE)
        W_n.x.array[:] = W_tmp.x.array; sig_n.x.array[:] = s_tmp.x.array; epsn.x.array[:] = e_tmp.x.array
        ep_tmp = fem.Function(QT); ep_tmp.interpolate(ep_new)
        p_tmp = fem.Function(QS); p_tmp.interpolate(p_new)
        p_out.x.array[:] = p_tmp.x.array
        if not params.get("deformation", False):
            # incremental (flow) theory: update plastic history. With --deformation the
            # history is frozen at zero, so the same radial return is a nonlinear-elastic
            # J2 (deformation-theory) solid: the R4 control of the review.
            ep_n.x.array[:] = ep_tmp.x.array
            p_n.x.array[:] = p_tmp.x.array
            if finite:
                f_tmp = fem.Function(QT); f_tmp.interpolate(Fhist_newE)
                Fn_hist.x.array[:] = f_tmp.x.array
        uy = u.x.array[map1]
        lam_max.x.array[:] = np.maximum(lam_max.x.array, 2 * uy / dc)
        u_state[:] = u.x.array
        a, zone = tip_positions()
        rows.append(dict(step=len(rows) + 1, mode=mode, K_over_K0=K_new / K0, da_over_R0=a / R0,
                         zone_over_R0=zone / R0, pmax=float(p_tmp.x.array.max()), newton=its,
                         **{k: fem.assemble_scalar(f) for k, f in E_forms.items()}, Wext=led["Wext"]))
        if (not elastic) and sY_c.value > 2 * sY:
            sY_c.value = sY
        return a

    u_state = u.x.array.copy()
    Kmax = params["Kmax_over_K0"] * K0

    # ---- phase A: K control until the tip opening reaches lam_switch
    dK = params["dK0"] * K0
    lam_tip = lambda: 2 * u.x.array[map1][lig_order[0]] / dc
    while state["K"] < Kmax:
        K_try = state["K"] + dK
        if dt_c is not None:
            dt_c.value = dK / K0
        ok, its = trial(K_try)
        if not ok:
            u.x.array[:] = u_state
            dK *= 0.5
            if dK < 1e-5 * K0:
                break
            continue
        if lam_tip() > params["lam_switch"] and dK > 2e-3 * K0:
            u.x.array[:] = u_state
            dK *= 0.5
            continue
        accept(K_try, its, "K")
        if lam_tip() > params["lam_switch"]:
            break
        if its <= 4:
            dK = min(dK * 1.5, params["dK0"] * K0)
    print(f"[{time.time()-t0:7.1f}s] phase A end K/K0={state['K']/K0:.4f} lam_tip={lam_tip():.3f}", flush=True)

    Jrings("endA")
    write_fields("endA")

    # ---- phase B: local-opening control. For each ligament node x_c in turn, the
    # opening there is prescribed (lam = 1, fully separated) and K is found such that
    # the node is in equilibrium (zero residual at that dof). This traces stable and
    # unstable (snap-through under K control) parts of the R-curve alike.
    from dolfinx.fem.petsc import assemble_vector
    F_form = fem.form(F)
    stride = params["stride"]
    dKbox = [0.01 * K0]


    unload_log = []

    def unload_probe(tag):
        """Elastic-plastic unloading K -> 0 from the current state (review C2): the energy left in the body at K = 0
        is the locked (residual) elastic energy plus stored cohesive energy. The state is restored afterwards, so
        growth continues unchanged. Records totals of the half model at the start and at K = 0."""
        funcs = [u, ep_n, p_n, W_n, sig_n, epsn, lam_max, p_out, Fn_hist]
        snap = [f.x.array.copy() for f in funcs]
        snap_state, snap_ustate = dict(state), u_state.copy()
        snap_led = dict(Wext=led["Wext"], f_prev=led["f_prev"].copy(), u_prev=led["u_prev"].copy())
        n_rows = len(rows)
        def tot():
            return {k: fem.assemble_scalar(f) for k, f in E_forms.items()} | dict(Wext=led["Wext"])
        start = dict(K_over_K0=state["K"] / K0, da_over_R0=tip_positions()[0] / R0, **tot())
        state["du"], state["dK"] = None, None
        K_s = state["K"]
        ok_all = True
        dKu = 0.02 * K_s
        while state["K"] > 1e-9:
            Kt = max(state["K"] - dKu, 0.0)
            ok, its = trial(Kt)
            if not ok:
                u.x.array[:] = u_state
                dKu *= 0.5
                if dKu < 1e-5 * K_s:
                    ok_all = False
                    print(f"    unload stalled at K/K0={state['K']/K0:.4f}", flush=True)
                    break
                continue
            accept(Kt, its, "unload")
            if its <= 4:
                dKu = min(2 * dKu, 0.1 * K_s)
        end = dict(K_over_K0=state["K"] / K0, ok=ok_all, **tot())
        unload_log.append(dict(tag=tag, start=start, end=end))
        print(f"[unload {tag}] da/R0={start['da_over_R0']:.3f} K/K0 {start['K_over_K0']:.3f}->{end['K_over_K0']:.3f} "
              f"U_el,res={end['Uel']:.4f} Dp {start['Wst']-start['Uel']:.4f}->{end['Wst']-end['Uel']:.4f} "
              f"Coh {start['Coh']:.4f}->{end['Coh']:.4f} ok={ok_all}", flush=True)
        (outdir / "unload.json").write_text(json.dumps(unload_log, indent=1))
        for f, a_ in zip(funcs, snap):
            f.x.array[:] = a_
        state.clear(); state.update(snap_state); u_state[:] = snap_ustate
        led.update(snap_led)
        del rows[n_rows:]

    def run_arc():
        """Phase B by arc-length-type control (review R5). The controlled quantity is the opening 'area'
        A = sum of u_y over the unseparated ligament nodes within Lw = arc_window*R0 ahead of the tip.
        K is an extra unknown; each Newton step solves the bordered system
            J a = -R,  J b = -J e_K,  du = a + dK (b + e_K),  c.(u + du) = A_target,
        with homogeneous Dirichlet data on the outer boundary for a and b (e_K = unit K field carries the
        boundary data). Unlike single-node control, A grows monotonically through snap-back events in which
        one node unloads while another opens, so the equilibrium path can be followed past them."""
        from dolfinx.fem.petsc import assemble_matrix
        J_form = fem.form(ufl.derivative(F, u))
        JeK_form = fem.form(ufl.derivative(F, u, u_unit))
        bdofs = np.asarray(bc.dof_indices()[0], dtype=np.int64)
        eK = u_unit.x.array.copy()
        ksp = PETSc.KSP().create(msh.comm)
        ksp.setType("preonly"); pc = ksp.getPC(); pc.setType("lu"); pc.setFactorSolverType("mumps")
        lig_y = map1[lig_order]
        Lw = params["arc_window"] * R0
        x_vec = None

        def weights():
            a_tip = tip_positions()[0]
            lmx = lam_max.x.array[lig_order]
            m = (lmx < 0.99) & (lig_x <= a_tip + Lw)
            c = np.zeros_like(u.x.array)
            c[lig_y[m]] = 1.0
            return c, int(m.sum())

        def newton(A_t, c, K_p, u_p):
            nonlocal x_vec
            K = K_p
            u.x.array[:] = u_p
            u_bc.x.array[:] = K * u_unitV.x.array
            for it in range(params["arc_maxit"] + 1):
                Rv = assemble_vector(F_form)
                Rv.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
                Rv.array[bdofs] = 0.0
                rn = Rv.norm()
                g = float(c @ u.x.array) - A_t
                if not np.isfinite(rn):
                    Rv.destroy(); return False, it, K
                if rn < params["atol"] * 10 and abs(g) < 1e-10 * max(1.0, abs(A_t)):
                    Rv.destroy(); return True, it, K
                if it == params["arc_maxit"]:
                    Rv.destroy(); return False, it, K
                Am = assemble_matrix(J_form, bcs=[bc0]); Am.assemble()
                tv = assemble_vector(JeK_form)
                tv.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
                tv.array[bdofs] = 0.0
                ksp.setOperators(Am)
                if x_vec is None:
                    x_vec = Am.createVecRight()
                Rv.scale(-1.0); ksp.solve(Rv, x_vec); a_ = x_vec.array.copy()
                tv.scale(-1.0); ksp.solve(tv, x_vec); b_ = x_vec.array.copy()
                Am.destroy(); Rv.destroy(); tv.destroy()
                v_ = b_ + eK
                cv = float(c @ v_)
                dK_ = (A_t - float(c @ (u.x.array + a_))) / cv
                u.x.array[:] += a_ + dK_ * v_
                K += dK_
                u_bc.x.array[:] = K * u_unitV.x.array
            return False, params["arc_maxit"], K

        dA = params["arc_dA"] * 0.5 * dc
        dA_min, dA_max = 1e-4 * 0.5 * dc, params["arc_dA_max"] * 0.5 * dc
        prev = None  # (dA, du, dK) of last accepted step for the secant predictor
        initiated = tip_positions()[0] > 0 or lam_max.x.array[lig_order[0]] >= 0.99
        nstep = 0
        while nstep < params["arc_steps"]:
            c, nw = weights()
            A_t = float(c @ u_state) + dA
            if prev is not None:
                sc = dA / prev[0]
                K_p, u_p = state["K"] + sc * prev[2], u_state + sc * prev[1]
            else:
                K_p, u_p = state["K"], u_state.copy()
            if dt_c is not None:
                dt_c.value = dA / (0.5 * dc)
            ok, its, K_new = newton(A_t, c, K_p, u_p)
            if not ok:
                dA *= 0.5
                if dA < dA_min:
                    print(f"[stop] arc step could not converge (dA -> {dA/(0.5*dc):.1e} dc/2)", flush=True)
                    unconv.append(dict(arc_stop=True, K=state["K"] / K0, da=tip_positions()[0] / R0))
                    break
                continue
            if K_new <= 0:
                print("[stop] K became non-positive on the arc path", flush=True)
                break
            du_ = u.x.array - u_state
            prev = (dA, du_.copy(), K_new - state["K"])
            a_tip = accept(K_new, its, "arc")
            nstep += 1
            ul = params["unload_at"]
            if ul and len(unload_log) < len(ul) and a_tip / R0 >= ul[len(unload_log)]:
                unload_probe(f"da{ul[len(unload_log)]}")
                prev = None
            if not initiated and lam_max.x.array[lig_order[0]] >= 0.99:
                initiated = True
                Jrings("init"); write_fields("init")
            elif nstep % params["out_every"] == 0:
                write_fields(f"arc{nstep}")
            if nstep % 10 == 0:
                print(f"[{time.time()-t0:7.1f}s] arc step {nstep} K/K0={state['K']/K0:.4f} da/R0={a_tip/R0:.3f} "
                      f"its={its} dA={dA/(0.5*dc):.3f} nw={nw}", flush=True)
                _write(rows, outdir)
            if a_tip >= 0.9 * Lg or state["K"] >= Kmax:
                break
            if its <= 4:
                dA = min(1.5 * dA, dA_max)
            elif its > 10:
                dA *= 0.7
    control = params.get("control", "node")
    for j in (range(0, len(lig_x), stride) if control == "node" else []):
        xc = lig_x[j]
        if xc >= 0.95 * Lg or state["K"] >= Kmax:
            break
        idx = lig_order[j]
        gdof = int(map1[idx])  # index in u.x.array (blocked, bs=2)
        if 2 * u_state[gdof] / dc >= 1.0:
            continue
        # combined BC: outer K field + prescribed opening at x_c
        dofs_pt = fem.locate_dofs_geometrical(
            (WU.sub(1), V1), lambda x, xc=xc: np.isclose(x[0], xc, atol=1e-8 * R) & np.isclose(x[1], 0.0, atol=1e-8 * R))
        assert dofs_pt[0].size == 1 and int(dofs_pt[0][0]) == gdof, (dofs_pt, gdof)
        u_pt = fem.Function(V1)
        lam_box = [1.0]
        bc_pt = fem.dirichletbc(u_pt, dofs_pt, WU.sub(1))
        prob2 = NonlinearProblem(F, u, bcs=[bc, bc_pt], petsc_options_prefix=f"ssyB{j}_", petsc_options=opts)

        def _solve_from(u0, K_try):
            u.x.array[:] = u0
            u_bc.x.array[:] = K_try * u_unitV.x.array
            u_pt.x.array[:] = 0.5 * dc * lam_box[0]
            u.x.array[gdof] = 0.5 * dc * lam_box[0]
            try:
                prob2.solve()
                rs, it = prob2.solver.getConvergedReason(), prob2.solver.getIterationNumber()
                if rs <= 0 and params.get("diag_stall"):
                    print(f"      newton fail K/K0={K_try/K0:.6f} reason={rs} its={it}", flush=True)
                return rs > 0, it
            except Exception as e:
                if params.get("diag_stall"):
                    print(f"      newton EXC K/K0={K_try/K0:.6f}: {e!r}"[:300], flush=True)
                return False, 99

        def resid(K_try, warm=None):
            """Equilibrium at K_try with the controlled node held; return (reaction r, its) or (None, its).
            Predictor 1: secant extrapolation from the last accepted state. If Newton fails and a converged
            bracket state warm = (K_w, u_w) exists, predictor 2 warm-starts from it (+ K-field increment).
            A Newton failure therefore means "no solution reached from either start", not "K too large"
            because of a poor predictor (stall diagnosis, review R5)."""
            K_s = state["K"]
            if state["du"] is None or state["dK"] == 0:
                u0 = u_state + (K_try - K_s) * u_unit.x.array
            else:
                u0 = u_state + (K_try - K_s) / state["dK"] * state["du"]
            ok, its = _solve_from(u0, K_try)
            if not ok and warm is not None:
                K_w, u_w = warm
                ok, its = _solve_from(u_w + (K_try - K_w) * u_unit.x.array, K_try)
                if ok:
                    nwarm[0] += 1
            if not ok:
                if params.get("debug"):
                    print(f"    resid K/K0={K_try/K0:.5f} FAILED", flush=True)
                return None, its
            b = assemble_vector(F_form)
            b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
            r = float(b.array[gdof])
            b.destroy()
            if params.get("debug"):
                print(f"    resid K/K0={K_try/K0:.5f} r={r:.4e} its={its}", flush=True)
            return r, its

        def solve_target(lam_t):
            """Find K that holds node x_c at opening lam_t in equilibrium; accept the state."""
            lam_box[0] = lam_t
            dKg = dKbox[0]
            # Root of r(K) at fixed opening. r > 0: K too small (node must be pushed open);
            # r < 0 or no converged solution: K too large. Bracket, then Illinois/bisection.
            K_a = state["K"]
            r_a, its_a = resid(K_a)
            u_a = u.x.array.copy()
            if r_a is None:
                return False
            K_b, r_b, u_b, its_b = None, None, None, 0
            if r_a < 0:  # crack already further than x_c at current K: step K down
                K_b, r_b, u_b, its_b = K_a, r_a, u_a, its_a
                K_a, r_a = None, None
                Kt = K_b - dKg
                for _ in range(40):
                    r, its = resid(Kt, warm=(K_b, u_b))
                    if r is not None and r > 0:
                        K_a, r_a, u_a, its_a = Kt, r, u.x.array.copy(), its
                        break
                    if r is not None:
                        K_b, r_b, u_b, its_b = Kt, r, u.x.array.copy(), its
                    Kt -= dKg; dKg *= 2
            else:
                Kt = K_a + dKg
                for _ in range(40):
                    r, its = resid(Kt, warm=(K_a, u_a))
                    if r is None or r < 0:
                        K_b, r_b = Kt, r
                        if r is not None:
                            u_b, its_b = u.x.array.copy(), its
                        break
                    K_a, r_a, u_a, its_a = Kt, r, u.x.array.copy(), its
                    Kt = K_a + 2 * (K_a - state["K"]) + dKg
            if K_a is None or K_b is None:
                return False
            side = 0
            for _ in range(60):
                if abs(K_b - K_a) < params["Ktol"] * K0 or abs(r_a) < params["rtol"] or (r_b is not None and abs(r_b) < params["rtol"]):
                    break
                if r_b is None:
                    Kt = 0.5 * (K_a + K_b)
                else:
                    Kt = K_a - r_a * (K_b - K_a) / (r_b - r_a)
                    lo, hi = min(K_a, K_b), max(K_a, K_b)
                    Kt = min(max(Kt, lo + 0.05 * (hi - lo)), hi - 0.05 * (hi - lo))
                r, its = resid(Kt, warm=(K_a, u_a))
                if r is not None and r > 0:
                    K_a, r_a, u_a, its_a = Kt, r, u.x.array.copy(), its
                    if side == 1 and r_b is not None:
                        r_b *= 0.5
                    side = 1
                else:
                    K_b, r_b = Kt, r
                    if r is not None:
                        u_b, its_b = u.x.array.copy(), its
                        if side == -1:
                            r_a *= 0.5
                    side = -1
            if r_b is None or u_b is None:
                r_b = np.inf
            Kst = K_a if abs(r_a) <= abs(r_b) else K_b
            # R5 (review 2026-12-07): never accept an unconverged root. If the bracket
            # collapsed in K without the residual reaching rtol, report failure so the
            # caller substeps (or stops) instead of recording a non-equilibrium state.
            if min(abs(r_a), abs(r_b)) >= params["rtol"]:
                unconv.append(dict(lam_t=lam_t, K_a=K_a / K0, K_b=K_b / K0, r_a=r_a,
                                   r_b=(None if not np.isfinite(r_b) else r_b)))
                print(f"    UNCONVERGED root at lam={lam_t:.3f}: K/K0 in [{K_a/K0:.5f},{K_b/K0:.5f}] "
                      f"r_a={r_a:.3e} r_b={r_b:.3e}; rejected", flush=True)
                if params.get("diag_stall"):
                    # Stall diagnosis: ligament state at the last converged bracket end, and Newton
                    # behaviour for tiny K increments from it (fold => no solution for any dK > 0;
                    # loading/unloading kink => residual cycles without a fold).
                    lam_now = 2 * u_a[map1][lig_order] / dc
                    np.savetxt(outdir / f"stall_{len(unconv):02d}_ligament.csv",
                               np.column_stack([lig_x / R0, lam_now, lam_max.x.array[lig_order]]), delimiter=",",
                               header="x_over_R0,lambda,lambda_max_accepted", comments="")
                    snes = prob2.solver
                    snes.setTolerances(max_it=100)
                    snes.setConvergenceHistory(length=200, reset=True)
                    diag = []
                    for frac in (-1e-4, 1e-6, 1e-5, 1e-4):
                        ok, its = _solve_from(u_a + frac * K0 * u_unit.x.array, K_a + frac * K0)
                        hist = snes.getConvergenceHistory()[0]
                        diag.append(dict(dK_over_K0=frac, ok=bool(ok), its=int(its),
                                         reason=int(snes.getConvergedReason()),
                                         res_hist=[float(x) for x in hist[:its + 1]]))
                        print(f"    diag dK/K0={frac:+.0e}: ok={ok} its={its} reason={snes.getConvergedReason()} "
                              f"last res={[f'{x:.2e}' for x in hist[max(0, its-4):its+1]]}", flush=True)
                    snes.setTolerances(max_it=params.get("maxit", 25))
                    (outdir / f"stall_{len(unconv):02d}_newton.json").write_text(json.dumps(diag, indent=1))
                return False
            u.x.array[:] = u_a if Kst == K_a else u_b
            dKbox[0] = max(abs(Kst - state["K"]), 2e-3 * K0)
            accept(Kst, its_a, "a")
            return True

        ok_node = True
        nsub = params["nsub0"]
        while True:
            lam_cur = 2 * u_state[gdof] / dc
            if lam_cur >= 0.999:
                break
            targets = [lam_cur + (1.0 - lam_cur) * k / nsub for k in range(1, nsub + 1)]
            if all(solve_target(t) for t in targets):
                break
            nsub *= 2
            if nsub > 32:
                ok_node = False
                break
        del prob2
        if not ok_node:
            print(f"[stop] node x_c/R0={xc/R0:.3f} could not be opened", flush=True)
            break
        a = tip_positions()[0]
        if j == 0:
            Jrings("init")
            write_fields("init")
        elif (j + 1) % params["out_every"] == 0:
            write_fields(f"node{j}")
        if j // stride + 1 >= params["max_nodes"]:
            break
        if len(rows) % 5 == 0 or nsub > 1:
            print(f"[{time.time()-t0:7.1f}s] xc/R0={xc/R0:.3f} K/K0={state['K']/K0:.4f} da/R0={a/R0:.3f} nsub={nsub}", flush=True)
            _write(rows, outdir)
    if control == "arc":
        run_arc()
    _write(rows, outdir)
    (outdir / "J.json").write_text(json.dumps(Jlog, indent=1))
    (outdir / "unconverged.json").write_text(json.dumps(dict(rejected=unconv, warm_restarts=nwarm[0]), indent=1))
    if not frames or frames[-1]["tag"] != "final":
        write_fields("final")
    xdmf.close(); vtk.close()
    print(f"[done] {time.time()-t0:.1f}s, {len(rows)} steps", flush=True)
    return rows


def _write(rows, outdir):
    if not rows:
        return
    with open(outdir / "history.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


DEFAULTS = dict(debug=False, N=0.0, soft=0.0, p_soft=0.05, vp_m=0.0, vp_Lambda=1.0, vp_law="power", vp_sc=0.04, mixed=False, E=300.0, nu=0.3, H=0.0, shat=2.5, lam1=0.15, lam2=0.5, elastic=False,
                R_over_R0=300.0, Lg_over_R0=6.0, h_over_R0=0.03, band_over_R0=1.0,
                nsub0=1, debug_J=False, deformation=False, out_every=5, diag_stall=False, smooth_eps=0.0, control="node", finite=False, true_traction=False, CR=0.0, n_chain=25.0, unload_at=[], arc_window=1.0, arc_dA=0.2, arc_dA_max=2.0, arc_maxit=25, arc_steps=100000, max_nodes=100000, rings=[[0.2,0.4],[0.5,1.0],[1.0,2.0],[2.0,4.0],[5.0,10.0],[10.0,20.0],[20.0,40.0]],
                dK0=0.05, dK_grow=0.01, Kmax_over_K0=6.0, lam_switch=0.5, stride=1, Ktol=2e-4, rtol=3e-3, atol=1e-7)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k, v in DEFAULTS.items():
        if isinstance(v, list):
            ap.add_argument(f"--{k}", type=json.loads, default=v)
        elif isinstance(v, bool):
            ap.add_argument(f"--{k}", action="store_true")
        else:
            ap.add_argument(f"--{k}", type=type(v), default=v)
    ap.add_argument("--out", type=str, required=True)
    a = vars(ap.parse_args())
    out = Path(a.pop("out"))
    run(a, out)
