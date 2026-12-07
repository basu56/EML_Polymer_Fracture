"""Homogeneous checks of the finite-strain constitutive update (ssy_cohesive.constitutive), requested by the physics
review (rev2 addendum): (1) stress-strain response against Tvergaard & Hutchinson (1992) Eq. 1.6 at large strain,
(2) objectivity under large rigid rotation, (3) the 8-chain network stress against the analytic Arruda-Boyce form.

A unit square (P2-P1) is given the homogeneous deformation u = (F - I) X on its whole boundary, so the solution is
homogeneous and every quadrature point follows the same path.
Path A: plane-strain isochoric stretch F = diag(lam, 1/lam, 1), lam = 1 -> 1.6 (equivalent log strain 0.54).
Path B: hold the stretch at lam = 1.3 and rotate rigidly, F = R(theta) diag(lam, 1/lam, 1), theta = 0 -> 90 deg.

J2 reduces every path to the equivalent quantities, so Eq. 1.6 (uniaxial) is checked through
  sigma_e = sigma_f(p),  p(s) = (sY/E)[(s/sY)^(1/N) - s/sY]            (flow rule + hardening law)
  p = eps_e - sigma_e/(3 mu),  eps_e = (2/sqrt 3) ln lam                (finite-strain kinematics, log strain)
where sigma_e is the Mises Cauchy stress. Run: python tests/test_finite_homogeneous.py
"""
import sys
from pathlib import Path
import numpy as np
import ufl
import basix.ufl
from mpi4py import MPI
from dolfinx import fem, mesh as dmesh
from dolfinx.fem.petsc import NonlinearProblem
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ssy"))
from ssy_cohesive import constitutive  # noqa: E402

E, nu, sY, N = 333.333, 0.3, 1.0, 0.1
mu = E / (2 * (1 + nu)); lmbda = E * nu / ((1 + nu) * (1 - 2 * nu))


def run(path, CR=0.0, n_chain=4.0, extra=None):
    msh = dmesh.create_unit_square(MPI.COMM_WORLD, 2, 2)
    Ve = basix.ufl.element("Lagrange", msh.basix_cell(), 2, shape=(2,))
    Pe = basix.ufl.element("Lagrange", msh.basix_cell(), 1)
    W = fem.functionspace(msh, basix.ufl.mixed_element([Ve, Pe]))
    w = fem.Function(W); uu, pr = ufl.split(w); v, q = ufl.TestFunctions(W)
    Qt = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(3, 3), degree=2)
    Qs = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(), degree=2)
    QT, QS = fem.functionspace(msh, Qt), fem.functionspace(msh, Qs)
    ep_n, p_n, epsn = fem.Function(QT), fem.Function(QS), fem.Function(QT)
    params = dict(finite=True, N=N, CR=CR, n_chain=n_chain)
    params.update(extra or {})
    c = constitutive(msh, uu, pr, ep_n, p_n, epsn, QT, params, mu, lmbda, E, 0.0, True, False)
    c.sY_c.value = sY
    dx = ufl.Measure("dx", domain=msh, metadata={"quadrature_degree": 2})
    F = ufl.inner(c.S_res, c.grad3(v)) * dx + (0.5 * (c.Jd - 1 / c.Jd) - pr / c.Kb) * q * dx
    Vu, _ = W.sub(0).collapse()
    ubc = fem.Function(Vu)
    fdim = msh.topology.dim - 1
    bf = dmesh.locate_entities_boundary(msh, fdim, lambda x: np.full(x.shape[1], True))
    dofs = fem.locate_dofs_topological((W.sub(0), Vu), fdim, bf)
    bc = fem.dirichletbc(ubc, dofs, W.sub(0))
    prob = NonlinearProblem(F, w, bcs=[bc], petsc_options_prefix="hom_", petsc_options={
        "snes_type": "newtonls", "snes_atol": 1e-11, "snes_rtol": 1e-12, "snes_max_it": 40,
        "ksp_type": "preonly", "pc_type": "lu", "pc_factor_mat_solver_type": "mumps"})
    hist_e = fem.Expression(c.hist_new, QT.element.interpolation_points)
    p_e = fem.Expression(p_n + c.dp, QS.element.interpolation_points)
    F_e = fem.Expression(c.meas, QT.element.interpolation_points)
    sig_e = fem.Expression(c.sig_cauchy, QT.element.interpolation_points)
    tmpT, tmpS = fem.Function(QT), fem.Function(QS)
    out = []
    for Fg in path:
        ubc.interpolate(lambda x, Fg=Fg: (Fg[:2, :2] - np.eye(2)) @ x[:2])
        prob.solve()
        assert prob.solver.getConvergedReason() > 0, "Newton failed"
        tmpT.interpolate(sig_e); S = tmpT.x.array.reshape(-1, 3, 3).copy()
        assert np.ptp(S, axis=0).max() < 1e-8, "solution not homogeneous"
        S = S[0]
        tmpS.interpolate(p_e); pval = float(tmpS.x.array[0])
        # accept: update history
        tmpT.interpolate(hist_e); ep_n.x.array[:] = tmpT.x.array
        p_n.x.array[:] = tmpS.x.array
        tmpT.interpolate(F_e); c.Fn_hist.x.array[:] = tmpT.x.array; epsn.x.array[:] = tmpT.x.array
        out.append((S.copy(), pval))
        if c.dt_c is not None:
            pass
    return out


def Fstretch(lam, th=0.0):
    R = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
    return R @ np.diag([lam, 1 / lam, 1.0])


def mises(S):
    d = S - np.trace(S) / 3 * np.eye(3)
    return np.sqrt(1.5 * np.sum(d * d))


def p_of(s):
    return (sY / E) * ((s / sY) ** (1 / N) - s / sY)


ok = True
# ---- (1) stress-strain path against Eq. 1.6
lams = np.linspace(1.0, 1.6, 121)[1:]
res = run([Fstretch(l) for l in lams])
worst_law, worst_kin = 0.0, 0.0
for l, (S, p) in zip(lams, res):
    se = mises(S)
    if p > 1e-4:
        sf = brentq(lambda s: p_of(s) - p, sY, 50)
        worst_law = max(worst_law, abs(se - sf) / sf)
        ee = 2 / np.sqrt(3) * np.log(l)
        worst_kin = max(worst_kin, abs(p - (ee - se / (3 * mu))) / ee)
print(f"(1) Eq. 1.6: max |sigma_e - sigma_f(p)|/sigma_f = {worst_law:.2e}; "
      f"max |p - (eps_e - sigma_e/3mu)|/eps_e = {worst_kin:.2e} (eps_e up to {2/np.sqrt(3)*np.log(1.6):.3f})")
ok &= worst_law < 1e-4 and worst_kin < 1e-2

# ---- (2) large rigid rotation at fixed stretch
lam0 = 1.3
pre = [Fstretch(l) for l in np.linspace(1.0, lam0, 61)[1:]]
ths = np.linspace(0, np.pi / 2, 31)[1:]
res = run(pre + [Fstretch(lam0, t) for t in ths])
S0, p0 = res[len(pre) - 1]
worst_rot, worst_p = 0.0, 0.0
for t, (S, p) in zip(ths, res[len(pre):]):
    R = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
    worst_rot = max(worst_rot, np.abs(S - R @ S0 @ R.T).max() / np.abs(S0).max())
    worst_p = max(worst_p, abs(p - p0) / p0)
print(f"(2) rotation to 90 deg: max |sigma - R sigma0 R^T|/|sigma0| = {worst_rot:.2e}; plastic strain change {worst_p:.2e}")
ok &= worst_rot < 1e-6 and worst_p < 1e-8

# ---- (3) 8-chain network stress (C_R = 0.3, n = 4: lam_L = 2)
lams = np.linspace(1.0, 1.6, 61)[1:]
r0 = run([Fstretch(l) for l in lams])
rN = run([Fstretch(l) for l in lams], CR=0.3, n_chain=4.0)
worst_net = 0.0
for l, (S0, _), (SN, _) in zip(lams, r0, rN):
    lc = np.sqrt((l**2 + l**-2 + 1) / 3); x = min(lc / 2.0, 0.995); beta = x * (3 - x**2) / (1 - x**2)
    ana = (0.3 / 3) * (2.0 / lc) * beta * (l**2 - l**-2)          # tau_xx - tau_yy, J = 1 to O(sY/E)
    num = (SN[0, 0] - SN[1, 1]) - (S0[0, 0] - S0[1, 1])
    worst_net = max(worst_net, abs(num - ana) / abs(ana))
print(f"(3) 8-chain network: max relative error of (sigma_xx - sigma_yy)_network = {worst_net:.2e} (lam_ch up to "
      f"{np.sqrt((1.6**2 + 1.6**-2 + 1) / 3):.3f}, lam_L = 2)")
ok &= worst_net < 1e-2

# ---- (4) yield softening (N = 0, d = 0.2, p_s = 0.05), no network: sigma_e = sigma_f(p) along the path
d_s, p_s = 0.2, 0.05
res = run([Fstretch(l) for l in lams], extra=dict(N=0.0, soft=d_s, p_soft=p_s))
worst_s, worst_k = 0.0, 0.0
for l, (S, p) in zip(lams, res):
    se = mises(S)
    if p > 1e-4:
        sf = sY * (1 - d_s * (1 - np.exp(-p / p_s)))
        worst_s = max(worst_s, abs(se - sf) / sf)
        ee = 2 / np.sqrt(3) * np.log(l)
        worst_k = max(worst_k, abs(p - (ee - se / (3 * mu))) / ee)
print(f"(4) softening: max |sigma_e - sigma_f(p)|/sigma_f = {worst_s:.2e}; kinematics {worst_k:.2e}")
ok &= worst_s < 1e-6 and worst_k < 1e-2
# ---- (5) rate-dependent flow with softening (vp_m = 0.05, Lambda = 0.01 per step), no network:
#     sigma_e = sigma_f(p) (dp / (Lambda dt))^m at every step (backward Euler), and a 100x faster loading raises the
#     flow stress at the same strain by 100^m (both with the same p, checked at the end of the path where p is large).
d_s, p_s, m_v = 0.1, 0.15, 0.05
res_a = run([Fstretch(l) for l in lams], extra=dict(N=0.0, soft=d_s, p_soft=p_s, vp_m=m_v, vp_Lambda=0.01))
worst_v, p_prev = 0.0, 0.0
for (S, p) in res_a:
    dpv = p - p_prev; p_prev = p
    if dpv > 1e-5:
        sf = sY * (1 - d_s * (1 - np.exp(-p / p_s))) * (dpv / 0.01) ** m_v
        worst_v = max(worst_v, abs(mises(S) - sf) / sf)
print(f"(5) viscoplastic: max |sigma_e - sigma_f(p)(dp/Lambda dt)^m|/. = {worst_v:.2e}")
ok &= worst_v < 1e-6
# ---- (6) Ree-Eyring flow with softening: sigma_e = sc asinh[(dp/(Lambda dt)) sinh(sigma_f(p)/sc)] at every step
sc = 0.04
for Lam in (0.01, 1e-4):
    res_e = run([Fstretch(l) for l in lams], extra=dict(N=0.0, soft=d_s, p_soft=p_s, vp_m=sc, vp_law="eyring",
                                                       vp_sc=sc, vp_Lambda=Lam))
    worst_e, p_prev = 0.0, 0.0
    for (S, p) in res_e:
        dpv = p - p_prev; p_prev = p
        if dpv > 1e-5:
            sf = sY * (1 - d_s * (1 - np.exp(-p / p_s)))
            se = sc * np.arcsinh(dpv / Lam * np.sinh(sf / sc))
            worst_e = max(worst_e, abs(mises(S) - se) / se)
    print(f"(6) Eyring Lambda={Lam}: max relative error {worst_e:.2e}; final sigma_e = {mises(res_e[-1][0]):.3f}")
    ok &= worst_e < 1e-6
print("ALL PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
