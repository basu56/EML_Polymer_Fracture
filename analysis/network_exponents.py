"""STATUS: cleared as labelled (review 27, PASS WITH CAVEATS after R10). a_sigma_hat remains unsourced;
a_Gamma0 ~ -0.8 [D, H] only if initiation toughness ~ Gamma0.

Sourced network exponents: Miller-Macosko strand density for two literature epoxy series
and the log-slopes of yield stress against strand density.

Labels: data digitized from figures [L]; strand densities from Miller-Macosko [D] under
stated conversion assumptions [C]; slopes [D+L].

Series V: Vallo, Frontini & Williams, Polym. Gels Networks 1 (1993) 257 (DGEBA/EDA, r = amine H / epoxy).
Series M: Mayr, Cook & Edward, Polymer 39 (1998) 3719 (DGEBA + monoamine/diamine, stoichiometric).
"""
import json
import numpy as np
from scipy.optimize import brentq

RHO = 1.2e3  # kg/m3, assumed for all networks [C]


def mm_finite_prob(pA, pB, rho4, rho2=None):
    """A2 epoxy + B-site amines; rho4 = fraction of B sites on B4 molecules, rest on B2.
    Returns X = P(looking out from a B site through its partner A, the branch is finite)."""
    if rho2 is None:
        rho2 = 1.0 - rho4

    def Y(X):  # from an A site outward into its amine partner
        return 1 - pA + pA * (rho2 * X + rho4 * X**3)

    def f(X):  # X = 1 - pB + pB * (other A of the A2 molecule looks out finite) = 1-pB+pB*Y(X)
        return 1 - pB + pB * Y(X) - X

    # smallest root in [0,1]; X=1 is always a root
    xs = np.linspace(0, 1, 20001)
    v = f(xs)
    for i in range(len(xs) - 1):
        if v[i] == 0:
            return xs[i]
        if v[i] * v[i + 1] < 0:
            return brentq(f, xs[i], xs[i + 1])
    return 1.0


def strands_per_B4(pB, X):
    """Effective strands per B4 junction (Scanlan: m/2 for m>=3 infinite arms)."""
    q = 1 - X  # arm reacted AND infinite: 1 - X = pB (1 - Y) (X already contains the unreacted branch)
    P3 = 4 * q**3 * (1 - q)
    P4 = q**4
    return 1.5 * P3 + 2.0 * P4


def vallo(r, p_lim=1.0):
    """DGEBA (174.3 g/eq) + EDA (15.0 g/eq H). Basis: 1 mol epoxy groups."""
    if r <= 1:
        pB, pA = p_lim, p_lim * r
    else:
        pA, pB = p_lim, p_lim / r
    X = mm_finite_prob(pA, pB, rho4=1.0)
    n_B4 = r / 4.0  # mol EDA per mol epoxy
    mass = (174.3 + 15.0 * r) * 1e-3  # kg
    nu = n_B4 * strands_per_B4(pB, X) / mass * RHO  # mol/m3
    return nu


def mayr(x, p=1.0, M_epoxy=374.0, M_mono=73.0, M_di=144.0):
    """DGEBA (374 g/mol, 2 epoxies) cured stoichiometrically; x = fraction of amine H on diamine.
    Defaults: aliphatic BA/DAO; aromatic An (93)/DDM (198) via arguments."""
    # per DGEBA: 2 amine-H needed; diamines x*2/4, monoamines (1-x)*2/2
    n_B4 = x / 2.0
    n_B2 = 1.0 - x
    mass = (M_epoxy + n_B2 * M_mono + n_B4 * M_di) * 1e-3
    X = mm_finite_prob(p, p, rho4=x)
    nu = n_B4 * strands_per_B4(p, X) / mass * RHO
    return nu


# ---- digitized data [L] (pixel-read from the figures; +-1 MPa reading error) ----
V_r = np.array([0.6, 0.7, 0.8, 1.0, 1.2, 1.4])
V_sigY = np.array([103.0, 98.2, 93.6, 86.0, 84.4, 82.4])   # Fig. 5, upper yield (aged)
V_sigL = np.array([73.2, 73.7, 77.1, 86.0, 82.1, 78.1])    # Fig. 6, lower yield
M_x = {"BA/DAO": np.array([0.0, 0.25, 0.50, 0.75, 1.0]),
       "An/DDM": np.array([0.05, 0.25, 0.50, 0.75, 1.0])}
M_sig = {"BA/DAO": np.array([67.0, 68.0, 70.5, 73.5, 79.0]),   # Fig. 9 uniaxial compression
         "An/DDM": np.array([95.5, 105.0, 111.0, 114.5, 114.5])}
M_mass = {"BA/DAO": (73.0, 144.0), "An/DDM": (93.0, 198.0)}


def slope(x, y):
    A = np.vstack([np.log(x), np.ones_like(x)]).T
    b, *_ = np.linalg.lstsq(A, np.log(y), rcond=None)
    return float(b[0])


out = {}
for p_lim in (1.0, 0.97, 0.95):
    nu = np.array([vallo(r, p_lim) for r in V_r])
    lo, hi = V_r <= 1.0, V_r >= 1.0
    out[f"vallo_p{p_lim}"] = {
        "nu_mol_m3": nu.round(0).tolist(),
        "beta_L_epoxy_excess": slope(nu[lo], V_sigL[lo]),
        "beta_L_amine_excess": slope(nu[hi], V_sigL[hi]),
        "beta_Y_epoxy_excess": slope(nu[lo], V_sigY[lo]),
        "beta_Y_amine_excess": slope(nu[hi], V_sigY[hi]),
    }
for p in (1.0, 0.97, 0.95):
    for k, xs in M_x.items():
        mm, md = M_mass[k]
        nu = np.array([mayr(x, p, M_mono=mm, M_di=md) for x in xs])
        ok = nu > 0
        out[f"mayr_{k}_p{p}"] = {"nu_mol_m3": nu.round(0).tolist(),
                                "beta_Y": slope(nu[ok], M_sig[k][ok]) if ok.sum() > 1 else None,
                                "beta_Y_x>=0.25": slope(nu[(xs >= 0.25) & ok], M_sig[k][(xs >= 0.25) & ok])}

if __name__ == "__main__":
    print(json.dumps(out, indent=1))
    json.dump(out, open("analysis/network_exponents.json", "w"), indent=1)


# ---- Espuche et al., Macromol. Symp. 93 (1995) 107, Table 2 [L]: DGEBA/3DCM + MCHA chain extender ----
E_n = np.array([2.16, 1.94, 1.51, 1.08, 0.87, 0.65])          # n_theor, mol/kg
E_sigY = np.array([126, 122, 114, 106, 104, 95.0])            # MPa, 25 C
E_E = np.array([2.36, 2.65, 2.60, 2.67, 2.73, 2.77])          # GPa
E_KIc = np.array([0.76, 0.90, 1.07, np.nan, 1.25, 1.37])      # MPa m^1/2 (initiation)
E_Grub = {"M0": (18.7, 2.16), "M30": (9.5, 1.51), "M60": (4.2, 0.87)}  # Table 3, MPa
ok = ~np.isnan(E_KIc)
E_G = E_KIc[ok]**2 * (1 - 0.35**2) / E_E[ok] * 1e3            # J/m2 (plane strain, Poisson 0.35 [C])
out["espuche"] = {"beta_Y": slope(E_n, E_sigY),
                  "dlnKIc_dlnnu": slope(E_n[ok], E_KIc[ok]),
                  "dlnGIc_dlnnu": slope(E_n[ok], E_G),
                  "GIc_J_m2": E_G.round(0).tolist(),
                  "CR_over_sigY_RT": {k: round(g * 298 / (273 + {'M0': 185, 'M30': 144, 'M60': 112}[k] + 30) /
                                            E_sigY[[0, 2, 4][i]], 3)
                                      for i, (k, (g, n)) in enumerate(E_Grub.items())}}

# ---- Lesser & Kody, J Polym Sci B 35 (1997) 1611 [L]: sigma_y = sigma_Tg + |alpha|(Tg - T), Fox Tg ----
alpha, sig_Tg, phi, Tginf, T = 0.47, 31.0, 38.8e3, 40.0, 21.0  # MPa/K, MPa (tension, digitized), K g/mol, C, C
Mc = np.array([640, 950, 1790.0])
Tg = Tginf + phi / Mc
sig = sig_Tg + alpha * (Tg - T)
out["lesser"] = {"Mc": Mc.tolist(), "Tg_C": Tg.round(1).tolist(), "sigY_MPa": sig.round(1).tolist(),
                 "beta_Y_local": (alpha * (phi / Mc) / sig).round(3).tolist(),
                 "note": "nu ~ 1/Mc; Mc 380/480 fail brittle at RT so excluded"}

# ---- Mayr 1998 rate sensitivity [L]: v_flow = 2.2 nm^3, sigma = 2 tau ----
kT = 1.380649e-23 * 295
dsig_dln = 2 * kT / 2.2e-27 / 1e6
out["mayr_rate"] = {"dsigma_dln_rate_MPa": round(dsig_dln, 2),
                    "per_decade_MPa": round(dsig_dln * np.log(10), 2),
                    "m_Y_at_70_115MPa": [round(dsig_dln / 70, 3), round(dsig_dln / 115, 3)]}

if __name__ == "__main__":
    print(json.dumps({k: out[k] for k in ("espuche", "lesser", "mayr_rate")}, indent=1))
    json.dump(out, open("analysis/network_exponents.json", "w"), indent=1)
