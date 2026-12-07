"""I1 — analytic quasi-static -> spall bridge (illustration, no new FE). STATUS: [H] illustration only
(review I1: PASS WITH CAVEATS, R7; ranking reversal needs Gamma0 ordered opposite to s_qs). Labels: [M] FE amplification curve,
[L] Grady 1988 brittle spall law, [H] rate laws, [C] illustrative parameter values (NOT Kutai's epoxy).

  Gamma_ss(rate) = Gamma0 * A(s(rate)),  s(rate) = s_qs * (1 + m_hat ln(rate/rate_qs)) / (1 + m_Y ln(rate/rate_qs))
  P_s = (3 rho c E' Gamma_ss rate)^(1/3)                                   (Grady brittle, K_c^2 = E' Gamma_ss)
A(s): FE points at s = 2.25-3.0 (N = 0.1, finite strain, E/sY = 333), log-linear interpolation; for s < 2.25 a linear
ramp to A = 1 at s = 2.0 (T&H: K_ss ~ K0 near 2) [extrapolation]; s > 3.0 not verified -> held at A(3.0) and flagged.
Two notional networks [C]: H (more crosslinked: higher s_qs = 2.9, Gamma0 = 100 J/m^2) and L (s_qs = 2.4, Gamma0 = 130 J/m^2).
Usage: python analysis/impact_bridge.py runs
"""
import sys, json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
pts = json.load(open(runs.parent / "analysis" / "molecular_map.json"))["points"]
S = np.array(sorted(float(k) for k in pts)); Av = np.array([pts[str(k) if str(k) in pts else f"{k}"]["A"] for k in S])
def A_of(s):
    s = np.asarray(s, float)
    a = np.exp(np.interp(np.log(np.clip(s, S[0], S[-1])), np.log(S), np.log(Av)))
    lo = s < S[0]
    a[lo] = 1 + (Av[0] - 1) * np.clip((s[lo] - 2.0) / (S[0] - 2.0), 0, 1)
    return a

rho, c, E, nu = 1200.0, 3000.0, 3.0e9, 0.35       # [C] glassy-epoxy-like; c from Epon 828 Hugoniot intercept
Ep = E / (1 - nu ** 2)
rate_qs = 1e-3
rates = np.logspace(-3, 7, 400)
nets = {"H": dict(s=2.9, G0=100.0, col="#08306B"), "L": dict(s=2.4, G0=130.0, col="#E9762B")}
fig, axs = plt.subplots(1, 3, figsize=(33 / 2.54, 10 / 2.54))
plt.rcParams.update({"mathtext.fontset": "cm"})
out = {}
for mY, ls in ((0.03, "-"), (0.05, "--")):
    for mh in (0.0,):
        res = {}
        for k, n in nets.items():
            L = np.log(rates / rate_qs)
            s = n["s"] * (1 + mh * L) / (1 + mY * L)
            G = n["G0"] * A_of(s)
            Ps = (3 * rho * c * Ep * G * rates) ** (1 / 3) / 1e6
            res[k] = (s, G, Ps)
            axs[0].semilogx(rates, s, ls, color=n["col"], lw=1.3)
            axs[1].semilogx(rates, G, ls, color=n["col"], lw=1.3)
        ratio = res["H"][1] / res["L"][1]
        axs[2].semilogx(rates, ratio, ls, color="black", lw=1.3, label=rf"$m_Y={mY}$")
        i = np.argmax(ratio < 1)
        out[f"mY={mY}"] = dict(Gss_qs_H=float(res["H"][1][0]), Gss_qs_L=float(res["L"][1][0]),
                               crossover_rate=float(rates[i]) if ratio[i] < 1 else None,
                               Ps_H_1e5=float(np.interp(1e5, rates, res["H"][2])), Ps_L_1e5=float(np.interp(1e5, rates, res["L"][2])))
axs[0].axhspan(3.0, 3.2, color="#DDDDDD"); axs[0].axhline(2.0, color="#8C8C8C", lw=0.8)
axs[0].set_ylabel(r"$\hat\sigma/\sigma_Y$"); axs[0].set_ylim(1.5, 3.1)
axs[1].set_ylabel(r"$\Gamma_{ss}$ (J/m$^2$)")
axs[2].axhline(1, color="#8C8C8C", lw=0.8); axs[2].set_ylabel(r"$\Gamma_{ss}^H/\Gamma_{ss}^L$ (= spall ratio$^3$)"); axs[2].legend(frameon=False)
for a_, l in zip(axs, "abc"):
    a_.set_xlabel(r"strain rate (s$^{-1}$)"); a_.text(-0.2, 1.03, f"({l})", transform=a_.transAxes, fontsize=13)
axs[0].text(2e-3, 2.95, "H", color="#08306B"); axs[0].text(2e-3, 2.45, "L", color="#E9762B")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(runs.parent / "figures" / f"fig_impact_bridge.{ext}", dpi=220)
print(json.dumps(out, indent=1))

# crossover rate vs the rate-sensitivity gap dm = m_Y - m_hat (m_Y = 0.04 fixed)
mY = 0.04; L = np.log(rates / rate_qs); rows = []
for dm in (0.001, 0.002, 0.005, 0.01, 0.02, 0.04):
    G = {}
    for k, n in nets.items():
        G[k] = n["G0"] * A_of(n["s"] * (1 + (mY - dm) * L) / (1 + mY * L))
    r = G["H"] / G["L"]; i = np.argmax(r < 1)
    rows.append((dm, float(rates[i]) if r[i] < 1 else None))
print("crossover rate vs dm:", rows)
