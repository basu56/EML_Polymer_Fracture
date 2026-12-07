"""Fig: sourced yield-stress exponents (a) and the a_sigma_hat the Espuche toughness data require (b)."""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, "analysis")
import network_exponents as ne

plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm"})
fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.0))

def pts(ax, nu, s, mk, lab):
    nu, s = np.asarray(nu, float), np.asarray(s, float)
    k = nu > 0
    ax.plot(nu[k] / nu[k].max(), s[k] / s[k][np.argmax(nu[k])], mk, mfc="none", mec="k", ms=5,
            ls="-", lw=0.6, color="k", label=lab)

nuV = np.array([ne.vallo(r) for r in ne.V_r])
pts(a, nuV[:4], ne.V_sigL[:4], "o", r"Vallo 1993, $\sigma_L$, $r\leq1$")
pts(a, nuV[3:], ne.V_sigL[3:], "s", r"Vallo 1993, $\sigma_L$, $r\geq1$")
for k, mk in (("BA/DAO", "^"), ("An/DDM", "v")):
    nu = [ne.mayr(x, 1.0, M_mono=ne.M_mass[k][0], M_di=ne.M_mass[k][1]) for x in ne.M_x[k]]
    pts(a, nu, ne.M_sig[k], mk, f"Mayr 1998, {k}")
pts(a, ne.E_n, ne.E_sigY, "D", "Espuche 1995")
x = np.linspace(0.05, 1, 80)
for beta, ls in ((0.1, ":"), (0.25, "--"), (0.5, "-.")):
    a.plot(x, x**beta, ls, color="0.5", lw=0.8)
    xl = max(0.055, 0.42**(1/beta)); a.text(xl, xl**beta*1.02, rf"$\beta_Y={beta}$", fontsize=7, color="0.4", va="bottom", clip_on=True)
a.set_xscale("log"); a.set_yscale("log")
a.set_xlabel(r"strand density $\nu/\nu_{\max}$"); a.set_ylabel(r"yield stress $\sigma/\sigma(\nu_{\max})$")
a.set_title("(a) yield stress vs strand density", fontsize=9, loc="left")
a.legend(fontsize=6, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.0))
a.set_ylim(0.3, 1.1); a.set_xlim(0.045, 1.1)
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
a.yaxis.set_major_locator(FixedLocator([0.3,0.5,0.7,1.0])); a.yaxis.set_minor_formatter(NullFormatter()); a.yaxis.set_major_formatter(ScalarFormatter())
a.xaxis.set_major_formatter(ScalarFormatter())

g = np.linspace(0.8, 3.3, 100)
D, bY = ne.out["espuche"]["dlnGIc_dlnnu"], ne.out["espuche"]["beta_Y"]
for aG, ls in ((-0.5, "-"), (0.0, "--"), (0.5, ":")):
    b.plot(g, bY + (D - aG) / g, ls, color="C0", lw=1.6 if aG == -0.5 else 1.0)
    b.text(1.0 if aG!=-0.5 else 3.25, bY + (D - aG) / (1.0 if aG!=-0.5 else 3.3) + 0.03, rf"$a_{{\Gamma_0}}={aG}$", fontsize=7, ha="left" if aG!=-0.5 else "right", va="bottom", color="C0")
b.axhline(0.5, color="k", lw=0.8, ls="-."); b.text(0.85, 0.52, r"strand counting $a_{\hat\sigma}=1/2$", fontsize=7)
for gi, s in ((0.91, 2.25), (1.91, 2.5), (3.17, 2.75)):
    b.axvline(gi, color="0.8", lw=0.6)
b.set_xlabel(r"$g=d\ln A/d\ln s$ (FE, $s=2.25$–$3.0$)")
b.set_ylabel(r"$a_{\hat\sigma}$ required by Espuche $G_{Ic}$")
b.set_title(r"(b) $a_{\hat\sigma}$ needed IF $G_{Ic}$ were a plateau value", fontsize=9, loc="left")
b.set_ylim(-1.3, 0.7)
fig.tight_layout()
fig.savefig("figures/fig_exponents.png", dpi=200)
