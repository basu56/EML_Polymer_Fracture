"""Figures for the living EML manuscript (manuscript/main.tex).

Every number plotted here is read from run histories already on main (data/verification/) or from the
literature tables in analysis/network_exponents.py. Nothing is fitted or recomputed with the FE code.
Run from the repository root:  python manuscript/figures/make_figures.py
Style: How to Make Figures/FIGURE_DESIGN.md (markers = reference or literature data, lines = this model;
one colour per model; heaviest line for the main result; labels on curves; LaTeX text; panel letters left).
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Wedge, FancyArrowPatch, Ellipse
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
V = ROOT / "data" / "verification"
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "analysis"))
import network_exponents as ne  # noqa: E402  (literature tables, cleared in review 27)

plt.rcParams.update({
    "text.usetex": True, "font.family": "serif", "font.size": 8.5,
    "axes.linewidth": 0.8, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "text.latex.preamble": r"\usepackage{amsmath}",
})
CM = 1 / 2.54
W = 16.5 * CM                      # print width
PURPLE, ORANGE, GREEN, GREY = "#4C1F7A", "#E9762B", "#1F7D53", "#8C8C8C"
SHADES = ["#C9B6E0", "#9C7CC4", "#6E44A0", PURPLE]   # light -> dark with sigma_hat/sigma_Y


def letter(ax, s, x=-0.17):
    ax.text(x, 1.0, s, transform=ax.transAxes, fontsize=10, va="top")


def rcurve(path):
    d = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding=None)
    m = (d["mode"] == "arc") & (d["da_over_R0"] > 0)
    return d["da_over_R0"][m], d["K_over_K0"][m]


def kss(x, y, a, b):
    """Crack-growth-weighted steady-state K: sqrt of the trapezoidal mean of K^2 over a <= da <= b (review M1).
    Weighting by da gives no weight to the vertical node-release drops of the sawtooth."""
    m = (x >= a) & (x <= b)
    xs, k2 = x[m], y[m] ** 2
    return np.sqrt(np.trapezoid(k2, xs) / (xs[-1] - xs[0]))


WIN = (5.33, 6.33)   # last R0 common to every N = 0.1 run (the s = 3.0 reference run ends at 6.33 R0)


def tail(x, y, end=None):
    end = x[-1] if end is None else end
    return kss(x, y, end - 1.0, end)


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


# ----------------------------------------------------------------------------------------------------------
# Homogeneous constitutive response (Fig. 1c, Fig. 4b). Plane-strain tension F = diag(lam, 1/lam, 1);
# p = Hencky equivalent strain, elastic strain neglected (sigma_Y/E = 0.003), as in analysis/ellipticity.py.
# ----------------------------------------------------------------------------------------------------------
def Linv(x):
    x = np.minimum(x, 0.995)
    return x * (3 - x * x) / (1 - x * x)        # Pade inverse Langevin, as in ssy_cohesive.py


def network_mises(t, CR, n):
    """Mises stress of the 8-chain back-stress along plane-strain tension with log stretch t."""
    lam = np.exp(t)
    b = np.stack([lam ** 2, lam ** -2, np.ones_like(lam)])
    lc = np.sqrt(b.sum(0) / 3)
    pre = CR / 3 * np.sqrt(n) / lc * Linv(lc / np.sqrt(n))
    dev = b - b.sum(0) / 3
    tau = pre * dev
    return np.sqrt(1.5 * (tau ** 2).sum(0))


def p_of_t(t):
    return 2 / np.sqrt(3) * t                    # Hencky equivalent strain in plane-strain tension


def j2_powerlaw(p, N=0.1, E=333.333):
    """T&H (1992) Eq. 1.6 uniaxial law written in plastic strain: (sY/E)[(s/sY)^(1/N) - s/sY] = p."""
    return np.array([brentq(lambda s: ((s ** (1 / N)) - s) / E - pi, 1.0, 10.0) if pi > 0 else 1.0 for pi in p])


def crit_CR(d_over_ps, n, ps=0.04):
    """Smallest C_R/sigma_Y for which sigma_Y[1 - d(1 - exp(-p/p_s))] + network has no negative tangent."""
    t = np.linspace(1e-6, 1.5, 6001)
    p = p_of_t(t)
    d = d_over_ps * ps

    def min_tan(CR):
        s = 1 - d * (1 - np.exp(-p / ps)) + network_mises(t, CR, n)
        return np.gradient(s, p).min()
    return brentq(min_tan, 1e-6, 50.0)


# ----------------------------------------------------------------------------------------------------------
# Figure 1: the model and where architecture enters
# ----------------------------------------------------------------------------------------------------------
def fig1():
    fig = plt.figure(figsize=(W, 5.6 * CM))
    a = fig.add_axes([0.02, 0.05, 0.36, 0.9])
    b = fig.add_axes([0.46, 0.2, 0.21, 0.72])
    c = fig.add_axes([0.765, 0.2, 0.21, 0.72])

    # (a) boundary layer
    a.set_aspect("equal"); a.axis("off")
    R = 1.0
    a.add_patch(Wedge((0, 0), R, 0, 180, fc="#F4F4F4", ec="black", lw=0.8))
    a.add_patch(Polygon([[-0.7, 0], [-0.7, 0.045], [-0.06, 0.07], [0.0, 0.0]], closed=True,
                        fc="#D9CCEA", ec="none"))                                # plastic wake
    a.add_patch(Ellipse((0.03, 0.06), 0.26, 0.16, angle=70, fc="#D9CCEA", ec=PURPLE, lw=0.6))  # active zone
    a.plot([-R, 0], [0, 0], color="black", lw=1.8)                          # traction-free crack faces
    a.plot([0, R], [0, 0], color="black", lw=0.6)
    for x in np.linspace(0.005, 0.2, 8):                                    # cohesive ligament
        a.plot([x, x], [0, 0.03], color=PURPLE, lw=0.7)
    for th in np.deg2rad([25, 65, 115, 155]):
        x0, y0 = R * np.cos(th), R * np.sin(th)
        a.add_patch(FancyArrowPatch((1.2 * x0, 1.2 * y0), (1.03 * x0, 1.03 * y0), arrowstyle="-|>",
                                    mutation_scale=7, color="black", lw=0.7))
    a.text(0.0, 1.27, r"$\boldsymbol{u}=K\,\boldsymbol{f}(\theta)$ on $r=R=10^3R_0$", ha="center", fontsize=8)
    a.text(-0.5, -0.13, r"crack", fontsize=7.5, ha="center")
    a.text(0.5, -0.13, r"cohesive ligament", fontsize=7.5, ha="center", color=PURPLE)
    a.annotate(r"plastic zone", xy=(0.1, 0.13), xytext=(0.3, 0.42), fontsize=7.5,
               arrowprops=dict(arrowstyle="-", lw=0.5))
    a.annotate(r"wake", xy=(-0.4, 0.045), xytext=(-0.55, 0.28), fontsize=7.5,
               arrowprops=dict(arrowstyle="-", lw=0.5))
    a.annotate(r"$\Gamma_0,\ \hat\sigma$", xy=(0.15, 0.02), xytext=(0.55, 0.12), fontsize=8, color=PURPLE,
               arrowprops=dict(arrowstyle="-", lw=0.5, color=PURPLE))
    a.text(-0.32, 0.6, r"bulk: $\sigma_Y,\ N,\ C_R,\ \lambda_L$", fontsize=8, ha="center")
    a.set_xlim(-1.25, 1.25); a.set_ylim(-0.22, 1.38)
    a.text(-1.25, 1.38, "(a)", fontsize=10, va="top")

    # (b) trapezoidal traction-separation law
    l1, l2 = 0.15, 0.5
    b.fill_between([0, l1, l2, 1], [0, 1, 1, 0], color="#E9E0F3", lw=0)
    b.plot([0, l1, l2, 1], [0, 1, 1, 0], color=PURPLE, lw=1.8)
    b.text(0.5, 0.45, r"$\Gamma_0$", ha="center", fontsize=10, color=PURPLE)
    b.set_xticks([0, l1, l2, 1]); b.set_xticklabels([r"$0$", r"$\lambda_1$", r"$\lambda_2$", r"$1$"])
    b.set_yticks([0, 1]); b.set_yticklabels([r"$0$", r"$\hat\sigma$"])
    b.set_xlim(0, 1.08); b.set_ylim(0, 1.25)
    b.set_xlabel(r"opening $\delta/\delta_c$"); b.set_ylabel(r"traction")
    letter(b, "(b)", -0.3)

    # (c) homogeneous bulk response
    t = np.linspace(1e-4, 1.45, 600)
    p = p_of_t(t)
    sj = j2_powerlaw(p)
    c.plot(p, sj, color=PURPLE, lw=1.8)
    c.plot(p, sj + network_mises(t, 0.3, 4), color=ORANGE, lw=1.2)
    c.plot(p, sj + network_mises(t, 0.3, 25), color=GREEN, lw=1.2, ls="--")
    c.text(0.9, 1.55, r"glassy $J_2$", color=PURPLE, fontsize=7.5)
    c.text(0.12, 3.45, r"$+$ network, $n=4$", color=ORANGE, fontsize=7.5, ha="left", va="top")
    c.text(1.08, 2.6, r"$n=25$", color=GREEN, fontsize=7.5)
    c.set_xlim(0, 1.6); c.set_ylim(0.8, 3.6)
    c.set_xlabel(r"plastic strain $p$"); c.set_ylabel(r"$\sigma_e/\sigma_Y$")
    letter(c, "(c)", -0.3)
    save(fig, "fig1_model")


# ----------------------------------------------------------------------------------------------------------
# Figure 2: verification against Tvergaard & Hutchinson (1992), N = 0, small strain
# ----------------------------------------------------------------------------------------------------------
TH_FIG5 = np.array([(2.0, 1.02), (2.5, 1.2), (2.6, 1.3), (2.7, 1.5), (2.8, 1.9), (2.85, 4.0)])  # read by eye, +-0.1


def w1m(x):
    return x >= x[-1] - 1


def fig2():
    cases = [(2.0, "rev1/ARC8_s2.0_R1000"), (2.5, "rev1/B_s2.5"), (2.6, "rev1/B_s2.6"),
             (2.75, "rev1/B_s2.75"), (2.85, "rev1/B_s2.85")]
    cols = ["#D7CBE8"] + SHADES
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 5.8 * CM), gridspec_kw=dict(wspace=0.32))
    ends = []
    for (s, name), col in zip(cases, cols):
        x, y = rcurve(V / name / "history.csv")
        a.plot(x, y, color=col, lw=0.8)
        dy = {2.0: 0.0, 2.5: -0.07, 2.6: 0.07}.get(s, 0.0)
        a.text(x[-1] + 0.2, tail(x, y) + dy, rf"${s:g}$", color=col, fontsize=7.5, va="center")
        w1 = x >= x[-1] - 1; w2 = (x >= x[-1] - 2) & ~w1
        ends.append((s, tail(x, y), y[w1].min(), y[w1].max(), tail(x, y) - tail(x, y, x[-1] - 1)))
    a.axhline(1, color=GREY, lw=0.6)
    a.text(10.9, 3.12, r"$\hat\sigma/\sigma_Y$", fontsize=8)
    a.set_xlim(0, 12.2); a.set_ylim(0.8, 3.3)
    a.set_xlabel(r"crack growth $\Delta a/R_0$"); a.set_ylabel(r"$K/K_0$")
    letter(a, "(a)")
    b.errorbar(TH_FIG5[:, 0], TH_FIG5[:, 1], yerr=0.1, fmt="o", ms=4.5, mfc="white", mec="black", mew=0.7,
               ecolor="black", elinewidth=0.6, capsize=1.5, zorder=3)
    e = np.array(ends)
    st = np.abs(e[:, 4]) < 0.02
    b.plot(e[st, 0], e[st, 1], color=PURPLE, lw=2.2, zorder=2)
    b.vlines(e[~st, 0], e[~st, 2], e[~st, 3], color=PURPLE, lw=1.2)
    b.plot(e[~st, 0], e[~st, 1], "_", color=PURPLE, ms=6)
    b.text(2.02, 2.9, r"Tvergaard \& Hutchinson (1992)", fontsize=7.5)
    b.text(2.02, 1.45, r"this model, steady", color=PURPLE, fontsize=7.5)
    b.text(2.72, 2.33, r"not steady" "\n" r"by $10R_0$", fontsize=7, color=PURPLE, ha="right", va="center")
    b.text(2.77, 1.18, r"not steady", fontsize=7, color=PURPLE, ha="left", va="center")
    b.set_xlim(1.95, 2.92); b.set_ylim(0.8, 4.3)
    b.set_xlabel(r"$\hat\sigma/\sigma_Y$"); b.set_ylabel(r"steady-state $K_{ss}/K_0$")
    letter(b, "(b)")
    save(fig, "fig2_verification")
    return ends


# ----------------------------------------------------------------------------------------------------------
# Figure 3: toughness amplification A(s), N = 0.1, finite strain
# ----------------------------------------------------------------------------------------------------------
AMP = [(2.25, "rev5/FSF_s2.25.csv"), (2.5, "rev4/FS_s2.5.csv"), (2.75, "rev5/FSF_s2.75.csv"),
       (3.0, "rev4/MESHFIX_h0.127.csv")]


def fig3():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 5.8 * CM), gridspec_kw=dict(wspace=0.32))
    S, A = [], []
    for (s, f), col in zip(AMP, SHADES):
        x, y = rcurve(V / f)
        a.plot(x, y, color=col, lw=1.5 if s < 3 else 1.9)
        k = kss(x, y, *WIN)
        a.text(7.45, tail(x, y) + (0.03 if s == 3.0 else 0), rf"${s:.2f}$".replace("3.00", "3.0").replace("2.50", "2.5"),
               color=col, fontsize=7.5, va="center")
        S.append(s); A.append(k ** 2)
    xh, yh = rcurve(V / "rev6/FSF_s3.0_h2.csv")
    a.plot(xh, yh, color=PURPLE, lw=0.8, ls="--")
    a.annotate(r"$3.0$, mesh $h/2$", xy=(6.9, 1.33), xytext=(5.0, 1.24), color=PURPLE, fontsize=7,
               arrowprops=dict(arrowstyle="-", lw=0.5, color=PURPLE))
    a.plot([1, 2], [1.47, 1.47], "o", ms=4.5, mfc="white", mec="black", mew=0.7, zorder=4)
    a.text(1.5, 1.42, r"T\&H (1992)", fontsize=7, ha="center", va="top")
    a.axhline(1, color=GREY, lw=0.6)
    a.text(7.35, 1.73, r"$\hat\sigma/\sigma_Y$", fontsize=8)
    a.set_xlim(0, 8.3); a.set_ylim(0.95, 1.8)
    a.set_xlabel(r"crack growth $\Delta a/R_0$"); a.set_ylabel(r"$K/K_0$")
    letter(a, "(a)")
    S, A = np.array(S), np.array(A)
    b.plot(S, A, color=PURPLE, lw=2.2, zorder=2)
    b.plot(S, A, "o", color=PURPLE, ms=4, zorder=3)
    x, y = rcurve(V / "rev6/FSF_s3.0_h2.csv")
    b.plot([3.0], [kss(x, y, *WIN) ** 2], "o", ms=4, mfc="white", mec=PURPLE, mew=0.8, zorder=3)
    b.text(2.975, 1.83, r"$h/2$", color=PURPLE, fontsize=7, ha="right", va="center")
    for i in range(3):
        g = np.log(A[i + 1] / A[i]) / np.log(S[i + 1] / S[i])
        b.text(0.5 * (S[i] + S[i + 1]) + (0.02 if i < 2 else -0.07), np.sqrt(A[i] * A[i + 1]) - 0.08, rf"$g={g:.1f}$",
               fontsize=7.5, ha="left")
    b.axhline(1, color=GREY, lw=0.6)
    b.set_xlim(2.2, 3.05); b.set_ylim(0.95, 2.05)
    b.set_xticks([2.25, 2.5, 2.75, 3.0])
    b.set_xlabel(r"strength ratio $s=\hat\sigma/\sigma_Y$"); b.set_ylabel(r"$A=\Gamma_{ss}/\Gamma_0$")
    letter(b, "(b)")
    save(fig, "fig3_amplification")
    return list(zip(S, A))


# ----------------------------------------------------------------------------------------------------------
# Figure 4: the entropic network
# ----------------------------------------------------------------------------------------------------------
def windows(f, ref, n=7):
    x, y = rcurve(V / f); xr, yr = ref
    c, v = [], []
    for k in range(n):
        hi = min(k + 1, x[-1], xr[-1])
        if hi - k > 0.5:
            c.append(k + 0.5); v.append(100 * (kss(x, y, k, hi) / kss(xr, yr, k, hi) - 1))
    return np.array(c), np.array(v)


def fig4():
    ref = rcurve(V / "rev4/MESHFIX_h0.127.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 5.9 * CM), gridspec_kw=dict(wspace=0.34))
    xm, vm = windows("rev6/FSF_s3.0_h2.csv", ref)
    a.fill_between(xm, np.minimum(vm, 0), np.maximum(vm, 0), color="#E6E6E6", lw=0, step="mid")
    a.text(3.0, -3.0, r"grey: mesh $h\to h/2$, no network", fontsize=7, color="0.35")
    for f, col, ls, lab, yl in (("rev5/NETF_n4_C0.1.csv", ORANGE, ":", r"$n=4$, $C_R=0.1\sigma_Y$", 0.35),
                                ("rev5/NETF_n4_C0.3.csv", ORANGE, "-", r"$n=4$, $C_R=0.3\sigma_Y$", -2.0),
                                ("rev6/NETF_n25_C0.3.csv", GREEN, "--", r"$n=25$, $C_R=0.3\sigma_Y$", -0.65)):
        x, v = windows(f, ref)
        a.plot(x, v, color=col, ls=ls, lw=1.3, marker="o", ms=2.5, label=lab)
    a.axhline(0, color=PURPLE, lw=1.0)
    a.text(4.6, 0.12, r"no network", color=PURPLE, fontsize=7)
    a.legend(frameon=False, loc="upper right", fontsize=7, handlelength=2.6)
    a.set_xlim(0, 7); a.set_ylim(-3.6, 1.9)
    a.set_xlabel(r"crack growth $\Delta a/R_0$"); a.set_ylabel(r"$K/K_{\mathrm{no\,net}}-1$ (\%)")
    letter(a, "(a)")

    r = np.logspace(-1, 1.1, 25)
    c4 = np.array([crit_CR(x, 4) for x in r])
    c25 = np.array([crit_CR(x, 25) for x in r])
    b.fill_between(r, 1e-3, c4, color="#F3E9DC", lw=0)
    b.plot(r, c4, color=ORANGE, lw=1.6)
    b.plot(r, c25, color=GREEN, lw=1.2, ls="--")
    b.add_patch(plt.Rectangle((3, 0.03), 7, 0.06, fc="none", ec="black", lw=0.8, ls="-"))
    b.text(5.4, 0.1, r"loose or aged" "\n" r"epoxies", fontsize=7, ha="center", va="bottom")
    b.plot([0.667, 0.667], [0.1, 0.3], "s", ms=3.5, mfc="white", mec="black", mew=0.7)
    b.text(0.667, 0.078, r"crack runs", fontsize=7, va="top", ha="center")
    b.text(0.2, 1.3, r"no net softening", fontsize=7.5)
    b.text(0.45, 0.016, r"net softening", fontsize=7.5)
    b.text(1.6, 0.32, r"$n=4$", color=ORANGE, fontsize=7, rotation=33)
    b.text(0.9, 0.36, r"$n=25$", color=GREEN, fontsize=7, rotation=33)
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlim(0.1, 12); b.set_ylim(0.01, 5)
    b.set_xlabel(r"yield drop per strain $d/p_s$"); b.set_ylabel(r"$C_R/\sigma_Y$")
    letter(b, "(b)")
    save(fig, "fig4_network")
    return dict(r=r.tolist(), c4=c4.tolist(), c25=c25.tolist())


# ----------------------------------------------------------------------------------------------------------
# Figure 5: literature exponents
# ----------------------------------------------------------------------------------------------------------
def fig5():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 6.0 * CM), gridspec_kw=dict(wspace=0.34))

    def pts(ax, nu, s, mk, lab, ms=4):
        nu, s = np.asarray(nu, float), np.asarray(s, float)
        k = nu > 0
        ax.plot(nu[k] / nu[k].max(), s[k] / s[k][np.argmax(nu[k])], marker=mk, mfc="white", mec="black",
                ms=ms, mew=0.7, ls="-", lw=0.5, color="black", label=lab)
    nuV = np.array([ne.vallo(r) for r in ne.V_r])
    pts(a, nuV[:4], ne.V_sigL[:4], "o", r"Vallo et al., epoxy excess")
    pts(a, nuV[3:], ne.V_sigL[3:], "s", r"Vallo et al., amine excess")
    for k, mk in (("BA/DAO", "^"), ("An/DDM", "v")):
        nu = [ne.mayr(x, 1.0, M_mono=ne.M_mass[k][0], M_di=ne.M_mass[k][1]) for x in ne.M_x[k]]
        pts(a, nu, ne.M_sig[k], mk, rf"Mayr et al., {k}")
    pts(a, ne.E_n, ne.E_sigY, "D", r"Espuche et al.", ms=3.5)
    x = np.linspace(0.04, 1, 50)
    for beta, ls in ((0.1, ":"), (0.3, "--")):
        a.plot(x, x ** beta, ls, color=GREY, lw=0.8)
    a.text(0.07, 0.715, r"$\beta_Y=0.1$", color="0.4", fontsize=7, va="top")
    a.text(0.043, 0.5, r"$\beta_Y=0.3$", color="0.4", fontsize=7, va="bottom", rotation=38)
    a.set_xscale("log"); a.set_yscale("log")
    a.set_xlim(0.04, 1.15); a.set_ylim(0.35, 1.15)
    from matplotlib.ticker import FixedLocator, NullFormatter, FuncFormatter
    fmt = FuncFormatter(lambda v, _: rf"${v:g}$")
    for ax in (a, b):
        ax.xaxis.set_major_formatter(fmt); ax.yaxis.set_major_formatter(fmt)
        ax.xaxis.set_minor_formatter(NullFormatter()); ax.yaxis.set_minor_formatter(NullFormatter())
    a.yaxis.set_major_locator(FixedLocator([0.4, 0.6, 0.8, 1.0]))
    a.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.5, 1.0]))
    a.set_xlabel(r"strand density $\nu/\nu_{\max}$"); a.set_ylabel(r"$\sigma_Y/\sigma_Y(\nu_{\max})$")
    a.legend(frameon=False, loc="lower right", fontsize=6.5, handlelength=2.2, bbox_to_anchor=(1.02, -0.01))
    letter(a, "(a)")

    ok = ~np.isnan(ne.E_KIc)
    G = ne.E_KIc[ok] ** 2 * (1 - 0.35 ** 2) / ne.E_E[ok] * 1e3
    nu = ne.E_n[ok]
    b.plot(nu / nu.max(), G / G[0], "o", ms=4.5, mfc="white", mec="black", mew=0.7, ls="-", lw=0.5,
           color="black")
    b.plot(ne.E_n / ne.E_n.max(), ne.E_sigY / ne.E_sigY[0], "D", ms=3.5, mfc="white", mec="black", mew=0.7,
           ls="-", lw=0.5, color="black")
    b.text(0.36, 2.75, r"$G_{Ic}$ (initiation)", fontsize=7.5)
    b.text(0.36, 0.86, r"$\sigma_Y$", fontsize=7.5)
    gs = ne.out["espuche"]["dlnGIc_dlnnu"]; bs = ne.out["espuche"]["beta_Y"]
    b.text(0.72, 1.85, rf"slope ${gs:.2f}$", fontsize=7, color="0.35")
    b.text(0.6, 0.8, rf"slope ${bs:.2f}$", fontsize=7, color="0.35")
    b.set_xscale("log"); b.set_yscale("log")
    b.xaxis.set_major_formatter(fmt); b.yaxis.set_major_formatter(fmt)
    b.xaxis.set_minor_formatter(NullFormatter()); b.yaxis.set_minor_formatter(NullFormatter())
    b.set_xlim(0.27, 1.1); b.set_ylim(0.6, 3.4)
    b.xaxis.set_major_locator(FixedLocator([0.3, 0.5, 0.7, 1.0]))
    b.yaxis.set_major_locator(FixedLocator([0.7, 1.0, 1.5, 2.0, 3.0]))
    b.set_xlabel(r"strand density $\nu/\nu_{\max}$"); b.set_ylabel(r"$G_{Ic}$, $\sigma_Y$ relative to densest")
    letter(b, "(b)")
    save(fig, "fig5_exponents")
    return dict(dlnG=gs, betaY_espuche=bs, G=G.round(0).tolist())


if __name__ == "__main__":
    import json
    which = sys.argv[1:] or ["1", "2", "3", "4", "5"]
    res = {}
    for k in which:
        res[k] = {"1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5}[k]()
    print(json.dumps(res, indent=1, default=float))
