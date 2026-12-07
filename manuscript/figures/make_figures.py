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
def _wlc(rng, n, start, ang, sig=0.33, step=0.11, box=None):
    """2-D worm-like random walk (projection of a coiled chain); reflected at the box walls."""
    p = np.zeros((n, 2)); p[0] = start
    for i in range(1, n):
        ang += rng.normal(0, sig)
        d = step * np.array([np.cos(ang), np.sin(ang)]); q = p[i - 1] + d
        if box is not None:
            x0, x1, y0, y1 = box
            if not x0 < q[0] < x1:
                ang = np.pi - ang
            if not y0 < q[1] < y1:
                ang = -ang
            q = p[i - 1] + step * np.array([np.cos(ang), np.sin(ang)])
        p[i] = q
    return p


def _bridge(rng, A, B, n=70, coil=0.55, smooth=3.0):
    """Random walk pinned at both ends (a strand between two junctions), lightly smoothed."""
    A, B = np.asarray(A, float), np.asarray(B, float)
    w = np.cumsum(rng.normal(0, 1, (n, 2)), axis=0); t = np.linspace(0, 1, n)[:, None]
    w = w - t * w[-1]; w -= w[0]
    k = np.exp(-0.5 * (np.arange(-12, 13) / smooth) ** 2); k /= k.sum()
    wp = np.pad(w, ((12, 12), (0, 0)), mode="edge")
    w = np.column_stack([np.convolve(wp[:, 0], k, "valid"), np.convolve(wp[:, 1], k, "valid")])
    w -= t * (w[-1] - w[0]) + w[0]
    return A + t * (B - A) + w / np.sqrt(n) * coil * np.linalg.norm(B - A)


def _draw_chain(ax, p, color, lw=1.0, halo=2.4, zbase=2, rng=None, piece=18):
    """Draw a chain in short pieces at random depths with a white halo, so crossings read as over/under.
    The halo of each piece stops one point short of its ends, so a chain never cuts itself at a joint."""
    for k in range(0, len(p) - 1, piece):
        seg = p[k:k + piece + 1]
        z = zbase + (rng.uniform(0, 1) if rng is not None else 0)
        if halo and len(seg) > 3:
            ax.plot(seg[1:-1, 0], seg[1:-1, 1], color="white", lw=halo, solid_capstyle="butt", zorder=z)
        ax.plot(seg[:, 0], seg[:, 1], color=color, lw=lw, solid_capstyle="round", zorder=z + 0.001)


def _fene_uniaxial(Wi, lam_max=3.0, L2=10.0, unload=False, n=4000):
    """Qualitative stress-stretch of one network model: FENE-P conformation tensor in uniaxial extension at
    constant Hencky rate, relaxation time tau (Wi = rate*tau). tau -> inf gives a permanent (cross-linked)
    network with finite extensibility; finite tau gives temporary constraints that release (entangled).
    Returns stretch and true stress / G (loading, then unloading at the same rate until sigma = 0)."""
    def f(a, b):
        return (L2 - 3.0) / (L2 - a - 2 * b)
    rate = 1.0; dt = np.log(lam_max) / n
    a, b, e = 1.0, 1.0, 0.0
    out = [(1.0, 0.0)]
    for sgn in ((1, -1) if unload else (1,)):
        for _ in range(20 * n):
            ff = f(a, b)
            relax = 0.0 if np.isinf(Wi) else 1.0 / Wi
            a += dt * (2 * sgn * rate * a - relax * (ff * a - 1))
            b += dt * (-sgn * rate * b - relax * (ff * b - 1))
            e += sgn * rate * dt
            sig = f(a, b) * (a - b)
            out.append((np.exp(e), sig))
            if sgn > 0 and e >= np.log(lam_max):
                break
            if sgn < 0 and (sig <= 0 or e <= 0):
                break
    return np.array(out).T


def fig0():
    """Introduction schematic: molecular architecture -> molecular constraints -> homogenized parameters ->
    macroscopic response. Drawings only; no data. The stress-strain curve is a sketch, labelled as such."""
    from matplotlib.patches import FancyBboxPatch, Circle
    from scipy.interpolate import make_interp_spline
    BLUE = "#1F4E9A"
    rng = np.random.default_rng(3)
    fig = plt.figure(figsize=(W, 8.4 * CM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 51); ax.axis("off")

    def box(x, y, w, h, ec="black", lw=0.9):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc="none",
                                    ec=ec, lw=lw))

    def arrow(x0, y0, x1, y1, c=BLUE, lw=1.4):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=9, lw=lw, color=c))

    def smooth(pts, n=80):
        pts = np.asarray(pts, float); t = np.linspace(0, 1, len(pts))
        sp = make_interp_spline(t, pts, k=min(3, len(pts) - 1))
        return sp(np.linspace(0, 1, n))

    def wavy(p, q, amp=0.5, k=3):
        p, q = np.asarray(p, float), np.asarray(q, float)
        d = q - p; L = np.hypot(*d); nrm = np.array([-d[1], d[0]]) / L
        t = np.linspace(0, 1, 2 + k)
        pts = [p + ti * d + (amp * rng.uniform(-1, 1) if 0 < i < len(t) - 1 else 0) * nrm for i, ti in enumerate(t)]
        return smooth(pts)

    heads = [(1, r"molecular architecture"), (26.5, r"molecular constraints"), (52, r"homogenized parameters"),
             (77, r"macroscopic response")]
    for i, (x, t) in enumerate(heads):
        ax.text(x + 11, 49.5, "(" + "abcd"[i] + ") " + t, ha="center", fontsize=8.5)

    # (a) cross-linked network (top) and entangled chains (bottom)
    box(1, 26, 22, 21.5); box(1, 2.5, 22, 21.5)
    ax.text(12, 45.2, r"cross-linked", ha="center", fontsize=7.5)
    # cross-linked: long, smooth chains spanning the box; junctions (blue) where chains are tied together
    def spl(pts, n=200):
        pts = np.asarray(pts, float); t = np.r_[0, np.cumsum(np.hypot(*np.diff(pts, axis=0).T))]
        sp = make_interp_spline(t, pts, k=3); return sp(np.linspace(0, t[-1], n))

    def crossings(P, Q):
        out = []
        for a1, a2 in zip(P[:-1], P[1:]):
            d1 = a2 - a1
            for b1, b2 in zip(Q[:-1], Q[1:]):
                d2 = b2 - b1; den = d1[0] * d2[1] - d1[1] * d2[0]
                if abs(den) < 1e-12:
                    continue
                w = b1 - a1; t_ = (w[0] * d2[1] - w[1] * d2[0]) / den; u_ = (w[0] * d1[1] - w[1] * d1[0]) / den
                if 0 <= t_ <= 1 and 0 <= u_ <= 1:
                    out.append(a1 + t_ * d1)
        return out
    rx = np.random.default_rng(5)
    X0, X1, Y0, Y1 = 2.6, 21.4, 28.8, 43.6
    chains = []
    for k in range(4):                                   # mostly horizontal chains
        y = Y0 + (k + 0.5) * (Y1 - Y0) / 4
        xs = np.linspace(X0, X1, 5); ys = y + rx.uniform(-1.6, 1.6, 5)
        chains.append(spl(np.column_stack([xs, np.clip(ys, Y0, Y1)])))
    for k in range(4):                                   # mostly vertical chains
        x = X0 + (k + 0.5) * (X1 - X0) / 4
        ys = np.linspace(Y0, Y1, 4); xs = x + rx.uniform(-2.0, 2.0, 4)
        chains.append(spl(np.column_stack([np.clip(xs, X0, X1), ys])))
    for c_ in chains:
        ax.plot(c_[:, 0], c_[:, 1], color="0.1", lw=0.9, solid_capstyle="round")
    J = []
    for a_ in range(4):
        for b_ in range(4, 8):
            J += crossings(chains[a_], chains[b_])
    J = np.array(J)
    keep = rx.uniform(size=len(J)) < 0.8
    ax.plot(J[keep, 0], J[keep, 1], "o", ms=3.6, color=BLUE, mec="white", mew=0.4, zorder=5)
    ax.text(12, 27.0, r"covalent junctions (dots)", ha="center", fontsize=6.5, color=BLUE)
    ax.text(12, 21.7, r"entangled, not cross-linked", ha="center", fontsize=7.5)
    # entangled: the same smooth chains, but long and coiled, weaving over and under; no junctions
    re_ = np.random.default_rng(14)
    EX0, EX1, EY0, EY1 = 2.6, 21.4, 5.4, 19.9
    # each chain: a gently curving backbone across the box with coils (loops) along it, like the strands above
    paths = [((EX0 - 1, EY0 + 2.8), (EX1 + 1, EY0 + 4.6)), ((EX0 - 1, EY0 + 9.0), (EX1 + 1, EY0 + 7.4)),
             ((EX0 - 1, EY1 - 2.0), (EX1 + 1, EY1 - 3.2)),
             ((EX0 + 4.5, EY0 - 1), (EX0 + 6.5, EY1 + 1)), ((EX1 - 4.5, EY1 + 1), (EX1 - 6.0, EY0 - 1))]
    for k, (A, B) in enumerate(paths):
        A, B = np.array(A), np.array(B); L = np.hypot(*(B - A)); tdir = (B - A) / L; nrm = np.array([-tdir[1], tdir[0]])
        t = np.linspace(0, 1, 900); nloop = int(L / 3.4); r = 1.05 + 0.2 * re_.uniform(size=1)
        ph = re_.uniform(0, 2 * np.pi); w = 2 * np.pi * nloop
        bend = 0.9 * np.sin(np.pi * t * re_.uniform(1, 2) + re_.uniform(0, 3))
        along = t * L + r * np.cos(w * t + ph)
        across = r * np.sin(w * t + ph) + bend
        c_ = A + along[:, None] * tdir + across[:, None] * nrm
        inside = (c_[:, 0] > EX0) & (c_[:, 0] < EX1) & (c_[:, 1] > EY0) & (c_[:, 1] < EY1)
        cuts = np.flatnonzero(np.diff(inside.astype(int))) + 1
        for run in np.split(np.arange(len(c_)), cuts):
            if inside[run[0]] and len(run) > 25:
                _draw_chain(ax, c_[run], "0.1", lw=0.85, halo=2.4, rng=re_, piece=40)
    ax.text(12, 3.2, r"long chains, no junctions", ha="center", fontsize=6.5, color="0.35")
    arrow(23.5, 36.7, 26.0, 36.7); arrow(23.5, 13.2, 26.0, 13.2)

    # (b) constraints
    box(26.5, 26, 22, 21.5); box(26.5, 2.5, 22, 21.5)
    p, q = np.array([29.5, 37.5]), np.array([45.5, 37.5])
    c = wavy(p, q, amp=1.6, k=6); ax.plot(c[:, 0], c[:, 1], color="0.2", lw=1.0)
    ax.plot(*zip(p, q), "o", ms=4, color=BLUE, zorder=5)
    ax.annotate("", xy=(45.5, 33.2), xytext=(29.5, 33.2), arrowprops=dict(arrowstyle="<->", lw=0.6))
    ax.text(37.5, 31.2, r"strand of $n$ segments", ha="center", fontsize=6.8)
    ax.text(37.5, 44.3, r"permanent: ends fixed", ha="center", fontsize=7)
    ax.text(37.5, 28.0, r"stretch limited, $\lambda\le\sqrt{n}$", ha="center", fontsize=6.8)
    ax.text(37.5, 41.4, r"$\nu$ strands per volume", ha="center", fontsize=6.8, color=BLUE)
    # tube
    tx = np.linspace(28.5, 46.5, 50); ty = 13 + 1.6 * np.sin((tx - 28.5) / 18 * 2 * np.pi)
    ax.plot(tx, ty + 1.9, color=GREY, lw=0.8, ls=(0, (3, 1.5))); ax.plot(tx, ty - 1.9, color=GREY, lw=0.8, ls=(0, (3, 1.5)))
    cy = ty + 0.9 * np.sin((tx - 28.5) * 2.2)
    ax.plot(tx[:44], cy[:44], color="0.2", lw=1.0)
    arrow(41.5, 7.2, 46.5, 7.2, c="0.3", lw=0.8)
    ax.text(37.5, 21.2, r"topological: no crossing", ha="center", fontsize=7)
    ax.text(37.5, 18.2, r"confined to a tube", ha="center", fontsize=6.8, color="0.4")
    ax.text(37.5, 4.2, r"slides out over time $\tau_d$", ha="center", fontsize=6.8)
    arrow(49, 25, 51.5, 25)

    # (c) homogenized parameters
    box(52, 2.5, 22, 45, ec=BLUE, lw=1.3)
    groups = [(41.0, r"network (strands)", r"$C_R=\nu kT$,\ $\lambda_L=\sqrt{n}$"),
              (28.5, r"intermolecular (glass)", r"$\sigma_Y$,\ $\dot\varepsilon_0$"),
              (16.0, r"process zone", r"$\hat\sigma$,\ $\Gamma_0$")]
    for y, g, pp in groups:
        ax.text(53.5, y + 2.6, g, fontsize=7, color="0.4", style="italic")
        ax.text(53.5, y - 1.2, pp, fontsize=9)
    ax.text(63, 5.2, r"averages over many" "\n" r"strands; no chains resolved", ha="center", fontsize=6.5, color="0.35")
    arrow(74.5, 25, 77, 25)

    # (d) response: sketch of stress-strain, then two structures
    box(77, 26, 22, 21.5); box(77, 2.5, 22, 21.5)
    x0, y0, sx, sy = 79.5, 28.8, 17.5, 14.0
    ax.plot([x0, x0], [y0, y0 + sy], color="black", lw=0.7); ax.plot([x0, x0 + sx], [y0, y0], color="black", lw=0.7)
    e = np.linspace(0, 1, 200)
    sig = np.where(e < 0.08, e / 0.08 * 0.55, 0.55 - 0.08 * np.sin(np.clip((e - 0.08) / 0.18, 0, 1) * np.pi / 2)
                   + 0.75 * np.clip(e - 0.30, 0, None) ** 2.2 / 0.7 ** 2.2)
    ax.plot(x0 + sx * e, y0 + sy * sig, color="black", lw=1.1)
    ax.text(x0 + 1.6, y0 + sy * 0.6, r"$\sigma_Y$", fontsize=7.5)
    ax.text(x0 + 0.27 * sx, y0 + sy * 0.28, r"softening", fontsize=6.3, color="0.35")
    ax.text(x0 + 0.40 * sx, y0 + sy * 0.86, r"hardening" "\n" r"$C_R$, $\lambda_L$ (assumed)", fontsize=6.3, color=BLUE, ha="center")
    ax.text(x0 + sx, y0 - 1.6, r"strain", fontsize=6.5, ha="right"); ax.text(x0 - 0.8, y0 + sy, r"stress", fontsize=6.5,
                                                                          ha="right", rotation=90, va="top")
    ax.text(88, 45.2, r"(sketch)", fontsize=6.3, color="0.45", ha="center")
    ax.text(88, 20.4, r"DCB: toughness $\Gamma_{ss}$", ha="center", fontsize=7.2)
    ax.text(88, 17.2, r"$\dot\varepsilon\sim10^{-3}\,\mathrm{s}^{-1}$", ha="center", fontsize=6.8)
    ax.text(88, 11.6, r"plate impact: spall $P_s$", ha="center", fontsize=7.2)
    ax.text(88, 8.4, r"$\dot\varepsilon\sim10^{4}$--$10^{6}\,\mathrm{s}^{-1}$", ha="center", fontsize=6.8)
    ax.text(88, 4.3, r"rankings can differ", ha="center", fontsize=6.5, color=BLUE)
    ax.plot([79, 97], [14.6, 14.6], color="0.8", lw=0.6)

    # length-scale bar
    ax.add_patch(FancyArrowPatch((3, 0.6), (97, 0.6), arrowstyle="<->", mutation_scale=7, lw=0.7, color="0.3"))
    ax.text(3, -1.6, r"$\sim1$ nm", fontsize=7, va="top"); ax.text(97, -1.6, r"$\sim1$ mm", fontsize=7, va="top", ha="right")
    ax.text(50, -1.6, r"about six orders of magnitude in length", fontsize=7, va="top", ha="center")
    ax.set_ylim(-4.5, 51)
    save(fig, "fig0_schematic")


def fig1():
    """(a) whole domain, upper half meshed (actual mesh of run MESHFIX_h0.127); (b) near-tip mesh and growth band;
    (c) computed plastic zone (s = 3.0, N = 0.1) at initiation and after 5.8 R0 of growth, mirrored about y = 0 for
    display only; (d) cohesive law; (e) homogeneous bulk response. Fields: data/fig1_fields_s3.0.npz, extracted from
    simulations_v2/MESHFIX_h0.127.zip (ParaView frames 1 and 7)."""
    import matplotlib.tri as mtri
    from matplotlib.patches import Circle, Rectangle
    d = np.load(OUT / "data" / "fig1_fields_s3.0.npz")
    R0 = 38.86563710304085
    P = d["P"] / R0; T = d["T"]
    tri = mtri.Triangulation(P[:, 0], P[:, 1], T)

    def nodal(pc):
        x, y = P[T, 0], P[T, 1]
        area = 0.5 * np.abs((x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0]))
        num = np.zeros(len(P)); den = np.zeros(len(P))
        for k in range(3):
            np.add.at(num, T[:, k], pc * area); np.add.at(den, T[:, k], area)
        return num / np.maximum(den, 1e-30)
    fig = plt.figure(figsize=(W, 10.0 * CM))
    a = fig.add_axes([0.0, 0.50, 0.40, 0.50])
    b = fig.add_axes([0.47, 0.585, 0.52, 0.39])
    c = fig.add_axes([0.04, 0.07, 0.40, 0.40])
    dd = fig.add_axes([0.53, 0.07, 0.19, 0.36])
    e = fig.add_axes([0.80, 0.07, 0.19, 0.36])

    # (a) whole domain; only the upper half is modelled
    R = 1000.0
    a.set_aspect("equal"); a.axis("off")
    a.add_patch(Circle((0, 0), R, fill=False, ls=(0, (3, 2)), lw=0.7, ec="0.55"))
    up = P[:, 1] >= -1e-9
    a.triplot(tri, lw=0.15, color="0.45")
    a.plot([-R, R], [0, 0], color="white", lw=0.1)
    a.plot([-R, 0], [0, 0], color="black", lw=1.8)
    a.plot([0, R], [0, 0], color=PURPLE, lw=1.2)
    th = np.linspace(0, np.pi, 200)
    a.plot(R * np.cos(th), R * np.sin(th), color="black", lw=1.0)
    a.annotate("", xy=(R * np.cos(np.deg2rad(125)), R * np.sin(np.deg2rad(125))), xytext=(0, 0),
               arrowprops=dict(arrowstyle="<->", lw=0.6, shrinkA=0, shrinkB=0))
    a.text(-330, 530, r"$R=10^3R_0$", fontsize=7.5, rotation=-55, ha="center", va="center",
           bbox=dict(fc="white", ec="none", pad=0.5))
    a.text(0, 1090, r"$\boldsymbol{u}=K\,\boldsymbol{f}(r,\theta)$ on $r=R$", ha="center", fontsize=8)
    a.text(-450, -70, r"crack faces:" "\n" r"$\boldsymbol{t}=\boldsymbol{0}$", ha="center", fontsize=7, va="top")
    a.text(430, -70, r"ligament:" "\n" r"$\sigma_{xy}=0$," "\n" r"$\sigma_{yy}=T(2u_y)$", ha="center", fontsize=7,
           va="top", color=PURPLE)
    a.text(0, -640, r"lower half not modelled" "\n" r"(mirror symmetry about $y=0$)", ha="center", fontsize=7,
           color="0.45", va="center")
    a.plot(0, 0, "o", ms=3, color="black", zorder=5)
    a.annotate(r"tip; (b) shows $|x|<15R_0$", xy=(0, 0), xytext=(180, 330), fontsize=6.8,
               bbox=dict(fc="white", ec="none", pad=0.6),
               arrowprops=dict(arrowstyle="-", lw=0.5, shrinkA=0, shrinkB=2))
    a.set_xlim(-1080, 1080); a.set_ylim(-1080, 1180)
    a.text(-1080, 1180, "(a)", fontsize=10, va="top")

    # (b) near-tip mesh and the refined growth band
    b.triplot(tri, lw=0.12, color="0.55")
    b.plot([-3.5, 0], [0, 0], color="black", lw=2.0)
    b.plot([0, 12.5], [0, 0], color=PURPLE, lw=1.4)
    b.add_patch(Rectangle((-2, 0), 12, 1, fill=False, lw=0.9, ec=ORANGE))
    b.annotate("", xy=(-2, -0.55), xytext=(10, -0.55), arrowprops=dict(arrowstyle="<->", lw=0.6, shrinkA=0, shrinkB=0))
    b.text(4, -0.62, r"refined growth band, $12R_0$; crack grown to $\Delta a=6.3R_0$", ha="center", va="top",
           fontsize=7)
    b.annotate("", xy=(10.4, 0), xytext=(10.4, 1), arrowprops=dict(arrowstyle="<->", lw=0.6, shrinkA=0, shrinkB=0))
    b.text(10.6, 0.5, r"$R_0$", fontsize=7, va="center")
    b.text(5, 2.3, r"$h=\Delta_0=10\delta_c=0.13R_0$ in the band, coarser outside",
           fontsize=6.8, va="center", ha="center", bbox=dict(fc="white", ec="none", pad=1))
    b.plot(0, 0, "o", ms=3, color="black", zorder=5)
    b.text(0, 0.25, r"initial tip", fontsize=6.8, ha="center")
    b.text(-3.3, 0.15, r"crack", fontsize=7)
    b.set_xlim(-3.5, 13.5); b.set_ylim(-1.4, 3.2); b.set_aspect("equal")
    b.set_xticks([0, 4, 8, 12]); b.set_yticks([0, 1, 2, 3])
    b.set_xlabel(r"$x/R_0$", labelpad=1); b.set_ylabel(r"$y/R_0$")
    b.spines[["top", "right"]].set_visible(True)
    letter(b, "(b)", -0.13)

    # (c) computed plastic zone: a model result, not a prescribed region
    pi_, ps_ = nodal(d["p_init"]), nodal(d["p_ss"])
    lev = [1e-4, 1e-3, 1e-2, 1.0]
    cols = ["#E7DDF2", "#B9A3D6", "#7650A8"]
    for sgn, alpha in ((1, 1.0), (-1, 0.45)):
        tr = mtri.Triangulation(P[:, 0], sgn * P[:, 1], T)
        c.tricontourf(tr, ps_, levels=lev, colors=cols, alpha=alpha)
        c.tricontour(tr, pi_, levels=[1e-4], colors=[ORANGE], linewidths=1.0, alpha=alpha)
    c.plot([-2, 5.76], [0, 0], color="black", lw=1.6)
    c.plot([5.76, 9.5], [0, 0], color=PURPLE, lw=1.0)
    c.plot([5.76], [0], "o", ms=2.5, color="black")
    c.text(5.9, 0.15, r"tip, $\Delta a=5.8R_0$", fontsize=6.8)
    c.annotate(r"plastic zone at initiation", xy=(0.45, 1.25), xytext=(-1.9, 3.0), fontsize=6.8, color=ORANGE,
               arrowprops=dict(arrowstyle="-", lw=0.5, color=ORANGE))
    c.text(2.6, 1.55, r"plastic wake", fontsize=7, ha="center", color="black")
    c.text(-1.9, -2.3, r"mirror (display only)", fontsize=6.5, color="0.5")
    c.text(9.3, -2.9, r"computed, $\hat\sigma/\sigma_Y=3.0$, $N=0.1$", fontsize=6.8, ha="right")
    from matplotlib.patches import Patch
    c.legend(handles=[Patch(fc=cols[0], label=r"$10^{-4}<p<10^{-3}$"), Patch(fc=cols[1], label=r"$10^{-3}<p<10^{-2}$"),
                      Patch(fc=cols[2], label=r"$p>10^{-2}$")],
             frameon=False, fontsize=6.3, loc="upper right", handlelength=1.2, borderaxespad=0.1)
    c.set_xlim(-2, 9.5); c.set_ylim(-3.2, 3.6); c.set_aspect("equal")
    c.set_xlabel(r"$x/R_0$", labelpad=1); c.set_ylabel(r"$y/R_0$")
    letter(c, "(c)", -0.12)

    # (d) trapezoidal traction-separation law
    l1, l2 = 0.15, 0.5
    dd.fill_between([0, l1, l2, 1], [0, 1, 1, 0], color="#E9E0F3", lw=0)
    dd.plot([0, l1, l2, 1], [0, 1, 1, 0], color=PURPLE, lw=1.6)
    dd.text(0.5, 0.42, r"$\Gamma_0$", ha="center", fontsize=9, color=PURPLE)
    dd.set_xticks([0, l1, l2, 1]); dd.set_xticklabels([r"$0$", r"$\lambda_1$", r"$\lambda_2$", r"$1$"])
    dd.set_yticks([0, 1]); dd.set_yticklabels([r"$0$", r"$\hat\sigma$"])
    dd.set_xlim(0, 1.08); dd.set_ylim(0, 1.25)
    dd.set_xlabel(r"$\delta/\delta_c$", labelpad=1); dd.set_ylabel(r"traction $T$", labelpad=1)
    letter(dd, "(d)", -0.36)

    # (e) homogeneous bulk response
    t = np.linspace(1e-4, 1.45, 600)
    p = p_of_t(t)
    sj = j2_powerlaw(p)
    e.plot(p, sj, color=PURPLE, lw=1.6)
    e.plot(p, sj + network_mises(t, 0.3, 4), color=ORANGE, lw=1.1)
    e.plot(p, sj + network_mises(t, 0.3, 25), color=GREEN, lw=1.1, ls="--")
    e.text(0.75, 1.45, r"glassy $J_2$", color=PURPLE, fontsize=7)
    e.text(0.08, 3.4, r"$+$ network, $n=4$", color=ORANGE, fontsize=7, va="top")
    e.text(1.0, 2.45, r"$n=25$", color=GREEN, fontsize=7)
    e.set_xlim(0, 1.6); e.set_ylim(0.8, 3.6)
    e.set_xlabel(r"plastic strain $p$", labelpad=1); e.set_ylabel(r"$\sigma_e/\sigma_Y$", labelpad=1)
    letter(e, "(e)", -0.40)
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
        k = tail(x, y)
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
    which = sys.argv[1:] or ["0", "1", "2", "3", "4", "5"]
    res = {}
    for k in which:
        res[k] = {"0": fig0, "1": fig1, "2": fig2, "3": fig3, "4": fig4, "5": fig5}[k]()
    print(json.dumps(res, indent=1, default=float))
