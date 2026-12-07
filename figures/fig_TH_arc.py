"""Verification figure after the physics review (arc-length control, outer radius 1000 R0).
(a) R-curves K/K0 vs Δa/R0, SSY cohesive model, P2-P1, N = 0, h = 0.11 R0 (T&H's element size Δ0 ≈ R0/9).
(b) K at the end of growth (mean over the last 1 R0 of each run) vs σ̂/σY, against Tvergaard & Hutchinson (1992)
    Fig. 5, N = 0, read by eye (±0.1 in K/K0): hollow markers = reference values, line = this model.
Style: FIGURE_DESIGN.md (markers = reference data, lines = model; one colour per σ̂/σY; labels on curves).
Usage: python figures/fig_TH_arc.py runs
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
cases = [("2.0", "ARC8_s2.0_R1000", "#8C8C8C"), ("2.5", "B_s2.5", "#1F7D53"), ("2.6", "B_s2.6", "#2166AB"),
         ("2.75", "B_s2.75", "#E9762B"), ("2.85", "B_s2.85", "#4C1F7A")]
plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.0, "xtick.direction": "in",
                     "ytick.direction": "in", "mathtext.fontset": "cm", "font.family": "serif"})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(29 / 2.54, 11.8 / 2.54))
ends = []
for s, name, c in cases:
    f = runs / name / "history.csv"
    if not f.exists():
        continue
    d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
    m = (d["mode"] == "arc") & (d["da_over_R0"] > 0)
    x, y = d["da_over_R0"][m], d["K_over_K0"][m]
    if x.size == 0:
        continue
    ax.plot(x, y, color=c, lw=1.6)
    ax.text(x[-1], y[-1] + (-0.05 if s == "2.5" else 0.03), rf"  ${s}$", color=c, fontsize=12, va="center")
    if x[-1] >= 3.0:
        w = x >= x[-1] - 1.0
        w2 = (x >= x[-1] - 2.0) & ~w
        slope = y[w].mean() - y[w2].mean()  # change of the 1 R0 mean over the last 1 R0
        ends.append((float(s), y[w].mean(), y[w].min(), y[w].max(), x[-1], slope))
ax.axhline(1.0, color="#8C8C8C", lw=1.0)
ax.text(0.97, 0.13, r"$\hat\sigma/\sigma_Y$ on curves" "\n" r"$N=0$, $h=0.11R_0$, $R=1000R_0$", transform=ax.transAxes, fontsize=11, va="top", ha="right")
ax.set_xlabel(r"$\Delta a / R_0$"); ax.set_ylabel(r"$K / K_0$")
ax.set_xlim(0, 12); ax.set_ylim(0.6, 3.3); ax.tick_params(top=True, right=True)

th = np.array([(2.0, 1.02), (2.5, 1.2), (2.6, 1.3), (2.7, 1.5), (2.8, 1.9), (2.85, 4.0)])
bx.errorbar(th[:, 0], th[:, 1], yerr=0.1, fmt="o", ms=6, mfc="white", mec="black", mew=0.8, ecolor="black",
            elinewidth=0.6, capsize=2)
bx.text(2.02, 2.45, "T&H 1992, $N=0$, Fig. 5\n(read by eye, ±0.1)", fontsize=11)
if ends:
    e = np.array(sorted(ends))
    st = np.abs(e[:, 5]) < 0.02          # steady: 1 R0 mean changed by < 0.02 K0 over the last R0
    bx.plot(e[st, 0], e[st, 1], color="#4C1F7A", lw=2.6)
    bx.vlines(e[:, 0], e[:, 2], e[:, 3], color="#4C1F7A", lw=1.0)
    if (~st).any():
        i0 = np.where(st)[0][-1]
        bx.plot(e[i0:, 0], e[i0:, 1], color="#4C1F7A", lw=1.6, ls="--")
        for row in e[~st]:
            bx.text(row[0] + 0.015, row[1], f" still falling\n ({row[5]:+.2f}/R$_0$ at $\\Delta a$={row[4]:.0f}R$_0$)",
                    color="#4C1F7A", fontsize=9, va="center")
    bx.text(2.22, 1.02, "this model (steady)", color="#4C1F7A", fontsize=12)
bx.set_xlabel(r"$\hat\sigma/\sigma_Y$"); bx.set_ylabel(r"$K/K_0$, last $1R_0$ of growth")
bx.set_xlim(1.9, 3.0); bx.set_ylim(0.9, 2.6); bx.tick_params(top=True, right=True)
for a_, l in ((ax, "(a)"), (bx, "(b)")):
    a_.text(-0.2, 1.0, l, transform=a_.transAxes, fontsize=16, va="top")
fig.tight_layout()
out = runs.parent / "figures"
for ext in ("png", "pdf"):
    fig.savefig(out / f"fig_TH_arc.{ext}", dpi=220)
np.savetxt(out / "fig_TH_arc_ends.csv", np.array(sorted(ends)) if ends else np.zeros((0, 6)), delimiter=",",
           header="shat_over_sY,K_mean_last_R0,K_min,K_max,da_end_over_R0,change_of_mean_over_last_R0", comments="")
print("saved", ends)
