"""Toughness amplification by crack-tip plasticity, N = 0.1, finite strain, E/sigma_Y = 333, h = Delta0, R = 1000 R0,
non-softening J2 (T&H power law), no network. (a) R-curves K/K0 vs crack growth for s = sigma_hat/sigma_Y = 2.25-3.0.
(b) Gamma_ss/Gamma0 = (K_tail/K0)^2 vs s, with the secant gain g = dlnA/dlns on each interval.
Usage: python figures/fig_amplification.py runs
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
cases = [(2.25, "FSF_s2.25"), (2.5, "FS_s2.5"), (2.75, "FSF_s2.75"), (3.0, "MESHFIX_h0.127")]
cols = ["#9ECAE1", "#4292C6", "#2171B5", "#08306B"]
plt.rcParams.update({"font.size": 12, "xtick.direction": "in", "ytick.direction": "in",
                     "mathtext.fontset": "cm", "font.family": "serif"})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(26 / 2.54, 10.5 / 2.54))
S, A = [], []
for (s, name), c in zip(cases, cols):
    d = np.genfromtxt(runs / name / "history.csv", delimiter=",", names=True, dtype=None, encoding=None)
    m = (d["mode"] == "arc") & (d["da_over_R0"] > 0)
    x, y = d["da_over_R0"][m], d["K_over_K0"][m]
    ax.plot(x, y, color=c, lw=1.3)
    ax.text(7.3, y[x >= x[-1] - 1].mean(), rf"${s:g}$", color=c, va="center", fontsize=11)
    S.append(s); A.append(y[x >= x[-1] - 1].mean() ** 2)
ax.text(7.3, 1.75, r"$\hat\sigma/\sigma_Y$", fontsize=11)
ax.axhline(1.0, color="#8C8C8C", lw=0.8)
ax.set_xlim(0, 8.4); ax.set_ylim(0.9, 1.8); ax.set_xlabel(r"$\Delta a/R_0$"); ax.set_ylabel(r"$K/K_0$")
bx.plot(S, A, "o", mfc="white", mec="black", ms=7, zorder=3)
bx.plot(S, A, "-", color="#08306B", lw=1.2)
for i in range(len(S) - 1):
    g = np.log(A[i + 1] / A[i]) / np.log(S[i + 1] / S[i])
    bx.text(np.sqrt(S[i] * S[i + 1]), np.sqrt(A[i] * A[i + 1]) * 0.94, f"$g={g:.1f}$", fontsize=10, ha="left")
bx.set_xscale("log"); bx.set_yscale("log")
bx.set_xticks(S); bx.set_xticklabels([f"{s:g}" for s in S]); bx.minorticks_off()
bx.set_yticks([1.0, 1.25, 1.5, 2.0]); bx.set_yticklabels(["1.0", "1.25", "1.5", "2.0"])
bx.set_xlabel(r"$\hat\sigma/\sigma_Y$"); bx.set_ylabel(r"$\Gamma_{ss}/\Gamma_0$"); bx.set_ylim(0.95, 2.1)
for a_, l in ((ax, "(a)"), (bx, "(b)")):
    a_.text(-0.16, 1.04, l, transform=a_.transAxes, fontsize=15)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(runs.parent / "figures" / f"fig_amplification.{ext}", dpi=220)
print(list(zip(S, np.round(A, 3))))
