"""C1 figure: R-curves with power-law hardening N = 0.1, sigma_Y/E = 0.003, nu = 0.3, element size = T&H's Delta0
(= 10 delta_c), outer radius 1000 R0, P2-P1, small strain, arc-length control; against Tvergaard & Hutchinson (1992)
Fig. 3 (finite strain), read by eye from the scanned figure (about +-0.15 in K/K0): hollow markers = reference,
lines = this model. Dashed line at 3.5: twice T&H's element size.
Usage: python figures/fig_TH_fig3_N01.py runs
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
col = {"3.0": "#1F7D53", "3.5": "#2166AB", "3.6": "#E9762B", "3.75": "#4C1F7A"}
TH = {  # read by eye from T&H 1992 Fig. 3
    "3.0": [(0.1, 1.3), (0.3, 1.42), (0.5, 1.45), (1, 1.47), (2, 1.47), (2.5, 1.47)],
    "3.5": [(0.25, 1.5), (0.5, 1.7), (1, 1.95), (2, 2.2), (3, 2.35), (4, 2.4), (5, 2.4)],
    "3.6": [(0.5, 1.75), (1, 2.1), (2, 2.6), (3, 2.9), (4, 3.05), (5, 3.1), (6, 3.1)],
    "3.75": [(0.5, 1.8), (1, 2.2), (2, 2.85), (3, 3.3), (4, 3.7), (5, 3.95), (6, 4.15)],
}
plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.0, "xtick.direction": "in",
                     "ytick.direction": "in", "mathtext.fontset": "cm", "font.family": "serif"})
fig, ax = plt.subplots(figsize=(16 / 2.54, 11.8 / 2.54))


def load(name):
    f = runs / name / "history.csv"
    if not f.exists():
        return None
    d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
    m = (d["mode"] == "arc") & (d["da_over_R0"] > 0)
    return d["da_over_R0"][m], d["K_over_K0"][m]


for s, c in col.items():
    p = np.array(TH[s])
    ax.plot(p[:, 0], p[:, 1], "o", ms=6, mfc="white", mec=c, mew=1.0)
    r = load(f"C1b_s{s}")
    if r is not None:
        ax.plot(r[0], r[1], color=c, lw=1.6)
        ax.text(r[0][-1], r[1][-1], rf"  ${s}$", color=c, fontsize=12, va="center")
r = load("C1m_s3.5_h0.218")
if r is not None:
    ax.plot(r[0], r[1], color=col["3.5"], lw=1.2, ls="--")
ax.axhline(1.0, color="#8C8C8C", lw=1.0)
ax.text(0.97, 0.30, r"$N=0.1$; lines: this model (small strain), dashed: $h=2\Delta_0$" "\n"
        r"hollow markers: T&H Fig. 3 (finite strain, by eye)", transform=ax.transAxes, fontsize=10, va="top", ha="right")
ax.set_xlabel(r"$\Delta a/R_0$"); ax.set_ylabel(r"$K_R/K_0$")
ax.set_xlim(0, 8); ax.set_ylim(0.8, 5.2); ax.tick_params(top=True, right=True)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(runs.parent / "figures" / f"fig_TH_fig3_N01.{ext}", dpi=220)
print("saved")
