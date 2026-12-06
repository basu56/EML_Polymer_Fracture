"""Verification figure: R-curves K/K0 vs Δa/R0 from the FEniCSx SSY model,
for several σ̂/σY (perfect plasticity), against Tvergaard & Hutchinson (1992).
Style: Kutai's FIGURE_DESIGN.md (lines = models; one colour per case; labels on curves;
panel letters left of the axes; LaTeX-like math via mathtext)."""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
cases = [("2.0", "#8C8C8C", "-", 1.4), ("2.5", "#1F7D53", "--", 1.8),
         ("2.75", "#E9762B", ":", 2.1), ("2.9", "#4C1F7A", "-", 2.8)]
plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.0, "xtick.direction": "in",
                     "ytick.direction": "in", "mathtext.fontset": "cm", "font.family": "serif"})
fig, ax = plt.subplots(figsize=(14.5 / 2.54, 11.8 / 2.54))
ax.axhline(1.0, color="#8C8C8C", lw=1.0)
ax.text(0.03, 1.02, r"elastic bulk: $K = K_0$", color="#5A5A5A", fontsize=11, transform=ax.get_yaxis_transform())
for s, c, ls, lw in cases:
    f = runs / f"TH_s{s}" / "history.csv"
    if not f.exists():
        continue
    d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
    m = d["mode"] == "a"
    x, y = d["da_over_R0"][m], d["K_over_K0"][m]
    if x.size == 0:
        continue
    ax.plot(x, y, color=c, ls=ls, lw=lw)
    ax.text(x[-1], y[-1], rf"  $\hat\sigma/\sigma_Y = {s}$", color=c, fontsize=12, va="center")
ax.set_xlabel(r"$\Delta a / R_0$")
ax.set_ylabel(r"$K / K_0$")
ax.set_xlim(0, None); ax.set_ylim(0.9, None)
ax.tick_params(top=True, right=True)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(runs.parent / "figures" / f"fig_TH_verification.{ext}", dpi=220)
print("saved")
