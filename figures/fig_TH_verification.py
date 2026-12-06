"""Verification figure.
(a) R-curves K/K0 vs Δa/R0 from the FEniCSx SSY model (perfect plasticity), P2 vs Taylor-Hood P2-P1.
(b) K at the end of each run vs σ̂/σY, against Tvergaard & Hutchinson (1992) Fig. 5, N = 0,
    read by eye from the scanned figure (about ±0.1 in K/K0) — reference markers, not a digitised dataset.
Style: Kutai's FIGURE_DESIGN.md."""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
col = {"2.0": "#8C8C8C", "2.5": "#1F7D53", "2.6": "#2166AB", "2.75": "#E9762B", "2.9": "#4C1F7A"}
plt.rcParams.update({"font.size": 13, "axes.linewidth": 1.0, "xtick.direction": "in",
                     "ytick.direction": "in", "mathtext.fontset": "cm", "font.family": "serif"})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(29 / 2.54, 11.8 / 2.54))

def load(name):
    f = runs / name / "history.csv"
    if not f.exists():
        return None
    d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
    m = d["mode"] == "a"
    return d["da_over_R0"][m], d["K_over_K0"][m]

ends = {"P2": [], "mixed": []}
for s in ["2.0", "2.5", "2.6", "2.75", "2.9"]:
    for name, ls, lw, key in [(f"TH_s{s}", ":", 1.6, "P2"), (f"THM_s{s}", "-", 2.6, "mixed")]:
        r = load(name)
        if r is None or r[0].size == 0:
            continue
        x, y = r
        ax.plot(x, y, color=col[s], ls=ls, lw=lw)
        if x[-1] >= 0.25:  # only runs that grew at least 0.25 R0
            ends[key].append((float(s), y[-1]))
        if key == "mixed" or s in ("2.0", "2.5"):
            ax.text(x[-1], y[-1], rf"  ${s}$", color=col[s], fontsize=12, va="center")
ax.axhline(1.0, color="#8C8C8C", lw=1.0)
ax.text(0.05, 0.94, r"$\hat\sigma/\sigma_Y$ on curves; solid: P2–P1 mixed, dotted: P2", transform=ax.transAxes, fontsize=11)
ax.set_xlabel(r"$\Delta a / R_0$"); ax.set_ylabel(r"$K / K_0$")
ax.set_xlim(0, 4); ax.set_ylim(0.9, 2.0)
ax.tick_params(top=True, right=True)

th = np.array([(2.0, 1.02), (2.25, 1.07), (2.5, 1.2), (2.6, 1.3), (2.7, 1.48), (2.8, 1.9), (2.85, 2.8)])
bx.plot(th[:, 0], th[:, 1], color="black", lw=0.6, marker="o", ms=5, mfc="white", mec="black", mew=0.6)
bx.text(2.05, 2.75, "T&H 1992, $N=0$\n(read from Fig. 5)", fontsize=11)
for key, ls, lw, c in [("P2", ":", 1.6, "#E9762B"), ("mixed", "-", 2.6, "#4C1F7A")]:
    if ends[key]:
        e = np.array(sorted(ends[key]))
        bx.plot(e[:, 0], e[:, 1], color=c, ls=ls, lw=lw)
        bx.text(e[-1, 0] + 0.02, e[-1, 1], " P2–P1" if key == "mixed" else " P2", color=c, fontsize=12, va="center")
bx.set_xlabel(r"$\hat\sigma/\sigma_Y$"); bx.set_ylabel(r"$K/K_0$ at end of run")
bx.set_xlim(1.9, 3.1); bx.set_ylim(0.9, 3.0); bx.tick_params(top=True, right=True)
for a_, l in ((ax, "(a)"), (bx, "(b)")):
    a_.text(-0.2, 1.0, l, transform=a_.transAxes, fontsize=16, va="top")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(runs.parent / "figures" / f"fig_TH_verification.{ext}", dpi=220)
print("saved")
