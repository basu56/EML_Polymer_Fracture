"""First architecture map: 8-chain network (C_R = nu k T, lambda_L = sqrt n) in parallel with intersegmental J2
(N = 0.1), finite strain, sigma_hat/sigma_Y = 3.0, E/sigma_Y = 333, h = Delta0, R = 1000 R0.
(a) R-curves for the 2x2 map and the no-network control. (b) Steady-state toughness Gamma_ss/Gamma0 = (K_tail/K0)^2
(mean over the last 1 R0) for each case. sigma_hat and Gamma0 are held fixed (prescribed), so only the bulk network
changes. Usage: python figures/fig_network_map.py runs
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
cases = [("FS_s3.0", "no network", "#8C8C8C", "-"),
         ("NET_n25_C0.1", r"$n=25$, $C_R=0.1\sigma_Y$", "#2166AB", "-"),
         ("NET_n25_C0.3", r"$n=25$, $C_R=0.3\sigma_Y$", "#2166AB", "--"),
         ("NET_n4_C0.1", r"$n=4$, $C_R=0.1\sigma_Y$", "#E9762B", "-"),
         ("NET_n4_C0.3", r"$n=4$, $C_R=0.3\sigma_Y$", "#E9762B", "--")]
plt.rcParams.update({"font.size": 12, "axes.linewidth": 1.0, "xtick.direction": "in",
                     "ytick.direction": "in", "mathtext.fontset": "cm", "font.family": "serif"})
fig, (ax, bx) = plt.subplots(1, 2, figsize=(29 / 2.54, 11 / 2.54))
tails = []
for name, lab, c, ls in cases:
    f = runs / name / "history.csv"
    if not f.exists():
        continue
    d = np.genfromtxt(f, delimiter=",", names=True, dtype=None, encoding=None)
    m = (d["mode"] == "arc") & (d["da_over_R0"] > 0)
    x, y = d["da_over_R0"][m], d["K_over_K0"][m]
    ax.plot(x, y, color=c, ls=ls, lw=1.4, label=lab)
    w = x >= x[-1] - 1.0
    tails.append((lab, y[w].mean() ** 2, c, ls))
ax.axhline(1.0, color="#8C8C8C", lw=1.0)
ax.set_xlabel(r"$\Delta a/R_0$"); ax.set_ylabel(r"$K/K_0$"); ax.set_xlim(0, 8); ax.set_ylim(0.9, 1.8)
ax.legend(frameon=False, fontsize=10, loc="lower left"); ax.tick_params(top=True, right=True)
for i, (lab, g, c, ls) in enumerate(tails):
    bx.barh(i, g, color="white" if ls == "--" else c, edgecolor=c, hatch="//" if ls == "--" else None, lw=1.2)
    bx.text(g + 0.02, i, f"{g:.2f}", va="center", fontsize=11)
bx.set_yticks(range(len(tails))); bx.set_yticklabels([t[0] for t in tails]); bx.invert_yaxis()
bx.axvline(1.0, color="#8C8C8C", lw=1.0)
bx.set_xlabel(r"$\Gamma_{ss}/\Gamma_0$ (last $1R_0$)"); bx.set_xlim(0, 2.3)
for a_, l in ((ax, "(a)"), (bx, "(b)")):
    a_.text(-0.15 if a_ is ax else -0.42, 1.06, l, transform=a_.transAxes, fontsize=15, va="top")
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(runs.parent / "figures" / f"fig_network_map.{ext}", dpi=220)
print([(t[0], round(t[1], 3)) for t in tails])
