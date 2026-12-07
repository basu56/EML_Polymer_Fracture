"""Structure -> toughness sensitivity through the FE amplification curve A(s) = Gamma_ss/Gamma0, s = sigma_hat/sigma_Y.

Labelled chain (see paper folder 21_Structure_to_Toughness_and_Impact_Map.md):
  Gamma0     ∝ (1 - phi_d) nu^(-1/2)          Lake-Thomas with dense packing nu n v = 1      [L + C]
  sigma_hat  ∝ (1 - phi_d)^(2/3) nu^(2/3)     strand areal density x bond force            [H]
  sigma_Y    ∝ nu^beta_Y                      beta_Y unknown (class d): swept               [H]
  Gamma_ss   = Gamma0 A(s)                    A from FE (N = 0.1, finite strain, E/sY = 333)  [model]
Local elasticity at s_ref:
  dln Gss / dln nu = -1/2 + g (2/3 - beta_Y),   g = dln A / dln s (FE)
Usage: python analysis/molecular_map.py runs  (reads the FE runs listed in CASES)
"""
import sys, json
from pathlib import Path
import numpy as np

runs = Path(sys.argv[1] if len(sys.argv) > 1 else "runs")
CASES = {2.25: "FSF_s2.25", 2.5: "FS_s2.5", 2.75: "FSF_s2.75", 3.0: "MESHFIX_h0.127"}


def tail(name):
    d = np.genfromtxt(runs / name / "history.csv", delimiter=",", names=True, dtype=None, encoding=None)
    m = (d["mode"] == "arc") & (d["da_over_R0"] > 0)
    x, y = d["da_over_R0"][m], d["K_over_K0"][m]
    w = x >= x[-1] - 1.0
    w2 = (x >= x[-1] - 2.0) & ~w
    # Delta-a-weighted <K^2> over the last 1 R0 (review file 28 M-finding: step means are biased by uneven arc steps)
    xw, yw = x[w], y[w]
    A_w = float(np.trapezoid(yw**2, xw) / (xw[-1] - xw[0]))
    return dict(da_end=float(x[-1]), A=A_w, A_stepmean=float(y[w].mean() ** 2), drift=float(y[w].mean() - y[w2].mean()),
                peak=float(y[x <= 2].max()), tailK=float(y[w].mean()))


pts = {s: tail(n) for s, n in CASES.items() if (runs / n / "history.csv").exists()}
for s, t in pts.items():
    print(f"s={s}: A={t['A']:.3f} K_tail={t['tailK']:.3f} peak={t['peak']:.3f} drift/R0={t['drift']:+.3f} da_end={t['da_end']:.2f}")
ss = np.array(sorted(pts)); lnA = np.log([pts[s]["A"] for s in ss]); lns = np.log(ss)
g_seg = np.diff(lnA) / np.diff(lns)
for (a, b), g in zip(zip(ss[:-1], ss[1:]), g_seg):
    print(f"g = dlnA/dlns on [{a}, {b}] = {g:.2f}")
g_mid = float(np.polyfit(lns, lnA, 1)[0]) if len(ss) > 1 else np.nan
print(f"g (log-linear fit over all points) = {g_mid:.2f}")
for g in list(g_seg) + [g_mid]:
    print(f"  g={g:.2f}: dlnGss/dlnnu = -0.5 + g(2/3 - beta_Y); neutral beta_Y* = {2/3 - 0.5/g:.2f}; "
          f"at beta_Y = 0: {-0.5 + g*2/3:+.2f}; beta_Y = 1: {-0.5 - g/3:+.2f}")
json.dump(dict(points={str(k): v for k, v in pts.items()}, g_segments=list(map(float, g_seg)), g_fit=g_mid),
          open(runs.parent / "analysis" / "molecular_map.json", "w"), indent=1)
