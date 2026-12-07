# ParaView-ready simulations, set 2 (2026-12-07, fixed mesh) — supersedes ../simulations (set 1)

Set 1 used a mesh with a far-field corner defect (K about 1% high). Use these instead.
Common: SSY boundary layer, remote K on a 1000 R0 semicircle, trapezoidal cohesive law (Gamma0 fixed), finite-strain
J2, E/sigma_Y = 333, P2-P1 elements, h = Delta0, arc-length control. Units sigma_Y = 1, Gamma0 = 1; half model.

## A. Toughness amplification vs strength ratio (N = 0.1 hardening, no network)
| zip | sigma_hat/sigma_Y | Gamma_ss/Gamma0 |
|---|---|---|
| FSF_s2.25 | 2.25 | 1.10 |
| FS_s2.5 | 2.5 | 1.21 |
| FSF_s2.75 | 2.75 | 1.45 |
| MESHFIX_h0.127 | 3.0 | 1.91 (h/2 check: 1.84) |
Figure: fig_amplification.png.

## B. 8-chain network at sigma_hat/sigma_Y = 3.0 (N = 0.1)
| zip | n (lambda_L) | C_R/sigma_Y | Gamma_ss/Gamma0 |
|---|---|---|---|
| NETF_n4_C0.1 | 4 (2) | 0.1 | 1.86 (not resolved from no network) |
| NETF_n4_C0.3 | 4 (2) | 0.3 | 1.83 |
| NETF_n25_C0.3 | 25 (5) | 0.3 | 1.84 |

## C. Yield softening (10% drop over plastic strain 0.15, N = 0) at sigma_hat/sigma_Y = 2.75 — WITHDRAWN
Review 26_ (R9-1): N = 0 at s = 2.75 is not mesh-converged in small or finite strain, so these levels are not results.
Kept only to look at the localisation in ParaView.
| zip | network | outcome |
|---|---|---|
| SOFT2_none | none | K rises without bound (4.1 K0 at 0.6 R0, solver stops) |
| SOFT2_n4_C0.3 | n = 4, C_R = 0.3 | K about 2.4 K0, solver stops at 1.2 R0 |
| SOFT2_n25_C0.3 | n = 25, C_R = 0.3 | K peaks 2.6 K0, falls to 1.9 K0 at 7 R0 |
Not mesh-checked; the plastic-strain field shows element-scale localisation spots (worth a look in ParaView).

## How to open
Unzip; File > Open `<run>/paraview/fields.pvd`; or File > Load State > `views.pvsm` with "Search files under
specified directory" = that paraview folder. frames.csv maps frames to K/K0 and crack growth; history.csv has the R-curve.
Script route: `pvpython paraview/view_run.py <run>/paraview` (in the repo) renders the standard views.
The zips are not on GitHub (size); they are in the paper folder `simulations_v2/`. Each run can be regenerated with
`ssy/ssy_cohesive.py` using the arguments in its `info.json`.
