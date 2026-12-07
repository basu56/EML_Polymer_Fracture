# Verification record (FEniCSx SSY cohesive model)

Status 2026-12-06 22:05 UTC. **Check 1 passes. Check 2 is qualitative only and has open issues.**

Setup: E/σ_Y = 300, ν = 0.3, perfect plasticity (H = 0), trapezoidal law λ1 = 0.15, λ2 = 0.5,
R = 100 R0, P2 triangles, 3-point quadrature, h = 0.04 R0 in the growth band (0.02 R0 for the mesh check).

## Check 1 — elastic bulk (exact answer K = K0 at initiation and in steady state)
- K control: the crack runs (no equilibrium) at K/K0 = 1.004 (h = 0.05 R0).
- Local-opening control: K/K0 = 1.005 at initiation, 1.013 after Δa = 0.8 R0 (h = 0.04 R0).
- Result: **pass** (≤ 1.3%). The slow drift is consistent with finite R/Δa and mesh coarsening; not yet separated.

## Check 2 — Tvergaard & Hutchinson (1992), J2, N = 0 (paper now read, 2026-12-06 23:45)

Their setup (verified in the PDF): σ_Y/E = 0.003 (E/σ_Y = 333; ours 300, which they show matters little), ν = 0.3,
δ1/δc = 0.15, δ2/δc = 0.5 (same as ours), finite-strain J2, crossed-triangle quads, element size Δ0 = 10 δc
(R0/Δ0 ≈ 9; ours R0/h = 25), outer radius 2000–9000 Δ0, crack-tip node opening controlled (as ours).
R0 = EΓ0/[3π(1−ν²)σ_Y²] (their Eq. 1.9; same as ours).

Reference values for N = 0, read by eye from their Fig. 5 (±0.1 in K/K0): K_ss/K0 ≈ 1.02 (σ̂/σ_Y = 2.0), 1.2 (2.5),
1.3 (2.6), 1.5 (2.7), 1.9 (2.8), ≈ 3–5 (2.85), vertical just below 2.9 in the plot (2.97 in the text).
Their Fig. 3 (N = 0.1) shows R-curves starting at K = K0 and, for σ̂/σ_Y = 3.0, levelling off within ≈ 0.3 R0, so
an early plateau is expected for moderate σ̂/σ_Y; it is not an error.

| σ̂/σ_Y | first separation K/K0 (P2 / P2–P1) | K/K0 at end, P2 | K/K0 at end, P2–P1 | T&H K_ss/K0 |
|---|---|---|---|---|
| 2.0 | 1.02 / running | 1.056 (Δa 3.8 R0) | running | ≈ 1.02 |
| 2.5 | 1.09 / 1.10 | 1.34 (0.64 R0) | running | ≈ 1.2 |
| 2.75 | 1.09 / 1.11 | 1.39 (0.68 R0) | 1.72 (0.32 R0, still rising) | ≈ 1.6 |
| 2.9 | 1.11 / 1.11 | 1.56 (0.56 R0) | 1.75 (0.52 R0, still rising) | very large (near asymptote) |

Reading:
1. **Locking matters.** Plain P2 under-predicts amplification near the asymptote (1.39 vs ≈ 1.6 at 2.75); the
   locking-free P2–P1 run gives a larger value at 2.75 (1.72 at Δa = 0.32 R0, still rising). This is **not** a
   comparison with T&H: the run is not converged in increment or mesh and has not reached steady state (physics
   review 2026-12-07, FAIL). Use P2–P1 (`--mixed`) from now on.
2. **Initiation is ~10% high in both formulations** (T&H: K0). Unexplained. Candidates: (i) T&H is finite strain, ours
   small strain (blunting changes near-tip constraint); (ii) the initiation step jumps the tip opening from λ = 0.5 to 1
   in one controlled step; (iii) a J-integral check on near and far contours at initiation would separate a
   bookkeeping error from real pre-initiation dissipation. To do.
3. **Runs stall at Δa ≈ 0.3–0.7 R0** for σ̂/σ_Y ≥ 2.5, before steady state near the asymptote. Needs a better
   path-following scheme (e.g. arc length on the tip-node opening, as T&H's Rayleigh–Ritz control).
4. P2 at 2.0–2.5 sits *above* T&H by 0.03–0.14; the P2–P1 runs at 2.0, 2.5, 2.6 (running) will show whether that
   is also locking.

Status: **FAILED physics review (2026-12-07, `reviews/2026-12-07_TH1992_SSY_review.md`)**. No agreement with T&H
is claimed. The numbers in the table above are unconverged (initiation drifts with substep size and mesh; R-curves
up to 40% low at coarse increments; h = 0.02 differs by ≈ 60%), and earlier versions of the solver could accept an
unconverged root. They are kept only as a record. Revision against items R1–R8 is in Check 3 below.

Figure: `figures/fig_TH_verification.png` — (a) R-curves; (b) K at end of run vs T&H Fig. 5 (N = 0), runs with
Δa ≥ 0.25 R0 only.


## Check 3 — Revision after the physics review (in progress, branch `dev/th-verification`)

Changes to `ssy/ssy_cohesive.py`:
- R3: ring J-integral (reviewer's implementation) in every run; written to `J.json` at end of phase A and at
  initiation, with J_far/G and (J + φ)/Γ0 per ring.
- R5: the opening-controlled root-finder no longer accepts a state whose residual exceeds `rtol`; it returns
  failure, the caller halves the opening increment, and every rejection is logged in `unconverged.json`.
- R4: `--deformation` freezes the plastic history at zero, turning the same radial return into a nonlinear-elastic
  J2 solid. For such a solid J is path-independent and initiation must occur at K = K0 (within discretization).
- `--nsub0` sets the opening increment from the first node (R1).
- `pmax` now reports the trial equivalent plastic strain, so it is also meaningful in deformation mode (R7).

- Power-law hardening `--N` (T&H 1992 uniaxial law), radial return by 12 unrolled Newton steps in
  w = (s/σ_Y)^(1/N); `tests/test_powerlaw_return.py` checks it against brentq (max relative error 5e-13).
- `--smooth_eps`: rounds the two corners of the trapezoid law (smooth min, width ε); δc rescaled so Γ0 = 1 exactly.
- ParaView output (`paraview/README.md`).

### 3a. Initiation: deformation-theory control (R4) and mesh study (R2), σ̂/σ_Y = 2.75, N = 0, P2–P1, 16 opening substeps

| h/R0 | K_init/K0, deformation theory | K_init/K0, flow theory |
|---|---|---|
| 0.08 | 1.020 | 1.156 |
| 0.04 | 1.023 | 1.181 |
| 0.02 | not reached (bracketed near 1.01; root rejected at λ_tip = 0.94) | 1.209 |

Ring J at initiation, h/R0 = 0.04: deformation theory gives (J + φ(r1))/Γ0 = 1.038 ± 0.001 on all seven rings
(0.2–40 R0), i.e. J is path-independent and the energy bookkeeping is right; the 2–4% excess over Γ0 is
discretization of the cohesive zone. Flow theory gives (J + φ)/Γ0 = 1.33 (0.2–0.4 R0) rising to 1.45 (20–40 R0):
the excess is plastic dissipation, inside 0.2 R0 as well as farther out.

Reading [model result]: the deformation-theory control reproduces T&H's initiation at K0 within ≈ 2%. The
flow-theory offset is therefore physical in the model (non-proportional loading of the incremental J2 solid
dissipates energy before the tip separates), not a bookkeeping error. It is **not mesh-converged**: it grows by
≈ 0.025–0.028 K0 per halving of h, consistent with T&H's own remark that their results are mesh sensitive.
Decision (Kutai, 2026-12-07): treat the offset as physical, keep K0 as the reference, report the mesh trend, and add
the N = 0.1 case to test whether hardening makes initiation mesh-converged.

### 3b. Initiation with hardening N = 0.1 (Kutai's decision), σ̂/σ_Y = 2.75, flow theory

| h/R0 | 0.08 | 0.04 | 0.02 |
|---|---|---|---|
| K_init/K0 | 1.146 | 1.162 | 1.170 |

Increments 0.016 then 0.008: converging at first order; Richardson estimate ≈ 1.178 K0. With N = 0 the increments
are 0.025 then 0.028 (not converging). [model result] Hardening regularizes the initiation value; the perfectly
plastic offset grows without bound under refinement in this model.

### 3c. Stall diagnosis and fix (R5)
At the stalls of single-node opening control, Newton converged in 2 iterations from the last converged state at
+1e-4 K0 but failed just beyond, and warm restarts did not help, so the stall is a loss of the solution branch,
not a poor predictor. Ligament profiles at the stall (`data/verification/rev1/THmesh_s2.75/stall_01_ligament.csv`)
show nodes ahead of the controlled node opening faster than nodes behind them (λ = 0.43 at 0.33 R0 vs 0.43 at
0.27 R0 while the controlled node at 0.22 R0 is held at 0.81): the path folds in the controlled variable.
Fix: `--control arc`. K becomes an unknown and the prescribed quantity is the summed opening of the
unseparated ligament nodes within `arc_window` R0 ahead of the tip (bordered Newton, two solves with one
factorization per iteration). Rounding the trapezoid corners (`--smooth_eps`) alone moved but did not remove the stall;
the arc runs below use the exact trapezoid.

### 3d. Outer-boundary bias (found during this revision)
With the K field applied about the original tip on R = 100 R0, an elastic run (`ARC8_el_R100`) drifts from
K/K0 = 1.016 to 1.081 over Δa = 7 R0, i.e. ≈ Δa/R. With R = 1000 R0 the drift is 0.0005 per R0 (σ̂/σ_Y = 2.0:
1.016–1.020 over 7 R0). All growth results below use R = 1000 R0; earlier R = 100 R0 R-curves are biased high by
≈ Δa/R.

### 3e. Increment and mesh convergence of growth (R1, R2), σ̂/σ_Y = 2.5, R = 100 R0 (bias identical across runs)
- Arc step cap 0.5 vs 0.25 (in δc/2 of summed opening): K differs by ≤ 0.013 K0 (≤ 1%) for Δa < 1.5 R0 and
  ≤ 0.005 K0 afterwards.
- Mesh h = 0.11 R0 vs 0.04 R0: R-curve means per R0 of growth 1.337/1.332, 1.317/1.329, 1.280/1.282,
  1.256/1.247 (≤ 0.012 K0). Growth resistance is mesh-insensitive at this σ̂/σ_Y even though initiation is not.
- Not yet done: three-mesh growth study at σ̂/σ_Y ≥ 2.75 (h = 0.04 costs ≈ 1 h per 3 R0 here).

### 3f. Benchmark against T&H 1992 Fig. 5 (R6), N = 0, h = 0.11 R0 (≈ T&H's element size), R = 1000 R0

Protocol: compare the mean K over the last 1 R0 of growth with values read by eye from T&H Fig. 5 (±0.1 K0);
call a run steady when that mean changed by less than 0.02 K0 over the preceding R0. Normalization: K0.

| σ̂/σ_Y | Δa reached / R0 | K/K0, tail value (last 1 R0) | steady? | T&H Fig. 5 (by eye) |
|---|---|---|---|---|
| 2.0 | 7.2 | 1.019 | yes | ≈ 1.02 |
| 2.5 | 7.3 | 1.184 | yes | ≈ 1.2 |
| 2.6 | 7.2 | 1.265 | yes | ≈ 1.3 |
| 2.75 | 10.8 | 1.42 (falling 0.04 per R0) | no | ≈ 1.6–1.7 |
| 2.85 | 10.2 | 2.36 (falling 0.08 per R0) | no | ≈ 3–5 |

Figure: `figures/fig_TH_arc.png`. Reading [model result]: in the flat part of the curve (2.0–2.6) the steady
values fall within the reading uncertainty of T&H Fig. 5. Near the asymptote no steady state is reached by
10 R0: K overshoots after initiation (2.2 K0 at 2.75, 3.3 K0 at 2.85) and then decays, so the end values depend on
how far the crack is grown. T&H show monotonically rising R-curves (Fig. 3, N = 0.1); the overshoot is a
difference from their results that is not explained here. Candidates: small vs finite strain (R7 below), the
plastic wake needing many plastic-zone lengths (R_p ∝ K², ≈ 4–9 R0 at these K) to develop, and the arc-control
start from a stationary crack loaded to λ_tip = 0.5.

### 3g. Strain level (R7)
Maximum equivalent plastic strain at h = 0.11 R0: 0.05 (2.5), 0.09 (2.6), 0.18 (2.75), 0.24 (2.85); at h = 0.04 R0
and 2.75 it reaches 0.55. Small-strain theory is acceptable in the flat region and not near the asymptote, where
T&H's finite-strain solution is the reference. Finite strain is not implemented; this bounds the benchmark to
σ̂/σ_Y ≤ 2.6.

Results are added here only after they converge; see the review folder for the re-review request.

## Re-review status (2026-12-07, `reviews/2026-12-07_TH1992_SSY_rev1_review.md`): PASS WITH CAVEATS

Cleared: the N = 0 benchmark at σ̂/σ_Y ≤ 2.6, compared as **tail values** (mean K over the last 1 R0 of growth).
Caveats recorded by the reviewer:
1. **R-curve overshoot also at 2.5 and 2.6**: peak 1.37 K0 at Δa ≈ 0.44 R0 falling to 1.16–1.18 (2.5); peak ≈ 1.6
   falling to 1.27 (2.6). T&H's curves rise monotonically. Under rising K the toughness an experiment sees is the
   peak, so agreement of the tail with Fig. 5 may be coincidental.
2. **Energy ledger not closed**: plastic dissipation accounts for ≈ 80% of G − Γ0 at Δa = 4–5 R0 (2 dD_p/da = 0.34
   vs 0.43); 0.09 Γ0 unattributed (reviewer's `reviews/tools/ssy_rev1_dissipation.py`).
3. **N = 0 initiation convergence undecided**: mesh-layout differences alone change K_init by ≈ 1%.

Not cleared: the architecture sweep. Conditions: C1 reproduce T&H Fig. 3 (N = 0.1, σ̂/σ_Y = 2.5–3.75) and report
whether the overshoot appears; C2 energy ledger closing to 2%; C3 define and justify the toughness the sweep
extracts (peak vs tail). Recommended: C4 deformation-theory arc run to λ = 1 with N = 0.1; C5 one growth mesh check
at 2.75; C6 label T&H comparisons as tail values (done above). No model number is a result until C1–C3 pass.

## Check 4 — Conditions C1–C3 of the re-review (branch `dev/th-verification`)

### C1. T&H Fig. 3 (N = 0.1, σ_Y/E = 0.003, ν = 0.3), element size h = Δ0 = 10 δc as in T&H, R = 1000 R0
T&H's mesh (their §2): square elements Δ0 of four CST triangles, δc = 0.1 Δ0, R0/Δ0 = 9.18 at σ̂/σ_Y = 3.5;
they report that doubling Δ0 lowers K_ss "noticeably" and halving it raises K_ss "slightly". Here h/R0 = 0.127,
0.109, 0.106, 0.102 for σ̂/σ_Y = 3.0, 3.5, 3.6, 3.75 (P2–P1 triangles of size h). Figure `figures/fig_TH_fig3_N01.png`
(T&H values read by eye, ±0.15).

| σ̂/σ_Y | first separation | K/K0 at Δa = 1 R0 | 2 R0 | end (Δa) | T&H Fig. 3 at 1 / 2 R0 / plateau |
|---|---|---|---|---|---|
| 3.0 | 1.42 | 1.56 (peak 1.57 at 0.5–1 R0) | 1.51 | 1.38 (7.2) | 1.47 / 1.47 / 1.47 |
| 3.5 | 1.56 | 2.79 | 2.87 | 2.87 (4.3, flat 2–4 R0) | 1.95 / 2.2 / 2.4 |
| 3.6 | 1.6 | 3.25 | 3.44 | (run stopped at 2.1) | 2.1 / 2.6 / 3.1 |
| 3.75 | 1.6 | 3.97 | 4.45 | 4.7 (2.8, rising) | 2.2 / 2.85 / ≥ 4.15 |

Mesh at 3.5: h = 2Δ0 gives 2.47 / 2.61 at 1 / 2 R0 (8% lower); h = Δ0/2 agrees with h = Δ0 to 0.6 R0.
Maximum plastic strain 0.04 (3.0), 0.10 (3.5), 0.13 (3.75).

Reading [verification result]: at σ̂/σ_Y = 3.0 the model agrees with Fig. 3 within ≈ 0.1 K0 up to Δa ≈ 2.5 R0 (T&H's
last point) but then decays to 1.38 by 7 R0 (overshoot ≈ 0.19 K0, weaker than with N = 0). At 3.5–3.75 the model is
**30–60% above Fig. 3** at Δa = 1–2 R0 and rises much faster. Mesh coarsening explains ≈ 8%, not the gap. Already at
first separation the model sits at 1.4–1.6 K0 against T&H's curves starting near 1.0–1.1, i.e. the
pre-initiation plastic dissipation found in Check 3a is larger here. The overshoot (C1 question): present at 3.0,
absent at 3.5–3.75 within the computed range (monotone rise, as T&H). **C1 is not met for σ̂/σ_Y ≥ 3.5.** Leading
candidate [hypothesis]: T&H solve finite-strain J2 and apply true stress in the traction law (their §2); near-tip
blunting changes the pre-initiation stress state, which in the small-strain model is where the extra toughness
appears. Not tested here (no finite-strain implementation).

### C2. Energy ledger (σ̂/σ_Y = 2.5, N = 0, h = 0.11 R0, R = 1000 R0)
Every accepted state records W_ext (boundary reactions, trapezoidal), ∫W dx (stress work = U_el + D_p), U_el and the
cohesive work C (half model). Global closure |W_ext − ∫W dx − C| ≤ 0.37 against W_ext ≈ 1.5e3 and dissipation
≈ 160 (0.2% of dissipated energy). Locked wake energy from elastic–plastic unloading to K = 0 at Δa = 2–6 R0
(`unload.json`; reverse plasticity during unloading ≤ 0.01). Rates per unit crack advance, full body, units Γ0:

| Δa window | G = (K/K0)² | Γ0 + cohesive excess | 2 dD_p/da | 2 dU_locked/da | sum | residual |
|---|---|---|---|---|---|---|
| 4–5 R0 | 1.425 | 1.015 | 0.328 | 0.055 | 1.398 | 0.027 (1.9%) |
| 5–6 R0 | 1.405 | 0.990 | 0.314 | 0.055 | 1.359 | 0.046 (3.3%) |

The reviewer's unattributed 0.09 Γ0 is mostly locked elastic energy in the wake (0.055 Γ0). The rest is (i) J_far/G
= 0.99 at this mesh (0.014) and (ii) K still falling (≈ −0.02 K0 per R0), so the far-field energy flux is not the
steady-state flux; the larger residual in the later window comes with the larger relative K change. With the
global ledger closing to 0.2%, the rate ledger closes to 2% at 4–5 R0 and 3.3% at 5–6 R0. [verification result]

### C3. Toughness quantity for the sweep (proposal; class-B choice, alternatives below)
- **Primary: steady-state propagation toughness Γ_ss = (K_tail/K0)² Γ0**, K_tail = mean K over the last 1 R0
  once that mean changes by < 0.02 K0 per R0. Physical justification: in a DCB (the quasi-static target) the crack
  grows by millimetres while R0 = EΓ0/[3π(1 − ν²)σ_Y²] is ≈ 5–10 μm for a glassy epoxy (E ≈ 3 GPa, σ_Y ≈ 70 MPa,
  Γ0 ≈ 100 J/m²), so the measured plateau G_c is the steady-state value (Δa ≫ R0); the peak is passed within
  ≈ 1 R0 and is not resolved by a DCB.
- **Secondary, always reported: K_peak** (maximum within 2 R0) and the overshoot ratio K_peak/K_tail. Under load
  (K) control growth becomes unstable at the peak when dR/da < 0 beyond it (stability, Anderson §2.4–2.5); this is
  the quantity relevant to initiation-controlled failure, and it carries the mesh-dependent pre-initiation
  dissipation (Checks 3a, 3b), so it needs N > 0 to be mesh-converged.
- Alternatives considered: K_peak as primary (cheap, reached early, but overshoot is absent in T&H and mesh/strain
  dependent); K at fixed Δa = 5 R0 (simple but not a material property while K is still changing).
- Consequences: the sweep must run each case to steady state (≈ 3–7 R0 here; longer near the asymptote), use
  N ≥ 0.05, and stay where small strain holds; given C1, the sweep window is σ̂/σ_Y ≤ 3.0 until finite strain exists.

### Corrections after review rev2 (PASS WITH CAVEATS: exploratory sweep cleared for N = 0.1, σ̂/σ_Y ≤ 3.0)
- R2-1: the "first separation" column in C1 was the second ligament node. The tip node separates at K ≈ 1.12–1.13 K0
  (reviewer's node-control runs at 3.5: 1.115/1.117/1.117, 1.163 at h/2), in line with T&H's start near 1.1. The
  "larger pre-initiation dissipation" reading is withdrawn: the gap to Fig. 3 opens in the first 0.1–0.3 R0 of growth.
- R2-2: reviewer's Fig. 3 readings at 1 / 2 R0: 3.6 ≈ 2.2 / 2.75, 3.75 ≈ 2.5 / 3.2 (mine were ≈ 0.3 low at 3.75).

### R2-4 discriminating test: finite strain (σ̂/σ_Y = 3.5, N = 0.1, h = Δ0, R = 1000 R0)
`--finite`: J2 with multiplicative split (Simo 1988; isochoric elastic left Cauchy–Green tensor as history, Kirchhoff
stress τ = J p I + μ dev b̄e, P2–P1 with p = κ(J − 1/J)/2), same power-law return with μ → μ̄. Elastic check: K_init
1.004 K0, J path-independent outside the process zone (as in small strain).

| model | K/K0 at Δa = 0.5 / 1 / 2 / 3 R0 |
|---|---|
| small strain | 2.57 / 2.76 / 2.87 / 2.88 |
| finite strain, nominal traction | 2.80 / 3.13 / 3.37 / 3.47 |
| finite strain, true-stress traction (T&H) | 2.78 / 3.10 / 3.31 / – |
| T&H Fig. 3 (reviewer's reading) | – / ≈ 1.9 / ≈ 2.2 / ≈ 2.35 |

At 3.0: small 1.58 / 1.52 / 1.46 at 1 / 2 / 3 R0; finite 1.60 / 1.55 / 1.48. Reading [verification result]: finite strain
raises K and moves the model further from Fig. 3 above 3.0. The finite-strain hypothesis for the gap is refuted.
The reviewer's alternative (T&H's coarse CST crossed-triangle elements under-resolve early growth) is untested.

## Check 5 — 8-chain network, homogeneous finite-strain tests, mesh defect, amplification curve (2026-12-07)

### 5a. Homogeneous tests (R2-4 requirement) — `tests/test_finite_homogeneous.py`, all pass
(1) plane-strain isochoric stretch to log strain 0.54: Mises Cauchy stress vs T&H Eq. 1.6 flow stress, error 3e-13;
kinematics p = ε_e − σ_e/3μ, 3e-5. (2) 90° rigid rotation at λ = 1.3: stress rotates objectively, 7e-13.
(3) 8-chain network stress vs analytic Arruda–Boyce (Padé), 5e-13.

### 5b. Mesh defect found and fixed [verification]
Runs with h = 0.127 and 0.139 R0 (R = 1000 R0) stored 77% of the elastic energy in two far-field cells at the
crack-face/outer-arc corner (−R, 0): W_ext at K = 0.05 K0 was 210 vs the analytic half-model K-field value 22.56, and
U_el ≠ W_st. Meshes with h = 0.109 and 0.153 were unaffected (22.53). Fix (af3ece0): mesh size capped at R/60 + 0.5 d
along the outer arc and its corners. Fixed mesh: 22.534 (0.1% from analytic), U_el = W_st. Effect on results: K too
high by 0.6–1.4% at all crack lengths (Γ by 1.3–2.8%), the same in every affected run (FS_s3.0 vs MESHFIX_h0.127:
−0.28 / −1.40 / −1.11 / −0.64 / −0.81 / −0.69% in successive 1 R0 windows). The ledger closure W_ext = W_st + Coh was
unaffected (both sides contain the spurious energy); the U_el / D_p split of affected runs is invalid.
Affected and superseded: FS_s3.0, NET_* (2×2), FS_s2.75 (h 0.139). Not affected: FS_s2.5, FS_s3.5, C1/C2 small-strain
runs (energy checked at the first step).

### 5c. Network map (σ̂/σ_Y = 3.0, N = 0.1, finite, E/σ_Y = 333, h = 0.127, defect mesh) [model result]
Γss/Γ0 (last 1 R0, drift ≤ 0.016 K0/R0 at 7.2 R0): none 1.907; n25/C0.1 1.880; n25/C0.3 1.858; n4/C0.1 1.881;
n4/C0.3 1.844. Peak / overshoot: 1.63/1.18, 1.62/1.18, 1.59/1.17, 1.63/1.19, 1.58/1.17. Ledger closes to < 1e-5.
Differences are common-mode with respect to the mesh defect; fixed-mesh rerun of n4/C0.3 pending.
Fixed-mesh no-network: 1.899 at 6.33 R0 (run ended by a container restart, drift −0.02 K0/R0).

### 5d. Amplification curve A(s) = Γss/Γ0 (N = 0.1, finite, h = Δ0) [model result]
s = 2.5: 1.206 (h = 0.153, steady: tail change 0.000 K0 over the last 2 R0, peak 1.146). s = 3.0: 1.899 (fixed mesh).
s = 2.25, 2.75 and the h/2 check at 3.0 (h = 0.0635) running.

### 5e. Open
E/σ_Y = 40 with --finite stalls after initiation (arc step does not converge); small strain runs. Unresolved.

### 5f. Revisions after the Check 5 review (R5-1 to R5-5; report reviews/2026-12-07_Check5_network_map_review.md)
- R5-3 amplification curve on fixed meshes (h = Δ0), all run 6.3–7.2 R0 to steady state:
  A = Γss/Γ0 = 1.096 / 1.206 / 1.447 / 1.907 at s = 2.25 / 2.5 / 2.75 / 3.0; secant g = 0.91 / 1.91 / 3.17.
  h/2 check at s = 3.0 (h = 0.0635, to 3.3 R0 so far): windowed K −0.36 / +0.30 / −1.51 / −1.53% vs h = Δ0;
  peak 1.622 vs 1.611. Figure figures/fig_amplification.png.
- R5-4 fixed-mesh network map (windowed K vs no network, 1 R0 windows from 0 to 7 R0):
  n4/C0.1: −0.81 +0.61 +0.15 −0.60 −0.50 −0.09 −1.01% (not resolved); n4/C0.3: −2.63 −1.20 −1.63 −2.02 −1.73 −1.65
  −1.57% (resolved, Γss 1.834 vs 1.907). n25/C0.3 rerun in progress; n25/C0.1 not rerun (unresolved on old mesh).
- R5-2, R5-1: interpretation rewritten in paper-folder file 21 v2 (scoped claims; exponents as hypotheses; no
  single neutral β_Y).
- R5-5 yield softening (--soft d --p_soft p_s, σ_f = σ_Y[1 − d(1 − e^{−p/p_s})], N = 0; homogeneous test (4) passes,
  3e-14). s = 2.75, h = 0.139, finite strain:
  d = 0.2, p_s = 0.05: arc control fails by 0.07–0.21 R0 with and without network (localization).
  d = 0.1, p_s = 0.15: no network K/K0 = 2.10 / 2.83 / 3.89 at Δa = 0.1 / 0.25 / 0.5 R0, rising until the solver
  stops at 0.62 R0 (4.11); with n4/C0.3: 1.81 / 2.26 / 2.43 / 2.35 at 0.1 / 0.25 / 0.5 / 1.0 R0 (stops 1.18 R0);
  n25/C0.3: 1.85 / 2.32 / 2.62 / 2.57 (running). Not steady state, no mesh check: exploratory only.
  Reading [H]: without re-hardening the post-drop flow stress 0.9 σ_Y puts the effective s at 3.06, beyond the N = 0
  steady-state limit (T&H ≈ 2.97), so K grows without bound; the network's re-hardening bounds it, and the stiffer
  short-strand network bounds it lower. This is the softening/re-hardening route the review named.
- Scope: every result in Check 5 is at E/σ_Y = 333 (E/σ_Y = 40 with --finite still stalls; open).

### 5g. Controls R6-3 and h/2 at s = 3.0 (closed by review 0e9a3ea)
h/2 at 3.0 to 7 R0: Γss 1.836 vs 1.907 (K −2.3 to −2.5% beyond 3 R0). R6-4: network effects are quoted only as
same-mesh differences (n4/C0.3 −4% equals the mesh change); refinement lowers Γss here while T&H report the opposite.
n25/C0.3 fixed mesh: 1.839 (n4/C0.3 1.834). Controls: Prandtl s_eff 3.056 unbounded (stops 0.19 R0); softening at
2.5 steady K_tail 1.20; n4/C0.3 + softening at h/2 differs from h by up to 35% at 0.1 R0 → bounded softening levels
withdrawn. Next: overstress regularization, pass = n4 at h and h/2 within 3% to ≥ 1 R0.

### 5h. Overstress regularization attempt (m = 0.05, Λ = 0.01 per load unit, d = 0.1, p_s = 0.15, s = 2.75): FAILS
K/K0 at Δa = 0.1 / 0.2 / 0.4 R0: n4/C0.3 at h 1.71 / 2.00 / 2.49, at h/2 2.11 / 2.64 / 3.59 (criterion: within 3% to
1 R0). All cases rise without bound (none 5.9, n4 4.9, n25 5.1 K0 at 2 R0). Reading: at this Λ the plastic strain rate
is below ε̇0, so the overstress factor is < 1 and lowers the flow stress, pushing the effective strength ratio further
past the Prandtl limit; with m = 0.05 the rate dependence is too weak to set a length above h. Status: softening ×
network question OPEN. Options: realistic Eyring activation parameters at a stated loading rate (stronger rate
sensitivity), or gradient plasticity (internal length). Not pursued further today.

### 5i. Ree-Eyring regularization (Kutai's choice 13:24): σ_c = 0.04 σ_Y, d = 0.1, p_s = 0.15, N = 0, s = 2.75
Homogeneous test (6): exact to 3e-15 at Λ = 1e-2 and 1e-4; 100× faster loading raises flow stress by σ_c ln 100.
- Λ = 1e-2 (tip near reference rate): n4/C0.3 K = 1.76 / 2.57 / 3.74 at 0.1 / 0.4 / 1.0 R0 (h); h/2 2.17 at 0.1 R0.
  Unbounded and mesh-dependent: FAIL.
- Λ = 1e-4 (100× faster): n4/C0.3 at h 1.270 / 1.366 / 1.414 / 1.401 / 1.324 at 0.1 / 0.4 / 1 / 2 / 5 R0; at h/2
  1.335 / 1.449 / 1.514 / 1.514 (0.1 / 0.4 / 1 / 2 R0): +5 to +8%, bounded but FAILS the 3% criterion.
  Same mesh (h), K at 1 R0: no network 1.446, n4/C0.3 1.414, n25/C0.3 1.419 (network −2%, below the 7% mesh effect).
Reading [H]: at the fast rate the rate strengthening (≈ σ_c ln 100 ≈ 0.18 σ_Y) outweighs the 10% yield drop, so the
material is effectively non-softening and the network is again a minor correction (as in §3a). Where net softening
remains (slow rate) the problem is still ill-posed. Rate dependence with epoxy-like σ_c does not regularize net
softening on its own.

### 5j. Review R8 tests (reviews/2026-12-07_Eyring_regularisation_review.md)
R8-1 accepted: the bounded Eyring K ≈ 1.4 corresponds to a perfectly plastic material at ≈ σ_Y (T&H Fig. 5, N = 0,
s = 2.75: 1.5–1.6), not to §3a; net tip rate strengthening is a few per cent; the −2% network comparison was at
K_peak (K decays to ≈ 1.32 by 5 R0).
Test 1, homogeneous net tangent (analysis/ellipticity.py; d = 0.1, p_s = 0.15, rate-independent; plane-strain
tension and simple shear give the same numbers): no network: min tangent −0.67 σ_Y, negative over the whole range;
n4/C0.3: +0.43, never negative; n25/C0.3: +0.26, never negative; n4/C0.1: −0.30, negative for p < 0.087, Maxwell
drawing stress 0.991 σ_Y (drawn strain 0.134). Critical C_R for no net softening: 0.18 σ_Y (n = 4), 0.22 σ_Y
(n = 25) at d/p_s = 0.67; C_R,crit ≈ (d/p_s)/3.7 for n = 4 (initial network tangent ≈ 3.7 C_R).
So the C_R = 0.3 runs never soften: their mesh dependence is not strain-softening localisation.
Test 2, same-mesh network difference at Λ = 1e-4 (n4/C0.3 minus none): h −0.4/−1.3/−1.6/−1.9/−2.2% at
0.1/0.2/0.4/0.6/1.0 R0; h/2 −2.6/−2.7/−2.5/−2.4% (0.1–0.6 R0). Robust as a same-mesh difference, small.
Source of the residual mesh dependence: plain finite-strain N = 0 at s = 2.75 (no softening, no network,
rate-independent) is itself strongly mesh-dependent and rising: h 1.61/1.96/2.27/2.86 at 0.05/0.1/0.2/0.4 R0;
h/2 already 2.84 at 0.035 R0. The N = 0 baseline at 2.75 is not converged under finite strain, so every softening
test at 2.75 inherits it. Next: baseline N = 0 at s = 2.25 (h, h/2) before repeating the contrast there.

### 5k. R9 diagnostics (review cb01bd9: finite N = 0 at s = 2.75 FAIL; softening results at 2.75 withdrawn)
(a) small strain N = 0, s = 2.75, R = 1000 R0: h 1.58/1.84/2.14/2.10/2.16/2.08 at 0.05/0.1/0.2/0.4/0.6/1.0 R0;
    h/2 2.01/2.27 at 0.05/0.1 R0. Not converged near T&H's ≈ 1.6: a mesh-dependent early overshoot in small strain
    too (as rev1 runs at R = 100: decay to 1.75 by 4 R0). Early rise is not finite-strain specific.
(b) the finite N = 0 runs already used nominal traction (--true_traction off). Finite at h: 1.61/1.96/2.27/2.86 at
    0.05/0.1/0.2/0.4 R0, then the arc step stalls at 0.42 R0 (K 2.89): finite strain adds a runaway beyond ≈ 0.2 R0.
(c) the crack advances (0.42 R0 finite, 1.25 R0 small strain at h); not a held first node.
(d) finite N = 0.01 at h/2: 2.20 at 0.05 R0, 2.70 at 0.07 R0: weak hardening does not remove the early rise.
Conclusion: N ≈ 0 at s = 2.75 lies outside the converged range of this model (consistent with the rev1 clearance
N = 0 only to s ≤ 2.6). Softening tests must stay where the N = 0 baseline converges.
R9-2 baseline s = 2.25, finite, N = 0: h 1.108/1.098/1.089/1.084/1.073/1.065 at 0.05/0.1/0.4/1/2/3 R0; h/2
1.104/1.099/1.089/1.083/1.069 (0.05–2 R0): agree within 0.4%. Cleared.
Softening at s = 2.25 (d = 0.1, p_s = 0.15, rate-independent, h): none 1.103/1.087/1.073/1.067 at 0.1/1/2/3 R0;
n4/C0.1 1.098/1.083/1.072/1.066: identical to each other and to the non-softening baseline within 0.4%.
Reading [M + H]: at s = 2.25 crack-tip plastic strains are ≈ 1%, far below p_s = 0.15, so the yield drop never
engages (flow stress falls by ≈ 0.7%). Softening and the network matter only where plastic strains reach p_s, i.e.
near the strength-ratio limit, which is exactly where the model is not converged.

### Validity range of the SSY model (closes R9-1, review 1dabf6c)
| bulk law | cleared σ̂/σ_Y | note |
|---|---|---|
| finite strain, N = 0.1 | ≤ 3.0 | 4% mesh uncertainty in Γss at 3.0 (h vs h/2) |
| small strain, N = 0 | ≤ 2.6 | rev1 benchmark |
| finite strain, N = 0 | checked only at 2.25 | h vs h/2 within 0.4% |
| N ≈ 0 (incl. post-drop softening) | ≥ 2.75 NOT converged | small and finite strain |
| softening and viscoplastic options (`--soft`, `--vp_law`) | exploratory, no converged crack-tip result | homogeneous tests 4–6 pass; §5g–§5k |
| 8-chain network effect (`--CR`, `--n_chain`) | same-mesh difference only | mesh uncertainty in absolute A ≈ 4% at s = 3.0 (R6-4) |
T&H's 1.5–1.6 at 2.75 (N = 0) came from coarse CST elements; their finer mesh gave higher K.

### Check 5l: Δa-weighted A(s) and plastic-work weighting (review 28 findings 1–2)
- **A(s) convention.** Γss/Γ0 is now the Δa-weighted ⟨K²⟩/K0² (trapezoid in Δa), not the mean of K over arc steps squared.
  Step sizes vary along the arc, so the step mean is biased high where K still drifts.
  - Over the last 1 R0, A = 1.096, 1.206, 1.428, 1.846 at s = 2.25, 2.5, 2.75, 3.0 (step means 1.096, 1.206, 1.447, 1.907).
  - Secant g = 0.91, 1.78, 2.95.
  - Common window 5.3–6.3 R0 at s = 3.0: no network 1.840; n4/C0.1 1.822 (−1.0%); n4/C0.3 1.795 (−2.4%); n25/C0.3 1.790 (−2.7%); h/2 1.797 (−2.3%).
  - The reviewer's 1.858 (no network, same window) differs by 1%, probably a different filter; not resolved.
  - `analysis/molecular_map.py` uses the weighted form.
- **Where the plastic work is done** (`analysis/plastic_work_weighting.py`).
  - W_p = Σ_e A_e ∫₀^{p_e} σ_f dp, with the T&H power law. This is exact for isotropic J2, whatever the loading path.
  - Base runs at s = 3.0, N = 0.1, from 0.6 R0 to the end:

    | run | f(p ≤ 0.01) | f(p ≤ 0.003) | ⟨p⟩_W | p_max (cell) |
    |---|---|---|---|---|
    | h (MESHFIX_h0.127) | 0.895–0.908 | 0.51–0.56 | 0.0040–0.0042 | 0.030 |
    | h/2 (FSF_s3.0_h2) | 0.886–0.905 | 0.50–0.56 | 0.0041–0.0043 | 0.041 |

    So about 90% of the plastic work is done at p ≤ 0.01, and the work-weighted plastic strain is about 0.004 on both meshes (converged). p_max is not.
  - Ledger cross-check: W_p (half model) = 114 at Δa = 5.76 R0, against (A − 1)Γ0·Δa/2 ≈ 108 plus the initial loading. They agree to within about 10%. The stress-work minus ψ ledger is not usable at finite strain at this level: far-field energy is 1.8e4, with an O(0.1%) form mismatch.
  - Reading [D, rough]: at ⟨p⟩_W ≈ 0.004 the 8-chain back stress is of order C_R(λ̄² − 1) ≈ 2C_R p ≈ 0.25% of σ_Y for C_R = 0.3. That is below the reviewer's ≈ 1% dissipation-weighted shift inferred from the −2 to −3% effect at g ≈ 3. So the network effect must come from the ~10% of work done at p > 0.01 near the tip, or from a non-local route (stress redistribution). This is not resolved here [H].
- Review acceptance and the rules that follow from it (review 28, Check 5l):
  - Use the trapezoid rule with mode == arc and da > 0.
  - **M13 labelling.** The A(s) curve uses the last 1 R0 of each run; paired differences (network, mesh) use the common window 5.3–6.3 R0. Each quoted number must say which one it is.
  - The plastic-work ledger gap is about 5%: 114 against 108 plus the initial loading. Report it whenever the ledger is quoted.
  - **No h/2 network difference exists at N = 0.1.** NETF_n4_C0.3_h2 did not run past 0.13 R0, so no text may claim one.
- **Near-tip opening stress, with and without the network** (`analysis/tip_opening_stress.py`; reviewer's discriminator) [M, exploratory, h only].
  - σ_yy is sampled just above the ligament at a distance d ahead of x_tip = Δa. Saved frames have nearly equal Δa but not equal K, so σ_yy is compared as σ_yy/K.
  - At d ≤ 0.3 R0 the probe is inside the cohesive zone, where traction is capped at σ̂ and cell-wise interpolation adds noise. No conclusion is drawn there.
  - σ_yy/K at d = 1 R0:

    | case | frames | σ_yy/K |
    |---|---|---|
    | no network | Δa = 4.75, 5.76 | 1.541, 1.534 |
    | n4/C0.3 | Δa = 4.94, 6.08, 7.09 | 1.626, 1.572, 1.624 |

    The network case is 2.5–6% higher.
  - At d = 2 R0 the network case is 0–3% higher (0.99, 0.98 against 1.01, 0.99, 1.00).
  - Reading [H]: at a given K, the network raises the stress carried just outside the cohesive zone, so σ̂ is reached at a lower K. That fits the −2.4% in A. One mesh only, with frames not matched in K.
