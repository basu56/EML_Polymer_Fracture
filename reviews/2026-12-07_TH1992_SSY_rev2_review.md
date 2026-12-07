# Physics review: conditions C1–C3, revision 2

| | |
|---|---|
| Reviewed | `dev/th-verification` at `a19815b`: `VERIFICATION.md` Check 4, the energy ledger and `--unload_at` in `ssy/ssy_cohesive.py`, `data/verification/rev2/`, `figures/fig_TH_fig3_N01.*` |
| Previous | [rev1 review](2026-12-07_TH1992_SSY_rev1_review.md): PASS WITH CAVEATS, with conditions C1–C3 |
| Date | 2026-12-07 |
| **Status** | **PASS WITH CAVEATS** for an architecture sweep restricted to N = 0.1 and σ̂/σ_Y ≤ 3.0. C2 and C3 are met; C1 is met only up to σ̂/σ_Y = 3.0. One factual correction is required (R2-1). |

Labels: [V] verification, [Val] validation, [I] interpretation.

## 1. What was reviewed

- **C1.** Reproduction of the R-curves in T&H Fig. 3 (N = 0.1, σ_Y/E = 0.003, h = Δ0).
- **C2.** The energy ledger, with W_ext from boundary reactions, ∫W, U_el and cohesive work, plus unloading probes for the locked wake energy.
- **C3.** The proposed toughness definition: tail Γ_ss as primary, K_peak and the overshoot ratio as secondary.

## 2. Equations and assumptions examined

- **Ledger.** The identity is W_ext = ∫W dA + C for the half body. Plastic dissipation is D_p = ∫W − U_el. The locked wake energy is U_el after elastic–plastic unloading to K = 0. Re-derived: correct. The rate budget G = (Γ0 + cohesive excess) + 2dD_p/da + 2dU_locked/da holds only in steady state, as the developer states.
- **T&H Fig. 3, re-read by me from the PDF at 300 dpi (±0.15).**

  | σ̂/σ_Y | K/K0 at Δa = 1 R0 | at 2 R0 | plateau |
  |---|---|---|---|
  | 3.0 | — | — | ≈ 1.45 |
  | 3.5 | ≈ 1.9 | 2.25 | 2.4 |
  | 3.6 | ≈ 2.2 | 2.75 | 3.15 |
  | 3.75 | ≈ 2.5 | 3.2 | ≥ 4.4 |

  All four curves start at about 1.1 K0. The developer's readings for 3.75 (2.2 and 2.85) are low by about 0.3. That does not change any conclusion.

## 3. Verification tests performed (by the reviewer)

1. **C2.** Recomputed the ledger and the rates from `rev2/C2_s2.5/history.csv` and `C2u_s2.5/unload.json`.
2. **C1, initiation** at σ̂/σ_Y = 3.5, N = 0.1, E/σ_Y = 333, R = 1000 R0, using node control with fine opening steps:
   - n_sub = 16 and n_sub = 64;
   - a phase-A step dK0 of 0.05 and of 0.0125;
   - h = 0.109 R0 and h = 0.0545 R0.
3. **C1, path control** at σ̂/σ_Y = 3.5, growth to 1.2 R0:
   - the developer's arc settings;
   - the arc step cut 8× (dA 0.05, cap 0.25);
   - the window cut to 0.4 R0.
4. **Run data.** Reviewer runs are in `reviews/data/2026-12-07_TH_rev2_review_runs.tgz`.

## 4. Results

**4.1 C2 is met [V].**
- The global closure error is at most 0.45, against about 190 of dissipation, so 0.24%. This agrees with the developer's figure.
- The locked wake energy from the unloading probes is 2ΔU/Δa ≈ 0.058 Γ0 (developer: 0.055).
- The rate budget closes to 1.9% at Δa = 4–5 R0 and to 3.3% at 5–6 R0. The larger residual tracks the K drift (about −0.02 K0 per R0), so the tail is not perfectly steady.
- The 0.09 Γ0 gap from the rev1 review is explained: it is mostly locked wake energy.

**4.2 C1: the developer's initiation values are wrong [V]. See R2-1.** The "first separation 1.4–1.6 K0" in Check 4 is the K at which the *second* ligament node separates (the first row with Δa > 0). The tip node (x = 0) separates earlier: in `C1b_s3.5` that happens at step 24, K = 1.13, the first row where `da_over_R0` turns from 0.0 to −2e−18. My node-control runs at 3.5 give:

| h/R0 | n_sub | dK0 | K_init/K0 |
|---|---|---|---|
| 0.109 | 16 | 0.05 | 1.115 |
| 0.109 | 16 | 0.0125 | 1.117 |
| 0.109 | 64 | 0.05 | 1.117 |
| 0.0545 | 16 | 0.05 | 1.163 |

Initiation is converged in step size, at about 1.12 K0. That agrees with T&H's curves, which start near 1.1. The developer's stated mechanism, that the gap "is the larger pre-initiation dissipation", is therefore **not supported**. The gap opens during the first 0.1–0.3 R0 of growth.

**4.3 C1: the R-curve at 3.5 is independent of the control path to about 1% [V].**

| Δa/R0 | developer | same settings, rerun | step ÷8 | window 0.4 |
|---|---|---|---|---|
| 0.108 | 1.88–2.06 | 1.85–2.06 | 1.88–2.08 | 1.83–2.01 |
| 0.5 | 2.54–2.57 | 2.55 | 2.56–2.57 | 2.54–2.56 |
| 1.0 | 2.76–2.78 | 2.74–2.77 | 2.75–2.78 | 2.76–2.78 |

The model gives about 2.77 at 1 R0 and 2.87 at 2 R0, against T&H's 1.9 and 2.25. That is 46% and 28% above. The developer's own mesh checks (h = 2Δ0 lowers K by 8%; h = Δ0/2 agrees with h = Δ0) show the discrepancy is not resolution of *our* mesh. It is a genuine model difference. At σ̂/σ_Y = 3.0 the model agrees with Fig. 3 to about 0.1 up to 2.5 R0, and its tail (1.38) is about 5% below T&H's plateau (1.45).

**4.4 C3 [I].**
- Choosing the tail Γ_ss as the primary quantity is physically sound. A DCB measures the propagation plateau after growth of millimetres, while R0 is micrometres: about 7 μm with Γ0 = 100 J/m², and about 0.3–0.7 μm with the project's Lake–Thomas Γ0 of 4–9 J/m².
- Reporting K_peak and K_peak/K_tail alongside it is right, because the peak governs stability under load control (Anderson §2.4–2.5) and would appear as an initiation value in a DCB.

## 5. Weaknesses and limitations

**Unresolved disagreement for Kutai.** At σ̂/σ_Y ≥ 3.5 and N = 0.1, the model's R-curve rises 30–45% above T&H Fig. 3 within 0.1–2 R0, although initiation agrees.
- **Interpretation A (developer) [hypothesis]:** T&H use finite strain and apply the traction law in true stress. Near-tip blunting and the true-stress traction lower the traction actually transmitted as the process zone advances, so T&H need less K. Against A: the plastic strains here are only 0.10–0.13, which is not large.
- **Interpretation B (reviewer) [hypothesis]:** T&H's 1992 crossed-triangle linear elements at Δ0 = 10 δc under-resolve the early-growth field. They themselves report that refining raises K_ss, and our quadratic elements at the same h resolve far more. Against B: coarsening *our* mesh 2× lowers K by only 8%.
- **Discriminating tests:**
  - a finite-strain J2 implementation with true-stress traction, which tests A;
  - a P1 crossed-triangle mesh at Δ0, which emulates T&H's discretisation and tests B.

  Neither exists yet.
- **Consequence:** T&H cannot verify the model above σ̂/σ_Y = 3.0. Results there would be unverified model predictions.

**Other limitations**
- Only N = 0 and N = 0.1 have been benchmarked. Other N values need a spot check against Fig. 5 (N = 0.1 and 0.2 curves) before use.
- The tail still drifts slowly (about 0.02 K0 per R0) at 5–7 R0, so the steady-state criterion must be applied per run.
- **Validation limits are unchanged [Val]:** Mises yield, no λ_L, rate independence, and the E/σ_Y of a metal. The sweep window σ̂/σ_Y ≤ 3.0 gives at most about a 2× increase in G at N = 0.1, so the hypothesis can be tested qualitatively there but not in the steep regime.

## 6. Required corrections

1. **R2-1.** Correct "first separation" in Check 4 C1 to the tip-node values, about 1.12–1.13 K0 at 3.5 (h = Δ0). Remove the claim that the C1 gap comes from pre-initiation dissipation. State that the gap opens during early growth (0.1–0.3 R0).
2. **R2-2.** Correct the T&H readings for 3.75 to about 2.5 at 1 R0 and 3.2 at 2 R0, and 3.6 to about 2.2 and 2.75.
3. **R2-3.** Apply the C3 criterion to every sweep case: run to steady state, report K_tail, K_peak and their ratio, use h ≤ Δ0, with one h/2 spot check per σ̂/σ_Y regime and the energy ledger logged.
4. **R2-4 (before using σ̂/σ_Y > 3.0).** Run one of the discriminating tests in §5.

## 7. Final status

**PASS WITH CAVEATS.**
- **Verified:** the N = 0 and N = 0.1 implementations for σ̂/σ_Y ≤ 3.0 (N = 0.1) and ≤ 2.6 (N = 0). They match T&H within reading error there, close the energy ledger to 2–3%, and are independent of mesh and path control to about 1–8%.
- **Cleared:** an exploratory architecture sweep within N = 0.1 and σ̂/σ_Y ≤ 3.0, with R2-1 to R2-3 applied.
- **Not cleared:** use at σ̂/σ_Y > 3.0, until R2-4 is done. The disagreement in §5 goes to Kutai.

## Addendum (2026-12-07 08:30 UTC): R2-4, finite-strain test (`9ac4c50`)

- **Implementation, code review.** Re-derived against Simo (1988) / Simo & Hughes Box 9.1:
  - isochoric trial b̄e = f̄ b̄e_n f̄ᵀ;
  - s = μ dev b̄e and μ̄ = μ tr b̄e/3;
  - radial return in Kirchhoff stress (T&H also use Kirchhoff in their Mises stress);
  - τ = J p I + s, with p = κ/2 (J − 1/J);
  - residual from P = τ F⁻ᵀ;
  - the true-stress traction scaled by the face stretch (1 + u_x,x).

  Correct.
- **Spot checks (reviewer runs).**
  - Elastic bulk with `--finite`: K_init = 1.004 K0, and (J + φ)/Γ0 = 1.000 on the 0.5–1 R0 ring.
  - σ̂/σ_Y = 2.0, N = 0: 1.031 against 1.029 for small strain.
- **R2-4 test (reviewer rerun).** σ̂/σ_Y = 3.5, N = 0.1, h = Δ0, R = 1000 R0. K/K0 at 1 R0 is 3.10–3.13 with finite strain, 3.09–3.13 adding true-stress traction, and 2.76 for small strain. This reproduces the developer's result.
- **Conclusion [V].** Interpretation A is **refuted**: finite strain moves K further from T&H Fig. 3, not toward it. Interpretation B (T&H's coarse linear crossed-triangle elements under-resolve early growth) is the remaining candidate and is untested.
- **Caveat.** The finite-strain code has only been spot-checked. A homogeneous uniaxial test against T&H Eq. (1.6), true stress against log strain, and a large-rotation test are required before finite-strain results are used for anything other than this comparison.
- **Status unchanged.** PASS WITH CAVEATS. σ̂/σ_Y > 3.0 stays unverified against T&H.
