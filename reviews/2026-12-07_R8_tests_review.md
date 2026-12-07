# Physics review: R8 tests (VERIFICATION §5j)

| | |
|---|---|
| Reviewed | `dev/th-verification` at `53c8c78`: `analysis/ellipticity.py`, §5j |
| Date | 2026-12-07 |
| **Status** | **Test 1: PASS. Test 2: PASS WITH CAVEATS. Finite-strain N = 0 baseline at s = 2.75: FAIL** (mesh-unconverged; see R9-1). **The reviewer withdraws part of its own R8-1** (§5). |

## 1. What was reviewed
- **Test 1:** homogeneous net tangent with and without the network.
- **Test 2:** the network effect as a same-mesh difference at h and h/2.
- **The newly reported N = 0 baseline:** finite strain, no softening, no network, s = 2.75.

## 2. Equations and assumptions
- **Localisation criterion.** For J2 with normality in plane strain, localisation requires a negative net tangent (Rice 1976). Using the homogeneous tangent as the test is appropriate.
- **Maxwell drawing stress.** The equal-area construction on the homogeneous τ(γ) curve is standard for propagating bands and necks. Applying it to a crack-tip zone is [H].

## 3. Verification (reviewer)
- **Critical C_R:** (d/p_s)/3.7 = 0.67/3.7 = 0.18σ_Y. This matches the reported value for n = 4.
- **n = 25 needs more C_R (0.22).** That is consistent: the minimum tangent occurs at finite stretch, where the short-strand network has stiffened more. Small-stretch moduli are equal.
- **n4/C0.1 drawing stress 0.991σ_Y with drawn strain 0.134.** Consistent with a softening interval that ends at p = 0.087.
- **Test 2 differences:** read from §5j; not re-run.

## 4. Results
- **Test 1, PASS.**
  - The C_R = 0.3 networks never soften homogeneously, so their mesh dependence is not strain-softening localisation.
  - Regularisation by the network needs C_R ≳ 0.18–0.22σ_Y at d/p_s = 0.67.
  - **This is a clean architecture-level statement:** network regularisation needs C_R/σ_Y ≳ (d/p_s)/3.7. It is a homogeneous result; whether it carries to the crack tip is not yet shown.
- **Test 2, PASS WITH CAVEATS.**
  - n4 minus none is −2.2% at h and −2.4% at h/2 at 0.6–1 R0.
  - Early on the two meshes disagree: −0.4% (h) against −2.6% (h/2) at 0.1 R0. So the difference is robust only from about 0.6 R0, and only as a K_peak-region comparison.
  - The network effect is small and same-sign on both meshes.
- **Test 3 input [H].** With n4/C0.1, σ_draw = 0.991σ_Y. In the drawing-stress picture this shifts s_eff by about 1%, which predicts a negligible network effect through this route at these parameters.
- **New finding, FAIL (R9-1).** The finite-strain N = 0 baseline at s = 2.75 is mesh-dependent and running away. At 0.4 R0, K is 2.86 at h; at h/2 it is already 2.84 by 0.035 R0.
  - T&H Fig. 5 (finite strain, N = 0) gives about 1.5–1.6 at 2.75.
  - The rev1 small-strain benchmark agreed with T&H at s ≤ 2.6 (at 2.75 it overshot and decayed).
  - So the finite-strain code does not reproduce the N = 0 benchmark at 2.75. Every softening result at 2.75 (§5g–§5j) inherits this, and none is usable quantitatively.

## 5. Correction to the reviewer's own R8-1
- **R8-1 assumed the rate-independent N = 0 reference sits at T&H's 1.5–1.6.** The finite-strain code instead runs past 2.8.
- **So the Λ = 1e-4 Eyring bound near 1.4 is not "a few per cent net strengthening".** The rate dependence is doing the bounding, and the inference about the size of tip strengthening is withdrawn.
- **What still stands:**
  - At 100× rate the result is bounded.
  - The network effect is small.

## 6. Required corrections
1. **R9-1, before any further softening work: diagnose the finite-strain N = 0 runaway at 2.75.** Discriminating runs:
   - **(a) Small-strain N = 0 at 2.75, h and h/2.** If they converge near 1.6, the fault is specific to finite strain.
   - **(b) Finite strain, nominal traction instead of true traction, at h/2.** This tests whether blunting combined with true-stress traction drives the runaway.
   - **(c) Check that K is rising with real crack advance.** Confirm by node-separation count that Δa is advancing, and that the rise is not the first node holding while K climbs. That was the earlier misreading at 3.5.
   - **(d) Finite strain, N = 0.01, at h/2.** Is the runaway a perfect-plasticity singularity that any small hardening removes?
2. **R9-2: the move to s = 2.25 is acceptable,** provided the N = 0 finite-strain baseline there converges at h vs h/2 within 3%, and the R9-1 diagnosis is recorded. T&H give K_ss ≈ 1.0–1.05 at 2.25, N = 0.
3. **R9-3: record the C_R regularisation criterion as [M, homogeneous]** in file 21. The drawing-stress route stays [H] until a crack-tip test.

## 7. Final status
- **Test 1: PASS.**
- **Test 2: PASS WITH CAVEATS** (from 0.6 R0 on).
- **Finite-strain N = 0 at 2.75: FAIL.** The quantitative softening results at 2.75 are withdrawn.
- **The finite-strain N = 0.1 results at s ≤ 3.0 (A(s)) are not affected.** They were mesh-checked separately (R6-4: about 4%).

## Addendum (15:05Z): R9 diagnostics (VERIFICATION §5k, rev7). Reviewer read §5k but did not re-run.
- **(a) Small strain N = 0 at 2.75 is also mesh-dependent**: 1.84 at h against 2.27 at h/2, at 0.1 R0. So the fault is not specific to finite strain. It is consistent with rev1, which cleared N = 0 only for s ≤ 2.6.
- **(b)** The finite-strain runs were already on nominal traction. Finite strain adds a runaway beyond 0.2 R0, and the arc-length step stalls at 0.42 R0.
- **(c)** The crack does advance, so the earlier misreading did not recur.
- **(d)** Finite strain with N = 0.01 still runs away (2.70 by 0.07 R0).
- **Reviewer reading.** This is a regime boundary, not a code bug. N ≈ 0 near s = 2.75 is at the strength-ratio limit, where the near-tip field is not resolved at h/2. T&H's 1.5–1.6 came from coarse CST elements, and their own finer mesh gave a higher K, so the mismatch with T&H Fig. 5 here is not evidence against our code. **R9-1 is closed with a documented validity range:**

  | model | verified range |
  |---|---|
  | finite strain, N = 0.1 | s ≤ 3.0 (about 4% mesh uncertainty at 3.0) |
  | N = 0, small strain | s ≤ 2.6 |
  | N = 0, finite strain | checked only at s = 2.25 |
  | N ≈ 0 at s ≥ 2.75 | not converged, in either formulation |

- **R9-2, PASS.** At s = 2.25, the N = 0 finite baseline agrees within 0.4% between h and h/2. K ≈ 1.07–1.08, slightly above T&H's 1.0–1.05, consistent with our finer-mesh trend.
- **Softening at 2.25 matches the baseline within 0.4%.** Tip p (about 1%) never reaches p_s = 0.15. This is a correct null result. It tests nothing about the network, because the drop never engages.
- **Combined reading [H], accepted as a hypothesis.** Yield softening and the network matter only where tip plastic strains reach p_s, which at p_s = 0.15 means near the strength-ratio limit, outside the converged range.
- **On the proposed sharper drop (p_s ≈ 0.03):**
  - Glassy epoxies do show yield drops over a few per cent strain, so this is physically motivated.
  - C_R,crit = (0.1/0.03)/3.7 ≈ 0.9σ_Y is well above the typical glassy-epoxy network moduli in the literature (C_R/σ_Y ≈ 0.05–0.2; Arruda–Boyce-type fits) [L, not re-verified here].
  - So the network cannot regularise, and that test is ill-posed without gradient or nonlocal regularisation and an internal length with no measured epoxy value.
  - This makes it a scope decision for Kutai, as the developer says.
- **Status: PASS WITH CAVEATS.** The diagnosis is accepted and the validity range must be recorded in VERIFICATION and file 21. The softening × network question stays open at the edge of the model's converged range.
