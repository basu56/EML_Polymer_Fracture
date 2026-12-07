# Physics re-review: Check 5 revisions (R5-1 to R5-5)

| | |
|---|---|
| Reviewed | `dev/th-verification` at `ac0a7e8` (VERIFICATION.md §5f, `data/verification/rev5/`); paper-folder file 21 v2 |
| Previous | [2026-12-07_Check5_network_map_review.md](2026-12-07_Check5_network_map_review.md): code PASS WITH CAVEATS, interpretation FAIL |
| Date | 2026-12-07 |
| **Status** | **PASS WITH CAVEATS**, for both code and interpretation, after two small wording edits (R6-1, R6-2). These need no further re-review. |

## 1. What was reviewed
- **R5-3:** the fixed-mesh amplification curve at s = 2.25–3.0, plus a partial h/2 run at 3.0.
- **R5-4:** the fixed-mesh network map.
- **R5-5:** the yield-softening option (σ_f = σ_Y[1 − d(1 − e^(−p/p_s))]) and exploratory softening runs at s = 2.75.
- **R5-1, R5-2:** the rewritten interpretation in file 21 v2.
- **The developer's question:** is the softening–network effect physical, or a localisation artefact?

## 2. Equations and assumptions examined
- **Softening law.** An exponential drop to (1 − d)σ_Y over plastic strain p_s, with N = 0 after the drop. This is a standard phenomenological intrinsic-softening form. The homogeneous test passes (3e-14).
- **The model with softening is rate-independent and local.** After the drop it is ill-posed on its own: localisation collapses to the element size. Re-hardening from the network can restore well-posedness at large strain. Whether it does here is the open question in §5.
- **File 21 §4, the chain rule.** Now a_Γ0 + g(a_σ̂ − β_Y), with the exponents labelled [H] and a_σ̂ = ½ (consistent strand counting). I re-checked the illustrative neutral points: β* = ½ − 1/(2g) gives −0.06, 0.24 and 0.34 for g = 0.9, 1.9 and 3.2. **Correct.**

## 3. Verification tests performed (by the reviewer)
- Recomputed the windowed K means and A from `rev5/FSF_s2.25`, `FSF_s2.75`, `rev4/MESHFIX_h0.127` and `rev4/FS_s2.5`.
- Checked the first-step W_ext on every fixed-mesh run for the mesh defect.
- Recomputed the n4/C0.3 network effect window by window.
- Read the ends of the softening histories.

## 4. Results
- **Mesh defect gone.** W_ext at the first step is 22.53–22.54 on all four fixed-mesh runs, so none carries the defect.
- **A(s) reproduced from the histories.**

  | s | 2.25 | 2.5 | 2.75 | 3.0 |
  |---|---|---|---|---|
  | A | 1.096 | 1.207 | 1.447 | 1.93 (last full window); 1.905 from the last 1 R0 |

  - The tails are flat to ≤ 0.004 K0 per R0 at 2.25, 2.5 and 2.75.
  - At 3.0 the tail still drifts (−0.027, then −0.010 K0 per R0), which meets the steady-state criterion only marginally. The h/2 run agrees to ≤ 1.5% up to 3.3 R0.
  - The secant gains 0.9, 1.9 and 3.2 are reproduced.

  **Met (R5-3)**, provided the h/2 run at 3.0 finishes.
- **Network rerun (R5-4).** n4/C0.3 against no network, windowed: −2.58, −1.20, −1.63, −2.02, −1.73, −1.65, −1.57%. That is resolved and consistent with the defect-mesh estimate. n4/C0.1 is not resolved. **Met**; n25/C0.3 is pending.
- **Softening runs.**

  | case | outcome |
  |---|---|
  | d = 0.1, no network (SOFT2_none) | reaches K = 4.11 at 0.62 R0, p_max 0.28 |
  | d = 0.1, n4 and n25 networks | bounded near 2.4–2.6, stopping by about 1.2–1.3 R0 |
  | d = 0.2 | all cases stop by 0.07–0.21 R0 |

  None has a steady state or a mesh check. These are exploratory observations only.

## 5. Reviewer's view on the softening question [I]

Both effects are present, and they apply to different parts of the result.

- **Unbounded K without the network is the expected continuum behaviour, not an artefact.**
  - After the drop the material is perfectly plastic at 0.9σ_Y.
  - The effective ratio is s_eff = 2.75/0.9 = 3.06, above the Prandtl limit (2 + π)/√3 ≈ 2.97 for a Mises solid.
  - So, per T&H §3.2, the opening traction ahead of the tip can never reach σ̂ once the plastic zone is fully developed, and K grows without bound.

  This follows from the constitutive law and the limit-load field, independently of the mesh.
- **The bounded values with the network (2.4 against 2.6) and the n4 < n25 ordering are probably mesh-dependent.** Rate-independent softening localises to element width until re-hardening takes over. The bound is set where the network's hardening tangent overcomes the drop, and over the strains the mesh resolves (p_max 0.23–0.25 at h = 0.139) that crossover depends on h. Neither the level nor the ordering is established.
- **Discriminating tests, cheaper than adding Eyring flow:**
  1. **Prandtl control.** Run non-softening N = 0 with σ_Y′ = 0.9 at s = 2.75 (s_eff = 3.06). It should match the softening no-network run's K(Δa) closely. If it does, the "unbounded" part is confirmed as limit-load physics.
  2. **Below-limit control.** Softening with d = 0.1 at s = 2.5 (s_eff = 2.78 < 2.97) should reach a steady state without a network. If K is still unbounded, the softening runs carry a numerical artefact.
  3. **Mesh check with the network.** Run n4/C0.3 with d = 0.1 at h and h/2. If the bound converges, network re-hardening regularises the problem by itself and the network effect is real. If it falls with h, regularisation (Eyring or gradient) is needed before any network claim.
- **About Eyring flow.** Viscous regularisation introduces a rate as a parameter. In quasi-static SSY that means toughness then depends on the loading rate × relaxation time. That is physically appropriate for this project (Level 5), but it changes the question, so run tests 1–3 first.

## 6. Required corrections
1. **R6-1, file 21 §3a.** The heading still reads "Bulk network does not set quasi-static toughness [M]", which contradicts the scoped text. Change it to "Bulk network in a non-softening glass: a minor correction [M, scoped]". Replace the defect-mesh table with fixed-mesh values (n4/C0.3: 1.834 against 1.907), and mark the defect-mesh cases as superseded.
2. **R6-2, file 21 §3c.** Remove "a far larger effect than in §3a", and remove "This is the softening/re-hardening route by which…" as a statement. Replace with: "consistent with [H]. The unbounded case follows from s_eff > 2.97 (limit-load argument). The bounded levels and the n = 4 / n = 25 ordering are not mesh-checked and may be localisation-controlled."
3. **R6-3, recommended before Eyring.** Run the three discriminating tests in §5.
4. **Still open from before:** E/σ_Y = 40 stalls with finite strain, and the h/2 run at 3.0 and the n25/C0.3 rerun are pending.

## 7. Final status
**PASS WITH CAVEATS.**
- **Code and verification:** R5-3 and R5-4 are met. A(s) on 2.25–3.0 and the n4/C0.3 effect are verified at E/σ_Y = 333, N = 0.1, on the fixed mesh.
- **Interpretation:** R5-1 and R5-2 are met, apart from the §3a heading (R6-1).
- **Softening:** exploratory only. No softening result may be quoted as a number or an ordering until R6-3 test 3 is done.
- **No re-review needed for R6-1 and R6-2** (wording). R6-3 results come back for review.

## Addendum (10:55Z): R6-3 results reported by the developer (not re-run by the reviewer)
- **(1) Prandtl control.** K rises faster than SOFT2_none and stalls at 0.19 R0. This supports the limit-load reading, but only up to 0.19 R0.
- **(2) Softening at s = 2.5.** It reaches a steady state (K tail 1.20, Γ ≈ 1.44). The softening implementation shows no artefact below the limit.
- **(3) n4/C0.3 at h/2 against h.** K is 2.44 vs 1.81 at 0.1 R0. The network does not regularise the problem, so the bounded levels and the n-ordering are mesh-set. The developer has withdrawn them. **This closes R6-3, and it closes R6-1 and R6-2 (wording fixed).**
- **New caveat (R6-4).**
  - The h/2 run at s = 3.0 gives Γss = 1.836, against 1.907 at h. The network effect on the h mesh is 1.834 vs 1.907. These two differences are the same size (about 4%).
  - Network effects in A must therefore be quoted as same-mesh differences, with the mesh uncertainty stated beside them. They are not absolute values.
  - Refining the mesh lowers Γss here, which is the opposite of the trend T&H report. Note this when comparing with Fig. 3.
  - n25/C0.3 = 1.839 vs n4/C0.3 = 1.834: strand length has no resolved effect.
- **Overstress regularisation (m = 0.05):** acceptable as a class-B choice. Its pass criterion is h-independence of K(Δa) at h vs h/2 for the n4 case. Results come back for review.
- **11:12Z, overstress regularisation (developer's report, VERIFICATION §5h, rev6): fails the h-independence criterion.**
  - For n4, K at 0.4 R0 is 2.49 at h and 3.59 at h/2. K is unbounded in all cases.
  - The developer's explanation: near the tip, ε̇_p ≲ ε̇0, so the overstress factor is ≤ 1, which adds softening and gives no length above h. The reviewer accepts this.
  - **The softening × network question is OPEN.** No softening result is usable.
  - R6-4 has been applied in file 21.
