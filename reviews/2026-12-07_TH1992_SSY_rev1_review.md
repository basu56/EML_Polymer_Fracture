# Physics re-review: SSY cohesive model, revision 1

| | |
|---|---|
| Reviewed | branch `dev/th-verification` at `2fd86e3`: `ssy/ssy_cohesive.py`, `VERIFICATION.md` Check 3 (3a–3g), `data/verification/rev1/`, `tests/test_powerlaw_return.py` |
| Previous review | [2026-12-07_TH1992_SSY_review.md](2026-12-07_TH1992_SSY_review.md) (FAIL) |
| Reviewer | Physics Review Agent |
| Date | 2026-12-07 |
| **Status** | **PASS WITH CAVEATS**, for the N = 0 benchmark at σ̂/σ_Y ≤ 2.6 only. Not yet cleared for the architecture sweep. |

Labels: **[V]** verification, **[Val]** validation, **[I]** interpretation.

## 1. What was reviewed

- **Arc-length growth control (`--control arc`).** K becomes an unknown, the summed opening of the unseparated ligament nodes within `arc_window` R0 of the tip is prescribed, and a bordered Newton solves the pair.
- **Other code changes.** Rejection and logging of unconverged roots, the `--deformation` control, power-law hardening `--N`, rounded cohesive corners `--smooth_eps`, the ring J-integral, ParaView output, and R = 1000 R0 for growth runs.
- **The developer's response to R1–R8,** and its proposed status: PASS WITH CAVEATS for σ̂/σ_Y ≤ 2.6.
- **Kutai's decision** (decision card, 01:08 UTC): treat the flow-theory initiation offset as physical, normalise by K0, and add N = 0.1.

## 2. Governing equations and assumptions examined

- **Bordered Newton (lines 500–546).** Write u = w + K e_K, where e_K is the unit K field over the whole domain and w = 0 on r = R. Then J(dw + dK e_K) = −R, so dw = a + dK b with J a = −R and J b = −J e_K, both with homogeneous data on r = R. The constraint c·(u + du) = A fixes dK. Re-derived: **correct**. Convergence requires both |R| < 10 atol and the constraint residual < 1e-10, so every accepted state is an equilibrium state. The control only selects a path.
- **Deformation theory.** Freezing ε_p = 0 in the same radial return gives a Hencky J2 solid: hyperelastic, with W(ε) growing linearly in |e| when N = 0, convex but **not strictly** convex. With N > 0 it is strictly convex. **Correct** as a J-path-independent control.
- **Power-law return.** The Newton iteration in w = (s/σ_Y)^{1/N} matches T&H Eq. (1.6), with p(s) = (σ_Y/E)[(s/σ_Y)^{1/N} − s/σ_Y]. Unit test checked: max relative error 5e-13. **Correct.**
- **R = 1000 R0.** The developer's elastic check shows that with the K field centred on the original tip, K drifts by about Δa/R. Moving R to 1000 R0 is the right fix (drift 0.0005 per R0). It is an assumption of SSY, now satisfied.
- **New assumption to state.** Arc control lets K fall along the equilibrium path. An experiment under rising K cannot follow a falling branch: the crack jumps. See §5, I1.

## 3. Verification tests performed (by the reviewer)

Scripts: `reviews/tools/ssy_rev1_dissipation.py`, which is the developer's revision-1 code plus a plastic-dissipation integral D_p = ∫(W − ½σ:C⁻¹:σ) dA logged every step. Logs: `reviews/data/2026-12-07_TH_rev1_review_runs.tgz`.

1. **Reproducibility.** Rerun of `B_s2.5` (σ̂/σ_Y = 2.5, h = 0.11 R0, R = 1000 R0).
2. **Control independence.** Same case with `arc_window` 0.5 instead of 1.0, and the step cap halved.
3. **Energy balance in growth.** Compare 2 dD_p/da (full body, units of Γ0) with G/Γ0 − 1 = (K/K0)² − 1. In steady state the difference is the elastic energy locked in the wake, which T&H call small.
4. **Mesh check at 2.6.** h = 0.06 R0 against the developer's h = 0.11 R0 (`B_s2.6`).
5. **Deformation-theory control with hardening (N = 0.1),** at h = 0.08 and 0.04 R0, plus a rerun of N = 0 at h = 0.04 R0.

## 4. Results of the verification

**4.1 Reproducibility: pass [V].** My rerun reproduces `B_s2.5` to all printed digits at every Δa compared, from 0.27 to 4.5 R0.

**4.2 Control independence: pass, within 1.5% [V].** Halving the arc window and the step cap changes K by at most 0.017 K0 over Δa = 0.25–4.5 R0. For example, at 3.0 R0 K is 1.207 against 1.190, and at 4.5 R0 1.160 against 1.160. The equilibrium path does not depend on the control parameters beyond this level.

**4.3 Energy balance: partial closure [V].** At σ̂/σ_Y = 2.5:

| Δa window (R0) | mean K/K0 | (K/K0)² − 1 | 2 dD_p/da | dissipation share |
|---|---|---|---|---|
| 0.5–1.5 | 1.311 | 0.718 | 0.476 | 66% |
| 2.5–3.5 | 1.220 | 0.488 | 0.357 | 73% |
| 4.0–5.0 | 1.194 | 0.425 | 0.338 | 80% |

The window 0.5 run agrees (0.423 against 0.345). Plastic dissipation accounts for about 80% of G − Γ0 by Δa = 5 R0, and the share is still rising. That leaves about 0.09 Γ0 per unit advance unattributed. T&H say the locked-in elastic energy is small, and 20% of the excess is not small. Candidates: locked wake elastic energy, a stored-energy change that has not settled (K is still drifting down), partial cohesive unloading ahead of the tip, and trapezoid error in the work integral over arc steps. This does not invalidate the equilibrium states. It does mean "steady state" is not yet shown energetically.

**4.4 Mesh at 2.6: pass for the tail, scatter in the transient [V].** h = 0.06 against 0.11 R0: K/K0 at 2.0 R0 is 1.384 against 1.385, and the peaks are 1.62 against 1.59. In the transient, values differ by up to 0.10 at 1 R0 (1.553 against 1.455), because both curves oscillate as discrete nodes release. The maximum plastic strain rises from 0.09 to 0.155 on the finer mesh.

**4.5 Deformation-theory control [V].**

| N | h/R0 | outcome | G/Γ0 against φ_tip/Γ0 |
|---|---|---|---|
| 0 | 0.04 | K_init = 1.021 (developer: 1.023) | 1.042 against 1.000; (J+φ)/Γ0 = 1.033 on rings 0.2–1 R0 |
| 0.1 | 0.08 | root rejected at λ_tip = 0.97, K = 1.0245 | 1.050 against 0.999, so 5% excess |
| 0.1 | 0.04 | root rejected at λ_tip = 0.87, K = 0.997 | 0.994 against 0.977, so 1.7% excess |

With hardening, the energy mismatch falls under refinement (5% to 1.7%), so the K bookkeeping in plastic material is right up to discretisation. With N = 0 it stays at 2–4% and does not fall, which is consistent with the non-strict convexity of the perfectly plastic Hencky solid. Neither hardened run reaches λ_tip = 1 under single-node control (the same fold as R5). A deformation-theory run with `--control arc` would give the clean K_init.

**4.6 Developer claims checked against the data [V, I].**
- R1 (step ≤ 1% at 2.5): consistent with 4.2.
- R2 at initiation: their N = 0 sequence 1.156/1.181/1.209 against mine from the first review, 1.148/1.192/1.203 with a different band and Lg. The two disagree on whether it converges. **Mesh layout alone moves K_init by about 1%,** so convergence of the N = 0 initiation cannot be decided at this resolution. The N = 0.1 sequence 1.146/1.162/1.170 does converge.
- R6 tail values at 2.0/2.5/2.6 within ±0.1 of Fig. 5: confirmed from the histories.
- R7 strain levels: confirmed (0.05 at 2.5 and h = 0.11; 0.155 at 2.6 and h = 0.06).

## 5. Identified weaknesses and limitations

**I1. The R-curve shape differs from T&H at every σ̂/σ_Y ≥ 2.5 [I]. This is the main caveat.**
- The developer calls the overshoot a problem at 2.75 and above. It is already present at 2.5 (peak 1.37 K0 at 0.44 R0, then a fall to 1.16) and at 2.6 (peak 1.59–1.62, then 1.27).
- T&H's R-curves rise monotonically (Fig. 3, N = 0.1).
- Under rising K, the toughness an experiment sees is the **peak**, not the tail. Past the peak the crack runs unstably.
- So agreement of the tail values with T&H Fig. 5 is agreement in one number, from a transient that differs in kind. It may be coincidental.
- Hypothesis: the overshoot comes from the same non-proportional pre-initiation dissipation that gives K_init > K0. T&H have neither. The N = 0.1 R-curve test in C1 checks this.

**I2. Validity range.**
- The verified range, σ̂/σ_Y ≤ 2.6, is where K_ss/K0 ≤ 1.27.
- The central hypothesis lives in the steep part, about 2.6–3.5 for N = 0.
- So this PASS covers the implementation, not the regime the sweep needs.

**Verification limits**
- Energy closure is about 80% (4.3).
- There is no mesh study for growth at σ̂/σ_Y ≥ 2.75.
- N = 0 initiation convergence is undecided at the 1% level.
- The deformation control does not reach λ = 1 with hardening.
- Small strain is used at plastic strains of 0.1–0.55.

**Validation limits, unchanged from the first review [Val]**
- No pressure-sensitive yield.
- No softening and no network locking stretch λ_L.
- No rate dependence.
- E/σ_Y = 300, against about 40 for epoxy.
- σ̂ and Γ0 standing in for network architecture is a hypothesis.

**Process.** I confirmed that Kutai picked the N = 0 normalisation option (offset treated as physical, normalise by K0, add N = 0.1) on the development thread's decision card, 2026-12-07 01:08 UTC.

## 6. Required corrections and conditions

**Before any architecture sweep or manuscript figure (conditions of this PASS):**

1. **C1. N = 0.1 growth benchmark.**
   - Reproduce T&H Fig. 3: R-curves for σ̂/σ_Y = 2.5–3.75, σ_Y/E = 0.003, N = 0.1. These are their only published R-curves, and the right test of curve shape.
   - Report whether the overshoot appears.
   - If the sweep is to use hardening, this becomes its benchmark.
2. **C2. Energy ledger.**
   - Log the external work, the stored elastic energy, the plastic dissipation and the cohesive work every step.
   - Show global closure to 2%.
   - Report the locked wake energy, so that the 20% gap in 4.3 is explained.
3. **C3. Define the toughness quantity.**
   - Define the toughness the sweep extracts: the peak K_R, the tail K_ss, or both.
   - Justify it physically: monotonic K loading in a DCB or SSY test sees the peak.
   - Use the same definition when comparing to T&H.
4. **C4. Deformation control.** Run `--deformation --control arc` with N = 0.1 to λ_tip = 1, and show K_init → K0 under refinement.

**Recommended:**
- **C5.** One growth mesh check at σ̂/σ_Y = 2.75 before any statement about that regime.
- **C6.** Label every T&H comparison in `VERIFICATION.md` as "tail value; transient differs (overshoot)".

## 7. Final review status

**PASS WITH CAVEATS** for the implementation as a small-strain J2 cohesive SSY solver, benchmarked at N = 0 and σ̂/σ_Y ≤ 2.6.
- The equations and the arc controller are correct.
- Every growth state is an equilibrium state, reproducible and independent of the control parameters to 1.5%.
- Tail values match T&H Fig. 5 within the reading error, and the K bookkeeping is right up to discretisation.

The caveats in §5 must travel with any use of these results. The code may be merged to `main`, with VERIFICATION.md carrying them. **It is not cleared for the architecture sweep** until C1–C3 are done and reviewed, because the sweep needs the hardened, steep regime and a defined toughness quantity, and neither is verified yet.
