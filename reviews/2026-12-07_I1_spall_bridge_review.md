# Physics review: I1, analytic quasi-static to spall bridge

| | |
|---|---|
| Reviewed | `dev/th-verification` at `6a7ce9e`: `analysis/impact_bridge.py`, `figures/fig_impact_bridge.png`, file 21 §5 "I1 result" |
| Date | 2026-12-07 |
| **Status** | **PASS WITH CAVEATS** as a labelled illustration. Claim (3) must be revised (R7-1); claim (2) must be restated (R7-2). |

## 1. What was reviewed
- **The model.**
  - Toughness at rate: Γss(ε̇) = Γ0·A(s(ε̇)).
  - Rate law: s(ε̇) = s_qs(1 + m_σ̂ ln(ε̇/ε̇_qs))/(1 + m_Y ln(ε̇/ε̇_qs)).
  - Spall: Grady brittle, P_s = (3ρc E′Γss ε̇)^(1/3).
  - Two notional networks: H (s = 2.9, Γ0 = 100 J/m²) and L (s = 2.4, Γ0 = 130 J/m²).
- **The three claims under review:**
  1. With equal rate sensitivities the ranking never reverses.
  2. The reversal rate depends very strongly on Δm.
  3. A Pepper-type reversal needs nearly matched sensitivities, and a DCB rate series would discriminate.

## 2. Equations and assumptions
- **Grady form and K_c² = E′Γss are correct** (Grady 1988 brittle; plane strain).
- **Grady contributes nothing to the ranking.** At equal ε̇, P_s^H/P_s^L = (Γss^H/Γss^L)^(1/3). So the bridge is a statement about Γss at rate, and the spall layer only rescales it. The figure axis already says this, and the text should too.
- **The rate law is [H].** It is a log-linear (Eyring-like) shift of σ_Y and σ̂, and it is labelled as such.
- **Unlabelled assumptions that need labels:**
  - The quasi-static, rate-independent A(s) is applied at spall rates. This ignores inertia and the fact that tip strain rates are far above the macroscopic ε̇.
  - Steady state is reachable within a fragment.
    - Check with H at 1e5/s: R0 ≈ EΓ0/(3π(1−ν²)σ_Y²) is about 4 µm, and steady state needs a few R0, so about 20 µm.
    - The Grady fragment size is about 0.5 mm.
    - So steady state is plausible. State it as an assumption.

## 3. Verification tests (by the reviewer)
- I re-implemented A(s) with the same interpolation (log-log, with a ramp to 1 at s = 2.0) and the same rate law, using an independent script.
- I reproduced the crossover rates: none at Δm = 0.002; 9e5/s at Δm = 0.005; 1.5/s at Δm = 0.01. These agree with the developer's 7e5/s and 1/s within the grid resolution.
- I varied Γ0 with everything else fixed:
  - Γ0^H = Γ0^L gives **no reversal at any Δm**.
  - Γ0^H = 50 gives a reversal already at quasi-static rates.

## 4. Results
- **What sets the reversal.** Both networks' s are multiplied by the same factor f(ε̇) = (1 + m_σ̂L)/(1 + m_Y L). A reversal occurs at the f* where A(2.9 f*)/A(2.4 f*) = Γ0^L/Γ0^H.
  - Here f* ≈ 0.945, reached at s_H = 2.74 and s_L = 2.26, for every Δm.
  - So f* is set entirely by the Γ0 ratio [C] and s_qs [C].
  - Δm only maps f* to a rate. Because the law is logarithmic, that mapping is exponential in about 1/Δm.
- **Claim 1** is correct, but it is an identity: f = 1 for all ε̇.
- **Claim 2** is correct arithmetic. The "very strong dependence" is a property of the assumed log rate law, not a finding.
- **A reversal needs Γ0^H < Γ0^L, i.e. the Γ0 ordering opposite to the s ordering.** With equal Γ0, H stays tougher at every rate, because A rises with s and f is common to both networks.
  - The quasi-static ratio chosen here is Γss^H/Γss^L = 1.13, so a small shift reverses it.
- **Extrapolation.** At the reported crossovers, s_L = 2.26 sits at the edge of the FE range and s_H = 2.74 sits inside it. So the ramp below 2.25 does not drive the reported numbers, but only marginally. The 4% mesh uncertainty in A(3.0) (R6-4) shifts A(2.9), and with it f*.
- **Pepper et al. 2018** has a quasi-static Γ ratio of about (2.07/1.02)² ≈ 4.1. The verified A range (1 to 1.91) cannot produce a factor-4 change in ranking from the A term alone. A Pepper-type reversal therefore requires either s > 3.0 (unverified) or a different mechanism (dynamic, or a different spall law). This bridge cannot represent it within the verified range.

## 5. Weaknesses
- The reversal and its rate are set by the illustrative choices: the Γ0 ratio, s_qs and the log rate law.
- Grady brittle under-predicts spall by 3–7×. Using it for ranking assumes that the missing mechanism scales equally for both networks. Label this [H].
- The quasi-static A is applied at dynamic rates; see §2.

## 6. Required corrections
1. **R7-1, claim 3.**
   - Replace "needs nearly matched sensitivities" with: "within this model a reversal requires Γ0 ordered opposite to s_qs [C]. The reversal point f* is set by the Γ0 ratio; Δm sets only the rate."
   - Add: "Pepper's quasi-static Γ ratio of about 4 exceeds what the verified A range can reverse, so this bridge does not explain that datum."
   - The DCB rate-series suggestion can stay. It measures m_Y and the rate dependence of Γss directly.
2. **R7-2, claim 2.** State that the exponential sensitivity comes from the assumed log rate law. Add a panel or a table showing f* (or the crossover rate) against Γ0^L/Γ0^H, because that, not Δm, is the controlling parameter.
3. **R7-3.** Label the quasi-static A at dynamic rates [H], add the steady-state-within-fragment estimate, and say in one line that the Grady layer adds nothing to the ranking.

## 7. Final status
- **Algebra and code: PASS** (reproduced independently).
- **Interpretation: PASS WITH CAVEATS** after R7-1 to R7-3. No re-review is needed if the edits are made as worded.
- **Verification / validation / interpretation:**
  - Verified: the arithmetic and the A interpolation.
  - Not validated: the rate law and the spall law (both [H]).
  - Interpretation: limited to "how reversal depends on parameters within this model".
