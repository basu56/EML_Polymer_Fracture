# Physics review: sourced network exponents (file 21 §4b v3)

| | |
|---|---|
| Reviewed | `dev/th-verification` at `817d864`: `analysis/network_exponents.py`, `figures/fig_exponents.png`, file 21 §4b v3 |
| Date | 2026-12-07 |
| **Status** | **FAIL**, needing revision: a strand-counting error (R10-1) and the initiation versus steady-state mapping in claim 3 (R10-2). Claims 4 and 5 are PASS WITH CAVEATS. The fixes are small; re-review is limited to the changed numbers and wording. |

## 1. What was reviewed
- **Claim 1:** Miller–Macosko strand densities for Vallo 1993 (DGEBA/EDA, r = 0.6–1.4) and Mayr 1998 (monoamine/diamine swaps).
- **Claim 2:** β_Y slopes from Vallo, Mayr, Espuche 1995 and Lesser & Kody 1997.
- **Claim 3:** the chain-rule inversion using Espuche's dlnG_Ic/dlnν.
- **Claim 4:** the Mayr activation volume and the rate sensitivity it implies.
- **Claim 5:** the yield-drop parameters, and C_R/σ_Y from the rubbery modulus.
- **Source values were not re-read.** The PDFs are in Kutai's uploads folder, which this thread does not have. The digitized and tabulated values are taken as given. Everything computed from them was checked.

## 2. Equations and assumptions
- **Miller–Macosko recursion (A2 epoxy, B2/B4 amine sites).** X = P(F_B^out) = 1 − p_B + p_B[1 − p_A + p_A(ρ2 X + ρ4 X³)]. **Correct.**
- **Effective strands.** Scanlan's count of m/2 strands per junction with m ≥ 3 infinite arms is correct in form. But the arm-infinite probability is coded as q = p_B(1 − X). **It must be q = 1 − X**, because X already includes the unreacted branch (1 − p_B). The code double-counts p_B.
- **Lesser:** β_Y = α(φ/M_c)/σ_Y from σ_Y = σ_Tg + α(T_g − T), with Fox T_g and ν ∝ 1/M_c. **Correct.**
- **Mayr rate sensitivity:** dσ/dln ε̇ = 2kT/v with σ = 2τ (Tresca). With von Mises (σ = √3τ) it is 13% lower. **State which convention Mayr's v uses.**
- **Rubbery-modulus estimate:** C_R(RT) = G′_rub·298/(T_g + 30 + 273), an entropic temperature scaling [C]. Acceptable as labelled.

## 3. Verification (reviewer)
- I re-ran the script with the original and with the corrected q, at p_lim = 1.0 and 0.95.
- I recomputed the Espuche slopes, the Mayr rate numbers and the chain-rule inversion by hand.

## 4. Results
- **Stoichiometric DGEBA/EDA: 3170 mol/m³** (2.64 mol/kg × 1200). **Correct**, and unaffected by the error because p_B = 1.
- **The error matters wherever p_B < 1**: amine excess (p_B = p_lim/r) and the 97% and 95% variants.

  | Vallo, p_lim = 1 | r = 1.2 | r = 1.4 | β (lower yield), amine excess | β (upper yield), amine excess |
  |---|---|---|---|---|
  | as coded | 1999 | 1051 | 0.087 | 0.039 |
  | **corrected** | **2864** | **2316** | **0.30** | **0.13** |

  - At p_lim = 0.95, the corrected amine-excess β_L is 0.19 (coded 0.070).
  - The epoxy-excess side is unchanged at p_lim = 1 (β_L 0.095).
  - The Mayr series is unchanged at p = 1 (0.100 and 0.064). At 0.95 it is almost unchanged (0.070 and 0.048).
  - So the **Vallo lower-yield range "0.07–0.10" becomes 0.08–0.30**, depending on the side of stoichiometry.
- **Espuche (Table 2), reproduced:** dlnG_Ic/dlnν = −0.79, dlnK_Ic/dlnν = −0.44, β_Y = 0.22. C_R/σ_Y = 0.091 / 0.056 / 0.029 for M0 / M30 / M60.
- **Mayr rate, reproduced:** 2kT/v = 3.7 MPa per e-fold, m_Y = 0.032–0.053. Consistent with the Eyring σ_c = 0.04.
- **Chain-rule inversion, reproduced:** a_σ̂ = β_Y + (−0.79 − a_Γ0)/g gives −0.10, 0.07 and 0.13 at g = 0.9, 1.9 and 3.2 for a_Γ0 = −½. Counting with a_σ̂ = ½ predicts +0.03 at g = 1.9, the wrong sign. **The arithmetic is correct.**

## 5. Challenges to the interpretation
1. **K_Ic as Γss (claim 3) is the weak link.**
   - In the T&H framework, initiation happens at about Γ0 (K ≈ 1.1–1.2 K0 at N = 0.1, by the J argument). The amplification g(a_σ̂ − β_Y) acts only on the steady-state or plateau toughness.
   - A K_Ic from a sharp-crack SENB or CT test on a brittle glassy epoxy is normally the load at unstable initiation, and the crack then runs. If Espuche's K_Ic is an initiation value, dlnG_Ic/dlnν ≈ a_Γ0 + (a small term from the weak s-dependence of initiation). The data then give a_Γ0 ≈ −0.8 directly and say almost nothing about a_σ̂.
   - That is reading B with a_Γ0 ≈ −0.8, not −1 to −1.7, and without any need for a large T − T_g dissipation.
   - So the inversion for a_σ̂ is valid **only if** G_Ic is a plateau value. That needs Espuche's test method and crack-growth mode (stable or stick-slip, arrest values). Check it in the PDF, and state it.
2. **A third reading the review must add: (C), ν acts on σ̂ and σ_Y together through T_g,** so a_σ̂ ≈ β_Y and s does not change with ν. Then dlnG/dlnν ≈ a_Γ0 at any g. This reading follows from the developer's own claim 2 (ν acts on σ_Y via T_g), applied to a cohesive strength that is itself a glassy-state property. It cannot be told apart from A or B using G_Ic alone.
3. **The parameters are coupled.** In our cohesive law Γ0 = ½σ̂δ_c(1 − λ1 + λ2), so a_Γ0 = a_σ̂ + a_δc. Readings A and B are not independent choices: A (a_σ̂ ≈ 0) with a_Γ0 ≈ −0.8 requires the separation length δ_c to fall steeply with ν. State this.
4. **Does the R-curve discriminate? Yes, with a qualification.**
   - Initiation gives a_Γ0. The plateau-to-initiation ratio gives g(a_σ̂ − β_Y).
   - But dense epoxies often grow cracks by stick-slip or unstable fracture, so a measured R-curve may not exist. Arrest toughness K_a, from stick-slip, is an alternative lower-bound observable.
   - A second discriminator that needs no R-curve: **temperature at fixed ν.** In readings A and C, toughness follows (T_g − T) through σ_Y. In reading B, it follows dissipation tied to T − T_g.
5. **β_Y spread.** The fixed-chemistry (Mayr) value is 0.03–0.10. The values through T_g (Lesser, Espuche, Vallo-amine corrected) are about 0.2–0.4. The T_g-mediated interpretation is supported [L + D]. Keep the two classes as separate rows, not one range.
6. **Claim 5.** With d/p_s ≈ 3–10, the ellipticity criterion needs C_R ≈ 0.8–2.7σ_Y, against an entropic 0.03–0.09. So the conclusion that the drop does not disappear because of entropic hardening follows.
   - Qualification: glassy strain-hardening moduli fitted in the literature are known to exceed the rubbery entropic value [not verified in library].
   - So say "not *entropic* hardening". Do not imply that no hardening mechanism could regularise.

## 6. Required corrections
1. **R10-1.** In `strands_per_B4`, set q = 1 − X. Re-run, and update the strand densities, the β values (Vallo amine-excess side and the p_lim < 1 variants) and fig_exponents.
2. **R10-2.** Rewrite claim 3:
   - State whether Espuche's G_Ic is an initiation or a plateau value.
   - If initiation, report a_Γ0 ≈ −0.8 as the primary inference, and the a_σ̂ inversion as conditional.
   - Add reading C (a_σ̂ ≈ β_Y through T_g) and the coupling a_Γ0 = a_σ̂ + a_δc.
   - Keep the R-curve discriminator, add arrest toughness and the temperature test, and label all of them [H].
3. **R10-3.** Split β_Y into fixed-chemistry and T_g-mediated rows. State the σ = 2τ convention for Mayr.
4. **R10-4.** Claim 5: change the wording to "not entropic hardening".

## 7. Final status
**FAIL**, needing revision: an implementation error in the strand counting, and claim 3 rests on an unstated initiation = Γss mapping.
- The stoichiometric strand density, the Espuche, Lesser and Mayr numbers, and the chain-rule arithmetic are verified.
- Claims 4 and 5: PASS WITH CAVEATS.
- Re-review covers only the R10-1 numbers and the R10-2 wording.

## Re-review (15:30Z): `559adba`, file 21 §4b v3.1
- **R10-1 met.** The code now has q = 1 − X. The numbers match the reviewer's: Vallo ν = 2864 and 2316 at r = 1.2 and 1.4; amine-excess β_L = 0.30 at p = 1 and 0.19 at p = 0.95.
- **R10-2 met.**
  - Espuche's values are K_Ic,init. M0 and M10 show stick-slip (K_Ia = 0.46); M30–M70 grow stably.
  - The text has been rewritten. Reading B (a_Γ0 ≈ −0.8) is now the direct reading. Reading C has been added. The coupling is stated, giving a_δc ≈ −1.0 for B+C (checked: −0.8 − 0.22). Reading A and the a_σ̂ inversion are now conditional on a plateau value.
  - The conflict between Espuche's text and Table 2 is flagged correctly.
  - A note for future work: because M30–M70 grow stably, Espuche's references 18 and 19 may hold R-curve or plateau data, which is the discriminator in §5.4.
- **R10-3 and R10-4 met:** β_Y is in two rows, the σ = 2τ convention is stated, and the text says "not entropic hardening".
- **Status: PASS WITH CAVEATS.**
  - The exponents may be cited as labelled: β_Y as [L+D] in two classes; a_Γ0 ≈ −0.8 as [D, H] conditional on initiation ≈ Γ0.
  - a_σ̂ stays unsourced.
  - The difference between the two Vallo branches stays open.

## Addendum (16:05Z): Yamini & Young 1980 Part 2, used as evidence for reading C (file 21 §4b ii-b)
The reviewer read the paper (Eqs. 2–5, Table I, Figs. 8–9).

**How σ_c was obtained:**
1. σ_c is not a measured strength. It is the *elastic* singular stress at a fitted distance c: K_Ic = σ_c√(2πc).
2. c is the single fitting parameter. It is found by fitting the blunt-crack ratio K_IB/K_Ic against (ρ/2c)^½.
3. ρ is taken as the Dugdale CTOD, ρ = ε_y·(K/σ_y)².
4. The reference K_Ic is the value at −60 °C, while σ_Y in the ratio is at 25 °C. The authors say 25 °C is arbitrary.

**Consequence.** σ_c/σ_Y = [2π c/(K_Ic/σ_Y)²]^(−½).
- The ratio is constant exactly when c scales with the plastic-zone length (K/σ_Y)², i.e. when the blunting data of the different formulations collapse in Dugdale-normalised variables.
- Reviewer check: c/(K_Ic/σ_Y)² = 0.0154, 0.0146 and 0.0161 for 9.8, 12.3 and 14.7 phr.
- So "σ_c/σ_Y ≈ 3.2, constant" is a restatement of "the critical distance scales with the plastic-zone size". It is not an independent measurement of a cohesive strength.
- Also, an elastic stress at c is not the peak traction σ̂ of our cohesive law. Their 3.2 cannot be compared with T&H's s or with the Prandtl limit of 2.97 as if it were.

**What the paper does support [L].** K_Ic,i against σ_Y falls on a single master curve across composition, temperature and rate (Fig. 8). Toughness is therefore controlled mainly through σ_Y, i.e. blunting, at fixed chemistry. That is consistent with readings B and C, and with any reading in which ν acts through σ_Y. It does not single out C.

**Required wording (R11-1).**
- Downgrade "direct support for reading C" to: "consistent with C [L, indirect]. The constancy of σ_c/σ_Y follows from the analysis whenever c ∝ (K/σ_Y)². It is not an independent cohesive-strength measurement."
- Replace caveat 2 (Prandtl ceiling) with this circularity, and with the mismatch between elastic σ_c and cohesive σ̂.
- Note the temperature mismatch (K_Ic at −60 °C, σ_Y at 25 °C).
- Keep caveat 3 (composition and ageing are confounded).
- Keep the Fig. 8 master curve as the paper's usable result.

**Status: PASS WITH CAVEATS** after R11-1. No re-review is needed if the edits are worded as above.
