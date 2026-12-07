# Physics review: Check 5 (finite-strain tests, 8-chain network, mesh defect, first map, sensitivity law)

| | |
|---|---|
| Reviewed | `dev/th-verification` at `80a21f1` (VERIFICATION.md Check 5, `tests/test_finite_homogeneous.py`, `data/verification/rev4/`); paper-folder file `21_Structure_to_Toughness_Map_and_Impact_Plan.md`, §0, §2–§4 |
| Date | 2026-12-07 |
| **Status** | **Code: PASS WITH CAVEATS. Interpretation in file 21: FAIL, revise before it goes into any figure, talk or manuscript.** |

Labels: [V] verification, [Val] validation, [I] interpretation.

## 1. What was reviewed

1. **Homogeneous finite-strain tests:**
   - Eq. 1.6 to log strain 0.54;
   - a 90° rotation;
   - the 8-chain stress against the analytic form.
2. **The 8-chain network,** placed in parallel with J2, and the 2×2 map (n ∈ {4, 25}, C_R/σ_Y ∈ {0.1, 0.3}) at σ̂/σ_Y = 3.0, N = 0.1, finite strain.
3. **The far-field corner mesh defect** and its fix.
4. **The first amplification points:** A(2.5) = 1.21 and A(3.0) = 1.90.
5. **The sensitivity law:** d ln Γss/d ln ν = −½ + g(⅔ − β_Y).

## 2. Equations and assumptions examined

- **8-chain network.** The network stress is τ_N = (C_R/3)(√n/λ_ch) L⁻¹(λ_ch/√n) dev b̄, with b̄ the total isochoric left Cauchy–Green tensor. This is Arruda–Boyce (1993), and the Cohen Padé approximant is the standard one. Placing the network in parallel with the J2 element is the Boyce–Parks–Argon / two-structure arrangement, so the network acts as a back stress on the total stress. **Correct.**
- **Network acting on total b̄.** Using the total rather than the plastic b̄ differs at O(σ_Y/E). Acceptable.
- **Sensitivity law (§4).** The chain rule applied to Γss = Γ0 A(s) is **mathematically correct**, but only if A depends on s alone. T&H's own parameter set (their Eq. 1.10) also has σ_Y/E, N and the network parameters. Crosslinking changes E and σ_Y together, so the law holds only where A is insensitive to those. That has been shown only at E/σ_Y = 333; it is untested at 30–40, the epoxy value.
- **Γ0 ∝ ν^(−1/2).** Lake–Thomas with dense packing gives Γ0 ∝ n^(1/2) ∝ ν^(−1/2). The algebra is correct.
- **σ̂ ∝ ν^(2/3).** This counts strands on a cubic lattice of spacing ν^(−1/3). See §5, I3.

## 3. Verification tests performed (by the reviewer)

1. Ran `tests/test_finite_homogeneous.py` on the branch: **all pass**.
   - Eq. 1.6: 3.2e-13.
   - Kinematics: 2.9e-5.
   - Rotation: 6.9e-13.
   - 8-chain: 5.2e-13.
2. Re-analysed `rev4/*.csv`. I averaged K over 1 R0 windows (end values oscillate by ±4% from node release), and compared:
   - the defect mesh (FS_s3.0) against the fixed mesh (MESHFIX);
   - each network case against no network on the same defect mesh.
3. Checked the first-step W_ext of every run for the size of the spurious energy.
4. Re-derived the §2 scalings and the §4 sensitivity law.

## 4. Results

**4.1 Homogeneous finite-strain tests: pass [V].** This meets the rev2 addendum requirement.

**4.2 Mesh defect: genuine, and the fix is correct [V].** At K = 0.05 K0, W_ext is 210.5–210.9 in all six defect-mesh runs, against 22.54 on the fixed mesh. The spurious energy is identical across runs to 0.2%, so the elastic bias is common-mode. But the defect-minus-fixed difference in windowed K is **not constant**:

| window (R0) | 0–1 | 1–2 | 2–3 | 3–4 | 4–5 | 5–6 |
|---|---|---|---|---|---|---|
| defect − fixed | +0.25% | +1.4% | +1.1% | +0.6% | +0.8% | +0.7% |

So comparisons on the defect mesh carry about ±0.6% noise in K, beyond the common shift.

**4.3 What the network map resolves [V].** K change from adding the network, per 1 R0 window from 0–1 to 6–7 R0, same defect mesh:

| case | ΔK/K, window by window | resolved? |
|---|---|---|
| C_R = 0.1, n = 25 | −0.5, −0.7, −0.7, −0.4, −0.7, −0.8, −0.5% | no, below the ±0.6% noise |
| C_R = 0.1, n = 4 | similar | no |
| C_R = 0.3, n = 25 | −2.0, −2.1, −1.9, −1.8, −2.0, −1.4, −1.1% | yes, marginally |
| C_R = 0.3, n = 4 | −3.2, −2.4, −2.2, −1.8, −2.1, −1.6, −1.4% | yes, marginally |
| n = 4 against n = 25 at the same C_R | ≤ 0.3% | no |

- **Resolved:** a C_R effect of about −1 to −3% in K (−2 to −6% in Γ) at C_R = 0.3σ_Y, shrinking with crack growth.
- **Not resolved:** any effect of n (locking stretch), and any effect at C_R = 0.1.

The sign (network hardening lowers Γss) agrees with T&H: hardening raises the traction ahead of the tip. The pending fixed-mesh n4/C0.3 rerun should confirm the C_R = 0.3 number.

**4.4 Amplification points [V, partial].**
- A(2.5) = 1.21 at h = 0.153 is steady.
- A(3.0) = 1.90 on the fixed mesh, but that run ended at 6.3 R0 while still drifting (−0.02 K0/R0), and the h/2 check is pending.
- **g ≈ 2.5 is a secant through two points on different meshes.** T&H Fig. 5 (N = 0.1) shows A rising steeply above s ≈ 3, so the local slope at 3.0 is likely well above 2.5.

## 5. Identified weaknesses and limitations (interpretation; these are what fail)

**I1. "The bulk network does not set quasi-static toughness" (§0, §3a) overreaches [I, Val].** The result holds only within this constitutive class and these parameters:
- **No strain softening.** The J2 + N = 0.1 bulk has no yield drop. In glassy polymers, the softening/re-hardening balance is the mechanism by which the network matters: it localises or stabilises shear bands. Estevez et al. 2000, in the project library, shows toughness depends on exactly this.
- **Hardening already present.** Power-law hardening N = 0.1 already supplies the hardening the network would add.
- **Metal-like E/σ_Y = 333.** Epoxy is 30–40, and that case stalls under finite strain (5e, unresolved).
- **Mesh-limited strains.** "Locking never engages (wake strains 2–4%)" is measured at h = Δ0. At h = 0.04 R0 the near-tip strains reached 0.55 (rev1). The strain the network sees is limited by mesh resolution, not converged.
- **Required wording:** "In a non-softening J2 (N = 0.1) solid with E/σ_Y = 333, an 8-chain network with C_R ≤ 0.3σ_Y and λ_L ≥ 2 changes Γss by ≤ 6%; n has no resolved effect [M]. Whether the network matters in a softening glass is untested."

**I2. Γ0 ∝ ν^(−1/2) (Lake–Thomas) is inconsistent with the project's own assessment [I].** File 06 and §2 of file 21 state that Lake–Thomas gives only 4–9 J/m² for epoxy strands, and that the cohesive Γ0 is likely dominated by local process dissipation (≈ 420 J/m² in Torres et al. 2018). If ≥ 95% of Γ0 is not Lake–Thomas, the −½ term describes ≤ 5% of Γ0. The ν-dependence of Γ0 is then **unknown**, not −½.

**I3. σ̂ ∝ ν^(2/3) is inconsistent with the counting used for Γ0 [I].**
- Γ0 uses Lake–Thomas areal strand density Σ = νL/2 ∝ ν√n b, which is ∝ ν^(1/2) with dense packing.
- The same counting for σ̂ = Σ f_b gives σ̂ ∝ ν^(1/2), not ν^(2/3). The ⅔ assumes a lattice of spacing ν^(−1/3), a different picture.
- With ½: neutral β_Y* = ½ − 1/(2g) ≈ 0.30, not 0.47.
- The taut fraction φ_lb ≪ 1 (file 21 §2) is likely ν-dependent, because network heterogeneity changes with cure, and it is unknown.

**I4. The "neutral point" is reported with false precision [I].** β* = a_σ̂ − 1/(2g) depends on two hypothesised exponents and on g, which is a two-point secant on a convex curve. Plausible ranges: a_σ̂ ∈ [½, ⅔], g ∈ [2, 5], and the Γ0 exponent unknown. Those give β* from about 0.2 to 0.6, and the sign of the crosslinking effect is undetermined.
- **What the FE supports:** the structure of the law. Toughness follows the competition between σ̂(ν) and σ_Y(ν), amplified by g(s). That is a useful framing [D + M].
- **What it does not support:** a numerical threshold.
- The defect law Γss ∝ (1 − φ_d)^2.7 inherits the same issues.

**I5. Labels.** §0 calls the sensitivity law "the new result". Per the project's labelling rule, it must be [H], built on [D] algebra and one [M] input (g). It also restates the project's central hypothesis (σ̂/σ_Y competition), which Estevez 2000 already frames as a time-scale competition, so the novelty claim needs care.

**Verification caveats (code)**
- The E/σ_Y = 40 finite-strain stall is unresolved. Until it is fixed, no result at epoxy-like E/σ_Y exists.
- A(2.25), A(2.75) and the h/2 check at 3.0 are pending.
- The n4/C0.3 fixed-mesh rerun is pending.
- The tail drift criterion (≤ 0.02 K0/R0) is met only marginally at 3.0.

## 6. Required corrections

1. **R5-1.** Reword file 21 §0 and §3a as in I1. Remove "the bulk network barely matters" as a general statement.
2. **R5-2.** In §4, present the law as d ln Γss/d ln ν = a_Γ0 + g(a_σ̂ − β_Y), labelled [D] structure + [H] exponents:
   - a_Γ0 unknown;
   - a_σ̂ ∈ [½, ⅔];
   - g from the completed A(s) curve, as a local slope with its range;
   - drop the single neutral value 0.47, or give it as a range;
   - drop "new result".
3. **R5-3.** Complete A(s) at 2.25, 2.5, 2.75 and 3.0 on one fixed mesh, with the h/2 check. Report the local g(s), not a secant.
4. **R5-4.** Rerun the network map on the fixed mesh: n4/C0.3 at minimum, ideally all four. Report the windowed means and the noise level.
5. **R5-5, before any network claim for epoxy.** Either add yield softening (for example a Boyce-type drop s_ss/s0 < 1) and repeat one network contrast, or state the limitation in every place the network result appears. Resolve the E/σ_Y = 40 stall, or state that all results are at E/σ_Y = 333.

## 7. Final status

- **Code: PASS WITH CAVEATS.**
  - The finite-strain update passes the homogeneous tests.
  - The 8-chain network is implemented correctly.
  - The mesh-defect fix is verified.
  - Results are usable for exploratory work at E/σ_Y = 333, N = 0.1, σ̂/σ_Y ≤ 3.0.
- **Interpretation in file 21 §0, §3a, §4: FAIL.**
  - It presents hypotheses as results (I5).
  - It generalises a constitutive-class-specific null result (I1).
  - It builds a numerical threshold on inconsistent and unsupported exponents (I2–I4).
  - Revise per R5-1 and R5-2 before any of it reaches Kutai's talk, figures or manuscript, then re-review.
