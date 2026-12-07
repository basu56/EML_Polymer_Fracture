# Physics review: Ree-Eyring regularisation of softening (VERIFICATION §5i)

| | |
|---|---|
| Reviewed | `dev/th-verification` at `d7579d6` (`c778031` Eyring flow, `e0de582` log-space return; §5i) |
| Date | 2026-12-07 |
| **Status** | **Regularisation: FAIL** against the 3% h vs h/2 criterion, as the developer reports. **Interpretation: PASS WITH CAVEATS** after R8-1. No network effect is claimed, which is correct. |

## 1. What was reviewed
- **The flow law:** Ree-Eyring overstress with σ_c = 0.04σ_Y, softening d = 0.1, p_s = 0.15, N = 0, s = 2.75.
- **The runs:** two loading rates (Λ = 1e-2 and 1e-4), h vs h/2 for n4/C0.3, and a same-mesh comparison of no network, n4 and n25.
- **The homogeneous test (6):** exact at both rates. I read the results; I did not re-run them.

## 2. Equations and assumptions
- **Ree-Eyring rate law:** σ_flow rises by σ_c ln(rate ratio). At 100×, that is 0.04 × 4.6 = 0.18σ_Y. The arithmetic is correct.
- **The log-space return avoids overflow.** This is a numerical detail and is acceptable.

## 3. Verification (reviewer)
- Read the K(Δa) tables in §5i and checked them for consistency with the earlier verified curves.
- Checked the developer's reading against the N = 0 benchmark (T&H Fig. 5; rev1 review).

## 4. Results
- **Λ = 1e-2:** unbounded and mesh-dependent. FAIL.
- **Λ = 1e-4:** bounded, but h/2 sits 5–8% above h in K (10–16% in Γ). FAIL on the 3% criterion.
  - The h/2 gap is stable rather than growing.
  - Its sign is opposite to the non-softening mesh trend (R6-4: finer mesh gives lower Γ). That points to residual localisation rather than ordinary discretisation error.
- **The K at h is a peak, not a tail:** 1.414 at 1 R0 decays to 1.324 at 5 R0. The −2% network comparison at 1 R0 is therefore a K_peak comparison, a secondary measure under C3.
- **The developer's reading needs a correction [I], R8-1.**
  - "Effectively non-softening, back to §3a" is not quite right. §3a uses N = 0.1, where A(2.75) = 1.45, which gives K ≈ 1.20. The Λ = 1e-4 runs reach K ≈ 1.4, well above that.
  - After the drop the softening runs are N = 0, so the right reference is the N = 0 curve. T&H Fig. 5 gives about 1.5–1.6 at s = 2.75.
  - A peak near 1.4 to 1.45 is consistent with N = 0 at a slightly lower s_eff. That implies net rate strengthening of only a few per cent at the tip, not 0.18σ_Y: the tip rate ratio is well below 100.
  - So the reading should be: "net flow stress ≈ σ_Y, perfectly plastic. The network is a minor correction, as in the non-softening class."

## 5. Weaknesses
- Only one σ_c, one d and one p_s were tried.
- Net softening at the tip was never measured directly. The argument that rate strengthening outweighs the drop is inferred, not logged.

## 6. Cleaner discriminating tests than gradient plasticity (recommended before bringing options to Kutai)
1. **Homogeneous ellipticity check.** This costs minutes and needs no FE.
   - Using the existing homogeneous driver, run simple shear and plane-strain tension for none, n4/C0.3 and n25/C0.3 (d = 0.1, p_s = 0.15, rate-independent).
   - Report the minimum of the net tangent dτ/dγ_p and the strain interval over which it is negative.
   - For J2 with normality, plane-strain localisation needs a negative tangent (Rice 1976).
   - If the network never removes the negative interval (the initial softening slope is d/p_s ≈ 0.67σ_Y per unit p, against the network's tangent at small stretch), then the network cannot regularise the yield drop with any mesh. That answers the R6-3 question analytically.
   - It also gives the critical C_R, or d/p_s, at which the network does regularise. That is a clean architecture-level statement.
2. **Network effect as a same-mesh difference at h and at h/2.** Repeat the no-network vs n4 pair at h/2 for Λ = 1e-4.
   - If the difference is the same on both meshes (≈ −2%), the network effect is robust as a difference even though the absolute K is not converged. This applies the R6-4 logic.
   - It costs two runs, both already set up.
3. **A hypothesis to state, not yet to compute [H].** In a softening and re-hardening solid, a propagating shear band has a mesh-independent drawing stress, set by the Maxwell construction on the homogeneous τ(γ) curve (cf. G'Sell / Hutchinson & Neale for necks).
   - If the tip plastic zone is controlled by band propagation, then the relevant ratio is s_eff = σ̂/σ_draw(n, C_R). The network then enters toughness through σ_draw, read from the verified A(s).
   - That gives a network prediction without resolving the localisation. Test 1 supplies σ_draw directly.
- **Gradient plasticity:** keep it as the fallback. It adds an internal length that has no measured value for epoxy, which would be a new [C] parameter in the paper.

## 7. Final status
- **Regularisation by Eyring (σ_c = 0.04σ_Y): FAIL** (mesh criterion), as reported.
- **No network claim: correct.**
- **Interpretation: PASS WITH CAVEATS** after R8-1 (use the N = 0 reference, not §3a).
- **Recommended next:** tests 1 and 2 above before choosing gradient plasticity. Test 1 is analytic and decides whether the question needs a regulariser at all.
