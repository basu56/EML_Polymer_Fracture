# Physics review gate

Every new model, calculation or computational implementation is reviewed by an independent Physics Review Agent before it reaches `main`. This workflow was set by Kutai on 2026-12-06.

## Roles
- **Development.** Derives the model, implements it, runs it, and opens the work on a branch with its own verification record.
- **Review.** Re-derives the equations and re-runs the key checks itself. It looks for errors and does not take the developer's confidence or verification claims at face value.

## What is checked
- **A. Physical consistency.** Are the governing equations, assumptions, constitutive relations and mechanisms right, and is the model used inside its range of validity?
- **B. Mathematical consistency.** Derivations, dimensions, boundary and initial conditions, scalings, and any missing terms.
- **C. Computational verification.** Does the implementation match the equations? Is it checked against analytic results and benchmarks? Are mesh, increment and convergence studied? Can discrepancies with the literature be explained?
- **D. Interpretation.** Do the results support the claims? Is any hypothesis stated as fact? Are there alternative explanations?

Three things are kept separate throughout: **verification** (solving the intended equations correctly), **validation** (do the equations represent the material) and **interpretation** (do the results support the conclusions). Passing a benchmark does not validate a constitutive model.

## Status
- **PASS.** Physics and numerics are adequately checked against the stated verification criteria.
- **PASS WITH CAVEATS.** Usable for exploratory work, with the listed limitations documented wherever the results are used.
- **FAIL.** A fundamental physical, mathematical or numerical problem. The developer revises, then the work is reviewed again. A failed review is never silently overridden.

When the developer and the reviewer still disagree, both interpretations are written down and the question goes to Kutai.

## Report (one per model or implementation, in this folder)
Each report has seven sections:
1. What was reviewed.
2. Governing equations and assumptions examined.
3. Verification tests performed.
4. Results.
5. Weaknesses and limitations.
6. Required corrections.
7. Final status.

Reports are named `YYYY-MM-DD_<topic>_review.md`. The reviewer's diagnostic scripts go in `tools/`, and its run logs in `data/`.

## Log
| Date | Item | Status | Report |
|---|---|---|---|
| 2026-12-07 | SSY cohesive model, T&H 1992 verification (main `f35042d`) | **FAIL** | [2026-12-07_TH1992_SSY_review.md](2026-12-07_TH1992_SSY_review.md) |
| 2026-12-07 | Revision 1 (`dev/th-verification` `2fd86e3`) | **PASS WITH CAVEATS** (N = 0 benchmark, σ̂/σY ≤ 2.6; not cleared for the sweep until C1–C3) | [2026-12-07_TH1992_SSY_rev1_review.md](2026-12-07_TH1992_SSY_rev1_review.md) |
| 2026-12-07 | Revision 2, C1–C3 (`dev/th-verification` `a19815b`) | **PASS WITH CAVEATS**: sweep cleared for N = 0.1, σ̂/σY ≤ 3.0; > 3.0 not verified (model 30–45% above T&H Fig. 3) | [2026-12-07_TH1992_SSY_rev2_review.md](2026-12-07_TH1992_SSY_rev2_review.md) |
| 2026-12-07 | Check 5 (`80a21f1`): finite-strain tests, 8-chain network, mesh fix, first map, sensitivity law (file 21) | **Code: PASS WITH CAVEATS. Interpretation in file 21: FAIL (revise R5-1, R5-2)** | [2026-12-07_Check5_network_map_review.md](2026-12-07_Check5_network_map_review.md) |
| 2026-12-07 | Check 5 revisions (`ac0a7e8`, file 21 v2): fixed-mesh A(s), network rerun, softening option | **PASS WITH CAVEATS** (R6-1, R6-2 wording; softening exploratory, R6-3 tests requested) | [2026-12-07_Check5_rev_review.md](2026-12-07_Check5_rev_review.md) |
| 2026-12-07 | I1 analytic spall bridge (`6a7ce9e`) | **PASS WITH CAVEATS** (algebra PASS; claims 2–3 revised, R7-1 to R7-3) | [2026-12-07_I1_spall_bridge_review.md](2026-12-07_I1_spall_bridge_review.md) |
| 2026-12-07 | Eyring regularisation of softening (`d7579d6`, §5i) | **Regularisation FAIL** (mesh criterion); interpretation PASS WITH CAVEATS (R8-1); tests recommended before gradient plasticity | [2026-12-07_Eyring_regularisation_review.md](2026-12-07_Eyring_regularisation_review.md) |
| 2026-12-07 | R8 tests (`53c8c78`, §5j): ellipticity, same-mesh network difference, N = 0 baseline | **Test 1 PASS; Test 2 PASS WITH CAVEATS; finite-strain N = 0 at 2.75 FAIL** (R9-1); reviewer withdraws part of R8-1 | [2026-12-07_R8_tests_review.md](2026-12-07_R8_tests_review.md) |
| 2026-12-07 | Sourced network exponents (`817d864`, file 21 §4b v3) | FAIL, then **PASS WITH CAVEATS** on re-review (`559adba`): strand count fixed; Espuche read as initiation, so a_Γ0 ≈ −0.8, and a_σ̂ is unsourced | [2026-12-07_network_exponents_review.md](2026-12-07_network_exponents_review.md) |
| 2026-12-07 | Manuscript v0.1 (`68ce4c6`, branch claude/project-thread-3oshse) | FAIL, then **PASS WITH CAVEATS** on re-review of v0.2 (`18c0424`; M11 minor: 1.91 → 1.84 in §3.5) | [2026-12-07_manuscript_v0.1_review.md](2026-12-07_manuscript_v0.1_review.md) |
| 2026-12-07 | Manuscript v0.5 Introduction + Fig. 1 schematic (`5a971dc`) | **PASS WITH CAVEATS** (I1–I11 wording/citations/figure labels; no re-review) | [2026-12-07_manuscript_v0.5_intro_review.md](2026-12-07_manuscript_v0.5_intro_review.md) |
