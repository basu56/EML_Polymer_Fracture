# Verification record (FEniCSx SSY cohesive model)

Status 2026-12-06 22:05 UTC. **Check 1 passes. Check 2 is qualitative only and has open issues.**

Setup: E/σ_Y = 300, ν = 0.3, perfect plasticity (H = 0), trapezoidal law λ1 = 0.15, λ2 = 0.5,
R = 100 R0, P2 triangles, 3-point quadrature, h = 0.04 R0 in the growth band (0.02 R0 for the mesh check).

## Check 1 — elastic bulk (exact answer K = K0 at initiation and in steady state)
- K control: the crack runs (no equilibrium) at K/K0 = 1.004 (h = 0.05 R0).
- Local-opening control: K/K0 = 1.005 at initiation, 1.013 after Δa = 0.8 R0 (h = 0.04 R0).
- Result: **pass** (≤ 1.3%). The slow drift is consistent with finite R/Δa and mesh coarsening; not yet separated.

## Check 2 — Tvergaard & Hutchinson (1992), J2, N = 0
Expected (from the paper's text; figure values not yet available): growth initiates at K ≈ K0 for any σ̂/σ_Y;
little amplification for σ̂/σ_Y ≲ 2.5; steady-state K_ss/K0 rises steeply as σ̂/σ_Y → (2+π)/√3 ≈ 2.97.

| σ̂/σ_Y | K at first separation / K0 | K/K0 at end of run | Δa/R0 reached |
|---|---|---|---|
| 2.0 | 1.02 | 1.056 (still rising slowly) | 3.75 |
| 2.5 | 1.09 | ≈ 1.30 | 0.44 (run continuing) |
| 2.75 | 1.09 (h = 0.04) / 1.13 (h = 0.02) | ≈ 1.39 | 0.68 (solver stopped) |
| 2.9 | 1.11 | ≈ 1.56 | 0.56 (solver stopped) |

What agrees: amplification is small at 2.0 and grows steeply toward 2.97. What does not (yet):
1. Initiation K exceeds K0 by 2–13%, increasing with σ̂/σ_Y, and did not move toward K0 on mesh refinement.
2. Most of the rise happens within Δa ≈ 0.1–0.2 R0, then K nearly plateaus; T&H R-curves rise over ~R0.
3. Runs at σ̂/σ_Y ≥ 2.75 stop near Δa ≈ 0.6 R0 (Newton fails to open the next node).

Candidate causes, to test in this order: (i) volumetric locking of P2 triangles in perfectly plastic plane strain
(try a mixed u–p or F-bar/B-bar formulation, or crossed-triangle quads as T&H used); (ii) mesh size relative to
the cohesive-zone length; (iii) definitions of initiation and K0 against the paper's figures (need the PDF);
(iv) independent Abaqus run of `abaqus/gen_th_inp.py` (CPE4 uses B-bar, so it also tests (i)).

Until these are resolved, **no number from this model is to be used as a result**.
