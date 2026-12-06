# Verification record (FEniCSx SSY cohesive model)

Status 2026-12-06 22:05 UTC. **Check 1 passes. Check 2 is qualitative only and has open issues.**

Setup: E/σ_Y = 300, ν = 0.3, perfect plasticity (H = 0), trapezoidal law λ1 = 0.15, λ2 = 0.5,
R = 100 R0, P2 triangles, 3-point quadrature, h = 0.04 R0 in the growth band (0.02 R0 for the mesh check).

## Check 1 — elastic bulk (exact answer K = K0 at initiation and in steady state)
- K control: the crack runs (no equilibrium) at K/K0 = 1.004 (h = 0.05 R0).
- Local-opening control: K/K0 = 1.005 at initiation, 1.013 after Δa = 0.8 R0 (h = 0.04 R0).
- Result: **pass** (≤ 1.3%). The slow drift is consistent with finite R/Δa and mesh coarsening; not yet separated.

## Check 2 — Tvergaard & Hutchinson (1992), J2, N = 0 (paper now read, 2026-12-06 23:45)

Their setup (verified in the PDF): σ_Y/E = 0.003 (E/σ_Y = 333; ours 300, which they show matters little), ν = 0.3,
δ1/δc = 0.15, δ2/δc = 0.5 (same as ours), finite-strain J2, crossed-triangle quads, element size Δ0 = 10 δc
(R0/Δ0 ≈ 9; ours R0/h = 25), outer radius 2000–9000 Δ0, crack-tip node opening controlled (as ours).
R0 = EΓ0/[3π(1−ν²)σ_Y²] (their Eq. 1.9; same as ours).

Reference values for N = 0, read by eye from their Fig. 5 (±0.1 in K/K0): K_ss/K0 ≈ 1.02 (σ̂/σ_Y = 2.0), 1.2 (2.5),
1.3 (2.6), 1.5 (2.7), 1.9 (2.8), ≈ 3–5 (2.85), vertical just below 2.9 in the plot (2.97 in the text).
Their Fig. 3 (N = 0.1) shows R-curves starting at K = K0 and, for σ̂/σ_Y = 3.0, levelling off within ≈ 0.3 R0, so
an early plateau is expected for moderate σ̂/σ_Y; it is not an error.

| σ̂/σ_Y | first separation K/K0 (P2 / P2–P1) | K/K0 at end, P2 | K/K0 at end, P2–P1 | T&H K_ss/K0 |
|---|---|---|---|---|
| 2.0 | 1.02 / running | 1.056 (Δa 3.8 R0) | running | ≈ 1.02 |
| 2.5 | 1.09 / 1.10 | 1.34 (0.64 R0) | running | ≈ 1.2 |
| 2.75 | 1.09 / 1.11 | 1.39 (0.68 R0) | 1.72 (0.32 R0, still rising) | ≈ 1.6 |
| 2.9 | 1.11 / 1.11 | 1.56 (0.56 R0) | 1.75 (0.52 R0, still rising) | very large (near asymptote) |

Reading:
1. **Locking matters.** Plain P2 under-predicts amplification near the asymptote (1.39 vs ≈ 1.6 at 2.75); the
   locking-free P2–P1 run reaches and slightly exceeds the T&H level at 2.75 (1.72 vs ≈ 1.6), part of which may be the initiation offset in item 2. Use P2–P1 (`--mixed`) from now on.
2. **Initiation is ~10% high in both formulations** (T&H: K0). Unexplained. Candidates: (i) T&H is finite strain, ours
   small strain (blunting changes near-tip constraint); (ii) the initiation step jumps the tip opening from λ = 0.5 to 1
   in one controlled step; (iii) a J-integral check on near and far contours at initiation would separate a
   bookkeeping error from real pre-initiation dissipation. To do.
3. **Runs stall at Δa ≈ 0.3–0.7 R0** for σ̂/σ_Y ≥ 2.5, before steady state near the asymptote. Needs a better
   path-following scheme (e.g. arc length on the tip-node opening, as T&H's Rayleigh–Ritz control).
4. P2 at 2.0–2.5 sits *above* T&H by 0.03–0.14; the P2–P1 runs at 2.0, 2.5, 2.6 (running) will show whether that
   is also locking.

Status: **partial agreement**. Steady-state level near σ̂/σ_Y = 2.75 matches with P2–P1; initiation offset and the
stall are open. Still no model number is to be used as a result.

Figure: `figures/fig_TH_verification.png` — (a) R-curves; (b) K at end of run vs T&H Fig. 5 (N = 0), runs with
Δa ≥ 0.25 R0 only.
