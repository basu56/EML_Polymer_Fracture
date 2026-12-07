# EML_Polymer_Fracture — polymer network architecture → fracture (quasi-static and spall): computations

Research code for an Extreme Mechanics Letters special-issue study (in preparation).
Mechanics first, ML later: nothing here is validated against experiment yet.

## Contents
- `ssy/ssy_cohesive.py` — small-scale-yielding (SSY) boundary-layer model of mode-I crack growth:
  plane strain, half model, remote K field on r = R, trapezoidal cohesive law (Γ0, σ̂) on the ligament,
  J2 elastic–plastic bulk (small strain, linear hardening H; H = 0 is perfect plasticity).
  Phase A: K control up to a tip opening of λ = 0.5. Phase B: local-opening control (the opening of the
  next ligament node is prescribed and K is solved for), so stable and unstable parts of the R-curve
  are both traced.
- `VERIFICATION.md` — verification cases and results.

## Model status (read before using results)
The cleared range of every option is in the validity table of `VERIFICATION.md` ("Validity range of the SSY model").
- Core model (`--finite`, power-law hardening N, `--control arc`, `R_over_R0 1000`): cleared for σ̂/σ_Y ≤ 3.0 at N = 0.1
  (finite strain); see the table for N = 0.
- `--soft`, `--p_soft`, `--vp_law` (power-law overstress and Eyring, `--vp_m`, `--vp_Lambda`, `--vp_sc`) and
  `--unload_at`: **exploratory**. The code passes homogeneous tests 4–6; crack-tip results are withdrawn (§5g–§5k);
  softening is not regularised.
- Network options (`--CR`, `--n_chain`, 8-chain back-stress): **minor correction** (−1 to −3% in K). Quote only as
  same-mesh differences (review R6-4).
- `analysis/impact_bridge.py`: [H] illustration (review I1 PASS WITH CAVEATS, R7). `analysis/network_exponents.py`:
  literature-sourced exponents, cleared as labelled (review 27).
- Review reports: `reviews/`.

## Units
σ_Y = 1, Γ0 = 1. K0 = [EΓ0/(1−ν²)]^½. R0 = EΓ0/[3π(1−ν²)σ_Y²].

## Run
```
conda env create -f environment.yml   # or micromamba
python ssy/ssy_cohesive.py --shat 2.5 --out runs/TH_s2.5
```
- `data/verification/` — run histories (CSV) and parameters (JSON) behind VERIFICATION.md.

## Review gate
Nothing reaches `main` without an independent physics review. See `reviews/README.md` for the workflow and the review log.
Current status of the T&H verification code: **PASS WITH CAVEATS** (revision 2, 2026-12-07): exploratory sweep cleared for N = 0.1, σ̂/σY ≤ 3.0. See `reviews/2026-12-07_TH1992_SSY_rev2_review.md`.
