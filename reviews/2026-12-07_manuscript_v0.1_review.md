# Physics review: living EML manuscript v0.1

| | |
|---|---|
| Reviewed | `claude/project-thread-3oshse` at `68ce4c6`: `manuscript/main.tex` (all sections, captions, Tables 1–2) |
| Date | 2026-12-07 |
| **Status** | **FAIL**, needing revision. The data and verified numbers are reported correctly. But the stated *reason* the network is minor (abstract, introduction, §3.3, conclusions) is unsupported, and it conflicts with the paper's own gain g. Other claims are at the wrong strength (M1 to M10). Re-review covers only the listed items. |

## 1. What was reviewed
- **Read in full:** the introduction, §2, §3.1–3.5, Tables 1–2, the conclusions and all figure captions. Figures were not re-plotted.
- **Re-computed from the run histories on main:**
  - the same-window toughness at s = 3.0 (no network, n4/C0.3, n25/C0.3, h/2);
  - the peak K;
  - the pmax columns.
- **Checked against the earlier reviews (files 16–27):** every numerical claim.

## 2. Equations and assumptions
- **Eq. 1 (Γss = (K_ss/K0)²Γ0)** and **Eq. 2 (chain rule):** correct.
- **R0 for an epoxy.** With E = 3 GPa, Γ0 = 100 J/m² and σ_Y = 70–100 MPa, R0 = EΓ0/[3π(1−ν²)σ_Y²] ≈ 3.5–7 µm, not 5–10 µm (minor).
- **The C_R = νkT assumption in Table 1.**
  - "Established" holds for rubbery entropic networks.
  - In the glass, the post-yield hardening is carried here mostly by the J2 power law (N = 0.1). At p = 0.03, N = 0.1 alone gives σ/σ_Y ≈ (333 × 0.03)^0.1 ≈ 1.26, far more than the network adds.
  - So "the network is minor" holds *given* N = 0.1, which is not tied to architecture. Say so (M4).

## 3. Verification (reviewer)

| run (s = 3.0) | A, step mean over 5.3–6.3 R0 | A, Δa-weighted | pmax | K_peak |
|---|---|---|---|---|
| no network | 1.913 | 1.858 | 0.034 | 1.611 |
| n4/C0.3 | 1.854 | 1.816 | 0.031 | 1.599 |
| n25/C0.3 | 1.872 | 1.815 | 0.031 | 1.609 |
| h/2 | 1.831 | 1.803 | 0.063 | 1.622 |

- **Developer's values** for the same window: 1.899 / 1.847 / 1.858 / 1.830.
- **The relative differences are robust across conventions.**
  - Network: −2.3 to −3.1% (n4) and −2.1 to −2.3% (n25).
  - Mesh: −3.0 to −4.3%.
- **The absolute A(3.0) is not robust.** It depends on the averaging convention by about 3% (1.86 against 1.91), the same size as the network effect (M1).
- **The 17% overshoot is in K, not A:** 1.611/1.38 = 1.17. In A it is 37%.

## 4. Point-by-point (the developer's six questions)
1. **Same-window recomputation: correct in substance.** Fixing the windows was the right call. Remaining issue: state the averaging convention and apply it to every A(s) value (M1).
2. **§3.2 mechanism and the ledger.**
   - The ledger cited (s = 2.5, N = 0, small strain) is not from the N = 0.1 finite-strain runs that §3.2 describes. Cite it as support from a related configuration, or close the ledger on one N = 0.1 run.
   - "To within 2–3%" sits next to §2's "closes to 0.3%". Say which quantity each number refers to.
   - G − Γ0 is plastic dissipation *plus locked elastic energy* (about 0.055 Γ0 per unit advance, from the earlier ledger). "Plastic work left in the wake adds to Γ0" omits the second term.
   - The mechanism sentence ("which the yielding glass supplies only by enlarging its plastic zone") is acceptable as T&H's interpretation if attributed: [L, T&H 1992] (M2).
3. **§3.3: pmax is not the right measure. This is the main error.**
   1. pmax doubles under mesh refinement (0.034 to 0.063). It is a mesh-dependent near-tip maximum, not a converged property, so "strains stay below 0.06" is not a bound.
   2. **The explanation conflicts with the paper's own gain.** If the network added 3–5% to the flow stress over the dissipating zone, s_eff would fall by 3–5%. With g ≈ 3.2 at s ≈ 3.0, A would then fall by 10–15%, but the runs show 2–3%.
      - Reversing the arithmetic: the dissipation-weighted increase in flow stress is ≈ 2.7%/3.2 ≈ 0.8%.
      - So most of the dissipation happens at plastic strains well below pmax, where the network adds less than 1%.
   - **The correct statement:** the network is minor because the plastic work is done mostly at small strain, where its stress is about 1% of σ_Y.
   - **Support it with a converged measure.** For example, the plastic-work-weighted mean of p over the dissipating zone, or the fraction of D_p done at p < 0.01, at h and h/2. Alternatively, state it as an inference from g with [I] (M3).
   - This changes the abstract, the introduction ("because the plastic strains at the crack tip stay below 0.06"), the Fig. 1c caption (the grey band and the "at most 5%"), and the conclusions.
4. **Eq. 2 and Espuche −0.79: correct and correctly conditional.**
   - "Close to Γ0" covers K = 1.0–1.2 K0, i.e. 1.0–1.44 Γ0. Add that an s-dependence of the initiation factor would add a small term to the slope.
   - Also note that M0 and M10 grow by stick-slip.
   - **Inconsistency:** §2 states that "a DCB measures Γss", while §3.4 treats literature K_Ic values as initiation values. Brittle epoxies often grow by stick-slip in DCB, so the measured value can be an initiation or an arrest value. Qualify §2 (M5).
5. **§3.5, the rate argument.**
   - "A reversal requires the network with the higher quasi-static s to have the lower Γ0" holds only if both networks share the same relative rate sensitivities (a common factor f; review I1).
   - The same section then sources v = 2.2 nm³ for all of Mayr's networks. That makes m_Y = (2kT/v)/σ_Y *differ* between networks: the network with the higher σ_Y has the lower m_Y.
   - So the shared-factor premise is broken by the paper's own sourced datum, and a reversal could then occur without opposite Γ0 ordering.
   - Fix: state the premise, and say what the Mayr datum implies (the higher-σ_Y network's yield rises relatively *slower*, so its s falls slower) (M6).
   - The rest is correctly labelled as a hypothesis.
6. **Introduction claims.**
   - **Espuche, "loosening nearly triples initiation fracture energy":** 215 to 595 J/m², ×2.8, correct. Add that the chain extender also changes chain flexibility; the paper's title says so.
   - **Pepper:** correct as stated.
   - **Polymer informatics:** Kim et al. 2018 (Polymer Genome) does predict T_g, but Audus & de Pablo 2017 is a perspective. Cite it as such.
   - **"A model trained on architecture and measured toughness alone would therefore learn a correlation between competing contributions"** is an argument, not a result. Write "could conflate" (M7).

## 5. Other findings
- **§3.1, "within about 0.1 K0 of T&H over 2.5 R0" at s = 3.0, N = 0.1.**
  - Our curve peaks at K = 1.61 near 1 R0, while T&H's curve is monotonic, with a plateau near 1.45 (my reading of their Fig. 3). That is a gap of about 0.15–0.2 K0 at the peak.
  - Report the maximum deviation, not a typical one (M8).
- **§3.1, "neither finite strain nor mesh refinement accounts for the difference" above 3.0.** Mesh refinement was tested only at s = 3.0 (−4%), not at 3.5. Reword (M8).
- **§3.3, paragraph 2.**
  - "The absence of a drop in dense networks *must* have another origin" is too strong. Fitted glassy hardening moduli exceed the entropic ones (R10-4). Write "cannot be entropic network hardening; candidates are ageing, distance to T_g, or non-entropic hardening".
  - The softening null at s = 2.25 was obtained on an **N = 0** finite-strain baseline, not N = 0.1. State this (M9).
- **Fig. 4b uses p_s = 0.04, the crack runs used p_s = 0.15, and both are plotted at d/p_s = 0.67.** State that the criterion was checked to be insensitive to p_s at fixed d/p_s, or plot both (M9).
- **Status table:** "network effect −2 to −3%" is correct. "Eq. 2 as a derivation" is correct. Add "N not tied to architecture" to Open (M4).

## 6. Required corrections
- **M1.** Define K_ss, and Γss = ⟨K²⟩, as a Δa-weighted mean over a fixed window (for example 5.3–6.3 R0, or the last R0 common to all runs). Recompute A(s) for all four s with it, and quote the network and mesh differences in the same convention.
- **M2.** In §3.2:
  - cite the ledger configuration (or close it on an N = 0.1 run);
  - reconcile the 0.3% and 2–3% figures;
  - include locked elastic energy in G − Γ0;
  - attribute the mechanism sentence to T&H.
- **M3.** Replace the pmax argument everywhere: abstract, introduction, §3.3, Fig. 1c caption, conclusions.
  - Use a converged, dissipation-weighted measure at h and h/2.
  - Or state the inference from g, labelled [I]: the effective flow-stress shift is about 1%, so the dissipation happens mainly at p ≲ 0.01.
  - Remove "strains below 0.06" as a bound.
- **M4.** State that N = 0.1 carries the post-yield hardening, which is not tied to architecture, and that "the network is minor" is conditional on it. In Table 1, change "established" for C_R = νkT to "for rubbery networks; in glasses, an assumption".
- **M5.** Qualify §2's statement that a DCB test measures Γss (stick-slip, initiation or arrest), and make it consistent with §3.4. Note Espuche's stick-slip in M0/M10.
- **M6.** §3.5: state the shared-sensitivity premise of the reversal condition, and its conflict with m_Y ∝ 1/σ_Y from Mayr.
- **M7.** Introduction: say that Espuche's chain extender also changes flexibility; cite Audus 2017 as a perspective; change "would learn" to "could conflate".
- **M8.** §3.1: report the maximum deviation from T&H at s = 3.0 (peak against plateau), and that mesh refinement above 3.0 was not tested.
- **M9.** §3.3: soften "must have another origin"; state N = 0 for the s = 2.25 softening null; state how p_s enters Fig. 4b.
- **M10 (minor).** For epoxy, R0 is about 3.5–7 µm.

## 7. Final status
**FAIL** (revise, then a targeted re-review of M1–M9).
- **Verification statements:** correct, apart from M1 and M8.
- **Validation:** none claimed, correctly ("They do not validate the model as a description of an epoxy").
- **Interpretation:**
  - The main finding (network −2 to −3% at s = 3.0, N = 0.1) stands.
  - Its stated cause (pmax) is unsupported and contradicts Eq. 2's gain, so it must be replaced.
  - The rate section needs its premise stated.

## Re-review (17:25Z): v0.2, commit `18c0424`
- **M1 met.** The growth-weighted trapezoidal rule reproduces exactly: A = 1.095 / 1.206 / 1.419 / 1.837 at s = 2.25 / 2.5 / 2.75 / 3.0; 1.795 / 1.787 / 1.792 for n4 / n25 / h/2.
  - My earlier "Δa-weighted" values used a left-point step rule: K just before the next node release, held over each node interval. That rule is biased high by sawtooth peaks.
  - The trapezoid in K² against Δa is the energy-consistent choice.
  - The statement that A(3.0) is still falling (1.91 over the preceding R0) is honest and required.
- **M2 met:** the ledger is attributed to its configuration, locked elastic energy is included, the N = 0.1 ledger is flagged as a gap, and the mechanism is attributed to T&H.
- **M3 met.**
  - pmax is no longer used as a bound.
  - The g-based inference (Δσ/σ_Y ≈ 1%, p ≈ 0.01) is stated and labelled. It checks: 8-chain at p = 0.01 with C_R = 0.3σ_Y gives about 0.3 × 3 × 0.01 ≈ 1% of σ_Y.
  - The work-weighted measure is flagged as a gap.
- **M4 met:** the result is stated as conditional on N = 0.1, and Table 1 now has the rubbery-only caveat and an N row.
- **M5 met:** stick-slip, initiation and arrest are now in §2.
- **M6 met:** the common-factor premise is stated and shown broken by Mayr's v (m_Y ∝ 1/σ_Y), and the direction is left to the unsourced σ̂ sensitivity.
- **M7–M10 met:** the p_s check is now in the text (<0.5%), and R0 is now 3.5–7 µm.
- **New, minor (M11, no re-review):** §3.5 still says "the largest amplification verified here, 1.91". Under the M1 convention this is 1.84. Change it.
- **Status: PASS WITH CAVEATS.** v0.2 may go to Kutai once M11 is fixed. The caveats are the ones the manuscript itself lists: A(3.0) still drifting, the work-weighted measure pending, a_σ̂ unsourced, and the N = 0.1 conditionality.
- **17:35Z, new data from the development thread (dev `8a050db`, Check 5l).**
  - **Plastic work (W_p from the T&H law, exact for J2), converged at h and h/2:** 90% of the work is done at p ≤ 0.01, and ⟨p⟩_W = 0.0041–0.0043. The near-tip cell p_max is not converged.
  - **At ⟨p⟩_W the network back stress is about 0.3% of σ_Y, not the 1% inferred from g.** So the uniform-shift reading of g overstates the strain at which the work is done. The network more plausibly acts through the high-strain region next to the tip (the remaining 10% of work), which sets the stress reaching σ̂ [H].
  - **M12 (wording, no re-review), in §3.3:**
    - Replace the inferred "plastic work mostly at p ~ 0.01" with the measured, converged values: 90% at p ≤ 0.01, ⟨p⟩_W ≈ 0.004 [D].
    - Keep the g-based estimate of an effective tip-stress shift of about 1%, but attribute it to the near-tip high-strain region [H] and not to the dissipating zone.
    - Remove the gap note, since the measure now exists.
  - **M13 (consistency, no re-review).** The development thread quotes A from each run's last R0 (1.096 / 1.206 / 1.428 / 1.846); the manuscript uses the common window 5.3–6.3 R0 (1.095 / 1.206 / 1.419 / 1.837).
    - Use one rule: the last R0 for the A(s) curve, and the common window for paired differences.
    - State which rule each number uses.
    - The two filters give 1.837 and 1.840 for the same window, which is negligible.
