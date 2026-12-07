# Physics review: manuscript v0.5, Introduction and Fig. 1 (schematic)

| | |
|---|---|
| Reviewed | `claude/project-thread-3oshse` at `5a971dc`: §1 of `manuscript/main.tex`, `fig0_schematic`, new refs.bib entries. §2–4 not re-reviewed: the developer says they changed only in wording. |
| Date | 2026-12-07 |
| **Status** | **PASS WITH CAVEATS** after I1–I11 (wording, citations, two figure labels). No re-review is needed if the fixes are made as worded. |

## 1. What was reviewed
Mainly category D (interpretation). I read every sentence for:
- physical correctness;
- the strength of each claim;
- forced links between paragraphs.

I checked two references against external sources:
- Frawley 2025 (full text, on the Ramprasad group's site);
- Yu & Jackson (DOI 10.1021/acs.macromol.4c02438; arXiv 2405.03551).

## 2. Equations and assumptions
- **E ≈ 3νkT** (affine rubber): correct as an approximation.
- **λ_max ≈ √n**: correct.
- **Reptation time τ_d rises steeply with chain length**: correct.
- **R0 ≈ 3.5–7 µm** (from §2) and a strand of a few nm: correct. So "six orders of magnitude" between strand and mm specimen holds.

## 3. Verification (reviewer)
- **Frawley et al. 2025:**
  - 23 polymers: confirmed. Eleven are new gas-gun tests; the rest are from the literature.
  - Correlations with quasi-static properties (strengths, moduli, T_g, fracture energy): r ≈ 0.2–0.4.
  - **The strongest single correlate is Izod impact energy, r ≈ 0.79.**
  - No machine learning is used. The paper relies on Grady's energy balance.
- **Yu & Jackson:** the work is published in Macromolecules (DOI above). Volume and pages in refs.bib (58, 1728–1736) were not confirmed. Check them against the DOI.

## 4. Results, by the developer's six points
1. **Cross-links and entanglements: correct.**
   - The tanglemer sentence (Kim et al. 2021) is close to the paper's claim. Suo's point is that dense entanglements raise the fatigue threshold and toughness with low hysteresis, without the usual loss of modulus. Write "without the usual trade-off with modulus" [L] rather than "without becoming soft".
   - "Epoxy thermosets ... have no entangled melt" is fine. Add the reason: their strands are shorter than an entanglement length (I1).
2. **Glassy stress–strain.**
   - Attributing modulus and yield to intersegmental interactions is correct [L: Wang 2014; Li 2018].
   - **"Whether the hardening modulus equals νkT is not settled" understates the evidence.** Measured glassy hardening moduli are typically far larger than νkT and fall with temperature, which is the opposite of entropic elasticity [L, not verified in library: e.g. van Melick et al. 2003, Kramer 2005, Hoy & Robbins 2006]. Write "is doubtful; measured hardening moduli of glasses exceed νkT ... we treat it as an assumption" (I2).
   - **"Architecture ... acts directly through the network, which sets the hardening and the limit of stretch"** states the model's assumption as fact. Write "in the network picture that we adopt, it acts directly ..." (I2).
   - **Mulliken & Boyce 2006** studied PC and PMMA. Scope it: "in amorphous thermoplastics such as PC and PMMA, yield rises more steeply above about 10³ s⁻¹". Do not imply it was shown for epoxies (I3).
3. **Toughness against spall.**
   - The definitions and the Grady link are correct.
   - **"Toughness ... set largely by dissipation around one crack"** conflicts with the paper's own result: A = 1.10–1.85, so plastic dissipation is 9–46% of Γss. It also conflicts with Torres et al. 2018, where the cohesive zone carries most of the toughness of an epoxy. Write "set by the process zone and the dissipation around one crack" (I4).
   - **Frawley:** "correlates poorly with any single quasi-static property" is accurate (r ≈ 0.2–0.4). For fairness, add that Izod impact energy correlates best (r ≈ 0.79), which is a rate-dependent property and supports the rate theme (I5).
   - **The pulse duration** depends on flyer thickness. Write "of order 0.1–1 µs" (minor, I5).
   - **"Improving toughness therefore does not, by itself, improve spall strength"** is forced. One reversal plus weak correlations show only that it *need not*. Write "need not" (I6).
   - The rate hypothesis is correctly marked as a gap.
4. **Homogenized parameters.**
   - **ε̇0 is listed as a homogenized parameter**, but the results use a rate-independent bulk, and the final paragraph says "five parameters". Either drop ε̇0 from the model list, or say it enters only the analytic rate argument (§3.5) (I7).
   - **"σ_Y and ε̇0 ... depend on architecture only indirectly"**: "only" is too strong. Write "mainly" (I7).
   - **"Γ0 carries ... the thin layer of strands that breaks"**, together with Lake–Thomas: in glassy thermosets, Lake–Thomas gives only about 4–9 J/m² against Γ0 ≈ 100 J/m² (project Level 1 notes, file 06). So Γ0 mostly holds dissipation in the process zone beyond strand scission. Add one sentence, so that Lake–Thomas is not read as the source of Γ0 (I8).
   - **Yu & Jackson:** "the short load paths on which molecular simulations show that rupture begins" overgeneralises one MD study of one chemistry. Write "on which a molecular-dynamics study of an epoxy network finds that bond rupture begins", and give the DOI (I9).
   - The kept-versus-lost list is good.
5. **Scales: correct.**
   - "Our numerical model is millimetres in size" holds only in dimensional terms (R = 10³R0 ≈ 3.5–7 mm). Say "its outer radius corresponds to millimetres".
   - The "few nm" strand against "~1 nm" on the figure arrow is fine as an order of magnitude.
6. **Hypotheses stated as fact, and forced links.** Beyond I2, I4 and I6:
   - **Final paragraph, "the effect of architecture on toughness reduces to a competition between cohesive strength and yield stress"**, drops the process-zone term a_Γ0 of Eq. 2. Write "reduces to the process-zone term plus a competition ..." (I10).
   - **"they say which ratio of parameters to change to make a glassy network tougher"** overclaims while a_σ̂ is unknown and the results cover only s ≤ 3.0 with N = 0.1. Write "they identify which ratio controls toughness, and which measurement is still needed to say how to change it" (I10).
   - **"Crack-tip models ... have not been used to ask which architectural parameters control toughness"**: cite Torres et al. 2018 (one epoxy, with a network) as the closest precedent, and write "not used systematically" (I10).
   - **Data-driven paragraph:** "could therefore mix up competing effects" is correctly hedged.
- **Fig. 1 (schematic):**
  - Panel (c) labels Γ0 and σ̂ as "process zone (scission)". Change it to "process zone", for the same reason as I8.
  - Panel (d) assigns hardening to C_R and λ_L without qualification. Add "(network, assumed)", or a dagger keyed to the caption.
  - Everything else is correct (I11).

## 5. Weaknesses
- Several literature attributions (glassy hardening modulus, Li 2018) rest on sources outside the library. Label them [L, not verified in library] in the working notes.

## 6. Required corrections
- **I1.** Tanglemer: "without the usual trade-off with modulus". Epoxy: strands shorter than the entanglement length.
- **I2.** "Doubtful", with the evidence, for hardening modulus = νkT. Frame "acts directly through the network" as the adopted picture.
- **I3.** Scope Mulliken & Boyce to PC and PMMA.
- **I4.** Toughness = process zone + dissipation, not "largely dissipation".
- **I5.** Frawley: add Izod r ≈ 0.79. Pulse duration "0.1–1 µs".
- **I6.** "need not improve".
- **I7.** ε̇0: remove from the model list or restrict it to §3.5. "Mainly", not "only", indirectly.
- **I8.** Γ0 in glasses exceeds Lake–Thomas; it is not scission alone.
- **I9.** Yu & Jackson as one MD study; add the DOI and verify volume and pages.
- **I10.** Final paragraph: include a_Γ0; temper the design claim; add Torres 2018 as the precedent.
- **I11.** Fig. 1c "process zone"; Fig. 1d network hardening marked as assumed.

## 7. Final status
**PASS WITH CAVEATS.**
- The physics of the Introduction is sound.
- The fixes are about strength and scope: three sentences state the model's picture or a hypothesis as fact (I2, I4, I6), and the closing summary drops the Γ0 term (I10).
- No re-review is needed if I1–I11 are made as worded.

## Addendum (19:45Z): redesigned Fig. 1 and rewritten Intro paragraph 1 (`0d73c65`)
**Status: PASS WITH CAVEATS** after F1–F5, all wording. No re-review needed.
1. **(c) and (f) from a single-mode FENE-P model (L² = 10, λ_L ≈ 3.2), uniaxial extension at constant Hencky rate.**
   - This is a defensible *qualitative* stand-in. It reproduces the Weissenberg-number ordering: elastic stiffening when ε̇τ ≫ 1, a dissipative loop with residual strain when ε̇τ ≈ 1, and flow when ε̇τ ≪ 1.
   - Two limits should be stated:
     - A real entangled melt has two times. Orientation relaxes over τ_d; chain stretch relaxes over τ_R ≪ τ_d. Rubber-like response needs ε̇τ_d ≫ 1, but chain stretch and strain hardening need ε̇τ_R ≳ 1. A single mode merges the two.
     - Drawing (c) and the fast curve in (f) on one stress scale implicitly sets the entanglement strand density equal to the cross-link strand density (G_N ≈ νkT).
   - The yield/rupture cross is correctly labelled as an observation, not a model output (Wang & Wang, J. Rheol. 52, 1275, 2008: elastic deformation, yield and rupture of entangled melts in fast extension) [L, not re-read here].
   - **F1:** add one caption clause. "A single relaxation time stands for τ_d; real melts also relax chain stretch over the shorter Rouse time. Both panels assume the same strand density."
2. **(b) Affine strand between fixed junctions (λ, 1/√λ): fine for a schematic.** Real network strands deform less than affinely because junctions fluctuate. That is not needed at this level.
3. **(e) Tube with obstacle cross-sections:** de Gennes' picture, drawn correctly. The arrow shows sliding along the contour.
4. **Paragraph 1 wording.**
   - **F2:** "only the topological constraint relaxes with time" is true only for permanent, covalent cross-links. You introduce "chemical or physical cross-links" earlier, and physical cross-links (hydrogen bonds, ionic clusters, crystallites) also relax. Write: "Covalent cross-links do not relax; entanglements, and physical cross-links, release with time."
   - **F3:** "store energy and return it on unloading". For a rubber the stored quantity is mainly entropic free energy. Write "store elastic (largely entropic) free energy".
   - **F4:** "leave a permanent strain" should be "leave a residual strain". Part of it recoils over time, and in the model it remains only because τ is a single time.
   - E ≈ 3νkT, the √n stretch limit, the reptation time and the Kim 2021 / epoxy sentences: correct (I1 applied).
5. **Caption: accurate**, including "above T_g; below T_g interactions between neighbouring segments set stiffness and yield", which is needed so that the rubbery picture is not read as the glassy one.
   - **F5:** panel (c) says "slope set by νkT". Either label it "shear modulus νkT", or add "(E ≈ 3νkT)", for consistency with the text.
