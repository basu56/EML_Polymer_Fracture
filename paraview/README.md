# ParaView post-processing

Every run of `ssy/ssy_cohesive.py` writes `runs/<run>/paraview/`:

| file | content |
|---|---|
| `fields.pvd` + `fields*.pvtu/.vtu` | **preferred.** One dataset per frame with all arrays (open the `.pvd`) |
| `fields.xdmf` + `fields.h5` | same fields in XDMF3 (open with the *Xdmf3 Reader T*; the legacy XDMF reader crashes on dolfinx files) |
| `frames.csv` | frame index (= ParaView time) → tag, K/K0, Δa/R0, process-zone length/R0 |
| `ligament_NNNN.csv` | crack-plane profile per frame: x/R0, current opening λ = δ/δc, max opening λ_max (λ_max ≥ 1 = separated) |

Arrays (units σ_Y = 1, Γ0 = 1; lengths in model units, R0 in `../info.json`):
- point data: `displacement` (P1 interpolation of the P2 field), `cohesive_lambda_max` (meaningful on y = 0 only);
- cell data (cell averages): `eq_plastic_strain`, `von_Mises_stress`, `sigma_yy`, `mean_stress`,
  `stress_work_density` (accumulated ∫σ:dε, the W of the J-integral).

Frames are written at the end of K-controlled loading (`endA`), at initiation (`init`), every `--out_every`
ligament nodes, and at the end (`final`). The model is a half model (y ≥ 0); the script reflects it.

## Reproducible views

    pvpython paraview/view_run.py runs/<run>/paraview/fields.pvd [--frame N] [--box 2] [--warp 1]

Writes one PNG per field (near-tip window of half-width `box` R0, reflected, warped by `warp` × displacement)
and `views.pvsm`. In the GUI: File → Load State → `views.pvsm`, choose "Search files under specified directory"
and select the run's `paraview/` folder. Tested with ParaView 5.13.3 (headless needs `xvfb-run`).
