"""Reproducible ParaView views of one SSY run.

Run with ParaView's Python (pvpython / pvbatch), not the FEniCSx environment:

    pvpython paraview/view_run.py runs/<run>/paraview/fields.pvd [--frame N] [--box 2] [--warp 1]

What it does
- loads fields.xdmf (point data: displacement, cohesive_lambda_max; cell data: eq_plastic_strain,
  von_Mises_stress, sigma_yy, mean_stress, stress_work_density). Units: sigma_Y = 1, Gamma0 = 1,
  so stresses are in units of sigma_Y and lengths in model units (R0 is in info.json and frames.csv).
- clips to a box of half-width `box` R0 centred on the crack tip of that frame (the far field is 100 R0 and hides the tip),
- reflects about y = 0 so the full crack is shown (half model in the solve),
- warps by displacement (`warp` = magnification, default 1 = true scale),
- makes one render view per field and writes PNGs plus a state file `views.pvsm` next to fields.xdmf.

Open `views.pvsm` in the ParaView GUI (File > Load State, choose "Search files under specified
directory" and point to the run's paraview/ folder) to get the same pipeline interactively.
frames.csv maps ParaView time (frame index) to K/K0, crack extension and process-zone length.
"""
import argparse
import csv
import json
import os

from paraview.simple import (OpenDataFile, Clip, Reflect, WarpByVector, GetActiveViewOrCreate, Show, Hide,
                             ColorBy, GetColorTransferFunction, SaveScreenshot, SaveState, ResetSession,
                             GetAnimationScene, CreateView, AssignViewToLayout, GetScalarBar, Render)

ap = argparse.ArgumentParser()
ap.add_argument("xdmf")
ap.add_argument("--frame", type=int, default=-1, help="frame index (default last)")
ap.add_argument("--box", type=float, default=2.0, help="half-width of near-tip window in R0")
ap.add_argument("--warp", type=float, default=1.0)
a = ap.parse_args()

pvdir = os.path.dirname(os.path.abspath(a.xdmf))
info = json.load(open(os.path.join(pvdir, "..", "info.json")))
R0 = info["R0"]
frames = list(csv.DictReader(open(os.path.join(pvdir, "frames.csv"))))
k = a.frame if a.frame >= 0 else len(frames) - 1
fr = frames[k]

src = OpenDataFile(os.path.abspath(a.xdmf))  # fields.pvd (preferred: one dataset, all arrays) or fields.xdmf
scene = GetAnimationScene(); scene.UpdateAnimationUsingDataTimeSteps(); scene.AnimationTime = float(k)

clip = Clip(registrationName="near_tip", Input=src)
clip.ClipType = "Box"
L = a.box * R0
xt = float(fr["da_over_R0"]) * R0   # window centred on the current crack tip
clip.ClipType.Position = [xt - L, 0.0, -1.0]
clip.ClipType.Length = [2 * L, L, 2.0]
clip.Invert = 1
refl = Reflect(registrationName="full_crack", Input=clip)
refl.Plane = "Y Min"; refl.Center = 0.0; refl.CopyInput = 1  # half model -> full crack
warp = WarpByVector(registrationName="deformed", Input=refl)
warp.Vectors = ["POINTS", "displacement"]; warp.ScaleFactor = a.warp

fields = [("CELLS", "eq_plastic_strain"), ("CELLS", "von_Mises_stress"), ("CELLS", "sigma_yy"),
          ("CELLS", "mean_stress"), ("CELLS", "stress_work_density"), ("POINTS", "cohesive_lambda_max")]
tag = f"frame{k:04d}"
title = f"K/K0={float(fr['K_over_K0']):.3f}, da/R0={float(fr['da_over_R0']):.3f} ({fr['tag']})"
for i, (assoc, name) in enumerate(fields):
    view = GetActiveViewOrCreate("RenderView") if i == 0 else CreateView("RenderView")
    view.ViewSize = [900, 600]
    view.OrientationAxesVisibility = 0
    disp = Show(warp, view)
    ColorBy(disp, (assoc, name))
    disp.SetScalarBarVisibility(view, True)
    bar = GetScalarBar(GetColorTransferFunction(name), view)
    bar.Title = name; bar.ComponentTitle = ""
    view.InteractionMode = "2D"
    view.CameraPosition = [xt, 0, 10 * L]; view.CameraFocalPoint = [xt, 0, 0]; view.CameraViewUp = [0, 1, 0]
    view.CameraParallelScale = 0.6 * L
    Render(view)
    SaveScreenshot(os.path.join(pvdir, f"{tag}_{name}.png"), view, ImageResolution=[1800, 1200])
SaveState(os.path.join(pvdir, "views.pvsm"))
print("wrote", tag, title, "->", pvdir)
