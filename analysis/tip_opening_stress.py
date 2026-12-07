"""Discriminator suggested in review (Check 5l): opening stress sigma_yy ahead of the crack tip with vs without the
8-chain network at (nearly) equal crack growth. Samples sigma_yy just above the ligament (y = 1e-6) at distances
d = x - x_tip, x_tip = da (crack grows along +x from x = 0), using the saved ParaView frames. [M, exploratory]
Usage: python analysis/tip_opening_stress.py runs/MESHFIX_h0.127 runs/NETF_n4_C0.3 ...
"""
import sys, csv, json
from pathlib import Path
import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy

D = np.array([-0.2, 0.0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0])
out = {}
for run in map(Path, sys.argv[1:]):
    R0 = json.load(open(run / "info.json"))["R0"]
    rows = [r for r in csv.DictReader(open(run / "paraview" / "frames.csv")) if r["tag"].startswith("arc")]
    res = []
    for r in rows:
        f = run / "paraview" / f"fields_p0_{int(r['frame']):06d}.vtu"
        rd = vtk.vtkXMLUnstructuredGridReader(); rd.SetFileName(str(f)); rd.Update()
        da = float(r["da_over_R0"])
        pts = vtk.vtkPoints()
        for d in D:
            pts.InsertNextPoint((da + d) * R0, 1e-6, 0.0)
        pd = vtk.vtkPolyData(); pd.SetPoints(pts)
        pr = vtk.vtkProbeFilter(); pr.SetInputData(pd); pr.SetSourceData(rd.GetOutput()); pr.Update()
        s = vtk_to_numpy(pr.GetOutput().GetPointData().GetArray("sigma_yy"))
        s = s if s.ndim == 1 else s[:, 0]
        res.append(dict(da=da, K=float(r["K_over_K0"]), syy=s.round(3).tolist()))
    out[run.name] = res
    for q in res:
        print(f"{run.name:15s} da={q['da']:.2f} K={q['K']:.3f} syy(d={list(D)}) = {q['syy']}")
json.dump(dict(d_over_R0=D.tolist(), runs=out), open("analysis/tip_opening_stress.json", "w"), indent=1)
