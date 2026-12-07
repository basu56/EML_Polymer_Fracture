"""Review request (file 28 finding 2): where in p is the plastic work done?
For each frame: total plastic work W_p = sum_e A_e w_p(p_e), with the T&H power-law hardening
  p = (sY/E)(w - w^N),  sigma = sY w^N   ->   w_p(p) = int sigma dp  (monotonic loading assumed [C])
Reports f01 = fraction of W_p done at p <= 0.01 (sum_e A_e w_p(min(p_e, 0.01)) / W_p) and the work-weighted mean p.
Units sY = 1, E from info.json. Base runs only (no network back-stress, which would add stored energy).
Usage: pvpython-env python analysis/plastic_work_weighting.py runs/MESHFIX_h0.127 runs/FSF_s3.0_h2 ...
"""
import sys, json, csv
from pathlib import Path
import numpy as np
from vtk.util.numpy_support import vtk_to_numpy
import vtk

def wp_table(E, N, pmax=2.0, n=200001):
    w = np.linspace(1.0, 1.0, 1)
    # parametrize by w from 1 upward until p >= pmax
    ws = np.concatenate([np.linspace(1, 2, 100001), np.linspace(2, 1e4, n)[1:]])
    p = (1.0 / E) * (ws - ws**N)
    sig = ws**N
    dW = np.concatenate([[0], 0.5 * (sig[1:] + sig[:-1]) * np.diff(p)])
    W = np.cumsum(dW); pW = np.cumsum(np.concatenate([[0], 0.5 * (sig[1:]*p[1:] + sig[:-1]*p[:-1]) * np.diff(p)]))
    k = p <= pmax
    return p[k], W[k], pW[k]

def frame(path):
    r = vtk.vtkXMLUnstructuredGridReader(); r.SetFileName(str(path)); r.Update()
    g = r.GetOutput()
    cs = vtk.vtkCellSizeFilter(); cs.SetInputData(g); cs.ComputeAreaOn(); cs.Update()
    A = vtk_to_numpy(cs.GetOutput().GetCellData().GetArray("Area"))
    cd, pd = g.GetCellData(), g.GetPointData()
    if cd.GetArray("eq_plastic_strain") is not None:
        p = vtk_to_numpy(cd.GetArray("eq_plastic_strain"))
    else:
        c2 = vtk.vtkPointDataToCellData(); c2.SetInputData(g); c2.Update()
        p = vtk_to_numpy(c2.GetOutput().GetCellData().GetArray("eq_plastic_strain"))
    return np.abs(A), np.clip(p, 0, None)

out = {}
for run in map(Path, sys.argv[1:]):
    info = json.load(open(run / "info.json")); prm = info.get("params", info)
    E = prm.get("E_over_sY", prm.get("E", 333.0)); N = prm.get("N", prm.get("Nh", 0.1))
    tp, tW, tpW = wp_table(E, N)
    rows = list(csv.DictReader(open(run / "paraview" / "frames.csv")))
    res = []
    for row in rows:
        f = run / "paraview" / f"fields_p0_{int(row['frame']):06d}.vtu"
        if not f.exists() or float(row["da_over_R0"]) <= 0: continue
        A, p = frame(f)
        Wt = np.interp(p, tp, tW); W01 = np.interp(np.minimum(p, 0.01), tp, tW); pW = np.interp(p, tp, tpW)
        tot = (A * Wt).sum()
        res.append(dict(da=float(row["da_over_R0"]), Wp=float(tot), f01=float((A * W01).sum() / tot),
                        f003=float((A * np.interp(np.minimum(p, 0.003), tp, tW)).sum() / tot),
                        p_work_mean=float((A * pW).sum() / tot), pmax=float(p.max())))
    out[run.name] = dict(E=E, N=N, frames=res)
    for r_ in res:
        print(f"{run.name:16s} da={r_['da']:.2f}  f(p<=0.01)={r_['f01']:.3f}  f(p<=0.003)={r_['f003']:.3f}  "
              f"<p>_W={r_['p_work_mean']:.4f}  pmax={r_['pmax']:.3f}")
json.dump(out, open("analysis/plastic_work_weighting.json", "w"), indent=1)
