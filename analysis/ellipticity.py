"""Review R8 test (1): homogeneous net tangent of softening J2 + 8-chain network (rate-independent).
Equivalent stress along a path = sigma_f(p) + Mises(tau_N), sigma_f(p) = sY[1 - d(1 - exp(-p/p_s))], elastic strain
neglected (sY/E = 0.003), so p = Hencky equivalent strain of the imposed F. With J2 + normality, localisation
(Rice 1976) needs a negative net tangent d sigma_e/dp. Reports min tangent, the interval where it is negative, the
Maxwell drawing stress (equal area), and the critical C_R that removes the negative interval.
Paths: plane-strain tension F = diag(lam, 1/lam, 1); simple shear F = [[1, g], [0, 1]].
"""
import numpy as np
from scipy.optimize import brentq

sY, d, ps = 1.0, 0.1, 0.15

def Linv(x):
    x = min(x, 0.995); return x * (3 - x * x) / (1 - x * x)

def path(kind, t):
    if kind == "pst":
        return np.diag([np.exp(t), np.exp(-t), 1.0])
    F = np.eye(3); F[0, 1] = t; return F

def state(kind, t, CR, n):
    F = path(kind, t); b = F @ F.T
    w, V = np.linalg.eigh(b); eps = 0.5 * np.log(w)
    ed = eps - eps.mean(); p = np.sqrt(2 / 3 * np.sum(ed ** 2))
    if CR > 0:
        lc = np.sqrt(np.trace(b) / 3)
        tau = CR / 3 * np.sqrt(n) / lc * Linv(lc / np.sqrt(n)) * (b - np.trace(b) / 3 * np.eye(3))
        sN = np.sqrt(1.5 * np.sum(tau * tau))
    else:
        sN = 0.0
    return p, sY * (1 - d * (1 - np.exp(-p / ps))) + sN

def curve(kind, CR, n, pmax=1.0):
    ts = np.linspace(1e-5, 2.0 if kind == "shear" else 1.0, 20001)
    P, S = np.array([state(kind, t, CR, n) for t in ts]).T
    m = P <= pmax; return P[m], S[m]

def analyse(kind, CR, n):
    P, S = curve(kind, CR, n)
    T = np.gradient(S, P)
    neg = P[T < 0]
    out = dict(min_tangent=float(T.min()), neg_interval=(float(neg.min()), float(neg.max())) if neg.size else None)
    # Maxwell drawing stress: equal area from p = 0 (peak sY) to the re-hardening point
    if neg.size and S[-1] > S[0]:
        def area(sd):
            j = np.argmax((P > neg.max()) & (S >= sd))
            return np.trapezoid(S[:j + 1] - sd, P[:j + 1])
        lo, hi = S.min() + 1e-9, S[0] - 1e-9
        try:
            sd = brentq(area, lo, hi); j = np.argmax((P > neg.max()) & (S >= sd))
            out["drawing_stress"] = round(float(sd), 4); out["draw_strain"] = round(float(P[j]), 3)
        except ValueError:
            out["drawing_stress"] = None
    return out

for kind in ("pst", "shear"):
    for CR, n in ((0.0, 4), (0.3, 4), (0.3, 25), (0.1, 4)):
        print(kind, f"C_R={CR} n={n}:", analyse(kind, CR, n))
    for n in (4, 25):
        crit = brentq(lambda c: analyse(kind, c, n)["min_tangent"], 0.0, 20.0)
        print(kind, f"critical C_R for no negative tangent, n={n}: {crit:.2f} sY (initial softening slope d/p_s = {d/ps:.2f} sY)")
