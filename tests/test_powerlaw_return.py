"""Check the unrolled 12-step Newton (in ln s) used for T&H power-law hardening against brentq."""
import numpy as np
from scipy.optimize import brentq

E, nu, sY = 300.0, 0.3, 1.0
mu = E / (2 * (1 + nu))


def p_of(s, N): return (sY / E) * ((s / sY) ** (1 / N) - s / sY)
def dp_ds(s, N): return (1 / E) * ((1 / N) * (s / sY) ** (1 / N - 1) - 1)


def unrolled(q, pn, N, n=12):
    # Newton in w = (s/sY)^(1/N): h(w) = (sY/E)(w - w^N) - pn - (q - sY w^N)/(3 mu) is increasing and
    # convex for nu < 1/2 (3 mu > E), so Newton from the right (w0 at s = q) converges monotonically.
    w = (max(q, sY) / sY) ** (1 / N)
    for _ in range(n):
        # Newton step w - h/dh written without the cancellation of the linear term (w can be ~1e20)
        wN = w ** N
        dh = (sY / E) * (1 - N * wN / w) + sY * N * (wN / w) / (3 * mu)
        w = ((sY / E) * (1 - N) * wN + pn + (q - sY * (1 - N) * wN) / (3 * mu)) / dh
    return sY * w ** N


worst = 0.0
for N in (0.05, 0.1, 0.2):
    for pn in (0.0, 1e-3, 0.05, 0.5):
        s_n = brentq(lambda s: p_of(s, N) - pn, sY, 1e3) if pn > 0 else sY
        for q in s_n * np.array([1.0001, 1.01, 1.1, 1.5, 3, 10, 30]):
            ref = brentq(lambda s: p_of(s, N) - pn - (q - s) / (3 * mu), sY * 0.999999, q)
            err = abs(unrolled(q, pn, N) - ref) / ref
            assert np.isfinite(err), (N, pn, q)
            worst = max(worst, err)
print(f"max relative error of flow stress: {worst:.2e}")
assert worst < 1e-10
