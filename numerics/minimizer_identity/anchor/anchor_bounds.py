"""Floating point, for one s: the smallest values of the class bounds of mode-bounds.md, sections 4 to 6, less
the lowest minimum of the variance found by descent (anchor_local.py). Class 4: the truncation to N modes, four cone
points in the band. Class 3: the projection bound with one cone point in a cap. Class 2: the projection bound with one
cone point in each cap. Each by Nelder-Mead from random starts. No enclosure is computed."""
import sys, numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_gap_three_band_check as b3; from numerics.conformal.checks import occupancy_gap_four_band_check as b4; from numerics.conformal.checks import occupancy_gap_two_band_check as b2
s = float(sys.argv[1]); v_min = float(sys.argv[2]); rng = np.random.default_rng(7)
def best(fn, draw, n=14):
    out = (9.0, None)
    for _ in range(n):
        r = minimize(fn, draw(), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=3000))
        if r.fun < out[0]: out = (r.fun, r.x)
    return out
print("s = %.6f, lowest minimum %.8f" % (s, v_min), flush=True)
for N in (5, 20, 40):
    v, x = best(lambda x: b3.bound(s, np.clip(x[:3], -1, 1), x[3], x[4], N), lambda: np.concatenate([rng.uniform(-1, 1, 3), rng.uniform(0, 2 * np.pi, 2)]))
    print("class 3, %2d modes: smallest bound less the minimum %+.6f at xi %s, longitudes %s" % (N, v - v_min, np.round(np.sort(np.clip(x[:3], -1, 1)), 3), np.round(np.degrees(x[3:]) % 360, 1)), flush=True)
for N in (4, 12):
    v, x = best(lambda x: b4.bound(s, np.clip(x[:4], -1, 1), np.concatenate(([0.0], x[4:])), N), lambda: np.concatenate([rng.uniform(-1, 1, 4), rng.uniform(0, 2 * np.pi, 3)]))
    print("class 4, %2d modes: smallest bound less the minimum %+.6f at xi %s" % (N, v - v_min, np.round(np.sort(np.clip(x[:4], -1, 1)), 3)), flush=True)
for N in (12, 24):
    v, x = best(lambda x: b2.LP(s, np.clip(x[0], -1, 1), np.clip(x[1], -1, 1), x[2], N), lambda: np.concatenate([rng.uniform(-1, 1, 2), rng.uniform(0, 2 * np.pi, 1)]))
    print("class 2, %2d modes: smallest bound less the minimum %+.6f at xi %s, longitude difference %.1f" % (N, v - v_min, np.round(np.clip(x[:2], -1, 1), 3), np.degrees(x[2]) % 360), flush=True)
