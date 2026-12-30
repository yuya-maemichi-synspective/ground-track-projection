"""Floating point, s = 23/25: around the band points of the lowest minimum (three cone points on one parallel, 120
degrees apart, the fourth at the pole), the distance along each of the five band coordinates at which the class-3
projection bound of mode-bounds.md, section 5, with N modes reaches the value V_REF of the minimum again. Coordinates: the three
xi_j = tanh(t_j) / s and the two longitude differences. No enclosure is computed."""
import sys, numpy as np
from scipy.optimize import minimize, brentq
from numerics.conformal.checks import occupancy_gap_three_band_check as b3
s = 0.92; V_REF = 0.02709429
for N in (20, 40):
    r = minimize(lambda x: b3.bound(s, x[:3], x[3], x[4], N), [-0.368, -0.368, -0.368, 2 * np.pi / 3, 4 * np.pi / 3], method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-14, maxfev=6000))
    x0 = r.x; print("N = %d: smallest bound less V_REF %+.6f at xi %s, longitudes %s deg" % (N, r.fun - V_REF, np.round(x0[:3], 4), np.round(np.degrees(x0[3:]), 2)))
    for k, name in enumerate(("xi_1", "xi_2", "xi_3", "longitude 2", "longitude 3")):
        out = []
        for sg in (1, -1):
            g = lambda d: b3.bound(s, *(lambda y: (y[:3], y[3], y[4]))(x0 + sg * d * np.eye(5)[k]), N) - V_REF
            hi = 0.01
            while g(hi) < 0 and hi < 0.6: hi *= 1.3
            out.append(brentq(g, 0, hi) if g(hi) > 0 else float("nan"))
        print("   %-11s bound = V_REF at +%.4f and -%.4f" % (name, out[0], out[1]))
