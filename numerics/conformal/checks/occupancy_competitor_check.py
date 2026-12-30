"""Numerical checks behind first-attainment.md section 2: the p2 configuration A* with two cone points on the
equator at longitudes +-arccos(2/5) and two at sin(latitude) = +-15/16 on the meridian pi.

1. V_s(A*) from the general evaluation of occupancy_collision_check against the closed formula of the note.
2. V_s(A*) - V_s(A_M) for s from 0.62 to 0.83, and the zero of the difference.
3. The upper bound of the derivative of the smooth part against central differences of V_s(A*) - V_s(A_M).
4. A* against the minimum of the two-ring family from 0.80 to 1.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_competitor_check.py.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.special import spence
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_tworing as tw
from numerics.conformal.checks import occupancy_tworing_phase as ph

PI = np.pi
TH0, Y0 = np.arccos(0.4), 15 / 16
li2 = lambda z: spence(1.0 - np.asarray(z, dtype=complex))


def configuration(): return [(0.0, TH0), (0.0, -TH0), (Y0, PI), (-Y0, PI)]
def gap(s): return oc.variance(s, configuration()) - oc.mercator(s)


def half_grid(s):
    """Z = |sin U| on graded nodes of [0, pi/2], 1 - x and 1 + x with x = s Z, and weights of total mass 1"""
    u = PI / 2 * oc.GX; return np.sin(u), 1 - s * np.sin(u), 1 + s * np.sin(u), oc.GW


def closed_formula(s):
    Z, omx, opx, w = half_grid(s); a = omx / opx; w2 = 1 / 31; ww = np.sqrt(w2)
    f = (3 * np.log(opx) + np.log(omx)) / 4
    H = lambda r, c: li2(r * np.exp(1j * np.arccos(c))).real
    L = lambda r: li2(r).real
    body = (L(a) + H(a, -17 / 25)) / 4 + (L(w2 / a) + L(w2 * a)) / 8 + H(ww * a, -0.4) / 2
    return w @ (f * f) - (w @ f) ** 2 + w @ body + L(w2) / 4 + H(ww, -0.4) / 2


def slope_bound(s):
    Z, omx, opx, w = half_grid(s); x = s * Z; a = omx / opx; w2 = 1 / 31; v = np.sqrt(w2) * a
    f = (3 * np.log(opx) + np.log(omx)) / 4; d = Z * (0.5 - x) / (omx * opx)
    q = s / (1 + np.sqrt(1 - s * s))
    return (2 * (w @ (f * d) - (w @ f) * (w @ d)) + w @ (-Z * np.log(1 - w2 / a) / (4 * omx * opx) + Z * np.log(1 + 0.8 * v + v * v) / (2 * omx * opx))
            + 2 * np.log(1 - q**4) / (s * np.sqrt(1 - s * s)))


def two_ring_minimum(s):
    w0 = brentq(lambda w: ph.normalized_slope(s, w), 1e-3, 0.75, xtol=1e-13)
    return tw.two_ring_variance(s, ph.t_of(s, w0))[0]


if __name__ == "__main__":
    print("1. general evaluation against the closed formula")
    for s in (0.62, 0.7, 0.78, 0.83):
        print(f"   s = {s}: V = {oc.variance(s, configuration()):.12f}, difference {oc.variance(s, configuration()) - closed_formula(s):+.1e}")
    print("2. V(A*) - V_s(A_M)")
    for s in (0.62, 0.66, 0.70, 0.74, 0.76, 0.77, 0.78, 0.79, 0.80, 0.81, 0.82, 0.83):
        print(f"   s = {s:.2f}: {gap(s):+.6e}   V_s(A_M) = {oc.mercator(s):.6f}")
    s0 = brentq(gap, 0.77, 0.79, xtol=1e-12)
    print(f"   zero at s = {s0:.10f}, {np.degrees(np.arcsin(s0)):.5f} deg; arcsin(39/50) = {np.degrees(np.arcsin(0.78)):.5f} deg")
    print("3. derivative: bound of the smooth part, central difference of the gap (h = 1e-5)")
    for s in (0.78, 0.79, 0.80, 0.81, 0.82, 0.83):
        print(f"   s = {s:.2f}: bound {slope_bound(s):+.5f}, difference quotient {(gap(s + 1e-5) - gap(s - 1e-5)) / 2e-5:+.5f}")
    print("4. A* against the minimum of the two-ring family")
    for s in (0.80, 0.83, 0.85, 0.86, 0.87, 0.88, 0.90, 0.95, 0.99):
        print(f"   s = {s:.2f}: V(A*) = {oc.variance(s, configuration()):.6f}, two-ring minimum = {two_ring_minimum(s):.6f}, V_s(A_M) = {oc.mercator(s):.6f}")
    sx = brentq(lambda s: oc.variance(s, configuration()) - two_ring_minimum(s), 0.83, 0.95, xtol=1e-9)
    print(f"   equal at s = {sx:.6f}, {np.degrees(np.arcsin(sx)):.3f} deg")
