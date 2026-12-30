"""Multiple precision without enclosures (mpmath, 40 digits): the variance of the two-ring family for the polar orbit
and its derivative in the Mercator ordinate a of the rings, coded from two-ring-family.md with tanh-sinh quadrature
in Y = |T| on the pieces (0, a), (a, a + 1), (a + 1, 60); the dilogarithm and the logarithm keep their singularity
at Y = a at an end of a piece. Values at the two ends and the middle of the bracket of the stationary point, the
derivative against a central difference of the variance, and the ordinate where the derivative vanishes, by the
secant method; and the variance against the binary64 evaluator numerics/minimizer_identity/polar/polar_variance.py,
which treats the four cone points separately. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_tworing_polar_orbit_check.py.

    uv run --locked python conformal/checks/occupancy_tworing_polar_orbit_check.py > conformal/checks/occupancy_tworing_polar_orbit_check.log
"""
import math
import sys
from pathlib import Path

import mpmath as mp

mp.mp.dps = 40
dens = lambda Y: 2 / (mp.pi * mp.cosh(Y))

def E(fn, a):
    return mp.quad(lambda Y: dens(Y) * fn(Y), [0, a, a + 1, 60])

def V(a):
    g = lambda Y: max(Y, a) - mp.log(mp.cosh(Y))
    m1 = E(g, a); m2 = E(lambda Y: g(Y) ** 2, a)
    li = lambda Y: mp.polylog(2, mp.exp(-4 * abs(Y - a))) + mp.polylog(2, mp.exp(-4 * (Y + a)))
    cross = lambda Y: mp.polylog(2, -mp.exp(-4 * max(Y, a)))
    return m2 - m1**2 + mp.re(E(li, a)) / 8 + mp.re(E(cross, a)) / 4

def dV(a):
    g = lambda Y: max(Y, a) - mp.log(mp.cosh(Y))
    P = mp.quad(dens, [0, a]); m1 = E(g, a); low = mp.quad(lambda Y: dens(Y) * g(Y), [0, a])
    sing = lambda Y: mp.sign(a - Y) * mp.log(1 - mp.exp(-4 * abs(Y - a))) if Y != a else mp.mpf(0)
    reg = lambda Y: mp.log(1 - mp.exp(-4 * (Y + a)))
    return 2 * (low - m1 * P) + E(sing, a) / 2 + E(reg, a) / 2 + P * mp.log(1 + mp.exp(-4 * a))

if __name__ == "__main__":
    ordinate = lambda deg: mp.atanh(mp.sin(mp.mpf(deg) * mp.pi / 180))
    lo, hi = ordinate("35.9032529"), ordinate("35.9032530"); mid = (lo + hi) / 2
    print("mpmath", mp.__version__, "digits", mp.mp.dps)
    print("derivative at the ring latitude 35.9032529 deg:", mp.nstr(dV(lo), 15))
    print("derivative at the ring latitude 35.9032530 deg:", mp.nstr(dV(hi), 15))
    print("variance at the middle of the bracket:", mp.nstr(V(mid), 25))
    h = mp.mpf(10) ** -12
    print("derivative at 35.9032529 deg by a central difference of the variance, step 1e-12:", mp.nstr((V(lo + h) - V(lo - h)) / (2 * h), 12))
    a0, a1 = lo, hi; f0, f1 = dV(a0), dV(a1)
    for _ in range(4):
        a2 = a1 - f1 * (a1 - a0) / (f1 - f0); a0, f0, a1, f1 = a1, f1, a2, dV(a2)
    print("zero of the derivative: ordinate", mp.nstr(a1, 20), "latitude", mp.nstr(mp.asin(mp.tanh(a1)) * 180 / mp.pi, 15), "deg; variance there", mp.nstr(V(a1), 25))
    from numerics.minimizer_identity.polar import polar_variance as pv
    for a in (0.5, 0.6721896, 0.9):
        v = float(pv.V(pv.two_ring(math.degrees(math.asin(math.tanh(a))))))
        print(f"ordinate {a}: variance {mp.nstr(V(mp.mpf(a)), 18)}; four separate cone points in binary64 differ by {v - float(V(mp.mpf(a))):+.1e}")
