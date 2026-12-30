"""Checker for the arithmetic and the witness behind the unrestricted bounds of classification.md, written
separately from collision_bounds_check.py.

1. Low inclinations, 0 < s <= 3/10: with r = 7/13 <= (1 - s) / (1 + s), the azimuthal variance of a configuration with a
   cone point in the closed band is at least (ln 2)^2 / (8 sum_{k=1..4} r^(-2k)) > 9/31250, and the Mercator variance
   is at most q^4 / (2 (1 - q^4)) < 8/28545 < 9/31250 with q < 2/13.  Exact rational arithmetic.
2. High inclinations: at s = 9/10 the member of phase 3/5 of the two-ring family has variance below V_s(A_M) / 2, by an
   interval enclosure that reuses check_transition.py; and d/ds [F_hat(s, 3/5) - V_s(A_M) / 2] < -1/10 for s >= 9/10, in
   rational arithmetic from the bounds of two-ring-family.md section 7.
Requires mpmath.  Run: uv run --locked python check_collision.py
"""
from fractions import Fraction as Fr
from mpmath import iv
import iv_outward as ivo
import check_transition as ct

iv.dps = 30

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    r = Fr(7, 13); total = sum(r ** (-2 * k) for k in range(1, 5))
    assert (1 - Fr(3, 10)) / (1 + Fr(3, 10)) == r
    assert ivo.log(2).a > ct.exact(Fr(69, 100)).b and Fr(6, 125) ** 2 * total < Fr(69, 100) ** 2          # (ln 2)^2 / total > (6/125)^2
    azimuthal = Fr(6, 125) ** 2 / 8
    assert 1 - Fr(3, 10) ** 2 > Fr(19, 20) ** 2
    q = Fr(3, 10) / (1 + Fr(19, 20)); mercator = q**4 / (2 * (1 - q**4))
    assert q == Fr(2, 13) and mercator == Fr(8, 28545) < azimuthal == Fr(9, 31250)
    print(f"low inclinations: azimuthal variance > {azimuthal} > {mercator} >= Mercator variance, for 0 < s <= 3/10")

    s, w = Fr(9, 10), Fr(3, 5)
    assert iv.sin(ct.exact(w)).b < ct.exact(Fr(7, 10)).a                                                  # the estimate of section 7 applies at this phase
    high = ct.gap(s, s, w, w, 2048, False) + ct.mercator(s, True).b / 2                                  # F_hat - V_s(A_M)/2 = (F_hat - V_s(A_M)) + V_s(A_M)/2
    low = ct.gap(s, s, w, w, 2048, True) + ct.mercator(s, False).a / 2
    assert high < 0
    print(f"F_hat(9/10, 3/5) - V_{{9/10}}(A_M) / 2 in [{float(low):.9f}, {float(high):.9f}], negative")
    root = Fr(11, 25); assert 1 - s * s < root * root and s * s > Fr(1, 2)
    x = (s / (1 + root)) ** 4; half_limit = (x + x * x / 2) / (s * root); two_ring_slope = Fr(7, 10) / 4 + 1 / (10 * s)
    assert ivo.log(2).b < ct.exact(Fr(7, 10)).a and half_limit - two_ring_slope > Fr(1, 10)
    print(f"s >= 9/10: d/ds V_s(A_M) / 2 > {float(half_limit):.10f}, d/ds F_hat(s, 3/5) < {float(two_ring_slope):.10f}, difference > 1/10")
    assert iv.sin(ct.exact(Fr(6415, 100)) * iv.pi / 180).b < ct.exact(s).a < iv.sin(ct.exact(Fr(6416, 100)) * iv.pi / 180).a
    assert iv.sin(ct.exact(Fr(1745, 100)) * iv.pi / 180).b < ct.exact(Fr(3, 10)).a < iv.sin(ct.exact(Fr(1746, 100)) * iv.pi / 180).a
    print("sin 17.45 deg < 3/10 < sin 17.46 deg; sin 64.15 deg < 9/10 < sin 64.16 deg")
    print("PASS")
