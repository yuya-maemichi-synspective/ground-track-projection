"""Exact check of the Bernstein expansion used in kernel-diagonal.md, section 7.

With u = sin(omega), v = cos(omega), m = 2 omega / pi, r = 1 / pi, p = (1 + m)/2, q = (1 - m)/2, y = s u:

    S'' = -4 r u / v + s v r [(1 + 3 q)/(1 - y) - (1 + 3 p)/(1 + y)] + p^2 (y + s^2)/(1 + y)^2 + q^2 (y - s^2)/(1 - y)^2

Claim: v (1 - s^2 u^2)^2 S'' = sum_k B_k C(4, k) s^k (1 - s)^(4 - k) as polynomials in (s, u, v, m, r) modulo u^2 + v^2 = 1.
The multiplier is nonzero for 0 < s < 1, 0 < omega < pi/2, where v > 0 and |s u| < 1.  Exits nonzero if the identity fails.
"""
import sys
import sympy as sp

s, u, v, m, r = sp.symbols("s u v m r")
p, q, y = (1 + m) / 2, (1 - m) / 2, s * u
S2 = -4 * r * u / v + s * v * r * ((1 + 3 * q) / (1 - y) - (1 + 3 * p) / (1 + y)) + p**2 * (y + s**2) / (1 + y) ** 2 + q**2 * (y - s**2) / (1 - y) ** 2
lhs = sp.expand(sp.cancel(v * (1 - y**2) ** 2 * S2))
w, R = 1 + m**2, sp.Rational
B = [-4 * r * u,
     -4 * r * u - R(3, 4) * r * m * v**2 + w * u * v / 8,
     -r * u * (R(19, 6) - u**2 / 2) - R(3, 2) * r * m * v**2 + w * u * v / 4 + m * v * (R(1, 6) - u**2 / 3),
     v * (w * u * (1 + u**2) / 8 + m * (R(1, 2) - u**2)) - r * v**2 * (R(3, 2) * u + R(3, 4) * m * (3 - u**2)),
     v**3 * (m - w * u / 2 - r * v * (3 * m - u))]
rhs = sum(B[k] * sp.binomial(4, k) * s**k * (1 - s) ** (4 - k) for k in range(5))
residue = sp.expand(sp.rem(sp.expand(lhs - rhs), u**2 + v**2 - 1, v))
print(f"sympy {sp.__version__}: left side is a polynomial: {lhs.is_polynomial(s, u, v, m, r)}, degree in s: {sp.degree(lhs, s)}; left - right modulo u^2 + v^2 - 1: {residue}")
sys.exit(0 if residue == 0 and lhs.is_polynomial(s, u, v, m, r) else 1)
