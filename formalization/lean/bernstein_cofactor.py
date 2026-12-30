"""Cofactor of the Bernstein expansion of kernel-diagonal.md §7, for the Lean proof by `linear_combination`.

With P = v (1 - y^2)^2 S'' written without denominators (y = s u) and R = sum_k B_k C(4, k) s^k (1 - s)^(4 - k):
P - R = c (u^2 + v^2 - 1) with a polynomial c.  Prints c in Lean syntax and checks the identity exactly.
"""
import sympy as sp

s, u, v, m, r = sp.symbols("s u v m r")
p, q, y = (1 + m) / 2, (1 - m) / 2, s * u
P = (-4 * r * u * (1 - y**2) ** 2
     + s * v**2 * r * ((1 + 3 * q) * (1 - y) * (1 + y) ** 2 - (1 + 3 * p) * (1 + y) * (1 - y) ** 2)
     + v * p**2 * (y + s**2) * (1 - y) ** 2 + v * q**2 * (y - s**2) * (1 + y) ** 2)
# the same expression as expansion.py, to tie P to S''
S2 = -4 * r * u / v + s * v * r * ((1 + 3 * q) / (1 - y) - (1 + 3 * p) / (1 + y)) + p**2 * (y + s**2) / (1 + y) ** 2 + q**2 * (y - s**2) / (1 - y) ** 2
assert sp.simplify(sp.cancel(v * (1 - y**2) ** 2 * S2) - sp.expand(P)) == 0
w, R = 1 + m**2, sp.Rational
B = [-4 * r * u,
     -4 * r * u - R(3, 4) * r * m * v**2 + w * u * v / 8,
     -r * u * (R(19, 6) - u**2 / 2) - R(3, 2) * r * m * v**2 + w * u * v / 4 + m * v * (R(1, 6) - u**2 / 3),
     v * (w * u * (1 + u**2) / 8 + m * (R(1, 2) - u**2)) - r * v**2 * (R(3, 2) * u + R(3, 4) * m * (3 - u**2)),
     v**3 * (m - w * u / 2 - r * v * (3 * m - u))]
Rhs = sum(B[k] * sp.binomial(4, k) * s**k * (1 - s) ** (4 - k) for k in range(5))
c, rem = sp.div(sp.expand(P - Rhs), u**2 + v**2 - 1, v)
assert rem == 0, rem
assert sp.expand(P - Rhs - c * (u**2 + v**2 - 1)) == 0
c = sp.factor_terms(sp.expand(c))
def lean(e):
    e = sp.expand(e)
    out = []
    for term in sp.Add.make_args(e):
        coeff, mono = term.as_coeff_Mul()
        ms = []
        for b, ex in mono.as_powers_dict().items():
            ms.append(f"{b}^{ex}" if ex != 1 else f"{b}")
        cs = f"({coeff.p}/{coeff.q})" if coeff.q != 1 else f"({coeff.p})"
        out.append("*".join([cs] + sorted(ms)))
    return " + ".join(out)
print(len(sp.Add.make_args(sp.expand(c))), "terms")
print(lean(c))
