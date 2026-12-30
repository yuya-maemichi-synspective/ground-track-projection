# /// script
# requires-python = ">=3.11"
# dependencies = ["sympy==1.14.0", "python-flint==0.9.0"]
# ///
"""Inputs of the SMT files smt/attainment_*.smt2: the steps of the lemmas of mercator-limit.md, sections 4 to 6,
that contain derivatives or transcendental functions.

Part 1 (sympy) checks closed forms as identities: the derivatives of T = artanh(s sin U) in the phase U and in s, the
derivatives in s as functions of T, and their derivatives in T, whose values at T = artanh s are the two Lipschitz
constants.  Part 2 (Arb, 128 bits) encloses the numerical inputs: artanh s, the length of the range of the zonal
function, the largest values of x exp(-x) and x^2 exp(-x), and the sums over the modes.  Exits nonzero on a failure.
"""

import sys

import sympy as sp
from flint import arb, ctx

results = []


def check(name, ok):
    results.append(bool(ok))
    print(f"{'ok    ' if ok else 'FAILED'}  {name}")


def zero(expr):
    return sp.simplify(expr) == 0


# --- Part 1: closed forms
s, U, g, T, x = sp.symbols("s U g T x", positive=True)
track = sp.atanh(s * sp.sin(U))
den = 1 - s**2 * sp.sin(U) ** 2
check(
    "dT/dU = s cos U / (1 - s^2 sin^2 U)", zero(sp.diff(track, U) - s * sp.cos(U) / den)
)
second = s * sp.sin(U) * (2 * s**2 - 1 - s**2 * sp.sin(U) ** 2) / den**2
check(
    "d2T/dU2 = s sin U (2 s^2 - 1 - x^2) / (1 - x^2)^2, x = s sin U",
    zero(sp.diff(track, U, 2) - second),
)
check("dT/ds = sin U / (1 - x^2)", zero(sp.diff(track, s) - sp.sin(U) / den))
check(
    "d2T/ds2 = 2 s sin^3 U / (1 - x^2)^2",
    zero(sp.diff(track, s, 2) - 2 * s * sp.sin(U) ** 3 / den**2),
)

# with tanh T = s g: the derivatives in s as functions of T
at_T = {g: sp.tanh(T) / s}
first_T = sp.sinh(2 * T) / (2 * s)
second_T = 2 * sp.sinh(T) ** 3 * sp.cosh(T) / s**2
check(
    "dT/ds = sinh 2T / (2 s)",
    zero((g / (1 - s**2 * g**2)).subs(at_T).rewrite(sp.exp) - first_T.rewrite(sp.exp)),
)
check(
    "d2T/ds2 = 2 sinh^3 T cosh T / s^2",
    zero(
        (2 * s * g**3 / (1 - s**2 * g**2) ** 2).subs(at_T).rewrite(sp.exp)
        - second_T.rewrite(sp.exp)
    ),
)
lip1 = sp.cosh(2 * T) / s
lip2 = 2 * (3 * sp.sinh(T) ** 2 * sp.cosh(T) ** 2 + sp.sinh(T) ** 4) / s**2
check(
    "d/dT of sinh 2T / (2 s) is cosh 2T / s",
    zero((sp.diff(first_T, T) - lip1).rewrite(sp.exp)),
)
check(
    "d/dT of 2 sinh^3 T cosh T / s^2 is 2 (3 sinh^2 cosh^2 + sinh^4) / s^2",
    zero((sp.diff(second_T, T) - lip2).rewrite(sp.exp)),
)
beta = sp.atanh(s)
u = 1 - s**2
check(
    "cosh(2 artanh s) / s = (1 + s^2) / ((1 - s^2) s)",
    zero(sp.expand_trig(lip1).subs(T, beta) - (1 + s**2) / (u * s)),
)
check(
    "at T = artanh s the second constant is 2 (3 + s^2) / (1 - s^2)^2",
    zero(lip2.subs(T, beta) - 2 * (3 + s**2) / u**2),
)
check(
    "ln cosh artanh s = -ln(1 - s^2) / 2", zero(sp.log(sp.cosh(beta)) + sp.log(u) / 2)
)
check(
    "d/dx of x exp(-x) is (1 - x) exp(-x)",
    zero(sp.diff(x * sp.exp(-x), x) - (1 - x) * sp.exp(-x)),
)
check(
    "d/dx of x^2 exp(-x) is x (2 - x) exp(-x)",
    zero(sp.diff(x**2 * sp.exp(-x), x) - x * (2 - x) * sp.exp(-x)),
)

# --- Part 2: enclosures
ctx.prec = 128


def below(name, value, bound):
    check(f"{name}: {value.str(12)} < {bound}", value < arb(bound))


def q(a, b):
    return arb(a) / arb(b)


for label, top, length in (
    ("77/100", q(77, 100), "2.6"),
    ("779/1000", q(779, 1000), "2.56"),
):
    b = top.atanh()
    if label == "77/100":
        below("artanh(77/100), increasing in s", b, "1.03")
        below("2 artanh(77/100), the largest distance of two ordinates", 2 * b, "2.06")
    below(
        f"range of f at s = {label}, increasing in s: 2 artanh s - ln(1 - s^2) / 2",
        2 * b - (1 - top * top).log() / 2,
        length,
    )
top = q(779, 1000)
below(
    "range of f_2 at s = 779/1000, increasing in s: artanh s - ln(1 - s^2) / 2",
    top.atanh() - (1 - top * top).log() / 2,
    "1.52",
)
below(
    "sum of 1/n^2 for n <= 40, times 380",
    380 * sum(q(1, k * k) for k in range(1, 41)),
    "616",
)
below(
    "sum of 1/n^2 for n <= 20, times 380",
    380 * sum(q(1, k * k) for k in range(1, 21)),
    "607",
)
below("ln cosh artanh(77/100)", -(1 - q(77, 100) ** 2).log() / 2, "0.5")
below("largest x exp(-x), at x = 1", arb(-1).exp(), "0.5")
below("largest x^2 exp(-x), at x = 2", 4 * arb(-2).exp(), "1")
pi = arb.pi()
check(f"3.14 < pi < 3.15: {pi.str(12)}", q(314, 100) < pi < q(315, 100))
for n, bound in ((40, "4.3"), (20, "3.6")):
    below(f"sum of 1/n for n <= {n}", sum(q(1, k) for k in range(1, n + 1)), bound)
below(
    "sum of 1/n^2 for n <= 40, times (2 * 144 + 8 * 344) / 8",
    380 * sum(q(1, k * k) for k in range(1, 41)),
    "760",
)

print(
    f"sympy {sp.__version__}, python-flint {__import__('flint').__version__}: {sum(results)} of {len(results)} checks hold"
)
sys.exit(0 if all(results) else 1)
