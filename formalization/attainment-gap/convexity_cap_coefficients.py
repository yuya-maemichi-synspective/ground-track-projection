#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["python-flint==0.9.0"]
# ///
"""The constants of the lemma on the convexity of the variance in the cap coefficients (identification.md,
section 2): two cone points in the band, one in each cap, 311/400 <= s <= 779/1000.

For band points with both ordinates in [-2/25, 2/25] and the longitude difference in [21 pi/32, 24 pi/32], and for all
cap coefficients of the closed unit disk, the second derivative of the variance along (u_N, u_S) is at least
mu (|u_N|^2 + |u_S|^2) with

    mu = (g_1 - o_1) / 4 - sum_{n=2}^{8} N_n - tail,

where g_n = E e^{-2n(beta - T)} and o_n = e^{-2 n beta} are the entries of the Gram matrix of the two cap functions of
the mode n, beta = artanh s, and N_n bounds the negative part of the mode n through A_n >= |Zhat_n|:

    N_2 = (g_2 A_2 + o_2 (1 + A_2)) / 8,
    N_3 = (3/16) b (b / (4 a))^(1/3),  a = g_3 / 3 - o_3,  b = (2/3) (g_3 A_3 + o_3 (1 + A_3)),
    N_n = (1 - 1/n) (g_n A_n + o_n (1 + A_n)) / 4  for 4 <= n <= 8,
    tail = 0.5005 rho^9 / (1 - rho) + e^{-18 beta},  rho = e^{-(beta - 2/25)}.

A_n comes from the coefficient l_n(t) of one band point at the ordinate t: Zhat_n = l_n(t_b) + l_n(t_c) e^{i n lam_bc}.
All numbers are balls of Arb at 80 bits, with s the ball of the whole range and t a ball for each of 64 cells; the
integrals over the phase are rigorous.  The program prints upper ends rounded up and lower ends rounded down, to six places, and ends
with PASS if mu > 0.

    uv run convexity_cap_coefficients.py > convexity_cap_coefficients.log
"""

import sys
from fractions import Fraction as Fr

import flint
from flint import acb, arb, ctx

ctx.prec = 80
PI = arb.pi()
S_LOW, S_HIGH = arb(311) / 400, arb(779) / 1000
T_MAX = arb(2) / 25
THETA = (21 * PI / 32).union(24 * PI / 32)
MODES, CELLS = 8, 64


def exact(x): man, exp = x.man_exp(); return Fr(int(man)) * Fr(2) ** int(exp)      # the value of an exact ball
def decimal(q, places, up, scientific=False):
    """the rational q in decimal, rounded up if `up` and down otherwise, with `places` digits after the point"""
    q = Fr(q); e = 0
    if scientific and q:
        while abs(q) >= Fr(10) ** (e + 1): e += 1
        while abs(q) < Fr(10) ** e: e -= 1
    n = q * Fr(10) ** (places - e); n = -(-n.numerator // n.denominator) if up else n.numerator // n.denominator
    if scientific and abs(n) == 10 ** (places + 1): n //= 10; e += 1
    digits = str(abs(n)).rjust(places + 1, "0"); text = ("-" if n < 0 else "") + digits[:-places] + "." + digits[-places:]
    return text + f"e{e:+03d}" if scientific else text


def integral(f, a, b):
    """(1/pi) times the integral of the analytic function f over [a, b]."""
    return acb.integral(lambda z, analytic: f(z), a, b).real / PI


def terms():
    s = S_LOW.union(S_HIGH)
    beta = s.atanh()
    half = PI / 2
    edges = [-T_MAX + 2 * T_MAX * k / CELLS for k in range(CELLS + 1)]
    cuts = [(t.tanh() / s).asin() for t in edges]  # the phase at which the track has the ordinate t
    rows = []
    for n in range(1, MODES + 1):

        def power(z, n=n):
            return ((1 + s * z.sin()) / (1 - s * z.sin())) ** n  # e^{2 n T}

        o = (-2 * n * beta).exp()
        g = o * integral(power, -half, half)
        if n == 1:
            rows.append((1, g, o, None, (g - o) / 4))
            continue
        # E[e^{2nT}; U < U_t] at the edges of the cells; it increases with t
        below = [integral(power, -half, cuts[0])]
        for k in range(CELLS):
            below.append(below[-1] + integral(power, cuts[k], cuts[k + 1]))
        north = []  # <e^{n(T - beta)}, e^{-n|T - t|}> for t in a cell
        for k in range(CELLS):
            t = edges[k].union(edges[k + 1])
            mass = (cuts[k].union(cuts[k + 1]) + half) / PI
            north.append((-n * (beta + t)).exp() * below[k].union(below[k + 1]) + (-n * (beta - t)).exp() * (1 - mass))
        hull = None
        for k in range(CELLS):
            minus_l = (g * north[k] - o * north[CELLS - 1 - k]) / (g * g - o * o)  # -l_n(t) on the cell
            assert minus_l > 0
            hull = minus_l if hull is None else hull.union(minus_l)
        small, big = arb(hull.lower()), arb(hull.upper())
        cosine = arb((n * THETA).cos().upper())
        # |l_b + l_c e^{i n lam_bc}|^2 = (l_b - l_c)^2 + 2 l_b l_c (1 + cos n lam_bc)
        size = ((big - small) ** 2 + 2 * big * big * (1 + cosine)).sqrt()
        m = g * size + o * (1 + size)
        if n == 2:
            assert g / 2 > o
            negative = m / 8
        elif n == 3:
            a, b = g / 3 - o, m * 2 / 3
            assert a > 0 and b < 4 * a
            negative = b * 3 / 16 * (b / (4 * a)).root(3)
        else:
            assert g / n > o
            negative = (1 - arb(1) / n) * m / 4
        rows.append((n, g, o, size, negative))
    rho = (-(beta - T_MAX)).exp()
    # for n >= 9: g_n >= 0.288 e^{-n beta}, the mass of the phases with T >= beta / 2 being at least 0.288,
    # so o_n / g_n < 0.001 and g_n / (g_n - o_n) < 1.001; with A_n <= 2 rho^n / (g_n - o_n) the mode n is below 0.5005 rho^n + e^{-2 n beta}
    assert (beta / 2).tanh() / s < arb("0.6163") and (half - arb("0.6163").asin()) / PI > arb("0.288")
    assert (-9 * beta).exp() / arb("0.288") < arb("0.001")
    tail = arb("0.5005") * rho ** (MODES + 1) / (1 - rho) + (-2 * (MODES + 1) * beta).exp()
    return rows, tail


def main():
    print(
        "Python",
        sys.version.split()[0],
        "python-flint",
        flint.__version__,
        "FLINT",
        flint.__FLINT_VERSION__,
        "bits",
        ctx.prec,
    )
    print(f"s in [311/400, 779/1000]; |t_b|, |t_c| <= 2/25; lam_bc in [21 pi/32, 24 pi/32]; {CELLS} cells of t")
    rows, tail = terms()
    first = rows[0][4]
    up = lambda v: decimal(exact(v.upper()), 6, True)
    down = lambda v: decimal(exact(v.lower()), 6, False)
    print(f"n=1 g<={up(rows[0][1])} o<={up(rows[0][2])} (g-o)/4>={down(first)}")
    total = arb(0)
    for n, g, o, size, negative in rows[1:]:
        print(f"n={n} g<={up(g)} o<={up(o)} A<={up(size)} N<={up(negative)}")
        total += negative
    mu = first - total - tail
    print(f"tail<={up(tail)} sum_of_N<={up(total)} mu>={down(mu)}")
    ok = mu > 0
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    sys.exit(main())
