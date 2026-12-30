#!/usr/bin/env python3
"""Checks the arithmetic of classification.md, sections 2 and 3, and the witness at s = 9/10 of section 3.

Prerequisites (analytic): the Fourier form of the variance (configuration-variations.md,
section 1), the bound of the variance with two cone points in one cap and the estimate of the
derivative at a fixed phase (classification.md, section 3). This script does not prove
those statements. Requires mpmath; no numerical quadrature samples used.
"""
from fractions import Fraction as F
from mpmath import iv
import iv_outward as ivo

iv.dps = 25


def point(x):
    x = F(x)
    return iv.mpf(x.numerator) / x.denominator


def atanh(x):
    return ivo.ln((1 + x) / (1 - x)) / 2


def maximum(x, y):
    return iv.mpf([max(x.a, y.a), max(x.b, y.b)])


def li2_partial(x, n):
    p = iv.mpf(0)
    for k in range(n, 0, -1):
        p = x * (p + iv.mpf(1) / k**2)
    return p


def li2_upper(x, n=64):
    x = x.b
    tail = (iv.mpf(1) / n).b
    if x < 1:
        tail = min(tail, (x**(n+1) / ((n+1)**2 * (1-x))).b)
    return li2_partial(x, n) + tail


def low_inclination_arithmetic():
    r, h = F(7, 13), F(6, 125)
    S = sum(r**(-2*k) for k in range(1, 5))
    # log(2) = 2 atanh(1/3) > 2/3 + 2/81 > 69/100.
    assert F(2, 3) + F(2, 81) > F(69, 100)
    assert h*h*S < F(69, 100)**2
    assert 1-F(3, 10)**2 > F(19, 20)**2
    q = F(3, 10)/(1+F(19, 20))
    C_upper = q**4/(2*(1-q**4))
    assert C_upper < h*h/8
    print('LOW ARITHMETIC PASS', 'Mercator upper', C_upper, 'angular lower', h*h/8)


def high_inclination_arithmetic():
    s, r = F(9, 10), F(11, 25)
    assert 1-s*s < r*r and s*s > F(1, 2)
    x = (s/(1+r))**4
    half_C_derivative_lower = (x+x*x/2)/(s*r)
    # log(2) < 7/10, checked independently by interval evaluation.
    assert ivo.ln(2).b < point(F(7, 10)).a
    fixed_phase_derivative_upper = F(7, 40)+1/(10*s)
    assert half_C_derivative_lower-fixed_phase_derivative_upper > F(1, 10)
    print('HIGH DERIVATIVE ARITHMETIC PASS',
          float(half_C_derivative_lower), float(fixed_phase_derivative_upper))


def witness(n=1024):
    s, omega = point(F(9, 10)), point(F(3, 5))
    t = atanh(s*iv.sin(omega))
    fs = []
    az = iv.mpf(0)
    for k in range(n):
        Z = iv.sin((iv.pi/2)*iv.mpf([k,k+1])/n)
        x = s*Z
        r = atanh(x)
        H = -ivo.ln(1-x*x)/2
        m = maximum(r,t)
        fs.append(maximum(ivo.ln(1+x), t-H))
        z1 = ivo.exp(-4*abs(r-t))
        z2 = ivo.exp(-4*(r+t))
        z3 = ivo.exp(-4*m).a
        az += (li2_upper(z1)+li2_upper(z2))/8 + (-z3+z3**2/4)/4
    center = (sum(fs)/n).mid
    fs = [f-center for f in fs]
    variance = sum(f**2 for f in fs)/n-(sum(fs)/n)**2
    q4 = (s/(1+iv.sqrt(1-s*s)))**4
    half_C_lower = li2_partial(q4,12)/4
    gap_upper = variance + az/n - half_C_lower
    assert gap_upper.b < point(F(-1,1000)).a
    print('HIGH WITNESS PASS', 'upper bound on F_hat(9/10, 3/5) - V_s(A_M)/2:', gap_upper.b)


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Enable Python assertions')
    low_inclination_arithmetic()
    high_inclination_arithmetic()
    witness()
