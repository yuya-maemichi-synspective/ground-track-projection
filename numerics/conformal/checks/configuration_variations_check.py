"""Floating point at 30 digits (mpmath): the first variations of configuration-variations.md, section 3, and the
identity (1) of that section.

With T = artanh(s sin U), U uniform on [-pi/2, pi/2], r_j = exp(-|T - t_j|), eps_j = sgn(t_j - T),
f = (1/4) sum_j |T - t_j| - ln cosh T and z_jl = r_j r_l exp(i (lam_j - lam_l)):

    d/dt_j   V_s = (1/2) Cov(f, eps_j) + (1/4) E[eps_j ln(1 - r_j^2)] + (1/4) sum_{l != j} E[eps_j ln|1 - z_jl|]
    d/dlam_j V_s = (1/4) sum_{l != j} E Im ln(1 - z_jl)

For a cone point inside the band, with U_j = arcsin(tanh t_j / s), X = s sin U and eps = eps_j:

(1) ln(1 - r_j^2) = ln|U - U_j| + ln(2 s) + ln cos((U + U_j)/2) + ln(sin((U - U_j)/2) / ((U - U_j)/2))
                    - ln(1 + eps tanh t_j) - ln(1 - eps X)

1. The two sides of (1) at random s, t_j and U.
2. The mean of eps_j ln|U - U_j| against its closed form (U+ (ln U+ - 1) - U- (ln U- - 1)) / pi, U+- = pi/2 +- U_j.
3. The first variations at two configurations: with (1) and a Gauss-Legendre rule of n nodes on each piece of the
   phase, the logarithm ln|U - U_j| integrated in closed form; the same rule without (1); and the form without (1) by
   mpmath's tanh-sinh quadrature.
   The nodes and weights of the rule are those of numpy, in binary64, so the differences stop near 1e-17.
4. The first variations with (1) against central differences of the variance of occupancy_symmetry_breaking_check.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/configuration_variations_check.py.  Needs mpmath, numpy and scipy.

    uv run --locked python conformal/checks/configuration_variations_check.py > conformal/checks/configuration_variations_check.log
"""
import random

import numpy as np
from mpmath import mp, mpf, mpc, asin, atanh, tanh, sin, cos, cosh, exp, log, pi, quad, arg, sign

from numerics.conformal.checks import occupancy_symmetry_breaking_check as sb

mp.dps = 30


def phase(s, t):
    return asin(tanh(t) / s)


def identity_sides(s, tj, U):
    """the two sides of (1)"""
    Uj = phase(s, tj); T = atanh(s * sin(U)); eps = sign(tj - T); X = s * sin(U)
    left = log(1 - exp(-2 * abs(T - tj)))
    right = (log(abs(U - Uj)) + log(2 * s) + log(cos((U + Uj) / 2)) + log(sin((U - Uj) / 2) / ((U - Uj) / 2))
             - log(1 + eps * tanh(tj)) - log(1 - eps * X))
    return left, right


def pieces(s, t):
    cuts = sorted({-pi / 2, pi / 2} | {phase(s, tj) for tj in t if abs(tanh(tj)) < s})
    return list(zip(cuts[:-1], cuts[1:]))


_gl = {}


def gauss_legendre(n):
    if n not in _gl:
        x, w = np.polynomial.legendre.leggauss(n)
        _gl[n] = [(mpf(float(a)), mpf(float(b))) for a, b in zip(x, w)]
    return _gl[n]


def mean(g, s, t, n):
    """E g(U): Gauss-Legendre with n nodes on each piece, or tanh-sinh when n is None"""
    total = mpf(0)
    for a, b in pieces(s, t):
        if n is None:
            total += quad(g, [a, b])
        else:
            total += sum(w * g((a + b) / 2 + (b - a) / 2 * x) for x, w in gauss_legendre(n)) * (b - a) / 2
    return total / pi


def first_variations(s, t, lam, n, with_identity):
    """(d/dt_1, ..., d/dt_4, d/dlam_1, ..., d/dlam_4) of the variance"""
    def T_of(U): return atanh(s * sin(U))
    def eps(j, U): return sign(t[j] - T_of(U))
    def r(j, U): return exp(-abs(T_of(U) - t[j]))
    def f(U): return sum(abs(T_of(U) - tj) for tj in t) / 4 - log(cosh(T_of(U)))
    Ef = mean(f, s, t, n); out = []
    for j in range(4):
        inside = abs(tanh(t[j])) < s
        cov = mean(lambda U: f(U) * eps(j, U), s, t, n) - Ef * mean(lambda U: eps(j, U), s, t, n)
        if inside and with_identity:
            Uj = phase(s, t[j]); up, um = pi / 2 + Uj, pi / 2 - Uj
            def rest(U): return identity_sides(s, t[j], U)[1] - log(abs(U - Uj))
            own = (up * (log(up) - 1) - um * (log(um) - 1)) / pi + mean(lambda U: eps(j, U) * rest(U), s, t, n)
        else:
            own = mean(lambda U: eps(j, U) * log(1 - r(j, U) ** 2), s, t, n)
        pair = sum(mean(lambda U, l=l: eps(j, U) * log(abs(1 - r(j, U) * r(l, U) * exp(mpc(0, lam[j] - lam[l])))), s, t, n) for l in range(4) if l != j)
        out.append(cov / 2 + own / 4 + pair / 4)
    for j in range(4):
        out.append(sum(mean(lambda U, l=l: arg(1 - r(j, U) * r(l, U) * exp(mpc(0, lam[j] - lam[l]))), s, t, n) for l in range(4) if l != j) / 4)
    return out


def e(x):
    return f"{float(abs(x)):.1e}"


def main():
    random.seed(1)
    print("1. the two sides of (1), 2000 random (s, t_j, U) with the cone point inside the band and U on either side of U_j")
    worst = mpf(0); small = mpf(1)
    for _ in range(2000):
        s = mpf(random.uniform(0.05, 0.999)); Uj = mpf(random.uniform(-1.5, 1.5)); tj = atanh(s * sin(Uj))
        U = mpf(random.uniform(-1.5707, 1.5707))
        if abs(U - Uj) < mpf(10) ** -6: continue
        left, right = identity_sides(s, tj, U); worst = max(worst, abs(left - right)); small = min(small, abs(U - Uj))
    print(f"   largest |left - right| = {e(worst)}; smallest |U - U_j| in the sample {e(small)}")

    print("2. E[eps_j ln|U - U_j|] against (U+ (ln U+ - 1) - U- (ln U- - 1)) / pi")
    for Uj in (mpf("-1.2"), mpf("0.3"), mpf("1.5")):
        num = (quad(lambda U: log(Uj - U), [-pi / 2, Uj]) - quad(lambda U: log(U - Uj), [Uj, pi / 2])) / pi
        up, um = pi / 2 + Uj, pi / 2 - Uj
        print(f"   U_j = {float(Uj):+.1f}: difference {e(num - (up * (log(up) - 1) - um * (log(um) - 1)) / pi)}")

    s = mpf("0.8")
    cases = (("two cone points inside the band, one in each cap", [mpf("0.31"), mpf("-0.12"), mpf("1.6"), mpf("-1.9")], [mpf("0.7"), mpf("-0.9"), mpf("3.3"), mpf("2.6")]),
             ("four cone points inside the band", [mpf("0.62"), mpf("0.18"), mpf("-0.27"), mpf("-0.74")], [mpf("0.2"), mpf("1.9"), mpf("3.4"), mpf("4.6")]))
    print(f"3. first variations at s = {float(s)}: largest difference from the form without (1) by tanh-sinh quadrature")
    keep = []
    for name, t, lam in cases:
        ref = first_variations(s, t, lam, None, False)
        print(f"   {name}; beta = {float(atanh(s)):.4f}")
        for n in (10, 20, 40):
            a = first_variations(s, t, lam, n, True); b = first_variations(s, t, lam, n, False)
            print(f"      {n:2d} nodes on a piece: with (1) {e(max(abs(x - y) for x, y in zip(a, ref)))}, without (1) {e(max(abs(x - y) for x, y in zip(b, ref)))}")
        keep.append((name, t, lam, first_variations(s, t, lam, 40, True)))

    print("4. first variations with (1), 40 nodes, against central differences of the variance with step 1e-4")
    for name, t, lam, g in keep:
        y = np.array([float(v) for v in t + lam])
        num = sb.gradient(lambda q: sb.variance(float(s), q[:4], q[4:]), y, h=1e-4)
        d = np.abs(num - np.array([float(v) for v in g]))
        print(f"   {name}: largest difference {d.max():.1e}; largest |first variation| {max(abs(float(v)) for v in g):.4f}")
        assert d.max() < 1e-7


if __name__ == "__main__":
    main()
