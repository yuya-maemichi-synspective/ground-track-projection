"""The first variation of the two-ring p2 family in the phase coordinate.

Phase w in (0, pi/2) of a ring: y = s sin w, t = artanh y, p = Pr(|T| < t) = 2 w / pi, for T = artanh X, X = s sin U,
U uniform on [-pi/2, pi/2]. The normalized slope is

    G(w) = F_s'(t(w)) / p = ln(2 s) + Cl2(pi - 2 w) / w + pi W(w) / (2 w) - pi t / w - 2 N(t) + 2 ln cosh t + ln(2 cosh 2 t),

    W(w) = E[sgn(y - X) ln(1 - X y)],   N(t) = E[max(|T|, t) - ln cosh T],   Cl2 the Clausen function.

Its derivative is the sum of five parts, in the order of normalized_slope_derivative:
    (Cl2(pi - 2w) / w)',  (pi W / (2 w))',  -pi (t / w)',  -2 p t',  2 t' (tanh t + tanh 2t),
with W'(w) = (2 / pi) ln(1 - y^2) + y' V(y), V(y) = E[(R 1{R > y} - R^2 y 1{R < y}) / (1 - R^2 y^2)], R = |X|.
bound(s) is the coefficient in G'(w) <= w (-2/3 + bound(s)); bound1(s), for s^2 <= 1/2, is the smaller coefficient obtained
by bounding the zonal and hyperbolic parts together.
"""
import numpy as np
import mpmath as mp
from scipy.integrate import quad

PI = np.pi


def cl2(theta): return float(mp.clsin(2, theta))


def _mean(f, w, eps=1e-13):
    """E f(U) over U uniform on [-pi/2, pi/2], split at -w, 0, w"""
    knots = [-PI / 2, -w, 0.0, w, PI / 2]
    return sum(quad(f, knots[k], knots[k + 1], epsabs=eps, epsrel=eps, limit=400)[0] for k in range(4)) / PI


def t_of(s, w): return np.arctanh(s * np.sin(w))


def N(s, w):
    t = t_of(s, w)
    return _mean(lambda u: max(abs(np.arctanh(s * np.sin(u))), t) + 0.5 * np.log1p(-(s * np.sin(u)) ** 2), w)


def W(s, w):
    y = s * np.sin(w); return _mean(lambda u: np.sign(w - u) * np.log1p(-s * np.sin(u) * y), w)


def V(s, w):
    y = s * np.sin(w)
    def g(u):
        R = abs(s * np.sin(u)); return (R if abs(u) > w else -R * R * y) / (1 - R * R * y * y)
    return _mean(g, w)


def signed_log_potential(s, w):
    """E[sgn(y - X) ln(4 |X - y|)] by quadrature, and its closed form p ln(2 s) + (2 / pi) Cl2(pi - 2 w)"""
    y = s * np.sin(w)
    num = _mean(lambda u: np.sign(w - u) * np.log(4 * abs(s * np.sin(u) - y)) if u != w else 0.0, w, eps=1e-12)
    return num, 2 * w / PI * np.log(2 * s) + 2 / PI * cl2(PI - 2 * w)


def normalized_slope(s, w):
    t = t_of(s, w)
    return np.log(2 * s) + cl2(PI - 2 * w) / w + PI * W(s, w) / (2 * w) - PI * t / w - 2 * N(s, w) + 2 * np.log(np.cosh(t)) + np.log(2 * np.cosh(2 * t))


def normalized_slope_derivative(s, w):
    """the five parts of G'(w)"""
    y, yp = s * np.sin(w), s * np.cos(w); t = np.arctanh(y); tp = yp / (1 - y * y)
    clausen = (2 * w * np.log(2 * np.cos(w)) - cl2(PI - 2 * w)) / w**2
    Wp = 2 / PI * np.log1p(-y * y) + yp * V(s, w)
    regular = PI / 2 * (w * Wp - W(s, w)) / w**2
    ordinate = -PI * (w * tp - t) / w**2
    zonal = -2 * (2 * w / PI) * tp
    hyperbolic = 2 * tp * (np.tanh(t) + np.tanh(2 * t))
    return np.array([clausen, regular, ordinate, zonal, hyperbolic])


def part_bounds(s, w):
    """upper bounds of the five parts used in the certificate"""
    return np.array([-2 * w / 3, PI / 6 * w * (s**4 / (1 - s**4) + 2 * s**6 / (1 - s**4) ** 2), PI * s * w / (3 * (1 - s * s)), 0.0, 6 * s * s * w / (1 - s * s) ** 2])


def bound(s): return PI * s / (3 * (1 - s * s)) + 6 * s * s / (1 - s * s) ** 2 + PI / 6 * (s**4 / (1 - s**4) + 2 * s**6 / (1 - s**4) ** 2)


def bound1(s): return PI * s / (3 * (1 - s * s)) + s * max(6 * s - 4 / PI, 0.0) + PI / 6 * (s**4 / (1 - s**4) + 2 * s**6 / (1 - s**4) ** 2)
