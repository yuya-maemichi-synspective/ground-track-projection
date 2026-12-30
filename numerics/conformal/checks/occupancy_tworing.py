"""The reduced variance of the two-ring p2 family, its first variation and the Hessian along the family.

Family: cone points (t, 0), (-t, 90), (t, 180), (-t, 270) in (Mercator ordinate, longitude in degrees), weights 1/2.
With T = artanh(s sin U), U uniform on [-pi/2, pi/2], m = max(|T|, t) and L_t = m - ln cosh T:

    F_s(t)  = Var[L_t] + (1/4) E Li2(exp(-4 |T - t|)) + (1/4) E Li2(-exp(-4 m))
    F_s'(t) = 2 Cov[L_t, 1{|T| < t}] + E[sgn(t - T) ln(1 - exp(-4 |T - t|))] + p ln(1 + exp(-4 t)),   p = Pr(|T| < t)

Limit t -> infinity (two points merging at each pole): Var[ln cosh T] = Li2(tan^4(iota / 2)) / 2, the variance of Mercator.

Hessian of the variance in the eight coordinates at a member of the family, with ell = F_s''(t) / 4:
    P_s = E tanh|T - t|,  P_c = E tanh(2 m),  S = P_s - p^2,  C = E[tanh(2 |T|); |T| > t] - p tanh(2 t) + p^2,
    a = 1 - P_c,  b = 1 - P_s,  Q = p sech(2 t)
    eigenvalues: 0 (rotation), ell (ring separation), ell + C/2 (common latitude shift), a/2 (relative twist),
    and twice those of [[ell + (C - S)/4, Q/4], [Q/4, (a + b)/4]] (coupled tilt).
Expectations are integrals over the phase, split at 0 and at the phases of +-t; s = 1 is the polar orbit.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import spence
from scipy.optimize import brentq

PI = np.pi
STATS = {"integrals": 0, "flagged": 0, "largest error estimate": 0.0, "largest flagged error estimate": 0.0}   # QUADPACK error estimates
XMAX = 1.0 - 1e-15                                                          # keeps artanh finite for s = 1; the pieces are open


def _expect(fs, s, t, eps=1e-11):
    """E[f(T, |T|-related)] for each f in fs; integrand given T as array-free scalar"""
    y = np.tanh(t); cuts = [0.0]
    if y < s: ut = np.arcsin(y / s); cuts += [-ut, ut] if ut > 0 else []
    out = []
    for f in fs:
        def g(u):
            X = min(max(s * np.sin(u), -XMAX), XMAX); return f(np.arctanh(X), X)
        knots = [-PI / 2] + sorted(cuts) + [PI / 2]                                # open pieces: the end points are not evaluated
        total = 0.0
        for k in range(len(knots) - 1):
            res = quad(g, knots[k], knots[k + 1], epsabs=eps, epsrel=eps, limit=400, full_output=1)
            total += res[0]; STATS["integrals"] += 1; STATS["largest error estimate"] = max(STATS["largest error estimate"], res[1] / PI)
            if len(res) > 3:
                STATS["flagged"] += 1; STATS["largest flagged error estimate"] = max(STATS["largest flagged error estimate"], res[1] / PI)
        out.append(total / PI)
    return out


def lncosh(X): return -0.5 * np.log1p(-X * X)                                   # ln cosh(artanh X)
def li2(z): return spence(1.0 - z)


def prob(s, t):
    y = np.tanh(t); return 1.0 if y >= s else 2 / PI * np.arcsin(y / s)


def two_ring_variance(s, t):
    """(F_s(t), zonal part, same-ring part, cross-ring part)"""
    Lf = lambda T, X: max(abs(T), t) - lncosh(X)
    m1, m2, same, cross = _expect([Lf, lambda T, X: Lf(T, X) ** 2, lambda T, X: li2(np.exp(-4 * abs(T - t))), lambda T, X: li2(-np.exp(-4 * max(abs(T), t)))], s, t)
    return m2 - m1 * m1 + same / 4 + cross / 4, m2 - m1 * m1, same / 4, cross / 4


def slope(s, t):
    """F_s'(t)"""
    Lf = lambda T, X: max(abs(T), t) - lncosh(X); p = prob(s, t)
    def logterm(T, X):
        r = abs(T - t); return np.sign(t - T) * np.log(-np.expm1(-4 * r)) if r > 0 else 0.0
    eL, eLi, elog = _expect([Lf, lambda T, X: Lf(T, X) * (abs(T) < t), logterm], s, t)
    return 2 * (eLi - eL * p) + elog + p * np.log1p(np.exp(-4 * t))


def mercator_variance(s):
    """Var[ln cosh T], by quadrature, and its closed form Li2(tan^4(iota/2)) / 2"""
    m1, m2 = _expect([lambda T, X: lncosh(X), lambda T, X: lncosh(X) ** 2], s, 50.0, eps=1e-13)
    q = s / (1 + np.sqrt(1 - s * s)); return m2 - m1 * m1, li2(q**4) / 2


def hessian_parts(s, t, h=None):
    """Quantities of the Hessian along the family at 0 < t < beta, and its eigenvalues"""
    p = prob(s, t); h = h or min(2e-4, t / 50)
    Ps, Pc, Ct = _expect([lambda T, X: np.tanh(abs(T - t)), lambda T, X: np.tanh(2 * max(abs(T), t)), lambda T, X: np.tanh(2 * abs(T)) * (abs(T) > t)], s, t)
    ell = (slope(s, t + h) - slope(s, t - h)) / (2 * h) / 4
    S, C, a, b, Q = Ps - p * p, Ct - p * np.tanh(2 * t) + p * p, 1 - Pc, 1 - Ps, p / np.cosh(2 * t)
    tilt = np.linalg.eigvalsh(np.array([[ell + (C - S) / 4, Q / 4], [Q / 4, (a + b) / 4]]))
    return {"p": p, "S": S, "C": C, "a": a, "b": b, "Q": Q, "ell": ell, "separation": ell, "common shift": ell + C / 2, "twist": a / 2, "tilt": tilt,
            "eigenvalues": np.sort([0.0, ell, ell + C / 2, a / 2, tilt[0], tilt[0], tilt[1], tilt[1]])}


def stationary_points(s, n=400, tol=1e-13):
    """Zeros of F_s' on 0 < t < beta (t < 12 for s = 1), from sign changes on a grid: uniform in the phase of the ring,
    with points beta (1 - 2^-k), k = 4 ... 43, added next to the turning latitude"""
    if s < 1:
        beta = np.arctanh(s)                                                   # phases, and a geometric approach to the turning latitude
        grid = sorted(set([np.arctanh(s * np.sin(a)) for a in np.linspace(0, PI / 2, n + 2)[1:-1]] + [beta * (1 - 2.0 ** (-k)) for k in range(4, 44)]))
    else: grid = list(np.linspace(0, 12.0, n + 2)[1:-1])
    vals = [slope(s, t) for t in grid]
    return [brentq(lambda t: slope(s, t), grid[k], grid[k + 1], xtol=tol) for k in range(len(grid) - 1) if vals[k] * vals[k + 1] < 0]


def latitude(t): return np.degrees(np.arcsin(np.tanh(t)))
