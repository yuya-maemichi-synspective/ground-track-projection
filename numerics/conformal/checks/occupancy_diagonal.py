"""First derivative of the diagonal of the occupancy kernel in the Mercator ordinate.

D(t) = K_{mu_i}(a, a) for a cone point with a.z = tanh(t), under the occupancy measure of a circular orbit of
effective inclination iota in (0, 90) deg; s = sin(iota), b = artanh(s) is the ordinate of the turning latitude.
With T = artanh(x), x = s sin(u), u uniform:

    D(t)  = Var[f_t(T)] + 2 E[Li2(exp(-2 |T - t|))],   f_t(T) = |T - t| - ln cosh T
    D'(t) = 2 Cov[f_t(T), sgn(t - T)] + 4 E[sgn(t - T) ln(1 - exp(-2 |T - t|))]

Evaluation.  f_t = ln C - ln cosh t and 1 - exp(-2 |T - t|) = 2 |y - x| / C, with y = tanh(t), C = 1 - x y + |y - x|.
The phase is v = pi/2 - u in [0, pi], x = s cos(v), and y - x = (y - s) + 2 s sin^2(v / 2).  For t = b + d the
offset y - s = sinh(d) / (cosh(t) cosh(b)) is formed without cancellation.  For d < 0 the integrand changes sign at
v_t = 2 asin(sqrt((s - y) / (2 s))), y - x = 2 s sin((v + v_t)/2) sin((v - v_t)/2), and the integral is split there.
Each piece is integrated by tanh-sinh quadrature (mpmath), which handles the logarithmic endpoint singularities;
no floor is applied to the argument of a logarithm.
"""
import mpmath as mp

mp.mp.dps = 30


def dprime(iota_deg, d):
    """D'(b + d) for effective inclination iota_deg; d may be negative (inside the band), zero or positive."""
    s = mp.sin(mp.radians(iota_deg)); b = mp.atanh(s); t = b + mp.mpf(d); y = mp.tanh(t)
    e = mp.sinh(mp.mpf(d)) / (mp.cosh(t) * mp.cosh(b))                     # y - s
    if abs(y) < s: vt = 2 * mp.asin(mp.sqrt(-e / (2 * s)))
    elif y <= -s: raise ValueError("ordinate below the southern turning latitude: use the reflection t -> -t")
    else: vt = None

    def parts(v):
        x = s * mp.cos(v)
        ymx = 2 * s * mp.sin((v + vt) / 2) * mp.sin((v - vt) / 2) if vt is not None else e + 2 * s * mp.sin(v / 2) ** 2
        C = 1 - x * y + abs(ymx); sg = mp.sign(ymx)
        return mp.log(C), sg, sg * (mp.log(2 * abs(ymx)) - mp.log(C))

    cuts = [0, mp.pi] if vt is None else [0, vt / 2, vt, min(2 * vt, (vt + mp.pi) / 2), mp.pi]
    E = lambda k: mp.quad(lambda v: (lambda p: [p[0], p[1], p[0] * p[1], p[2]][k])(parts(v)), cuts) / mp.pi
    ef, es, efs, ew = E(0), E(1), E(2), E(3)
    return 2 * (efs - ef * es) + 4 * ew, 2 * (efs - ef * es), 4 * ew


def coefficient(iota_deg):
    """c_i of the endpoint density h(b - v) = c_i v^(-1/2) + O(v^(1/2))"""
    s = mp.sin(mp.radians(iota_deg)); return mp.sqrt(1 - s * s) / (mp.pi * mp.sqrt(2 * s))


# Equatorial curvature and fourth derivative of D(t) at t = 0; h0 = h(0) = 1 / (pi s), h2 = h''(0) = h0 (1 / s^2 - 2),
# M(s) = E ln(1 + |X|), X = s sin(U).
#   kappa = D''(0) = -2 + 4 h0 (2 ln(4 s) - M),   gamma = D''''(0) = -24 h0^2 - 4 h0 + 4 h2 (2 ln(4 s) - M - 4)

def M(s): return 2 / mp.pi * mp.quad(lambda u: mp.log(1 + s * mp.sin(u)), [0, mp.pi / 2])
def M1(s): return 2 / mp.pi * mp.quad(lambda u: mp.sin(u) / (1 + s * mp.sin(u)), [0, mp.pi / 2])
def h0h2(s): return 1 / (mp.pi * s), (1 / s**2 - 2) / (mp.pi * s)
def psi(s): return 2 * mp.log(4 * s) - M(s) - mp.pi * s / 2                   # kappa = 4 h0 psi


def kappa(iota_deg):
    """(kappa, zonal part V''(0) = 2 - 4 h0 M, azimuthal part W''(0) = 8 h0 ln(4 s) - 4)"""
    s = mp.sin(mp.radians(iota_deg)); h0, _ = h0h2(s); v, w = 2 - 4 * h0 * M(s), 8 * h0 * mp.log(4 * s) - 4
    return v + w, v, w


def kappa_prime(iota_deg):
    """d kappa / d iota, per radian"""
    t = mp.radians(iota_deg); s = mp.sin(t); F = 2 * mp.log(4 * s) - M(s)
    return 4 / mp.pi * ((2 / s - M1(s)) / s - F / s**2) * mp.cos(t)


def gamma(iota_deg):
    """(gamma, zonal part -24 h0^2 - 4 h0 - 4 h2 M, azimuthal part 8 h2 (ln(4 s) - 2))"""
    s = mp.sin(mp.radians(iota_deg)); h0, h2 = h0h2(s); v, w = -24 * h0**2 - 4 * h0 - 4 * h2 * M(s), 8 * h2 * (mp.log(4 * s) - 2)
    return v + w, v, w


def critical():
    """s_* with psi(s_*) = 0 and the effective inclination in degrees"""
    s = mp.findroot(psi, mp.mpf("0.37")); return s, mp.degrees(mp.asin(s))


def w2_regularized(iota_deg):
    """W''(0) = 8 h0 ln(1 - exp(-2 beta)) + 16 int_0^beta (h(T) - h0) / (exp(2 T) - 1) dT, in the phase u:
    the integrand is (8/pi) [(1 - X) / X - cos(u) / (X (1 + X))] = (8/pi) (2 sin^2(u/2) - X^2) / (X (1 + X)),
    X = s sin(u), which vanishes at u = 0."""
    s = mp.sin(mp.radians(iota_deg)); h0, _ = h0h2(s)
    def f(u):
        X = s * mp.sin(u); return (2 * mp.sin(u / 2) ** 2 - X * X) / (X * (1 + X)) if u > 0 else mp.mpf(0)
    return 8 * h0 * mp.log(2 * s / (1 + s)) + 8 / mp.pi * mp.quad(f, [0, mp.pi / 2])


def w4_cutoff(iota_deg, eps):
    """4 (I + C): I = int_eps^beta g''''(T) h(T) dT, C the boundary terms of the quadratic Taylor polynomial of h at eps;
    tends to W''''(0) as eps -> 0.  g(r) = Li2(exp(-2 r))."""
    s = mp.sin(mp.radians(iota_deg)); h0, h2 = h0h2(s); eps = mp.mpf(eps)
    g1, g2, g3 = 2 * mp.log(1 - mp.exp(-2 * eps)), 2 * (mp.coth(eps) - 1), -2 * mp.csch(eps) ** 2
    I = 4 / (mp.pi * s**3) * mp.quad(lambda u: mp.csc(u) ** 3 - s**2 * mp.csc(u), [mp.asin(mp.tanh(eps) / s), mp.pi / 2])
    return 4 * (I + h0 * g3 + h2 / 2 * (eps**2 * g3 - 2 * eps * g2 + 2 * g1))


# Near-polar orbits, parametrized by beta = artanh(s).  With T = beta - v on the northern half and A(v) = cosh(v) - s sinh(v),
#   h(beta - v) = c H(v),   H(v) = sqrt(2 s) / (A sqrt(1 - A^2)),   c = sech(beta) / (pi sqrt(2 s)),   H(2 beta - v) = H(v).
# A = exp(-v) + (1 - s) sinh(v) and 1 - A = -expm1(-v) - (1 - s) sinh(v) with 1 - s = 2 / (exp(2 beta) + 1) avoid forming
# 1 - tanh(beta) by subtraction; the southern half is folded onto 0 < v < beta by the symmetry of H.

def dprime_scaled(beta, delta):
    """(D'(beta - delta) / c, zonal part, azimuthal part) for 0 <= delta < beta.
    Zonal part: V' = 4 P (E f_t - E[f_t | T > t]), P = Pr(T > t), E f_t = t + 2 E (T - t)_+ - ln(2 / (1 + sech(beta)))."""
    beta, delta = mp.mpf(beta), mp.mpf(delta); t = beta - delta
    q = 2 / (mp.exp(2 * beta) + 1); s = 1 - q; c = mp.sech(beta) / (mp.pi * mp.sqrt(2 * s))
    def H(v):
        sh = q * mp.sinh(v); A = mp.exp(-v) + sh; return mp.sqrt(2 * s) / (A * mp.sqrt((-mp.expm1(-v) - sh) * (1 + A)))
    ell = lambda r: mp.log(-mp.expm1(-2 * r))
    if delta > 0:
        tail = [0, delta / 2, delta]
        p = mp.quad(H, tail)                                                              # P / c
        ftail = mp.quad(lambda v: (delta - v - mp.log(mp.cosh(beta - v))) * H(v), tail) / p   # E[f_t | T > t]
        ef = t + 2 * c * mp.quad(lambda v: (delta - v) * H(v), tail) - mp.log(2 / (1 + mp.sech(beta)))
        zonal = 4 * p * (ef - ftail)
    else:
        zonal = mp.mpf(0)
    cuts = sorted({mp.mpf(x) for x in ([0, delta / 2, delta, 2 * delta] if delta > 0 else [0]) + [1, 5, 20, 60] if x < beta} | {beta})
    def w(v):
        r = v - delta; near = mp.sign(r) * ell(abs(r)) if r != 0 else mp.mpf(0)
        return (near + ell(2 * beta - delta - v)) * H(v)
    azim = 4 * mp.quad(w, cuts)
    return zonal + azim, zonal, azim


def layer_root(beta, lo="0.2", hi="1.4", tol="1e-22"):
    """a = beta^2 delta at the stationary point of D next to the turning latitude: false position with the Illinois
    modification on the bracket [lo, hi]; returns (a, D' / c at a)."""
    beta = mp.mpf(beta); f = lambda a: dprime_scaled(beta, a / beta**2)[0]
    a0, a1 = mp.mpf(lo), mp.mpf(hi); f0, f1 = f(a0), f(a1)
    if f0 * f1 > 0: raise ValueError("no sign change on the bracket")
    for _ in range(200):
        a2 = a1 - f1 * (a1 - a0) / (f1 - f0); f2 = f(a2)
        if f2 * f1 < 0: a0, f0 = a1, f1
        else: f0 = f0 / 2
        a1, f1 = a2, f2
        if abs(a1 - a0) < mp.mpf(tol) or f1 == 0: break
    return a1, f1


# The slope in the phase coordinate.  For a cone point inside the band put y = s sin(a), 0 <= a <= pi/2, t = artanh(y),
# p = 1/2 + a/pi = Pr(X < y), q = 1 - p.  Then S_s(a) = D'(t) / 4 is
#   S = (p - q) ln s + (2/pi) Cl2(pi - 2a) - p^2 ln(1 + y) + q^2 ln(1 - y) - p F(pi/2 + a) + q F(pi/2 - a),
# with Cl2 the Clausen function and F(b) = (1/pi) int_0^b ln(1 + s cos u) du, and
#   S'' = -(4/pi) tan a + (z/pi) [(1 + 3q)/(1 - y) - (1 + 3p)/(1 + y)] + p^2 (y + s^2)/(1 + y)^2 + q^2 (y - s^2)/(1 - y)^2,
# z = s cos(a), derivatives in a at fixed s.

def slope_phase(s, a):
    s, a = mp.mpf(s), mp.mpf(a); y = s * mp.sin(a); p = mp.mpf(1) / 2 + a / mp.pi; q = 1 - p
    F = lambda b: mp.quad(lambda u: mp.log(1 + s * mp.cos(u)), [0, b]) / mp.pi
    return ((p - q) * mp.log(s) + 2 / mp.pi * mp.clsin(2, mp.pi - 2 * a) - p * p * mp.log(1 + y) + q * q * mp.log(1 - y)
            - p * F(mp.pi / 2 + a) + q * F(mp.pi / 2 - a))


def slope_phase_dd(s, a):
    s, a = mp.mpf(s), mp.mpf(a); y, z = s * mp.sin(a), s * mp.cos(a); p = mp.mpf(1) / 2 + a / mp.pi; q = 1 - p
    return (-4 / mp.pi * mp.tan(a) + z / mp.pi * ((1 + 3 * q) / (1 - y) - (1 + 3 * p) / (1 + y))
            + p * p * (y + s * s) / (1 + y) ** 2 + q * q * (y - s * s) / (1 - y) ** 2)


def bernstein(a):
    """Coefficients B_0 ... B_4 of cos(a) (1 - s^2 sin^2 a)^2 S''_s(a) = sum_k B_k C(4, k) s^k (1 - s)^(4 - k)"""
    a = mp.mpf(a); u, v, r, m = mp.sin(a), mp.cos(a), 1 / mp.pi, 2 * a / mp.pi; w = 1 + m * m
    return [-4 * r * u,
            -4 * r * u - mp.mpf(3) / 4 * r * m * v**2 + w * u * v / 8,
            -r * u * (mp.mpf(19) / 6 - u**2 / 2) - mp.mpf(3) / 2 * r * m * v**2 + w * u * v / 4 + m * v * (mp.mpf(1) / 6 - u**2 / 3),
            v * (w * u * (1 + u**2) / 8 + m * (mp.mpf(1) / 2 - u**2)) - r * v**2 * (mp.mpf(3) / 2 * u + mp.mpf(3) / 4 * m * (3 - u**2)),
            v**3 * (m - w * u / 2 - r * v * (3 * m - u))]


# The diagonal at the equator and at the pole as functions of s = sin(iota).  With Z = |sin U|, U uniform:
#   D^e(s) = D_i(0) = Var[ln(1 + s Z)] + 2 E[Li2((1 - s Z) / (1 + s Z))],   D^p(s) = D_i(1) = 2 Li2(tan^2(iota / 2)),
#   d/ds D^e(s) = 2 Cov[ln(1 + s Z), Z / (1 + s Z)] + 4 E[Z ln(2 s Z / (1 + s Z)) / (1 - s^2 Z^2)].

def _mean(f): return 2 / mp.pi * mp.quad(f, [0, mp.pi / 4, mp.pi / 2])


def diagonal_equator(s):
    """(D^e, zonal part, azimuthal part)"""
    s = mp.mpf(s); mean = _mean(lambda u: mp.log1p(s * mp.sin(u)))
    v = _mean(lambda u: (mp.log1p(s * mp.sin(u)) - mean) ** 2)
    w = 2 * _mean(lambda u: mp.polylog(2, (1 - s * mp.sin(u)) / (1 + s * mp.sin(u))))
    return v + w, v, w


def diagonal_equator_prime(s):
    """(d/ds D^e, zonal part, azimuthal part)"""
    s = mp.mpf(s); f = lambda u: mp.log1p(s * mp.sin(u)); g = lambda u: mp.sin(u) / (1 + s * mp.sin(u))
    v = 2 * (_mean(lambda u: f(u) * g(u)) - _mean(f) * _mean(g))
    def h(u):
        x = s * mp.sin(u); return mp.sin(u) * mp.log(2 * x / (1 + x)) / (1 - x * x) if u > 0 else mp.mpf(0)
    w = 4 * _mean(h)
    return v + w, v, w


def diagonal_pole(s):
    s = mp.mpf(s); return 2 * mp.polylog(2, (s / (1 + mp.sqrt(1 - s * s))) ** 2)


def crossing():
    """s_g with D^e(s_g) = D^p(s_g), and the effective inclination in degrees"""
    s = mp.findroot(lambda x: diagonal_equator(x)[0] - diagonal_pole(x), (mp.mpf("0.85"), mp.mpf("0.92")), solver="anderson", tol=1e-22)
    return s, mp.degrees(mp.asin(s))
