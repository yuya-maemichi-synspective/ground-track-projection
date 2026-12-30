"""First variation of the two-ring variance next to the turning latitude, for near-polar orbits.

Parameter beta = artanh(s); rings at t = beta - delta.  With T = beta - v on the northern half, A(v) = cosh v - s sinh v,
h(beta - v) = c H(v), H = sqrt(2 s) / (A sqrt(1 - A^2)), c = sech(beta) / (pi sqrt(2 s)), H(2 beta - v) = H(v):

    G / c = zonal + same-ring + cross-ring
    zonal     = 2 (q / c) (E L_t - E[L_t | |T| > t]),  q = Pr(|T| > t) = 2 c int_0^delta H,
                L_t = ln(1 + tanh|T|) on |T| > t,  E L_t = t + E(|T| - t)^+ - ln(2 / (1 + sech beta))
    same-ring = int_0^{2 beta} sgn(v - delta) ln(1 - exp(-4 |v - delta|)) H(v) dv
    cross     = (1 - q) ln(1 + exp(-4 t)) / c

Limit beta -> infinity at delta = a / beta^2:  G / c -> 8 sqrt(a) - 2 pi (sqrt 2 - 1), zero at a = pi^2 (sqrt 2 - 1)^2 / 16.
1 - s = 2 / (exp(2 beta) + 1) and 1 - A = -expm1(-v) - (1 - s) sinh v are formed without cancellation; mpmath, 30 digits.
"""
import mpmath as mp

mp.mp.dps = 30
A_STAR = mp.pi**2 * (mp.sqrt(2) - 1) ** 2 / 16


def slope_scaled(beta, delta):
    """(G(beta - delta) / c, zonal part, same-ring part, cross-ring part), 0 <= delta < beta"""
    beta, delta = mp.mpf(beta), mp.mpf(delta); t = beta - delta
    q1 = 2 / (mp.exp(2 * beta) + 1); s = 1 - q1; c = mp.sech(beta) / (mp.pi * mp.sqrt(2 * s))
    def H(v):
        sh = q1 * mp.sinh(v); A = mp.exp(-v) + sh; return mp.sqrt(2 * s) / (A * mp.sqrt((-mp.expm1(-v) - sh) * (1 + A)))
    ell4 = lambda r: mp.log(-mp.expm1(-4 * r))
    if delta > 0:
        tail = [0, delta / 2, delta]; half = mp.quad(H, tail)                      # Pr(T > t) / c
        ltail = mp.quad(lambda v: mp.log1p(mp.tanh(beta - v)) * H(v), tail) / half
        el = t + 2 * c * mp.quad(lambda v: (delta - v) * H(v), tail) - mp.log(2 / (1 + mp.sech(beta)))
        zonal = 2 * (2 * half) * (el - ltail); qtail = 2 * c * half
    else:
        zonal, qtail = mp.mpf(0), mp.mpf(0)
    cuts = sorted({mp.mpf(x) for x in ([0, delta / 2, delta, 2 * delta] if delta > 0 else [0]) + [1, 5, 20, 60] if x < beta} | {beta})
    def w(v):
        r = v - delta; near = mp.sign(r) * ell4(abs(r)) if r != 0 else mp.mpf(0)
        return (near + ell4(2 * beta - delta - v)) * H(v)
    same = mp.quad(w, cuts); cross = (1 - qtail) * mp.log1p(mp.exp(-4 * t)) / c
    return zonal + same + cross, zonal, same, cross


def layer_root(beta, lo="0.01", hi="0.5", tol="1e-22"):
    """a = beta^2 delta at the stationary point next to the turning latitude: false position with the Illinois modification"""
    beta = mp.mpf(beta); f = lambda a: slope_scaled(beta, a / beta**2)[0]
    a0, a1 = mp.mpf(lo), mp.mpf(hi); f0, f1 = f(a0), f(a1)
    if f0 * f1 > 0: raise ValueError("no sign change on the bracket")
    for _ in range(200):
        a2 = a1 - f1 * (a1 - a0) / (f1 - f0); f2 = f(a2)
        if f2 * f1 < 0: a0, f0 = a1, f1
        else: f0 = f0 / 2
        a1, f1 = a2, f2
        if abs(a1 - a0) < mp.mpf(tol) or f1 == 0: break
    return a1, f1
