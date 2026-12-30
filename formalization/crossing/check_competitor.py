"""Checker for the p2 configuration of first-attainment.md section 2 with a smaller variance than Mercator,
written separately from check_four_point_competitor.py and on mpmath interval arithmetic.

The configuration A* has two cone points on the equator at longitudes +-theta_0, cos theta_0 = 2/5, and two at the
latitudes +-phi_0, sin phi_0 = 15/16, both at longitude pi.  With Z = |sin U|, x = s Z, a = (1 - x) / (1 + x), w^2 = 1/31,

    V_s(A*) = Var f + E[ P(a) / 4 + (L(w^2 / a) + L(w^2 a)) / 8 + H(w a) / 2 ] + L(w^2) / 4 + H(w) / 2,
    f = (3 ln(1 + x) + ln(1 - x)) / 4,   L = Li_2,   H(r) = Re Li_2(r e^{i(pi - theta_0)}),
    P(a) = Li_2(a) + Re Li_2(a e^{2 i theta_0}) = sum_n (1 + T_n(-17/25)) a^n / n^2.

1. At s = 39/50: V_s(A*) < V_s(A_M).  On each panel of the phase, P(a), L(w^2 a) are nondecreasing in a and L(w^2 / a),
   H(w a) nonincreasing in a, so each is bounded by its values at the two ends of the panel; f is bounded through its
   values at the ends and at x = 1/2; the variance of f is E[(f - c)^2] - (E[f - c])^2.
2. On 20 equal intervals of [39/50, 83/100]: an upper bound of the derivative in s of V_s(A*) - V_s(A_M) without the two
   nonincreasing terms E P(a) / 4 and E L(w^2 a) / 8 is negative,
       2 Cov(f, d) - E[Z ln(1 - w^2 / a)] / (4 (1 - x^2)) + E[Z ln(1 + 4 w a / 5 + w^2 a^2)] / (2 (1 - x^2)) - d/ds V_s(A_M),
   d = Z (1/2 - x) / (1 - x^2), enclosed with plain intervals over each panel and interval of s.
Series: Chebyshev coefficients as exact rationals, N terms, tail at most 2 r^(N+1) / N for P and r^(N+1) / N otherwise.
Requires mpmath.  Run: uv run --locked python check_competitor.py
"""
import time
from fractions import Fraction as Fr
from mpmath import iv, mpf
import iv_outward as ivo
import check_transition as ct

iv.dps = 30
exact, PI = ct.exact, iv.pi
S0, S1 = Fr(39, 50), Fr(83, 100)
C_EQ, C_X = Fr(-17, 25), Fr(-2, 5)             # cos 2 theta_0 and cos(pi - theta_0)
W2 = exact(Fr(1, 31)); W = iv.sqrt(W2)
PANELS, TERMS_EQ, TERMS = 4096, 256, 40
PANELS_D, STEPS = 1024, 20


def chebyshev(c, n, plus_one):
    out, a, b = [], Fr(1), Fr(c)
    for j in range(1, n + 1):
        out.append(exact((b + (1 if plus_one else 0)) / (j * j))); a, b = b, 2 * c * b - a
    return out


COEF_P = chebyshev(C_EQ, TERMS_EQ, True); COEF_X = chebyshev(C_X, TERMS, False); COEF_L = chebyshev(1, TERMS, False)


def series(r, coef, tail_factor, signed):
    """enclosure of sum coef_n r^n at 0 <= r <= 1, with the tail"""
    assert r.a >= 0 and r.b <= 1
    p = iv.mpf(0)
    for v in reversed(coef): p = r * (p + v)
    tail = (tail_factor * r ** (len(coef) + 1) / len(coef)).b
    return p + iv.mpf([-tail if signed else 0, tail])


def P(a): return series(a, COEF_P, 2, False)
def L(r): return series(r, COEF_L, 1, False)
def H(r): return series(r, COEF_X, 1, True)
def f_of(x): return (3 * ivo.log(1 + x) + ivo.log(1 - x)) / 4
def point(v): return iv.mpf(v)


def variance(q):
    """enclosure of V_s(A*) at the rational s = q"""
    s = exact(q); edges = [s * iv.sin(PI / 2 * iv.mpf(k) / PANELS) for k in range(PANELS + 1)]; edges[0] = iv.mpf(0); edges[-1] = s
    half = iv.mpf(1) / 2; fs = [f_of(x) for x in edges]; f_half = f_of(half)
    f_lo, f_hi = [], []
    for k in range(PANELS):
        values = [fs[k], fs[k + 1]] + ([f_half] if edges[k].a <= half.b and edges[k + 1].b >= half.a else [])
        f_lo.append(min(v.a for v in values)); f_hi.append(max(v.b for v in values))
    center = sum(f_lo + f_hi) / (2 * PANELS)
    square_lo = square_hi = mean_lo = mean_hi = iv.mpf(0)
    for lo, hi in zip(f_lo, f_hi):
        g = iv.mpf([lo, hi]) - center; sq = g ** 2
        square_lo += sq.a; square_hi += sq.b; mean_lo += g.a; mean_hi += g.b
    mean = iv.mpf([mean_lo.a, mean_hi.b]) / PANELS
    zonal = iv.mpf([(square_lo / PANELS).a, (square_hi / PANELS).b]) - mean ** 2
    zonal = iv.mpf([max(zonal.a, mpf(0)), zonal.b])
    # the terms monotone in a: values at the two ends of each panel; a decreases along the phase
    ends = []
    for x in edges:
        a = (1 - x) / (1 + x); a = iv.mpf([a.a, min(a.b, mpf(1))])
        ends.append((P(a) / 4 + L(W2 * a) / 8, L(W2 / a) / 8 + H(W * a) / 2))               # (nondecreasing in a, nonincreasing in a)
    low = high = iv.mpf(0)
    for k in range(PANELS):
        (up0, down0), (up1, down1) = ends[k], ends[k + 1]
        assert up1.a <= up0.b and down0.a <= down1.b
        high += up0.b + down1.b; low += up1.a + down0.a
    azimuthal = iv.mpf([(low / PANELS).a, (high / PANELS).b]) + L(W2) / 4 + H(W) / 2
    return zonal + azimuthal, zonal, azimuthal


def derivative_upper(lo, hi):
    """upper bound of the derivative of the smooth part of V_s(A*) - V_s(A_M) for s in [lo, hi]"""
    s = ct.hull(lo, hi); fd = f = d = rest = iv.mpf(0)
    for Z in ct.sines(PANELS_D):
        x = s * Z; a = (1 - x) / (1 + x); a = iv.mpf([a.a, min(a.b, mpf(1))]); weight = Z / (1 - x * x)
        fv = f_of(x); dv = weight * (iv.mpf(1) / 2 - x)
        fd += fv * dv; f += fv; d += dv
        v = W * a
        rest += -weight * ivo.log(1 - W2 / a) / 4 + weight * ivo.log(1 + 4 * v / 5 + v * v) / 2
    n = PANELS_D; q = s / (1 + iv.sqrt(1 - s * s))
    mercator_slope = -2 * ivo.log(1 - q ** 4) / (s * iv.sqrt(1 - s * s))
    return (2 * (fd / n - (f / n) * (d / n)) + rest / n - mercator_slope).b


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import mpmath
    start = time.monotonic()
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits; configuration: equator at longitudes +-arccos(2/5), sin(latitude) = +-15/16 at longitude pi", flush=True)
    assert S1 < Fr(15, 16) and (W * W - W2).a <= 0 <= (W * W - W2).b
    total, zonal, azimuthal = variance(S0)
    upper, lower = ct.mercator(S0, True), ct.mercator(S0, False)
    gap = total - iv.mpf([lower.a, upper.b])
    print(f"s = {S0}, {PANELS} panels: zonal part in [{float(zonal.a):.9f}, {float(zonal.b):.9f}], azimuthal part in [{float(azimuthal.a):.9f}, {float(azimuthal.b):.9f}]")
    print(f"V(A*) in [{float(total.a):.9f}, {float(total.b):.9f}], V_s(A_M) in [{float(lower.a):.12f}, {float(upper.b):.12f}], V(A*) - V_s(A_M) in [{float(gap.a):.6e}, {float(gap.b):.6e}]")
    assert gap.b < 0
    worst = None
    for j in range(STEPS):
        lo = S0 + (S1 - S0) * j / STEPS; hi = S0 + (S1 - S0) * (j + 1) / STEPS; bound = derivative_upper(lo, hi)
        assert bound < 0, (lo, hi, bound)
        worst = bound if worst is None else max(worst, bound)
        print(f"  s in [{lo}, {hi}]: derivative of the smooth part below {float(bound):.6f}", flush=True)
    print(f"derivative below {float(worst):.6f} on all {STEPS} intervals of [{S0}, {S1}], {PANELS_D} panels")
    assert iv.sin(exact(Fr(5126, 100)) * PI / 180).b < exact(S0).a < iv.sin(exact(Fr(5127, 100)) * PI / 180).a
    print("sin 51.26 deg < 39/50 < sin 51.27 deg")
    print(f"{time.monotonic() - start:.0f} s")
    print("PASS")
