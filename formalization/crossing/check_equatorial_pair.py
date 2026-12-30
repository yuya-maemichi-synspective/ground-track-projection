"""Checker for equatorial-pair-family.md, written separately from the check_two_band_*.py programs and on mpmath
interval arithmetic.

The family: two cone points on the equator at longitudes +-theta and two at Mercator ordinates +-t_c on the meridian
pi, outside the band; rho = exp(-t_c), c = cos theta, p = rho^2, q = c^2, v = rho c.  With Z = |sin U|, x = s Z,
R = (1 - x) / (1 + x) and the convex extension W_s(p, q, v) of the variance:

1. The pole configuration.  Delta_P(s) = 4 A B - C^2 with 4A = 1 - 2s/pi, C = J = 2 alpha / (pi d), alpha = arccos s,
   d = sqrt(1 - s^2), B = 1/(2d) - 1/4 - s J'/2, J' = (s J - 2/pi) / d^2:  Delta_P < 0 on (0, 9/10], Delta_P' > 0 on
   [9/10, 91/100], Delta_P > 0 on [91/100, 1), and the signs at 0.90320 and 0.90322.
2. The cap edge p = (1 - s) / (1 + s), 1/10 <= s <= 91/100: a lower bound of 8 p times the derivative in p is positive.
3. The family minimum against Mercator at s = 389/500 and 779/1000: value of W at a rational anchor, and the lower
   bound W + e_p (p - p0) + e_q (q - q0) over the rectangle of (p, q) from the supporting hyperplane there.
4. The anchor of 779/1000 on [779/1000, 4/5]: the derivative in s of the smooth part of W - V_s(A_M) is negative.
5. The minimum of the family on [389/500, 779/1000]: an enclosure of the minimizer from the residuals at an anchor
   and the strong convexity, and the same derivative bound over that enclosure.
6. The minimum of the family on [31/50, 389/500]: the lower bound of 3 over intervals of s, bisected until it exceeds
   V_s(A_M) at the upper end, with anchors interpolated from the table TABLE of approximate minimizers.
Expectations over the phase: every integrand used is monotone in Z for fixed s, apart from f, so its range on a panel
is spanned by its values at the two ends; f is bounded through the ends and x = 1/2.  Series with Chebyshev
coefficients from the recurrence in interval arithmetic and the tails 2 r^(N+1) / N, r^(N+1) / N.
Requires mpmath.  Run: uv run --locked python check_equatorial_pair.py [processes]
"""
import sys
import time
from fractions import Fraction as Fr
from multiprocessing import Pool
from mpmath import iv, mpf
import iv_outward as ivo
import check_transition as ct
import check_mercator_range as cmr

iv.dps = 30
exact, hull, PI = ct.exact, ct.hull, iv.pi
ONE = iv.mpf(1)
LADDER = (24, 48, 96, 192, 384, 768, 1536, 4096)
ANCHORS = ((Fr(389, 500), Fr(19321, 100000), Fr(441, 1000), +1), (Fr(779, 1000), Fr(19243, 100000), Fr(440, 1000), -1))
PANELS = 32768
TABLE = ((Fr(62, 100), Fr(29263, 100000), Fr(52693, 100000)), (Fr(63, 100), Fr(28730, 100000), Fr(52383, 100000)),
         (Fr(64, 100), Fr(28188, 100000), Fr(52053, 100000)), (Fr(65, 100), Fr(27636, 100000), Fr(51703, 100000)),
         (Fr(66, 100), Fr(27074, 100000), Fr(51329, 100000)), (Fr(67, 100), Fr(26500, 100000), Fr(50931, 100000)),
         (Fr(68, 100), Fr(25914, 100000), Fr(50505, 100000)), (Fr(69, 100), Fr(25316, 100000), Fr(50049, 100000)),
         (Fr(70, 100), Fr(24704, 100000), Fr(49560, 100000)), (Fr(71, 100), Fr(24078, 100000), Fr(49035, 100000)),
         (Fr(72, 100), Fr(23436, 100000), Fr(48469, 100000)), (Fr(73, 100), Fr(22777, 100000), Fr(47858, 100000)),
         (Fr(74, 100), Fr(22099, 100000), Fr(47196, 100000)), (Fr(75, 100), Fr(21401, 100000), Fr(46479, 100000)),
         (Fr(76, 100), Fr(20681, 100000), Fr(45697, 100000)), (Fr(77, 100), Fr(19936, 100000), Fr(44843, 100000)),
         (Fr(78, 100), Fr(19164, 100000), Fr(43906, 100000)))


def atan(z): return ivo.atan2(z, ONE)


# ---------------------------------------------------------------- 1. the pole configuration
def pole(s):
    """(Delta_P, its derivative) on the interval s"""
    d = iv.sqrt(1 - s * s); alpha = ivo.atan2(d, s)
    J = 2 * alpha / (PI * d); Jp = (s * J - 2 / PI) / d**2; Jpp = (J + 3 * s * Jp) / d**2
    A4 = 1 - 2 * s / PI; B = 1 / (2 * d) - ONE / 4 - s * Jp / 2; Bp = s / (2 * d**3) - Jp / 2 - s * Jpp / 2
    return A4 * B - J * J, -2 / PI * B + A4 * Bp - 2 * J * Jp


def sign_on(lo, hi, index, sign, first):
    """bisect [lo, hi] until sign * pole(.)[index] > 0 on every piece; returns (pieces, smallest bound)"""
    pending = [(lo + (hi - lo) * Fr(k, first), lo + (hi - lo) * Fr(k + 1, first)) for k in range(first)]; pieces = 0; worst = None
    while pending:
        a, b = pending.pop(); value = sign * pole(hull(a, b))[index]
        if value.a > 0: pieces += 1; worst = value.a if worst is None else min(worst, value.a); continue
        assert b - a > Fr(1, 10**7), (a, b, value)
        pending += [(a, (a + b) / 2), ((a + b) / 2, b)]
    return pieces, worst


# ---------------------------------------------------------------- expectations over the phase
def edges(s, panels):
    """x = s Z at the ends of the panels of the phase"""
    out = [s * iv.sin(PI / 2 * iv.mpf(k) / panels) for k in range(panels + 1)]; out[0] = iv.mpf(0); out[-1] = s
    return out


def mean_monotone(values):
    """enclosure of the mean of a function monotone on every panel, from its enclosures at the panel ends"""
    low = high = iv.mpf(0)
    for a, b in zip(values, values[1:]): low += min(a.a, b.a); high += max(a.b, b.b)
    n = len(values) - 1
    return iv.mpf([(low / n).a, (high / n).b])


def f_star(x): return (3 * ivo.log(1 + x) + ivo.log(1 - x)) / 4


def zonal_variance(xs):
    half = ONE / 2; fs = [f_star(x) for x in xs]; f_half = f_star(half); n = len(xs) - 1; lows, highs = [], []
    for k in range(n):
        values = [fs[k], fs[k + 1]] + ([f_half] if xs[k].a <= half.b and xs[k + 1].b >= half.a else [])
        lows.append(min(v.a for v in values)); highs.append(max(v.b for v in values))
    center = sum(lows + highs) / (2 * n); sq_lo = sq_hi = m_lo = m_hi = iv.mpf(0)
    for lo, hi in zip(lows, highs):
        g = iv.mpf([lo, hi]) - center; sq = g**2; sq_lo += sq.a; sq_hi += sq.b; m_lo += g.a; m_hi += g.b
    mean = iv.mpf([m_lo.a, m_hi.b]) / n
    out = iv.mpf([(sq_lo / n).a, (sq_hi / n).b]) - mean**2
    return iv.mpf([max(out.a, mpf(0)), out.b])


def coefficients(c, plus_one, n):
    """(T_j(c) + plus_one) / j^2 for j = 1..n, with T_j from the recurrence in interval arithmetic"""
    c = exact(c); out, a, b = [], ONE, c
    for j in range(1, n + 1):
        out.append((b + (1 if plus_one else 0)) / (j * j)); a, b = b, 2 * c * b - a
        b = iv.mpf([max(b.a, mpf(-1)), min(b.b, mpf(1))])
    return out


def series(r, coef, tail_factor, signed):
    """sum of coef_j r^j over all j, 0 <= r <= 1, from the first N terms with N on LADDER and the tail"""
    assert r.a >= 0 and r.b <= 1
    n = next((m for m in LADDER if m <= len(coef) and (r.b ** (m + 1) / m) < mpf(10) ** -13), min(LADDER[-1], len(coef)))
    p = iv.mpf(0)
    for v in reversed(coef[:n]): p = r * (p + v)
    tail = (tail_factor * r ** (n + 1) / n).b
    return p + iv.mpf([-tail if signed else 0, tail])


def ratio(x): r = (1 - x) / (1 + x); return iv.mpf([max(r.a, mpf(0)), min(r.b, mpf(1))])


# ---------------------------------------------------------------- 2. the cap edge
def cap_edge(lo, hi, panels=256):
    """lower bound of E[-ln(1 - p/R) - ln(1 - p R)] - 2 ln(1 - p) - 2 ln(1 + rho) - 2 E ln(1 + rho R), p = (1 - s) / (1 + s)"""
    s = hull(lo, hi); p = (1 - s) / (1 + s); rho = iv.sqrt(p); total = iv.mpf(0)
    for Z in ct.sines(panels):
        R = ratio(s * Z); below = (p / R).a
        gain = (-ivo.log(1 - below)).a if below < 1 else iv.mpf(0)
        total += gain + (-ivo.log(1 - (p * R).a)).a - (2 * ivo.log(1 + rho * R)).b
    return (total / panels - 2 * ivo.log(1 - p) - 2 * ivo.log(1 + rho)).a


# ---------------------------------------------------------------- 3. value and supporting hyperplane at an anchor
def at_anchor(s, rho, c, panels, want_value=True):
    """enclosures of W at (rho^2, c^2, rho c), of the residuals e_p, e_q of the reduced gradient, and of the two
    curvature bounds m_p, m_q; s is an interval, rho and c are rationals"""
    w = exact(rho); p = w * w; cc = exact(c); q = cc * cc; v = w * cc; a = 2 * q - 1; dq = iv.sqrt(1 - a * a); b = iv.sqrt(p - v * v)
    xs = edges(s, panels); Rs = [ratio(x) for x in xs]
    def I0(y): return atan(y * b / (1 + v * y)) / b
    def I1(y): return (ivo.log(1 + 2 * v * y + p * y * y) - 2 * v * I0(y)) / (2 * p)
    gq = mean_monotone([atan(R * dq / (1 - a * R)) / dq for R in Rs]) / 2
    gv = -(I0(ONE) + mean_monotone([I0(R) for R in Rs])) / 2
    # ln(1 - p/R) and ln(1 - p R) are monotone in R; p/R < 1 on the band since the cap point is outside it
    logs = mean_monotone([ivo.log(1 - p / R) for R in Rs]) + mean_monotone([ivo.log(1 - p * R) for R in Rs])
    gp = -(logs + 2 * ivo.log(1 - p)) / (8 * p) - (I1(ONE) + mean_monotone([I1(R) for R in Rs])) / 4
    lam = -gv; assert lam.a > 0
    ep = gp - lam * v / (2 * p); eq = gq - lam * v / (2 * q)
    mp_ = (mean_monotone([1 / (R * R) + R * R for R in Rs]) / 16 + ONE / 8).a; mq_ = (mean_monotone([R * R for R in Rs]) / 16).a
    value = None
    if want_value:
        coef_eq = coefficients(2 * c * c - 1, True, LADDER[-1]); coef_x = coefficients(-c, False, 48); coef_l = coefficients(1, False, 96)
        P = lambda r: series(r, coef_eq, 2, False); L = lambda r: series(r, coef_l, 1, False); H = lambda r: series(r, coef_x, 1, True)
        value = (zonal_variance(xs) + mean_monotone([P(R) for R in Rs]) / 4 + mean_monotone([L(p / R) for R in Rs]) / 8
                 + mean_monotone([L(p * R) for R in Rs]) / 8 + L(p) / 4 + H(w) / 2 + mean_monotone([H(w * R) for R in Rs]) / 2)
    return value, ep, eq, mp_, mq_, p, q


def comparison(job):
    q_s, rho, c, sign = job; s = exact(q_s)
    value, ep, eq, _, _, p, q = at_anchor(s, rho, c, PANELS)
    cap = (1 - s) / (1 + s)
    lower = value + ep * iv.mpf([(-p).a, (cap - p).b]) + eq * iv.mpf([(-q).a, (1 - q).b])
    upper_m, lower_m = ct.mercator(q_s, True), ct.mercator(q_s, False)
    f = lambda z, up: cmr.up(z) if up else cmr.down(z)
    return (str(q_s), f(value - upper_m, False), f(value - lower_m, True), f(lower - upper_m, False), f(ep, False), f(ep, True), f(eq, False), f(eq, True))


# ---------------------------------------------------------------- 4, 5. derivative of the smooth part in s
def slope_upper(s, p, c, panels=1024):
    """upper bound of 2 Cov(f, d) - E[Z ln(1 - p/R)] / (4 (1 - x^2)) + E[Z ln(1 + 2 c rho R + p R^2)] / (2 (1 - x^2)) - d/ds V_s(A_M)
    for s, p, c in the given intervals, rho = sqrt(p)"""
    rho = iv.sqrt(p); fd = f = d = rest = iv.mpf(0)
    for Z in ct.sines(panels):
        x = s * Z; R = ratio(x); weight = Z / (1 - x * x); fv = f_star(x); dv = weight * (ONE / 2 - x)
        fd += fv * dv; f += fv; d += dv
        rest += -weight * ivo.log(1 - p / R) / 4 + weight * ivo.log(1 + 2 * c * rho * R + p * R * R) / 2
    q = s / (1 + iv.sqrt(1 - s * s)); slope_m = -2 * ivo.log(1 - q**4) / (s * iv.sqrt(1 - s * s))
    return (2 * (fd / panels - (f / panels) * (d / panels)) + rest / panels - slope_m).b


def branch(job):
    """on [lo, hi]: enclosure of the minimizer (p, q) and the upper bound of the slope over it"""
    lo, hi = job; mid = (lo + hi) / 2; t = (mid - ANCHORS[0][0]) / (ANCHORS[1][0] - ANCHORS[0][0])
    rho = ANCHORS[0][1] + t * (ANCHORS[1][1] - ANCHORS[0][1]); c = ANCHORS[0][2] + t * (ANCHORS[1][2] - ANCHORS[0][2])
    s = hull(lo, hi); _, ep, eq, mp_, mq_, p, q = at_anchor(s, rho, c, 4096, want_value=False)
    radius = iv.sqrt(ep**2 / mp_ + eq**2 / mq_).b; dp = (radius / iv.sqrt(iv.mpf(mp_))).b; dq = (radius / iv.sqrt(iv.mpf(mq_))).b
    P = p + iv.mpf([-dp, dp]); Q = q + iv.mpf([-dq, dq])
    assert P.a > 0 and P.b < ((1 - s) / (1 + s)).a and Q.a > 0 and Q.b < 1
    return cmr.up(iv.mpf(slope_upper(s, P, iv.sqrt(Q)))), cmr.up(iv.mpf(dp)), cmr.up(iv.mpf(dq))


def family_above(job):
    """lower bound of the minimum of the family minus V_s(A_M) over s in [lo, hi], from the hyperplane at an interpolated anchor"""
    lo, hi, depth = job; mid = (lo + hi) / 2; k = min(int((mid - TABLE[0][0]) * 100), len(TABLE) - 2); t = (mid - TABLE[k][0]) * 100
    rho = Fr(round((TABLE[k][1] + t * (TABLE[k + 1][1] - TABLE[k][1])) * 10**5), 10**5); c = Fr(round((TABLE[k][2] + t * (TABLE[k + 1][2] - TABLE[k][2])) * 10**5), 10**5)
    s = hull(lo, hi); panels = 4096 if depth < 2 and hi <= Fr(76, 100) else (16384 if depth < 5 else PANELS)
    value, ep, eq, _, _, p, q = at_anchor(s, rho, c, panels); cap = (1 - s) / (1 + s)
    lower = value + ep * iv.mpf([(-p).a, (cap - p).b]) + eq * iv.mpf([(-q).a, (1 - q).b])
    return cmr.down(lower - ct.mercator(hi, True))


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import mpmath
    processes = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    start = time.monotonic()
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits", flush=True)

    n1, w1 = sign_on(Fr(0), Fr(9, 10), 0, -1, 360); n2, w2 = sign_on(Fr(9, 10), Fr(91, 100), 1, +1, 20); n3, w3 = sign_on(Fr(91, 100), Fr(95, 100), 0, +1, 16)
    print(f"1. Delta_P < 0 on (0, 9/10]: {n1} intervals, largest value {float(-w1):.6f}; Delta_P' > 0 on [9/10, 91/100]: {n2} intervals, smallest {float(w2):.6f}; Delta_P > 0 on [91/100, 19/20]: {n3} intervals, smallest {float(w3):.6f}")
    s95 = exact(Fr(95, 100)); d95 = iv.sqrt(1 - s95 * s95); J95 = 2 * ivo.atan2(d95, s95) / (PI * d95)
    tail = (1 - 2 / PI) * (1 / (2 * d95) - ONE / 4) - J95 * J95; assert tail.a > 0
    below, above = pole(exact(Fr(90320, 100000)))[0], pole(exact(Fr(90322, 100000)))[0]; assert below.b < 0 < above.a
    print(f"   for s >= 19/20: Delta_P >= {float(tail.a):.6f}; Delta_P(0.90320) = {float(below.b):.6e}, Delta_P(0.90322) = {float(above.a):.6e}")

    worst = None
    for j in range(324):
        lo = Fr(1, 10) + Fr(j, 400); g = cap_edge(lo, lo + Fr(1, 400)); assert g > 0, (lo, g); worst = g if worst is None else min(worst, g)
    assert 1 - Fr(9, 11) < Fr(1, 4)
    print(f"2. cap edge, 1/10 <= s <= 91/100: bound at least {float(worst):.6f} on 324 intervals, 256 panels", flush=True)

    with Pool(processes) as pool:
        rows = pool.map(comparison, ANCHORS)
        for (q_s, rho, c, sign), (label, v_lo, v_hi, low, ep_lo, ep_hi, eq_lo, eq_hi) in zip(ANCHORS, rows):
            print(f"3. s = {label}, anchor rho = {rho}, c = {c}, {PANELS} panels: W - V_s(A_M) in [{v_lo:.6e}, {v_hi:.6e}]; residuals e_p in [{ep_lo:.3e}, {ep_hi:.3e}], e_q in [{eq_lo:.3e}, {eq_hi:.3e}]; minimum of the family minus V_s(A_M) above {low:.6e}", flush=True)
            assert (low > 0) if sign > 0 else (v_hi < 0)

        p779 = exact(ANCHORS[1][1]) ** 2; c779 = exact(ANCHORS[1][2]); worst = None
        for j in range(21):
            lo = Fr(779 + j, 1000); u = slope_upper(hull(lo, lo + Fr(1, 1000)), p779, c779); assert u < 0, (lo, u)
            worst = u if worst is None else max(worst, u)
        print(f"4. anchor of 779/1000 on [779/1000, 4/5]: derivative of the smooth part below {float(worst):.6f} on 21 intervals", flush=True)

        jobs = [(Fr(778, 1000) + Fr(j, 20000), Fr(778, 1000) + Fr(j + 1, 20000)) for j in range(20)]
        out = pool.map(branch, jobs)
    assert all(u < 0 for u, _, _ in out)
    print(f"5. minimum of the family on [389/500, 779/1000], 20 intervals: minimizer within {max(o[1] for o in out):.2e} in p and {max(o[2] for o in out):.2e} in q of the anchor; derivative of the smooth part below {max(o[0] for o in out):.6f}")
    pending = [(Fr(62 + k, 100), min(Fr(63 + k, 100), Fr(778, 1000)), 0) for k in range(16)]; boxes = 0; worst = None; deepest = 0
    with Pool(processes) as pool:
        while pending:
            results = pool.map(family_above, pending); following = []
            for (lo, hi, depth), g in zip(pending, results):
                if g > 0: boxes += 1; worst = g if worst is None else min(worst, g); deepest = max(deepest, depth); continue
                assert depth < 12, (lo, hi, g)
                following += [(lo, (lo + hi) / 2, depth + 1), ((lo + hi) / 2, hi, depth + 1)]
            pending = following
    print(f"6. minimum of the family minus V_s(A_M) on [31/50, 389/500]: above {worst:.6e} on {boxes} intervals, from 16 intervals bisected up to {deepest} times", flush=True)
    assert iv.sin(exact(Fr(5116, 100)) * PI / 180).b < exact(Fr(779, 1000)).a < iv.sin(exact(Fr(5117, 100)) * PI / 180).a
    print("sin 51.16 deg < 779/1000 < sin 51.17 deg")
    print(f"{time.monotonic() - start:.0f} s")
    print("PASS")
