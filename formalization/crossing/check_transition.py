"""Checker for the transition certificate of the two-ring family, written separately from the program that
accompanies the certificate.

With F_hat(s, w) the variance of the member of phase w, t = artanh(s sin w), and V_s(A_M) = Li2(q^4) / 2, q = tan(iota / 2),
the Mercator limit, it reads the rectangles (s_lo, s_hi, w_lo, w_hi) of two-ring-transition-certificate.json
and, with its own interval evaluation of the closed form of two-ring-family.md section 2,

1. verifies that the rectangles of each region lie in its domain, are pairwise disjoint in their interiors and have
   the area (for the region at w = 0: the length) of the domain, in exact rational arithmetic;
2. verifies F_hat(s, w) - V_s(A_M) > 0 on every rectangle: at w = 0 for 2/5 <= s <= 139/200, and on 0 <= w <= 3/4 for
   69/100 <= s <= 163/200;
3. verifies F_hat(s, w) - V_s(A_M) < 0 at the point (83/100, 267/500);
4. verifies the rational arithmetic of the bound d/ds [F_hat(s, w_min(s)) - V_s(A_M)] < -1/100 for 163/200 <= s < 1.

In the phase U of the track, with Z = |sin U|, r = artanh(s Z), m = max(r, t),
    F_hat(s, w) = Var[m - ln cosh r] + E[Li2(e^{-4|r - t|}) + Li2(e^{-4(r + t)})] / 8 + E[Li2(-e^{-4m})] / 4.
Expectations are enclosed by the mean of the interval ranges on equal panels of U; the variance is taken about a fixed
centre; Li2 of a positive argument is bounded below by a partial sum and above by a partial sum with a tail bound;
Li2 of a negative argument by partial sums of its alternating series; V_s(A_M), which increases in s, is taken at the end
of the s interval that makes the bound valid.  A rectangle whose enclosure does not decide the sign is bisected in both
directions, up to MAX_DEPTH times.  Requires mpmath.  Run: uv run --locked python check_transition.py [certificate.json]
"""
import json
import sys
import time
from fractions import Fraction as Fr
from functools import lru_cache
from pathlib import Path
from mpmath import iv
import iv_outward as ivo

iv.dps = 30
REFINE = 2                     # panels used = REFINE * the number recorded with the rectangle
MAX_DEPTH = 3
TERMS = 20
PI = iv.pi


def exact(q): q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def hull(lo, hi): return iv.mpf([exact(lo).a, exact(hi).b])
def artanh(z): return ivo.log((1 + z) / (1 - z)) / 2
def top(x): return iv.mpf(x.b)
def bottom(x): return iv.mpf(x.a)


@lru_cache(None)
def sines(n): return [iv.sin(PI / 2 * iv.mpf([k, k + 1]) / n) for k in range(n)]


def li2_sum(x, terms=TERMS):
    """partial sum of Li2 at a number 0 <= x <= 1: a lower bound of Li2(x)"""
    return sum((x**k / (k * k) for k in range(1, terms + 1)), iv.mpf(0))


def li2_tail(x, terms=TERMS):
    """upper bound of the terms beyond the partial sum, 0 <= x <= 1"""
    tail = iv.mpf(1) / terms
    return min(tail.b, (x ** (terms + 1) / ((terms + 1) ** 2 * (1 - x))).b) if x.b < 1 else tail.b


def li2_minus(v, terms):
    """partial sum of Li2(-v), 0 <= v <= 1: lower bound for odd terms, upper bound for even terms"""
    return sum(((-v) ** k / (k * k) for k in range(1, terms + 1)), iv.mpf(0))


def mercator(q, upper):
    """bound of V_s(A_M) at a rational s"""
    s = exact(q); x = (s / (1 + iv.sqrt(1 - s * s))) ** 4
    return (li2_sum(top(x)) + li2_tail(top(x))) / 2 if upper else li2_sum(bottom(x)) / 2


def gap(lo, hi, b, c, n, lower):
    """lower (or upper) bound of F_hat(s, w) - V_s(A_M) over the rectangle"""
    s, w = hull(lo, hi), hull(b, c); t = artanh(s * iv.sin(w)); values, dilog = [], iv.mpf(0)
    for z in sines(n):
        x = s * z; r = artanh(x); below = t + ivo.log(1 - x * x) / 2; above = ivo.log(1 + x)          # m - ln cosh r on r < t and on r > t
        values.append(iv.mpf([max(below.a, above.a), max(below.b, above.b)]))
        near, far = ivo.exp(-4 * abs(r - t)), ivo.exp(-4 * (r + t)); m = iv.mpf([max(r.a, t.a), max(r.b, t.b)]); cross = ivo.exp(-4 * m)
        if lower:
            dilog += (li2_sum(bottom(near)) + li2_sum(bottom(far))) / 8 + li2_minus(top(cross), 7) / 4
        else:
            dilog += (li2_sum(top(near)) + li2_tail(top(near)) + li2_sum(top(far)) + li2_tail(top(far))) / 8 + li2_minus(bottom(cross), 6) / 4
    centre = (sum(values, iv.mpf(0)) / n).mid; values = [v - centre for v in values]
    variance = sum((v * v for v in values), iv.mpf(0)) / n - (sum(values, iv.mpf(0)) / n) ** 2
    total = variance + dilog / n
    return (total - mercator(hi, True)).a if lower else (total - mercator(lo, False)).b


def decide(lo, hi, b, c, n, depth=0):
    low = gap(lo, hi, b, c, n, True)
    if low > 0: return float(low), 1
    if depth == MAX_DEPTH: raise RuntimeError(f"undecided rectangle {lo} {hi} {b} {c}")
    ms, mw = (lo + hi) / 2, (b + c) / 2; phases = ((b, c),) if b == c else ((b, mw), (mw, c))
    parts = [decide(p, q, r, u, n, depth + 1) for p, q in ((lo, ms), (ms, hi)) for r, u in phases]
    return min(p[0] for p in parts), sum(p[1] for p in parts)


def coverage(domain, boxes):
    a, b, c, d = domain; line = c == d
    assert all(a <= l < h <= b and c <= u <= v <= d and ((u == v) if line else (u < v)) for l, h, u, v in boxes)
    assert sum((h - l) * (1 if line else v - u) for l, h, u, v in boxes) == (b - a) * (1 if line else d - c)
    boxes = sorted(boxes)
    for i, (l, h, u, v) in enumerate(boxes):
        for l2, h2, u2, v2 in boxes[i + 1:]:
            if l2 >= h: break
            assert not line and (v <= u2 or v2 <= u), ("overlap", (l, h, u, v), (l2, h2, u2, v2))


def analytic_arithmetic():
    """bounds at s0 = 163/200 with z = sin w <= sin(3/4) < 7/10; returns (lower bound of d/ds V_s(A_M), upper bound of d/ds F_hat(s, w))"""
    s0, z = Fr(163, 200), Fr(7, 10)
    assert iv.sin(exact(Fr(3, 4))).b < exact(z).a and ivo.log(2).b < exact(Fr(7, 10)).a and ivo.log(2).a > exact(Fr(68, 100)).b
    assert (-ivo.log(1 - exact(z * z)) / 2).b < exact(Fr(34, 100)).a < ivo.log(1 + exact(s0)).a      # first end of the range of f, s <= 1; below ln(1 + s)
    half_ln2 = Fr(34, 100)                                                                           # ln 2 / 2 > 0.34
    assert Fr(34, 100) * (z * z / (1 - z * z)) == Fr(34, 100) * Fr(49, 51) < 2 * half_ln2 and z * z / (1 + z) ** 2 == Fr(49, 289) < 2 * half_ln2
    assert Fr(34, 100) * Fr(49, 51) < Fr(68, 100) / 2 and Fr(49, 289) < Fr(68, 100) / 2              # both products below ln 2 / 2
    two_ring_slope = Fr(7, 10) / 4 + 1 / (10 * s0)                                                           # ln 2 / 4 + 1 / (10 s)
    assert s0 * s0 > Fr(1, 2) and 1 - s0 * s0 < Fr(29, 50) ** 2
    x = (s0 / (1 + Fr(29, 50))) ** 4; limit = 2 * (x + x * x / 2) / (s0 * Fr(29, 50))                # -2 ln(1 - q^4) / (s sqrt(1 - s^2))
    assert limit - two_ring_slope > Fr(1, 100)
    return limit, two_ring_slope


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    path = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("two-ring-transition-certificate.json"))
    data = json.loads(path.read_text(encoding="utf-8"))
    import mpmath
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits, {REFINE} x the recorded panels, {TERMS} terms of Li2, bisection depth at most {MAX_DEPTH}")
    limit, two_ring_slope = analytic_arithmetic()
    print(f"analytic arithmetic at s = 163/200: d/ds V_s(A_M) > {float(limit):.10f}, d/ds F_hat(s, w_min) < {float(two_ring_slope):.10f}, difference > 1/100: {limit - two_ring_slope > Fr(1, 100)}")
    for region in data["regions"]:
        domain = tuple(map(Fr, region["domain"])); leaves = region["leaves"]; boxes = [tuple(map(Fr, leaf["box"])) for leaf in leaves]
        coverage(domain, boxes); start = time.monotonic(); worst, used, split = float("inf"), 0, 0
        for leaf, box in zip(leaves, boxes):
            low, count = decide(*box, REFINE * leaf["panels"]); worst = min(worst, low); used += count; split += count > 1
        print(f"domain {' '.join(region['domain'])}: {len(boxes)} rectangles, exact coverage; F_hat(s, w) - V_s(A_M) > 0 on all, {split} bisected ({used} rectangles used); smallest lower bound {worst:.6e}; {time.monotonic() - start:.1f} s")
    s, w = Fr(83, 100), Fr(267, 500)
    high, low = gap(s, s, w, w, 2048, False), gap(s, s, w, w, 2048, True)
    assert high < 0
    print(f"F_hat(83/100, 267/500) - V_{{83/100}}(A_M), 2048 panels: in [{float(low):.9f}, {float(high):.9f}], negative")
    assert iv.sin(exact(Fr(5458, 100)) * PI / 180).b < exact(Fr(163, 200)).a and iv.sin(exact(Fr(5610, 100)) * PI / 180).a > exact(Fr(83, 100)).b
    print("bracket of the transition: 163/200 < s < 83/100; sin 54.58 deg < 163/200 and 83/100 < sin 56.10 deg, so 54.58 deg < iota < 56.10 deg")
    print("PASS")
