"""Checker for the two-root certificate of the two-ring family on 69/100 <= s <= 1, written separately from the
program that accompanies the certificate.

Reads the rectangles (s_lo, s_hi, w_lo, w_hi) and predicate tags of supercritical-two-root-certificate.json
and, with its own interval evaluation of the formulas of two-ring-family.md sections 5 and 6,

1. verifies that the rectangles of each region lie in its domain, are pairwise disjoint in their interiors and have
   the area (for the two regions at a fixed phase: the length) of the domain, in exact rational arithmetic;
2. on rectangles tagged "rising" (0 <= w <= 3/4) verifies G'(w) / w > 0;
3. on rectangles tagged "positive", "positive_ibp" or "pivot1" verifies G(w) > 0;
4. on rectangles tagged "descending" verifies G'(w) < 0;
5. verifies the rational arithmetic of the bound G'(w) < 0 on 3/2 <= w < pi/2, 0 < s <= 1.

G is enclosed in two algebraically equivalent groupings and the larger lower bound is used. A rectangle whose enclosure
does not decide the sign is bisected in both directions, up to MAX_DEPTH times. Integrals over [0, 1] are enclosed by
the mean of the interval ranges of the integrand on PANELS equal panels; M(s) = E ln(1 + s |sin U|), which increases
in s, is enclosed between its values at the two ends of the rectangle, each by the midpoint rule with its remainder.
Requires mpmath. Run: uv run --locked python check_supercritical.py [certificate.json]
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
PANELS = 64
MAX_DEPTH = 3
PI = iv.pi
X = [iv.mpf([k, k + 1]) / PANELS for k in range(PANELS)]


def exact(q): q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def hull(lo, hi): return iv.mpf([exact(lo).a, exact(hi).b])
def mean(f): return sum((f(x) for x in X), iv.mpf(0)) / PANELS
def artanh(z): return ivo.log((1 + z) / (1 - z)) / 2


def sinc(v):
    """sin v / v on an interval inside [0, pi], where it decreases from 1"""
    top = iv.mpf(1) if v.a == 0 else iv.sin(iv.mpf(v.a)) / iv.mpf(v.a)
    bottom = iv.mpf(1) if v.b == 0 else iv.sin(iv.mpf(v.b)) / iv.mpf(v.b)
    return iv.mpf([bottom.a, top.b])


@lru_cache(None)
def M(q, n=400):
    """M(s) at a rational s"""
    s, total = exact(q), iv.mpf(0)
    for k in range(n):
        u_mid = PI / 2 * (iv.mpf(2 * k + 1) / (2 * n)); u = PI / 2 * (iv.mpf([k, k + 1]) / n); d = 1 + s * iv.sin(u)
        total += ivo.log(1 + s * iv.sin(u_mid)) / n - (s * iv.sin(u) / d + (s * iv.cos(u) / d) ** 2) * (PI / 2) ** 2 / (24 * iv.mpf(n) ** 3)
    return total


def value(s, w, m):
    """lower bound of G_s(w); m encloses M(s)"""
    y, rest = s * iv.sin(w), PI / 2 - w; t = artanh(y)
    ring = mean(lambda x: ivo.log(1 - (s * iv.sin(w * x) * y) ** 2) / 2) + rest / w * mean(lambda x: artanh(s * iv.sin(w + rest * x) * y))
    head = ivo.log(2 * s) + 2 * mean(lambda x: ivo.log(2 * iv.cos(w * x))) + ring - 2 * m + ivo.log(2 * (1 + y * y)) - 4 * ivo.log(1 + y)
    by_slope = head + (4 - PI / w) * t - 4 * w * w / PI * mean(lambda x: x * s * iv.cos(w * x) / (1 - (s * iv.sin(w * x)) ** 2))
    by_ordinate = head - (PI - 2 * w) ** 2 / (PI * w) * t + 4 * w / PI * mean(lambda x: artanh(s * iv.sin(w * x)))
    return max(by_slope.a, by_ordinate.a)


def derivative(s, w):
    """enclosure of G_s'(w), with the terms in t' collected into one nonpositive coefficient"""
    y, yp, rest = s * iv.sin(w), s * iv.cos(w), PI / 2 - w; t, tp = artanh(y), s * iv.cos(w) / (1 - (s * iv.sin(w)) ** 2)
    ring = mean(lambda x: ivo.log(1 - (s * iv.sin(w * x) * y) ** 2) / 2) + rest / w * mean(lambda x: artanh(s * iv.sin(w + rest * x) * y))
    def below(x):
        r = s * iv.sin(w * x); return -r * r * y / (1 - (r * y) ** 2)
    def above(x):
        r = s * iv.sin(w + rest * x); return r / (1 - (r * y) ** 2)
    v = 2 / PI * (w * mean(below) + rest * mean(above))
    coefficient = -(PI - 2 * w) ** 2 / (PI * w) - 2 * (1 - y) - 2 * (1 - y) ** 2 / (1 + y * y)
    return -2 * mean(lambda x: x * iv.tan(w * x)) + (2 * ivo.log(1 + y) + PI / 2 * yp * v - ring) / w + (PI - 2 * w) * t / (w * w) + tp * coefficient


def derivative_over_phase(s, w, terms=12):
    """enclosure of G_s'(w) / w for 0 <= w <= 3/4, from the difference form G(w) - G(0), with no division by w"""
    k_w = sinc(w); r = s * k_w; y, yp = s * iv.sin(w), s * iv.cos(w); tp = yp / (1 - y * y)
    clausen = -2 * mean(lambda x: x * x * sinc(w * x) / iv.cos(w * x))
    linear = (PI * s - s * s) * mean(lambda x: x * x * sinc(w * x))
    series, moment = iv.mpf(0), iv.mpf(1)
    for k in range(1, terms + 1):
        moment = moment * (2 * k) / (2 * k + 1); series += (PI - s ** (2 * k + 1) * moment) * r ** (2 * k) * w ** (2 * k - 2) * (yp - r / (2 * k + 1))
    series += iv.mpf([-1, 1]) * PI * r ** (2 * terms + 2) * w ** (2 * terms) * (yp + r) / (1 - y * y)
    ring = -mean(lambda x: s * s * x * (iv.cos(w * x) * k_w + sinc(w * x) * iv.cos(w)) / (1 - s * s * iv.sin(w * x) * iv.sin(w)))
    return clausen + linear - series + ring - 4 / PI * tp + r * yp * (2 / (1 + y * y) + 4 / (1 - y * y))


def lower_bound(kind, lo, hi, b, c):
    s, w = hull(lo, hi), hull(b, c)
    if kind == "rising": return derivative_over_phase(s, w).a
    if kind == "descending": return (-derivative(s, w)).a
    return value(s, w, iv.mpf([M(lo).a, M(hi).b]))


def decide(kind, lo, hi, b, c, depth=0):
    try: low = lower_bound(kind, lo, hi, b, c)
    except (ValueError, ZeroDivisionError): low = None
    if low is not None and low > 0: return float(low), 1
    if depth == MAX_DEPTH: raise RuntimeError(f"undecided rectangle {kind} {lo} {hi} {b} {c}")
    ms, mw = (lo + hi) / 2, (b + c) / 2
    phases = ((b, c),) if b == c else ((b, mw), (mw, c))
    parts = [decide(kind, p, q, r, t, depth + 1) for p, q in ((lo, ms), (ms, hi)) for r, t in phases]
    return min(p[0] for p in parts), sum(p[1] for p in parts)


def coverage(domain, boxes):
    a, b, c, d = domain; line = c == d
    assert all(a <= l < h <= b and c <= u <= v <= d and ((u == v) if line else (u < v)) for l, h, u, v in boxes)
    measure = sum((h - l) * (1 if line else v - u) for l, h, u, v in boxes)
    assert measure == (b - a) * (1 if line else d - c)
    boxes = sorted(boxes)
    for i, (l, h, u, v) in enumerate(boxes):
        for l2, h2, u2, v2 in boxes[i + 1:]:
            if l2 >= h: break
            assert not line and (v <= u2 or v2 <= u), ("overlap", (l, h, u, v), (l2, h2, u2, v2))


def analytic_arithmetic():
    """G'(w) < 0 for 3/2 <= w < pi/2 and 0 < s <= 1; rest = pi/2 - w <= 1/14"""
    assert PI.b < exact(Fr(22, 7)).a and ivo.log(7).a > exact(Fr(19, 10)).b and ivo.log(2).b < exact(Fr(7, 10)).a and ivo.log(42).b < 4
    clausen = -Fr(19, 5) / Fr(11, 7)                      # 2 ln(2 cos w) / w with 2 cos w <= 1/7 and w < 11/7
    logs = 3 * Fr(7, 10) / Fr(3, 2)                       # (2 ln(1 + y) + ln 2) / w
    moving = Fr(2, 3) / (1 - Fr(1, 14) ** 2 / 6)          # rest / (w sin rest)
    ordinate = 2 * Fr(1, 14) * 4 / Fr(3, 2) ** 2          # 2 rest ln(3 / rest) / w^2
    assert (clausen, logs, moving, ordinate) == (-Fr(133, 55), Fr(7, 5), Fr(784, 1175), Fr(16, 63))
    total = clausen + logs + moving + ordinate
    assert total == -Fr(78968, 814275) < 0
    return total


KIND = {"rising": "rising", "descending": "descending", "positive": "positive", "positive_ibp": "positive", "pivot1": "positive"}

if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    path = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("supercritical-two-root-certificate.json"))
    data = json.loads(path.read_text(encoding="utf-8"))
    import mpmath
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits, {PANELS} panels, bisection depth at most {MAX_DEPTH}")
    print(f"analytic arithmetic: bound of G' on 3/2 <= w < pi/2: {analytic_arithmetic()}")
    for region in data["regions"]:
        domain = tuple(map(Fr, region["domain"])); leaves = region["leaves"]; boxes = [tuple(map(Fr, leaf["box"])) for leaf in leaves]
        coverage(domain, boxes); start = time.monotonic(); worst, used, split, count = {}, 0, 0, {}
        for leaf, box in zip(leaves, boxes):
            kind = KIND[leaf["predicate"]]; low, n = decide(kind, *box)
            worst[kind] = min(worst.get(kind, float("inf")), low); count[kind] = count.get(kind, 0) + 1; used += n; split += n > 1
        print(f"{region['name']}: domain {' '.join(region['domain'])}; {len(boxes)} rectangles, exact coverage; " + ", ".join(f"{count[k]} {k} (smallest lower bound {worst[k]:.3e})" for k in count)
              + f"; {split} bisected ({used} rectangles used); {time.monotonic() - start:.1f} s")
    print("PASS")
