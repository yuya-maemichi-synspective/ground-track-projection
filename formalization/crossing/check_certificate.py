"""Checker for the single-crossing certificate of the two-ring family, written separately from its generator.

Reads the rectangles (s_lo, s_hi, w_lo, w_hi) recorded in single-crossing-certificate.json and, with its
own interval evaluation of the formulas of two-ring-family.md sections 5 and 6,

1. verifies that the rectangles of each region lie in its domain, are pairwise disjoint in their interiors and have
   the area of the domain, in exact rational arithmetic;
2. encloses on every rectangle of the region "right" the derivative G'(w) of the normalized slope and verifies G' < 0;
3. encloses on every rectangle of the region "left" the difference G(w) - G(0) and verifies
   max(0, min(G0(s_lo), G0(s_hi))) + (G(w) - G(0)) > 0, which gives G > 0 where G0 = G(0) >= 0 (G0 is unimodal in s);
4. verifies the rational arithmetic of the analytic bounds next to w = 0 and w = pi/2 and for s <= 1/3.

A rectangle whose enclosure does not decide the sign is bisected in both directions, up to MAX_DEPTH times.
Integrals over [0, 1] are enclosed by the sum of the interval ranges of the integrand on PANELS equal panels.
G0 at a rational s is enclosed through M(s) = E ln(1 + s |sin U|) by the midpoint rule with its remainder term.
Requires mpmath. Run: uv run --locked python check_certificate.py [certificate.json]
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
PANELS = 48
MAX_DEPTH = 3
PI = iv.pi
X = [iv.mpf([k, k + 1]) / PANELS for k in range(PANELS)]


def exact(q): q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def hull(lo, hi): return iv.mpf([exact(lo).a, exact(hi).b])
def mean(f): return sum((f(x) for x in X), iv.mpf(0)) / PANELS
def artanh(z): return ivo.log((1 + z) / (1 - z)) / 2


@lru_cache(None)
def G0(s, n=400):
    """G_s(0) = ln(16 s) - 2 M(s) - pi s + s^2 at a rational s"""
    s = exact(s); total = iv.mpf(0)
    for k in range(n):
        u_mid = PI / 2 * (iv.mpf(2 * k + 1) / (2 * n)); u = PI / 2 * (iv.mpf([k, k + 1]) / n)
        d = 1 + s * iv.sin(u)
        second = -(s * iv.sin(u) / d + (s * iv.cos(u) / d) ** 2) * (PI / 2) ** 2          # second derivative in x = 2 u / pi
        total += ivo.log(1 + s * iv.sin(u_mid)) / n + second / (24 * iv.mpf(n) ** 3)
    return ivo.log(16 * s) - 2 * total - PI * s + s * s


def difference(s, w, terms=20):
    """enclosure of G_s(w) - G_s(0)"""
    y = s * iv.sin(w)
    clausen = 2 * mean(lambda x: ivo.log(iv.cos(w * x)))
    linear = (PI * s - s * s) * (1 - iv.sin(w) / w)
    series, moment = iv.mpf(0), iv.mpf(1)
    for k in range(1, terms + 1):
        moment = moment * (2 * k) / (2 * k + 1); series += (PI - s ** (2 * k + 1) * moment) * y ** (2 * k + 1) / (2 * k + 1)
    series += iv.mpf([0, 1]) * PI * y ** (2 * terms + 3) / ((2 * terms + 3) * (1 - y * y))
    def ring(x):
        z = s * iv.sin(w * x) * y; return ivo.log(1 - z * z) / 2 - artanh(z)
    zonal = -4 * w * w / PI * mean(lambda x: x * s * iv.cos(w * x) / (1 - (s * iv.sin(w * x)) ** 2))
    return clausen + linear - series / w + mean(ring) + zonal + ivo.log(1 + y * y) - 2 * ivo.log(1 - y * y)


def derivative(s, w):
    """enclosure of G_s'(w): Clausen, regular, ordinate, zonal and hyperbolic parts"""
    y, yp = s * iv.sin(w), s * iv.cos(w); t, tp, rest = artanh(y), s * iv.cos(w) / (1 - (s * iv.sin(w)) ** 2), PI / 2 - w
    clausen = -2 * mean(lambda x: x * iv.tan(w * x))
    w_over_p = mean(lambda x: ivo.log(1 - (s * iv.sin(w * x) * y) ** 2) / 2) + rest / w * mean(lambda x: artanh(s * iv.sin(w + rest * x) * y))
    def below(x):
        r = s * iv.sin(w * x); return -r * r * y / (1 - (r * y) ** 2)
    def above(x):
        r = s * iv.sin(w + rest * x); return r / (1 - (r * y) ** 2)
    v = 2 / PI * (w * mean(below) + rest * mean(above))
    regular = (ivo.log(1 - y * y) + PI / 2 * yp * v - w_over_p) / w
    ordinate = -PI * (tp - t / w) / w
    zonal_hyperbolic = tp * (2 * y + 4 * y / (1 + y * y) - 4 * w / PI)
    return clausen + regular + ordinate + zonal_hyperbolic


def lower_bound(mode, lo, hi, b, c):
    s, w = hull(lo, hi), hull(b, c)
    if mode == "right": return (-derivative(s, w)).a
    floor = max(iv.mpf(0), min(G0(lo).a, G0(hi).a))
    return (floor + difference(s, w)).a


def decide(mode, lo, hi, b, c, depth=0):
    """(smallest lower bound, number of rectangles used) or raises"""
    try: low = lower_bound(mode, lo, hi, b, c)
    except (ValueError, ZeroDivisionError): low = None
    if low is not None and low > 0: return float(low), 1
    if depth == MAX_DEPTH: raise RuntimeError(f"undecided rectangle {mode} {lo} {hi} {b} {c}")
    ms, mw = (lo + hi) / 2, (b + c) / 2
    parts = [decide(mode, p, q, r, t, depth + 1) for p, q in ((lo, ms), (ms, hi)) for r, t in ((b, mw), (mw, c))]
    return min(p[0] for p in parts), sum(p[1] for p in parts)


def coverage(domain, boxes):
    a, b, c, d = domain
    assert all(a <= l < h <= b and c <= u < v <= d for l, h, u, v in boxes)
    assert sum((h - l) * (v - u) for l, h, u, v in boxes) == (b - a) * (d - c)
    boxes = sorted(boxes)
    for i, (l, h, u, v) in enumerate(boxes):
        for l2, h2, u2, v2 in boxes[i + 1:]:
            if l2 >= h: break
            assert v <= u2 or v2 <= u, ("overlap", (l, h, u, v), (l2, h2, u2, v2))


def analytic_arithmetic():
    pi = Fr(22, 7)                                               # upper bound of pi; 3 is used as a lower bound
    assert exact(3).b < PI.a and PI.b < exact(pi).a
    s = Fr(1, 3)                                                 # G'(w) <= w (B1(s) - 2/3) for s <= 1/3
    b1 = pi * s / (3 * (1 - s * s)) + s * (6 * s - 4 / pi) + pi / 6 * (s**4 / (1 - s**4) + 2 * s**6 / (1 - s**4) ** 2)
    assert Fr(2, 3) - b1 == Fr(5757, 246400) > 0
    assert G0(Fr(9, 100)).b < 0 < G0(Fr(1, 10)).a and G0(Fr(69, 100)).a > 0 > G0(Fr(139, 200)).b
    r, rows = Fr(1, 4), []                                       # G(w) >= G(0) + C w^2 on 0 < w <= 1/4, l <= s <= h
    for l, h, floor in ((Fr(1, 3), Fr(1, 2), Fr(22, 100)), (Fr(1, 2), Fr(3, 5), Fr(108, 1000)), (Fr(3, 5), Fr(13, 20), Fr(51, 1000)), (Fr(13, 20), Fr(7, 10), None)):
        C = (-1 / (3 * (1 - r * r / 2) ** 2) + 3 * l * (Fr(1, 6) - r * r / 120) - h * h / 6 - pi * h**3 / (3 * (1 - h * h * r * r))
             - h * h / (2 * (1 - h**4 * r * r)) - h**4 * r * r / (6 * (1 - h**4 * r**4)) - 2 * h / 3 + 3 * l * l * (1 - r * r / 6) ** 2 - h**4 * r * r / 2)
        if floor is None: assert C > 0
        else: assert min(G0(l).a, G0(h).a) > exact(floor).b and floor + min(C, 0) * r * r > 0
        rows.append((l, h, float(C), floor))
    s = Fr(7, 10)                                                # G'(w) < 0 on 3/2 <= w < pi/2, s <= 7/10
    assert PI.b / 2 - exact(Fr(3, 2)).a < exact(Fr(1, 10)).a                                 # cos w <= pi/2 - w <= 1/10
    assert artanh(exact(s)).b < 1                                                             # t <= beta < 1
    tan_series = Fr(2, 3) * Fr(3, 2) + Fr(2, 15) * Fr(3, 2) ** 3 + Fr(4, 105) * Fr(3, 2) ** 5 + Fr(34, 2835) * Fr(3, 2) ** 7
    assert tan_series >= Fr(21, 11)
    bound = -Fr(21, 11) + pi * Fr(4, 9) + (pi / 3 * s * s / 10 / (1 - s**4) + s**4 / (3 * (1 - s**4))) + s / 10 / (1 - s * s) * (6 * s - Fr(21, 11))
    assert bound == -Fr(73004, 2925615) < 0
    s = exact(Fr(2, 5)); q = s / (1 + iv.sqrt(1 - s * s))        # F_s(0) > V_s(A_M) for s <= 2/5
    assert (((1 - s) / (1 + s)) ** 4 / 8).a > (PI**2 / 12 * q**4).b
    return rows, bound, Fr(2, 3) - b1


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    path = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("single-crossing-certificate.json"))
    data = json.loads(path.read_text(encoding="utf-8"))
    import mpmath
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits, {PANELS} panels, bisection depth at most {MAX_DEPTH}")
    rows, bound, slack = analytic_arithmetic()
    print(f"analytic arithmetic: 2/3 - B1(1/3) = {slack} with pi < 22/7; turning strip bound {bound}; " + "; ".join(f"[{l}, {h}]: C >= {C:.8f}" + (f", G0 > {float(f)}" if f else ", G0 >= 0") for l, h, C, f in rows))
    for region in data["regions"]:
        mode = "right" if region["mode"] == "right" else "left"
        domain = tuple(map(Fr, region["domain"])); boxes = [tuple(map(Fr, leaf["box"])) for leaf in region["certified_boxes"]]
        coverage(domain, boxes); start = time.monotonic(); worst, used, split, drift = float("inf"), 0, 0, 0.0
        for leaf, box in zip(region["certified_boxes"], boxes):
            low, count = decide(mode, *box); worst = min(worst, low); used += count; split += count > 1
            recorded = float(leaf["lower"].strip("[]").split(",")[0]); drift = max(drift, abs(recorded - low)) if count == 1 else drift
        print(f"{region['mode']}: domain {' '.join(region['domain'])}; {len(boxes)} rectangles, exact coverage; sign decided on all, {split} bisected ({used} rectangles used); "
              f"smallest lower bound {worst:.6e}; largest |recorded - recomputed| on rectangles not bisected {drift:.2e}; {time.monotonic() - start:.1f} s")
    print("PASS")
