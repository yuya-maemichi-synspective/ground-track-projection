"""Checker for the transverse-stability certificate of the branch of minima of the two-ring family, written separately
from the program that accompanies the certificate and on a different interval arithmetic (mpmath.iv instead of
binary64 with outward steps).

Each row of transverse-certificate.json is an interval [s_lo, s_hi] with a phase bracket [w_lo, w_hi] and
a number of panels.  With the formulas of two-ring-family.md sections 5, 6 and 8 and of
configuration-theory.md section 7, the checker verifies

1. that the s intervals have disjoint interiors, lie in [69/100, 1] and have total length 31/100, and that
   0 <= w_lo < w_hi <= 3/4, in exact rational arithmetic;
2. G_s(w_lo) < 0 (unless w_lo = 0) and G_s(w_hi) > 0 for every s of the interval, so that the minimum of the family,
   the only zero of G_s on 0 < w <= 3/4, has its phase in the bracket;
3. (4 l* + C - S)(a + b) - Q^2 > 0 on the rectangle, where 4 l* = p w (G_s'(w) / w) / t'(w) equals 4 l at a
   stationary member and has no meaning elsewhere;
4. the lower bound [(4 l* + C - S)(a + b) - Q^2] / (4 (4 l* + C - S + a + b)) of the smaller eigenvalue of the tilt
   block on the rectangle.

G_s on an s interval is enclosed in mean-value form, G at the midpoint plus (s - midpoint) times an enclosure of dG/ds.
Integrals over [0, 1] are enclosed by the mean of the interval ranges of the integrand on equal panels; M(s) by the
midpoint rule with its remainder.  Requires mpmath.  Run: uv run --locked python check_transverse.py [certificate.json]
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
PI = iv.pi
TERMS = 12


def end(t): sign, man, exp, bc = t; return (-1 if sign else 1) * Fr(int(man)) * Fr(2) ** int(exp)
def lower(x): return end(x._mpi_[0])                                     # the lower end of an interval, exactly
def upper(x): return end(x._mpi_[1])
def decimal(q, places, up, scientific=False):
    """the rational q in decimal, rounded up if `up` and down otherwise, with `places` digits after the point"""
    q = Fr(q); e = 0
    if scientific and q:
        while abs(q) >= Fr(10) ** (e + 1): e += 1
        while abs(q) < Fr(10) ** e: e -= 1
    n = q * Fr(10) ** (places - e); n = -(-n.numerator // n.denominator) if up else n.numerator // n.denominator
    if scientific and abs(n) == 10 ** (places + 1): n //= 10; e += 1
    digits = str(abs(n)).rjust(places + 1, "0"); text = ("-" if n < 0 else "") + digits[:-places] + "." + digits[-places:]
    return text + f"e{e:+03d}" if scientific else text


def exact(q): q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def hull(lo, hi): return iv.mpf([exact(lo).a, exact(hi).b])


@lru_cache(None)
def panels(n): return [iv.mpf([k, k + 1]) / n for k in range(n)]


def mean(f, n): return sum((f(x) for x in panels(n)), iv.mpf(0)) / n


def sinc(v):
    """sin v / v on an interval inside [0, pi], where it decreases from 1"""
    top = iv.mpf(1) if v.a == 0 else iv.sin(iv.mpf(v.a)) / iv.mpf(v.a)
    bottom = iv.mpf(1) if v.b == 0 else iv.sin(iv.mpf(v.b)) / iv.mpf(v.b)
    return iv.mpf([bottom.a, top.b])


@lru_cache(None)
def G0(q, n=400):
    """G_s(0) = ln(16 s) - 2 M(s) - pi s + s^2 at a rational s"""
    s, total = exact(q), iv.mpf(0)
    for k in range(n):
        u_mid = PI / 2 * (iv.mpf(2 * k + 1) / (2 * n)); u = PI / 2 * (iv.mpf([k, k + 1]) / n); d = 1 + s * iv.sin(u)
        total += ivo.log(1 + s * iv.sin(u_mid)) / n - (s * iv.sin(u) / d + (s * iv.cos(u) / d) ** 2) * (PI / 2) ** 2 / (24 * iv.mpf(n) ** 3)
    return ivo.log(16 * s) - 2 * total - PI * s + s * s


def moments():
    m = iv.mpf(1)
    for k in range(1, TERMS + 1):
        m = m * (2 * k) / (2 * k + 1); yield k, m


def slope_at(q, w, n):
    """G_s(w) at a rational s and a point phase w > 0, from the difference form G(w) - G(0)"""
    s = exact(q); y = s * iv.sin(w); rho = s * iv.sin(w) / w
    series = sum(((PI - s ** (2 * k + 1) * m) * rho ** (2 * k + 1) * w ** (2 * k) / (2 * k + 1) for k, m in moments()), iv.mpf(0))
    series += iv.mpf([0, 1]) * PI * rho ** (2 * TERMS + 3) * w ** (2 * TERMS + 2) / ((2 * TERMS + 3) * (1 - y * y))
    return (G0(q) + 2 * mean(lambda x: ivo.log(iv.cos(w * x)), n) + (PI * s - s * s) * (1 - iv.sin(w) / w) - series
            + mean(lambda x: ivo.log(1 - s * iv.sin(w * x) * y), n)
            - 4 * w * w / PI * mean(lambda x: x * s * iv.cos(w * x) / (1 - (s * iv.sin(w * x)) ** 2), n)
            + ivo.log(1 + y * y) - 2 * ivo.log(1 - y * y))


def slope_ds(s, w, n):
    """enclosure of the derivative of G_s(w) in s, s an interval, w a point phase > 0"""
    sw = iv.sin(w); y = s * sw; rho = s * sw / w
    m_prime = mean(lambda x: iv.sin(PI / 2 * x) / (1 + s * iv.sin(PI / 2 * x)), n)
    series = sum(((PI - 2 * s ** (2 * k + 1) * m) * rho ** (2 * k + 1) * w ** (2 * k) / s for k, m in moments()), iv.mpf(0))
    series += iv.mpf([0, 1]) * PI * rho ** (2 * TERMS + 3) * w ** (2 * TERMS + 2) / (s * (1 - y * y))
    def ring(x):
        sx = iv.sin(w * x); return 2 * s * sx * sw / (1 - s * s * sx * sw)
    def zonal(x):
        r2 = (s * iv.sin(w * x)) ** 2; return x * iv.cos(w * x) * (1 + r2) / (1 - r2) ** 2
    return (1 / s - 2 * m_prime - PI + 2 * s + (PI - 2 * s) * (1 - sw / w) - series - mean(ring, n) - 4 * w * w / PI * mean(zonal, n)
            + 2 * y * sw / (1 + y * y) + 4 * y * sw / (1 - y * y))


def slope(lo, hi, wq, n):
    """enclosure of G_s(w) for lo <= s <= hi at the rational phase w"""
    mid = (lo + hi) / 2; w = exact(wq)
    return slope_at(mid, w, n) + slope_ds(hull(lo, hi), w, min(n, 256)) * hull(lo - mid, hi - mid)


def derivative_over_phase(s, w, n):
    """enclosure of G_s'(w) / w for 0 <= w <= 3/4"""
    k_w = sinc(w); r = s * k_w; y, yp = s * iv.sin(w), s * iv.cos(w); tp = yp / (1 - y * y)
    clausen = -2 * mean(lambda x: x * x * sinc(w * x) / iv.cos(w * x), n)
    linear = (PI * s - s * s) * mean(lambda x: x * x * sinc(w * x), n)
    series = sum(((PI - s ** (2 * k + 1) * m) * r ** (2 * k) * w ** (2 * k - 2) * (yp - r / (2 * k + 1)) for k, m in moments()), iv.mpf(0))
    series += iv.mpf([-1, 1]) * PI * r ** (2 * TERMS + 2) * w ** (2 * TERMS) * (yp + r) / (1 - y * y)
    ring = -mean(lambda x: s * s * x * (iv.cos(w * x) * k_w + sinc(w * x) * iv.cos(w)) / (1 - s * s * iv.sin(w * x) * iv.sin(w)), n)
    return clausen + linear - series + ring - 4 / PI * tp + r * yp * (2 / (1 + y * y) + 4 / (1 - y * y))


def tilt(lo, hi, b, c, n):
    """(4 l* + C - S, a + b, Q) on the rectangle"""
    s, w = hull(lo, hi), hull(b, c); p = 2 * w / PI; y = s * iv.sin(w); tp = s * iv.cos(w) / (1 - y * y)
    def inside(x):
        r = s * iv.sin(w * x); return y * (1 - r * r) / (1 - (r * y) ** 2)
    def outside(x):
        r = s * iv.sin(w * (1 - x) + PI / 2 * x); return r * (1 - y * y) / (1 - (r * y) ** 2)
    def across(x):
        r = s * iv.sin(w * (1 - x) + PI / 2 * x); return 2 * r / (1 + r * r)
    k = 2 * y / (1 + y * y); tail = (1 - p) * mean(across, n)
    p_same = p * mean(inside, n) + (1 - p) * mean(outside, n); p_cross = p * k + tail
    curvature = p * w * derivative_over_phase(s, w, n) / tp
    return curvature + (tail - p * k + p * p) - (p_same - p * p), 2 - p_cross - p_same, p * (1 - y * y) / (1 + y * y)


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    path = Path(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).with_name("transverse-certificate.json"))
    rows = json.loads(path.read_text(encoding="utf-8"))["rows"]
    import mpmath
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits, panels as recorded (at most 2048 for the determinant)")
    boxes = sorted(tuple(map(Fr, row["box"])) + (row["panels"],) for row in rows)
    assert all(Fr(69, 100) <= l < h <= 1 and 0 <= b < c <= Fr(3, 4) for l, h, b, c, n in boxes)
    assert all(boxes[i][1] <= boxes[i + 1][0] for i in range(len(boxes) - 1)) and sum(h - l for l, h, b, c, n in boxes) == Fr(31, 100)
    assert (3 / (2 * PI)).b < 0.5                                             # p = 2 w / pi < 1/2 for w <= 3/4
    print(f"{len(boxes)} intervals of s with disjoint interiors and total length 31/100 in [69/100, 1]; phase brackets inside [0, 3/4]")
    start = time.monotonic(); left, right, det_min, gap_min, at_zero = [], [], [], [], 0
    for l, h, b, c, n in boxes:
        if b: 
            g = slope(l, h, b, n); assert g.b < 0, ("left", l, h, g); left.append(upper(g))
        else: at_zero += 1
        g = slope(l, h, c, n); assert g.a > 0, ("right", l, h, g); right.append(lower(g))
        A, B, Q = tilt(l, h, b, c, min(n, 2048)); d = A * B - Q * Q
        assert d.a > 0 and B.a > 0 and (A + B).a > 0, ("determinant", l, h, d)
        det_min.append(lower(d)); gap_min.append(lower(d / (4 * (A + B))))
    print(f"G at the lower phase: negative on {len(boxes) - at_zero} intervals, largest upper bound {decimal(max(left), 6, True, True)}; lower phase 0 on {at_zero} interval(s)")
    print(f"G at the upper phase: positive on all, smallest lower bound {decimal(min(right), 6, False, True)}")
    print(f"(4 l* + C - S)(a + b) - Q^2 > 0 on all rectangles, smallest lower bound {decimal(min(det_min), 10, False, True)}")
    print(f"lower bound of the smaller tilt eigenvalue on the rectangles: {decimal(min(gap_min), 10, False, True)}")
    print(f"{time.monotonic() - start:.1f} s")
    print("PASS")
