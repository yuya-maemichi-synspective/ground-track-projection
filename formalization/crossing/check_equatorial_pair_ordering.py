"""Checker for the comparisons of the pole configuration A_P in equatorial-pair-family.md, written separately from
check_two_band_ordering_fixed.py and certify_equatorial_ring_ordering.py and on mpmath interval arithmetic.

A_P has two cone points at the poles and two antipodal on the equator; V_s(A_P) = Var f + E Li_2(R^2) / 8 with
f = (3 ln(1 + x) + ln(1 - x)) / 4, x = s |sin U|, R = (1 - x) / (1 + x).

a. V_s(A_P) < V_s(A_M) on [4/5, 97/100], and at s = 97/100 the bound V_s(A_M) - (sqrt(V_s(A_M)) + ln 2 / 2)^2 / 4 - pi^2 E R^2 / 48 > 0
   with 3 sqrt(V_s(A_M)) > ln 2 / 2, which carries the comparison to all s in [97/100, 1).
b. V_s(A_P) is below the minimum of the two-ring family on [163/200, 187/200]: on each interval of s the variance of
   the two-ring family is bounded below over the phase bracket of transverse-certificate.json, which
   contains the phase of the minimum (check_transverse.py verifies the brackets).
c. V_s(A_P) is below that minimum at s = 47/50, with a narrower phase bracket whose ends have normalized slopes of
   opposite signs (slope_at of check_transverse.py), and above the member of phase 247/400 at s = 118/125.
d. V_s(A_P) is above the member of phase 5/8 of the two-ring family on [19/20, 997/1000].
e. On [187/200, 19/20] the derivative in s of V_s(A_P) exceeds an upper bound, over the phase bracket of the
   certificate, of the partial derivative in s of the variance of the two-ring family:
       d/ds V_s(A_P) = 2 Cov(f, Z (1/2 - x) / (1 - x^2)) + E[Z ln(1 - R^2) / (1 - x^2)] / 2,
       ln(1 - R^2) = ln Z + ln(4 s) - 2 ln(1 + x),
       d/ds F_hat(s, w) <= 2 Cov(g, g') + E[m' ln(1 + exp(-4 m))],   g = m - ln cosh r,   m = max(r, t),
   with r = artanh x, t = artanh(s sin w), and ' the derivative in s at fixed phases; plain intervals on each panel.
Intervals of s are bisected until the comparison is decided.  The expectations of V_s(A_P) use the bounds from the two
ends of each panel of check_equatorial_pair.py; the two-ring family uses gap() of check_transition.py.
Requires mpmath.  Run: uv run --locked python check_equatorial_pair_ordering.py [processes]
"""
import json
import sys
import time
from fractions import Fraction as Fr
from multiprocessing import Pool
from pathlib import Path
from mpmath import iv, mpf
import iv_outward as ivo
import check_transition as ct
import check_mercator_range as cmr
import check_equatorial_pair as ep
import check_transverse as tv

iv.dps = 30
exact, hull, PI = ct.exact, ct.hull, iv.pi
COEF = ep.coefficients(1, False, ep.LADDER[-1])
ROWS = [tuple(Fr(v) for v in row["box"]) for row in json.loads(Path(__file__).with_name("transverse-certificate.json").read_text(encoding="utf-8"))["rows"]]
PHASE = Fr(5, 8)
BRACKET = (Fr(1231, 2000), Fr(6167, 10000))      # contains the phase of the two-ring minimum at s = 47/50
MEMBER = Fr(247, 400)


def pole_variance(lo, hi, panels):
    """enclosure of V_s(A_P) over s in [lo, hi]"""
    xs = ep.edges(hull(lo, hi), panels)
    return ep.zonal_variance(xs) + ep.mean_monotone([ep.series(ep.ratio(x) ** 2, COEF, 1, False) for x in xs]) / 8


def ring(lo, hi, b, c, lower, n=1024):
    """lower (or upper) bound of the variance of the two-ring family over s in [lo, hi] and phases in [b, c]"""
    g = ct.gap(lo, hi, b, c, n, lower)
    return g + (ct.mercator(hi, True).b if lower else ct.mercator(lo, False).a)


def covariance(fs, gs):
    """enclosure of the covariance of two functions given by their enclosures on equal panels"""
    n = len(fs); centre = (sum(fs, iv.mpf(0)) / n).mid
    return sum(((f - centre) * g for f, g in zip(fs, gs)), iv.mpf(0)) / n - (sum(fs, iv.mpf(0)) / n - centre) * (sum(gs, iv.mpf(0)) / n)


def pole_slope(lo, hi, n):
    """enclosure of d/ds V_s(A_P) over s in [lo, hi]"""
    s = hull(lo, hi); fs, ds, rest = [], [], iv.mpf(0); e = ivo.exp(-1)
    for Z in ct.sines(n):
        x = s * Z; fs.append(ep.f_star(x)); ds.append(Z * (iv.mpf(1) / 2 - x) / (1 - x * x))
        ends = [z * ivo.log(z) if z > 0 else iv.mpf(0) for z in (iv.mpf(Z.a), iv.mpf(Z.b))] + ([-e] if Z.a <= e.b and Z.b >= e.a else [])
        zlogz = iv.mpf([min(v.a for v in ends), max(v.b for v in ends)])
        rest += (zlogz + Z * (ivo.log(4 * s) - 2 * ivo.log(1 + x))) / (1 - x * x)
    return 2 * covariance(fs, ds) + rest / (2 * n)


def ring_slope(lo, hi, b, c, n):
    """enclosure of the upper bound of the partial derivative in s of the two-ring variance, s in [lo, hi], phase in [b, c]"""
    s, w = hull(lo, hi), hull(b, c); sw = iv.sin(w); y = s * sw; t = ct.artanh(y); tdot = sw / (1 - y * y); gs, gds, rest = [], [], iv.mpf(0)
    for Z in ct.sines(n):
        x = s * Z; r = ct.artanh(x); rdot = Z / (1 - x * x)
        if Z.b < sw.a: m, mdot = t, tdot
        elif Z.a > sw.b: m, mdot = r, rdot
        else: m = iv.mpf([max(r.a, t.a), max(r.b, t.b)]); mdot = iv.mpf([min(rdot.a, tdot.a), max(rdot.b, tdot.b)])
        gs.append(m + ivo.log(1 - x * x) / 2); gds.append(mdot - x * Z / (1 - x * x)); rest += mdot * ivo.log(1 + ivo.exp(-4 * m))
    return 2 * covariance(gs, gds) + rest / n


def job_e(job): lo, hi, depth, b, c = job; n = 1024 * (1 + depth); return cmr.down(pole_slope(lo, hi, n) - ring_slope(lo, hi, b, c, n))


def panels_for(depth): return 1024 if depth == 0 else 4096


def job_a(job): lo, hi, depth = job; return cmr.down(ct.mercator(lo, False) - pole_variance(lo, hi, panels_for(depth)))
def job_b(job): lo, hi, depth, b, c = job; return cmr.down(iv.mpf(ring(lo, hi, b, c, True)) - pole_variance(lo, hi, panels_for(depth)))
def job_d(job): lo, hi, depth = job; return cmr.down(pole_variance(lo, hi, panels_for(depth)) - iv.mpf(ring(lo, hi, PHASE, PHASE, False)))


def sweep(pool, function, jobs, limit=10):
    """bisect the jobs in s until the bound of each is positive; returns (pieces, smallest bound)"""
    pieces = 0; worst = None
    while jobs:
        results = pool.map(function, jobs); following = []
        for job, g in zip(jobs, results):
            if g > 0: pieces += 1; worst = g if worst is None else min(worst, g); continue
            lo, hi, depth = job[:3]; assert depth < limit, (job, g); mid = (lo + hi) / 2
            following += [(lo, mid, depth + 1) + job[3:], (mid, hi, depth + 1) + job[3:]]
        jobs = following
    return pieces, worst


def split(lo, hi, step):
    """intervals of [lo, hi] of width at most step that do not cross a row of the certificate, with the phase bracket"""
    cuts = sorted({lo, hi} | {r[k] for r in ROWS for k in (0, 1) if lo < r[k] < hi} | {lo + step * k for k in range(int((hi - lo) / step) + 1) if lo + step * k < hi}); out = []
    for a, b in zip(cuts, cuts[1:]):
        row = next(r for r in ROWS if r[0] <= a and b <= r[1]); out.append((a, b, 0, row[2], row[3]))
    return out


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import mpmath
    processes = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    start = time.monotonic()
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits", flush=True)
    assert all(a[1] == b[0] for a, b in zip(ROWS, ROWS[1:])) and ROWS[0][0] == Fr(69, 100) and ROWS[-1][1] == 1
    with Pool(processes) as pool:
        n, w = sweep(pool, job_a, [(Fr(800 + k, 1000), Fr(801 + k, 1000), 0) for k in range(170)])
        print(f"a. V_s(A_M) - V(A_P) > 0 on [4/5, 97/100]: {n} intervals, smallest lower bound {w:.6e}", flush=True)
        s0 = Fr(97, 100); xs = ep.edges(exact(s0), 4096); second = ep.mean_monotone([ep.ratio(x) ** 2 for x in xs]); m = ct.mercator(s0, False); root = iv.sqrt(m)
        tail = m - (iv.sqrt(ct.mercator(s0, True)) + ivo.log(2) / 2) ** 2 / 4 - PI**2 / 48 * second
        assert tail.a > 0 and (3 * root - ivo.log(2) / 2).a > 0
        print(f"   at s = 97/100: V_s(A_M) - (sqrt(V_s(A_M)) + ln 2 / 2)^2 / 4 - pi^2 E R^2 / 48 >= {float(tail.a):.6f}; 3 sqrt(V_s(A_M)) - ln 2 / 2 >= {float((3 * root - ivo.log(2) / 2).a):.4f}", flush=True)

        n, w = sweep(pool, job_b, split(Fr(163, 200), Fr(187, 200), Fr(1, 1000)))
        print(f"b. two-ring minimum - V(A_P) > 0 on [163/200, 187/200]: {n} intervals, smallest lower bound {w:.6e}", flush=True)

        q = Fr(47, 50); row = next(r for r in ROWS if r[0] <= q <= r[1]); pole = pole_variance(q, q, 16384)
        left, right = tv.slope_at(q, exact(BRACKET[0]), 4096), tv.slope_at(q, exact(BRACKET[1]), 4096)
        assert row[2] <= BRACKET[0] < BRACKET[1] <= row[3] and left.b < 0 < right.a
        value = pole - iv.mpf(ring(q, q, BRACKET[0], BRACKET[1], True, 4096)); assert value.b < 0
        print(f"c. s = {q}: normalized slope of the two-ring family below {float(left.b):.3e} at phase {BRACKET[0]} and above {float(right.a):.3e} at {BRACKET[1]}; V(A_P) in [{float(pole.a):.8f}, {float(pole.b):.8f}]; V(A_P) - two-ring minimum below {float(value.b):.6e}", flush=True)
        q = Fr(118, 125); pole = pole_variance(q, q, 16384); value = pole - iv.mpf(ring(q, q, MEMBER, MEMBER, False, 4096)); assert value.a > 0
        print(f"   s = {q}: V(A_P) in [{float(pole.a):.8f}, {float(pole.b):.8f}]; V(A_P) - member of phase {MEMBER} of the two-ring family above {float(value.a):.6e}", flush=True)

        n, w = sweep(pool, job_d, [(Fr(950 + k, 1000), min(Fr(951 + k, 1000), Fr(997, 1000)), 0) for k in range(47)])
        print(f"d. V(A_P) - member of phase 5/8 > 0 on [19/20, 997/1000]: {n} intervals, smallest lower bound {w:.6e}", flush=True)
        n, w = sweep(pool, job_e, split(Fr(187, 200), Fr(19, 20), Fr(1, 1000)))
        print(f"e. derivative of V(A_P) minus the bound of the derivative of the two-ring variance on [187/200, 19/20]: {n} intervals, smallest lower bound {w:.6f}", flush=True)
    print(f"{time.monotonic() - start:.0f} s")
    print("PASS")
