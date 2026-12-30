"""Checker for the range 0 < s <= 113/200 in which Mercator is the only minimizer (classification.md section 2),
written separately from mercator_bound_check.py and on mpmath interval arithmetic.

For a cone point in the closed band, y = s xi, the azimuthal part of the variance of any generalized configuration
containing it is at least L_s(xi) = E[B(r)] / 8, r = exp(-|T - t|), where B = max(B_0, B_32, B_40) is nondecreasing,

    B_0(r) = (ln 2)^2 / (r^-2 + r^-4 + r^-6 + r^-8),
    B_m(r) = max(sum_{n=1..m} c_n r^n - 3/2, 0)^2 / sum_n n^2 c_n^2,   c_n = binom(2m, m + n) / binom(2m, m).

L_s(xi) is nonincreasing in s and the Mercator variance V_s(A_M) increasing, so it suffices that L_s(xi) > V_s(A_M) at
s = 113/200 for 0 <= xi <= 1.  The checker verifies this on CELLS equal cells of xi and PANELS equal panels of the
phase: on each product cell it bounds |T - t| above, r below, rounds r down to a multiple of 1/GRID, and uses a lower
bound of B there.  Requires mpmath.  Run: uv run --locked python check_mercator_range.py [processes]
"""
import sys
import time
from fractions import Fraction as Fr
from math import comb, nextafter, inf
from multiprocessing import Pool
from mpmath import iv, mpf, floor
from mpmath.libmp import from_float, mpf_ge, mpf_le
import iv_outward as ivo
import check_transition as ct

iv.dps = 20
S = Fr(113, 200)
CELLS, PANELS, GRID = 1024, 2048, 8192
DEGREES = (32, 40)
PI = iv.pi


def exact(q): q = Fr(q); return iv.mpf(q.numerator) / q.denominator
def artanh(z): return ivo.log((1 + z) / (1 - z)) / 2


def down(x):
    """a binary64 number not above the lower end of the interval x"""
    m = x._mpi_[0]; f = float(mpf(m))
    while not mpf_le(from_float(f), m): f = nextafter(f, -inf)
    return f


def up(x):
    """a binary64 number not below the upper end of the interval x"""
    m = x._mpi_[1]; f = float(mpf(m))
    while not mpf_ge(from_float(f), m): f = nextafter(f, inf)
    return f


def table():
    """lower bounds of B at r = k / GRID, as mpmath numbers"""
    ln2 = ivo.log(2); out = []
    polys = []
    for m in DEGREES:
        c = [Fr(comb(2 * m, m + n), comb(2 * m, m)) for n in range(1, m + 1)]
        polys.append(([exact(v) for v in c], exact(sum((n * v) ** 2 for n, v in enumerate(c, 1)))))
    for k in range(GRID + 1):
        r = exact(Fr(k, GRID)); best = mpf(0)
        if k: best = (ln2**2 / (r**-2 + r**-4 + r**-6 + r**-8)).a
        for c, denominator in polys:
            p = iv.mpf(0)
            for v in reversed(c): p = r * (p + v)
            excess = (p - exact(Fr(3, 2))).a
            if excess > 0: best = max(best, (iv.mpf(excess) ** 2 / denominator).a)
        out.append(best)
    assert all(out[k] <= out[k + 1] for k in range(GRID))               # the lower bounds are themselves nondecreasing
    return out


def setup():
    global TABLE, TRACK, SIV
    SIV = exact(S); TABLE = table()
    TRACK = [artanh(SIV * iv.sin(PI / 2 * (iv.mpf([2 * k, 2 * k + 2]) / PANELS - 1))) for k in range(PANELS)]     # T on each panel of U in [-pi/2, pi/2]


def cell(i):
    """lower bound of L_s(xi) on the cell [i, i + 1] / CELLS"""
    t = artanh(SIV * iv.mpf([i, i + 1]) / CELLS); total = iv.mpf(0)
    for T in TRACK:
        d = max((T - t).b, (t - T).b, mpf(0))                           # upper bound of |T - t| on the product cell
        r = ivo.exp(-iv.mpf(d)).a; k = int(floor(r * GRID))
        assert 0 <= k <= GRID and mpf(k) / GRID <= r
        total += TABLE[k]
    return down((total / PANELS / 8).a)


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    processes = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    import mpmath
    print(f"mpmath {mpmath.__version__}, {iv.dps} digits; s = {S}, {CELLS} cells of xi in [0, 1], {PANELS} panels of the phase, B tabulated at multiples of 1/{GRID}", flush=True)
    start = time.monotonic(); setup(); upper = up(ct.mercator(S, True))
    assert Fr(CELLS).denominator == 1 and iv.sin(exact(Fr(3440, 100)) * PI / 180).b < exact(S).a < iv.sin(exact(Fr(3441, 100)) * PI / 180).a
    with Pool(processes, initializer=setup) as pool: lows = pool.map(cell, range(CELLS), chunksize=16)
    gaps = [nextafter(low - upper, -inf) for low in lows]; worst = min(range(CELLS), key=lambda i: gaps[i])
    assert all(g > 0 for g in gaps)
    print(f"upper bound of V_{{113/200}}(A_M): {float(upper):.15f}")
    print(f"L_s(xi) - V_s(A_M) > 0 on all {CELLS} cells; smallest lower bound {float(gaps[worst]):.6e}, on cell {worst}; smallest lower bound of L_s {float(min(lows)):.9f}")
    print("sin 34.40 deg < 113/200 < sin 34.41 deg")
    print(f"{time.monotonic() - start:.0f} s")
    print("PASS")
