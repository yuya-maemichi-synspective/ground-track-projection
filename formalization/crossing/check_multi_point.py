"""Checker for the range 0 < s <= 61/100 in which Mercator is the only minimizer (mercator-limit.md section 2),
written separately from two_point_bound_check.py and joint_variance_check.py.

A minimizer other than Mercator has at most one cone point in each cap, hence k >= 2 cone points in the closed band,
tanh t_j = s xi_j with |xi_j| <= 1.  With r_j = exp(-|T - t_j|) and r_(1) >= r_(2) the two largest of the k radii at the
ordinate T, the azimuthal part of the variance is at least E max(B(r_(1)), B_pair(r_(2))) / 8, where B is the bound
through one cone point and

    B_pair(r) = max_{m = 32, 40} min_{0 <= delta <= pi} max(N_m(r, delta), 0)^2 / D_m(delta),
    N_m = 2 sum_n c_n r^n (1 + cos n delta) - 2,   D_m = 2 sum_n n^2 c_n^2 (1 + cos n delta),   c_n = binom(2m, m+n) / binom(2m, m).

Part A, s = 59/100: the azimuthal bound for two points of the band exceeds V_s(A_M) on the cells of (xi_b, xi_c) meeting
0 <= xi_b <= 1, |xi_c| <= xi_b.  Part B, 59/100 <= s <= 61/100: the zonal variance of
f = sum_j |T - t_j| / 4 + (n_S - n_N) T / 4 - ln cosh T plus the azimuthal bound at the upper end of each interval of s
exceeds V_s(A_M) there, on an adaptive subdivision of the sorted xi in [-1, 1]^k, for (n_N, k, n_S) = (1, 2, 1), (1, 3, 0), (0, 4, 0).

Arithmetic: binary64 with explicit margins.  Every elementary result (ordinates, logarithms, radii) is widened by
PAD (1 + |x|), far above the rounding error of NumPy's functions, and every accumulated bound by SUMPAD.  The minimum
over delta uses the values at the midpoints of ANGLES equal cells and the bounds |dN/d delta| <= 2 sum n c_n r^n,
|dD/d delta| <= 2 sum n^3 c_n^2.  B comes from the mpmath interval table of check_mercator_range.py and V_s(A_M) from
check_transition.py.  Requires numpy and mpmath.  Run: uv run --locked python check_multi_point.py
"""
import time
from fractions import Fraction as Fr
from math import comb, pi
import numpy as np
import check_mercator_range as cmr
import check_transition as ct

PAD, SUMPAD = 1e-13, 1e-12
GRID = cmr.GRID                       # radii are rounded down to multiples of 1 / GRID
ANGLES = 4096
DEGREES = (32, 40)
S_A = Fr(59, 100)
CELLS_A, PANELS_A = 256, 1024
S_B = (Fr(59, 100), Fr(61, 100)); INTERVALS_B, PANELS_B = 8, 512


def lo(x): return x - PAD * (1 + np.abs(x))
def hi(x): return x + PAD * (1 + np.abs(x))


def weighted_sum(a, b):
    """sum over the last index k of a[..., k] * b[..., k]: elementwise products, added in the order of k"""
    total = a[..., 0] * b[..., 0]
    for k in range(1, a.shape[-1]): total = total + a[..., k] * b[..., k]
    return total


def pair_table():
    """lower bounds of B_pair at r = k / GRID, nondecreasing in k"""
    r = np.arange(GRID + 1) / GRID
    delta = (np.arange(ANGLES) + 0.5) * pi / ANGLES; half = pi / (2 * ANGLES)
    best = np.zeros(GRID + 1)
    for m in DEGREES:
        c = np.array([comb(2 * m, m + n) / comb(2 * m, m) for n in range(1, m + 1)]); n = np.arange(1, m + 1)
        w = 1 + np.cos(np.outer(delta, n))                                 # (angles, n)
        den = hi(2 * weighted_sum(w, (n * c) ** 2) + 2 * np.sum(n**3 * c**2) * half)    # upper bound of D_m on each cell of delta
        assert np.all(den > 0)
        for start in range(0, GRID + 1, 512):
            powers = r[start:start + 512, None] ** n                       # (radii, n)
            num = lo(2 * weighted_sum((powers * c)[:, None, :], w[None, :, :]) - 2 - 2 * weighted_sum(powers, n * c)[:, None] * half)
            value = lo(np.min(np.maximum(num, 0) ** 2 / den, axis=1))
            best[start:start + 512] = np.maximum(best[start:start + 512], value)
    return np.maximum.accumulate(np.maximum(best, 0))      # B_pair is nondecreasing, so earlier lower bounds stay valid


def ordinate_bounds(s_lo, s_hi, x_lo, x_hi):
    """bounds of artanh(s x) for s in [s_lo, s_hi], x in [x_lo, x_hi], elementwise"""
    low = np.where(x_lo >= 0, s_lo * x_lo, s_hi * x_lo); high = np.where(x_hi >= 0, s_hi * x_hi, s_lo * x_hi)
    return lo(np.arctanh(lo(low))), hi(np.arctanh(hi(high)))


def phase_panels(panels):
    edges = np.sin(-pi / 2 + pi * np.arange(panels + 1) / panels); edges[0], edges[-1] = -1.0, 1.0
    return np.maximum(lo(edges[:-1]), -1.0), np.minimum(hi(edges[1:]), 1.0)     # bounds of sin U on each panel


def radius_index(T_lo, T_hi, t_lo, t_hi):
    """index of a multiple of 1 / GRID not above exp(-|T - t|) on the product cell"""
    distance = np.maximum(T_hi - t_lo, t_hi - T_lo)
    index = np.floor(lo(np.exp(-hi(distance))) * GRID).astype(int)
    assert np.all((0 <= index) & (index <= GRID))
    return index


def part_a(single, pair, upper):
    s = float(S_A); x_lo, x_hi = phase_panels(PANELS_A)
    T_lo, T_hi = ordinate_bounds(s, s, x_lo, x_hi)
    cells = np.arange(CELLS_A)
    t_lo, t_hi = ordinate_bounds(s, s, 2 * cells / CELLS_A - 1, 2 * (cells + 1) / CELLS_A - 1)
    index = radius_index(T_lo[None, :], T_hi[None, :], t_lo[:, None], t_hi[:, None])      # (cells, panels)
    count = 0; worst = (1.0, None)
    for i in range(CELLS_A // 2, CELLS_A):                 # cells of xi_b meeting [0, 1]
        js = np.arange(CELLS_A - 1 - i, i + 1)             # cells of xi_c meeting [-xi_b, xi_b]
        p, q = index[i][None, :], index[js]
        bound = np.maximum(single[np.maximum(p, q)], pair[np.minimum(p, q)])
        gap = bound.mean(axis=1) / 8 - SUMPAD - upper
        assert np.all(gap > 0), (i, gap.min())
        k = int(np.argmin(gap)); count += len(js)
        if gap[k] < worst[0]: worst = (float(gap[k]), (i, int(js[k])))
    assert count == (CELLS_A // 2) * (CELLS_A // 2 + 1)
    return count, worst


def zonal_and_indices(boxes, k, s_lo, s_hi, panels):
    """lower bound of the zonal variance over s in [s_lo, s_hi] and radius indices at s_hi; boxes has shape (boxes, k, 2)"""
    x_lo, x_hi = panels
    T_lo, T_hi = ordinate_bounds(s_lo, s_hi, x_lo, x_hi)                                   # (panels,)
    square_lo = np.where((x_lo <= 0) & (x_hi >= 0), 0.0, np.minimum(x_lo**2, x_hi**2)) * s_lo**2
    square_hi = np.maximum(x_lo**2, x_hi**2) * s_hi**2
    f_lo = lo(0.5 * np.log(lo(1 - hi(square_hi))))[None, :]                                # -ln cosh T = ln(1 - X^2) / 2
    f_hi = hi(0.5 * np.log(hi(1 - lo(square_lo))))[None, :]
    if k == 3: f_lo, f_hi = f_lo - T_hi[None, :] / 4, f_hi - T_lo[None, :] / 4
    A_lo, A_hi = ordinate_bounds(s_hi, s_hi, x_lo, x_hi)                                   # ordinates at the upper end of s
    indices = []
    for j in range(k):
        xi_lo, xi_hi = boxes[:, j, 0:1], boxes[:, j, 1:2]
        t_lo, t_hi = ordinate_bounds(s_lo, s_hi, xi_lo, xi_hi)                             # (boxes, 1)
        d_lo = np.maximum(0.0, np.maximum(T_lo[None, :] - t_hi, t_lo - T_hi[None, :]))
        d_hi = np.maximum(T_hi[None, :] - t_lo, t_hi - T_lo[None, :])
        f_lo, f_hi = f_lo + d_lo / 4, f_hi + d_hi / 4
        a_lo, a_hi = ordinate_bounds(s_hi, s_hi, xi_lo, xi_hi)
        indices.append(radius_index(A_lo[None, :], A_hi[None, :], a_lo, a_hi))
    f_lo, f_hi = lo(f_lo), hi(f_hi)
    center = (0.5 * (f_lo + f_hi)).mean(axis=1, keepdims=True)
    g_lo, g_hi = lo(f_lo - center), hi(f_hi - center)
    square = np.where((g_lo <= 0) & (g_hi >= 0), 0.0, np.minimum(g_lo**2, g_hi**2))        # lower bound of (f - c)^2
    mean_bound = np.maximum(np.abs(g_lo.mean(axis=1)), np.abs(g_hi.mean(axis=1))) + SUMPAD
    zonal = np.maximum(square.mean(axis=1) - SUMPAD - hi(mean_bound**2), 0.0)
    return zonal, np.stack(indices)


def bounds_b(boxes, k, s_lo, s_hi, panels, single, pair, upper):
    """lower bound of zonal variance + azimuthal bound - V_{s_hi}(A_M) on each box; boxes has shape (boxes, k, 2)"""
    zonal, indices = zonal_and_indices(boxes, k, s_lo, s_hi, panels)
    order = np.sort(indices, axis=0)
    azimuthal = np.maximum(single[order[-1]], pair[order[-2]]).mean(axis=1) / 8 - SUMPAD
    return zonal + azimuthal - SUMPAD - upper


def feasible(box, k):
    """whether the box can meet xi_1 <= ... <= xi_k, and xi_1 + xi_k >= 0 for even k"""
    if any(box[j][0] > box[j + 1][1] for j in range(k - 1)): return False
    return k % 2 == 1 or box[0][1] + box[-1][1] >= 0


def part_b(single, pair):
    rows = []; panels = phase_panels(PANELS_B)
    for i in range(INTERVALS_B):
        s_lo = S_B[0] + (S_B[1] - S_B[0]) * i / INTERVALS_B; s_hi = S_B[0] + (S_B[1] - S_B[0]) * (i + 1) / INTERVALS_B
        upper = cmr.up(ct.mercator(s_hi, True))
        fl, fh = np.nextafter(float(s_lo), 0.0), np.nextafter(float(s_hi), 1.0)
        for k in (2, 3, 4):
            pending = [tuple((-1.0, 1.0) for _ in range(k))]; leaves = 0; worst = 1.0; depth = 0
            while pending:
                following = []
                for start in range(0, len(pending), 256):
                    chunk = pending[start:start + 256]
                    gap = bounds_b(np.array(chunk), k, fl, fh, panels, single, pair, upper)
                    for box, g in zip(chunk, gap):
                        if g > 0: leaves += 1; worst = min(worst, float(g)); continue
                        j = max(range(k), key=lambda j: box[j][1] - box[j][0]); mid = (box[j][0] + box[j][1]) / 2
                        assert box[j][0] < mid < box[j][1]
                        for half in ((box[j][0], mid), (mid, box[j][1])):
                            child = box[:j] + (half,) + box[j + 1:]
                            if feasible(child, k): following.append(child)
                pending = following; depth += 1
                assert depth <= 40 and len(pending) <= 400000, ("unresolved", s_lo, s_hi, k)
            rows.append((s_lo, s_hi, k, leaves, worst))
            print(f"  s in [{s_lo}, {s_hi}], k = {k}: {leaves} boxes, smallest lower bound {worst:.6e}", flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import mpmath
    start = time.monotonic()
    print(f"numpy {np.__version__}, mpmath {mpmath.__version__}; radii at multiples of 1/{GRID}, {ANGLES} cells of the angle, degrees {DEGREES}", flush=True)
    single = np.array([cmr.down(cmr.iv.mpf(v)) for v in cmr.table()]); pair = pair_table()
    assert np.all(np.diff(single) >= 0) and np.all(np.diff(pair) >= 0)
    print(f"B_pair at r = 0.7, 0.8, 0.9, 1: {pair[int(0.7 * GRID)]:.6f}, {pair[int(0.8 * GRID)]:.6f}, {pair[int(0.9 * GRID)]:.6f}, {pair[GRID]:.6f}; smallest r with B_pair > 0: {np.argmax(pair > 0) / GRID:.4f}")
    upper = cmr.up(ct.mercator(S_A, True))
    count, worst = part_a(single, pair, upper)
    print(f"part A, s = {S_A}: upper bound of V_s(A_M) {upper:.15f}; azimuthal bound - V_s(A_M) > 0 on all {count} cells of (xi_b, xi_c), {PANELS_A} panels; smallest lower bound {worst[0]:.6e}, on cell {worst[1]}")
    print(f"part B, {INTERVALS_B} intervals of s in [{S_B[0]}, {S_B[1]}], {PANELS_B} panels:")
    rows = part_b(single, pair)
    print(f"part B: {sum(r[3] for r in rows)} boxes, smallest lower bound {min(r[4] for r in rows):.6e}")
    assert cmr.iv.sin(cmr.exact(Fr(3758, 100)) * cmr.PI / 180).b < cmr.exact(S_B[1]).a < cmr.iv.sin(cmr.exact(Fr(3759, 100)) * cmr.PI / 180).a
    print("sin 37.58 deg < 61/100 < sin 37.59 deg")
    print(f"{time.monotonic() - start:.0f} s")
    print("PASS")
