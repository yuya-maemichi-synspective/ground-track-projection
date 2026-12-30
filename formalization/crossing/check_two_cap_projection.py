"""Checker for the range 31/50 <= s <= 13/20 in which Mercator is the only minimizer (mercator-limit.md
section 2), written separately from check_gap_projection.py.

A minimizer other than Mercator has at most one cone point in each cap, hence k = 2, 3 or 4 cone points in the closed
band, tanh t_j = s xi_j with |xi_j| <= 1.  On an adaptive subdivision of the sorted xi in [-1, 1]^k, for every interval
of s of length 1/1000, the zonal variance plus a lower bound of the azimuthal part exceeds V_s(A_M) at the upper end of the
interval.  For k = 3 and 4 the azimuthal bound is that of check_multi_point.py.  For k = 2 it is the larger of that
bound and the two-cap projection bound

    (1/8) min_{0 <= lam_bc <= pi} sum_{n = 1}^{6} max(a_{b,n} + a_{c,n} + 2 d_n cos(n lam_bc), 0) / n^2,

where a_{j,n} = E g_{j,n}^2, d_n = E g_{b,n} g_{c,n}, and g_{j,n} is exp(-n |T - t_j|) minus its orthogonal projection
on cosh(nT) and sinh(nT).  With v_j = exp(-n |T - t_j|) - alpha_j cosh(nT) - nu_j sinh(nT) for any real alpha_j, nu_j,

    E g_i g_j = E v_i v_j - E(v_i C) E(v_j C) / E C^2 - E(v_i S) E(v_j S) / E S^2,     C = cosh(nT), S = sinh(nT).

Arithmetic: binary64 with explicit margins, as in check_multi_point.py.  Every quantity is a pair of arrays (lower,
upper); every elementary result and every product is widened by PAD (1 + |x|) and every mean by SUMPAD.  The phase is
cut into PANELS equal panels, on each of which T, the ordinates t_j and all functions of them are enclosed over the
interval of s and the box of xi.  The angle is cut into CELLS equal cells, with cos(n lam_bc) enclosed on each by its
value at the midpoint and the bound n / 2 times the length of the cell on its variation.  alpha_j and nu_j are the
projection coefficients of the midpoints.  Requires numpy and mpmath.  Run: uv run --locked python check_two_cap_projection.py
"""
import time
from fractions import Fraction as Fr
from math import pi
import numpy as np
import check_mercator_range as cmr
import check_transition as ct
import check_multi_point as cmp

PAD, SUMPAD = cmp.PAD, cmp.SUMPAD
lo, hi = cmp.lo, cmp.hi
S_RANGE = (Fr(31, 50), Fr(13, 20)); STEP = Fr(1, 1000)
PANELS, CELLS, MODES = 2048, 512, 6


def mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return lo(np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3]))), hi(np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3])))


def sq(a):
    low = np.where((a[0] <= 0) & (a[1] >= 0), 0.0, np.minimum(a[0] ** 2, a[1] ** 2))
    return np.maximum(lo(low), 0.0), hi(np.maximum(a[0] ** 2, a[1] ** 2))


def sub(a, b): return lo(a[0] - b[1]), hi(a[1] - b[0])


def mean(a): return a[0].mean(axis=-1) - SUMPAD, a[1].mean(axis=-1) + SUMPAD


def over(a, c):
    """a / c for an interval c with positive lower end"""
    assert np.all(c[0] > 0)
    return lo(np.minimum(a[0] / c[0], a[0] / c[1])), hi(np.maximum(a[1] / c[0], a[1] / c[1]))


def projection_bound(boxes, s_lo, s_hi, panels):
    """lower bound of the sum over the modes, minimized over the angle; boxes has shape (boxes, 2, 2)"""
    x_lo, x_hi = panels
    T_lo, T_hi = cmp.ordinate_bounds(s_lo, s_hi, x_lo, x_hi)
    A_lo = np.where((T_lo <= 0) & (T_hi >= 0), 0.0, np.minimum(np.abs(T_lo), np.abs(T_hi))); A_hi = np.maximum(np.abs(T_lo), np.abs(T_hi))
    distance = []
    for j in range(2):
        t_lo, t_hi = cmp.ordinate_bounds(s_lo, s_hi, boxes[:, j, 0:1], boxes[:, j, 1:2])
        distance.append((np.maximum(0.0, np.maximum(T_lo[None, :] - t_hi, t_lo - T_hi[None, :])), np.maximum(T_hi[None, :] - t_lo, t_hi - T_lo[None, :])))
    lam_bc = (np.arange(CELLS) + 0.5) * pi / CELLS; total = np.zeros((len(boxes), CELLS))
    for n in range(1, MODES + 1):
        C = np.maximum(lo(np.cosh(n * A_lo)), 1.0)[None, :], hi(np.cosh(n * A_hi))[None, :]
        S = lo(np.sinh(n * T_lo))[None, :], hi(np.sinh(n * T_hi))[None, :]
        C2 = mean(sq(C)); S2 = mean(sq(S)); Cm = 0.5 * (C[0] + C[1]); Sm = 0.5 * (S[0] + S[1])
        v = []; vc = []; vs = []; a = []
        for d_lo, d_hi in distance:
            phi = lo(np.exp(-n * hi(d_hi))), np.minimum(hi(np.exp(-n * lo(d_lo))), 1.0); pm = 0.5 * (phi[0] + phi[1])
            alpha = (pm * Cm).mean(axis=1, keepdims=True) / (Cm * Cm).mean(); nu = (pm * Sm).mean(axis=1, keepdims=True) / (Sm * Sm).mean()
            vj = sub(sub(phi, mul((alpha, alpha), C)), mul((nu, nu), S))
            v.append(vj); vc.append(mean(mul(vj, C))); vs.append(mean(mul(vj, S)))
            a.append(sub(sub(mean(sq(vj)), over(sq(vc[-1]), C2)), over(sq(vs[-1]), S2)))
        d = sub(sub(mean(mul(v[0], v[1])), over(mul(vc[0], vc[1]), C2)), over(mul(vs[0], vs[1]), S2))
        q = np.maximum(a[0][0], 0.0) + np.maximum(a[1][0], 0.0)
        c_lo = np.maximum(np.cos(n * lam_bc) - n * pi / (2 * CELLS) - PAD, -1.0)[None, :]; c_hi = np.minimum(np.cos(n * lam_bc) + n * pi / (2 * CELLS) + PAD, 1.0)[None, :]
        cross = np.minimum(np.minimum(d[0][:, None] * c_lo, d[0][:, None] * c_hi), np.minimum(d[1][:, None] * c_lo, d[1][:, None] * c_hi))
        total += np.maximum(lo(q[:, None] + 2 * lo(cross)), 0.0) / (n * n)
    return lo(total).min(axis=1) - SUMPAD


def bounds(boxes, k, s_lo, s_hi, panels, single, pair, upper):
    """(lower bound of the variance minus V_{s_hi}(A_M), number of boxes on which the projection bound was evaluated)"""
    gap = cmp.bounds_b(boxes, k, s_lo, s_hi, panels, single, pair, upper)
    if k != 2 or np.all(gap > 0): return gap, 0
    need = np.flatnonzero(gap <= 0)
    zonal, _ = cmp.zonal_and_indices(boxes[need], 2, s_lo, s_hi, panels)
    gap[need] = np.maximum(gap[need], zonal + projection_bound(boxes[need], s_lo, s_hi, panels) / 8 - SUMPAD - upper)
    return gap, len(need)


def run(single, pair):
    panels = cmp.phase_panels(PANELS); rows = []; s_lo = S_RANGE[0]
    while s_lo < S_RANGE[1]:
        s_hi = min(s_lo + STEP, S_RANGE[1]); upper = cmr.up(ct.mercator(s_hi, True))
        fl, fh = np.nextafter(float(s_lo), 0.0), np.nextafter(float(s_hi), 1.0)
        for k in (2, 3, 4):
            pending = [tuple((-1.0, 1.0) for _ in range(k))]; leaves = used = 0; worst = 1.0; depth = 0
            while pending:
                following = []
                for start in range(0, len(pending), 128):
                    chunk = pending[start:start + 128]; gap, count = bounds(np.array(chunk), k, fl, fh, panels, single, pair, upper); used += count
                    for box, g in zip(chunk, gap):
                        if g > 0: leaves += 1; worst = min(worst, float(g)); continue
                        j = max(range(k), key=lambda j: box[j][1] - box[j][0]); mid = (box[j][0] + box[j][1]) / 2
                        assert box[j][0] < mid < box[j][1]
                        for half in ((box[j][0], mid), (mid, box[j][1])):
                            child = box[:j] + (half,) + box[j + 1:]
                            if cmp.feasible(child, k): following.append(child)
                pending = following; depth += 1
                assert depth <= 40 and len(pending) <= 400000, ("unresolved", s_lo, s_hi, k)
            rows.append((k, leaves, used, worst))
            print(f"  s in [{s_lo}, {s_hi}], k = {k}: {leaves} boxes, projection bound evaluated on {used}, smallest lower bound {worst:.6e}", flush=True)
        s_lo = s_hi
    return rows


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import mpmath
    start = time.monotonic()
    print(f"numpy {np.__version__}, mpmath {mpmath.__version__}; {PANELS} panels of the phase, {CELLS} cells of the angle, modes 1 to {MODES}", flush=True)
    single = np.array([cmr.down(cmr.iv.mpf(v)) for v in cmr.table()]); pair = cmp.pair_table()
    assert np.all(np.diff(single) >= 0) and np.all(np.diff(pair) >= 0)
    rows = run(single, pair)
    for k in (2, 3, 4):
        sel = [r for r in rows if r[0] == k]
        print(f"k = {k}: {sum(r[1] for r in sel)} boxes, projection bound evaluated on {sum(r[2] for r in sel)}, smallest lower bound {min(r[3] for r in sel):.6e}")
    lo_deg = float(mpmath.degrees(mpmath.asin(mpmath.mpf(13) / 20)))
    print(f"13/20 = sin {lo_deg:.4f} deg; {round(time.monotonic() - start)} s"); print("PASS")
