"""Checker for the range 61/100 <= s <= 31/50 in which Mercator is the only minimizer (mercator-limit.md
section 2), written separately from check_shared_longitudes.py.

For kappa = 3, 4 cone points in the closed band it uses the bound of check_multi_point.py.  For kappa = 2 it uses that
bound first and, on boxes of width at most WIDTH where it fails, the bound with one longitude difference lam_bc for all
ordinates T of the track:

    azimuthal part >= min_{lam_bc} E B*(T, lam_bc) / 8 >= min_cells E inf_{lam_bc in cell} B*(T, lam_bc) / 8,
    B* = max(B(r_b), B(r_c), T_32(r_b, r_c, lam_bc), T_40(r_b, r_c, lam_bc)),
    T_m = max(S_m(r_b, lam_bc) + S_m(r_c, lam_bc) - 2, 0)^2 / D_m(lam_bc),
    S_m(r, lam_bc) = sum_n c_n r^n (1 + cos n lam_bc),   D_m = 2 sum_n n^2 c_n^2 (1 + cos n lam_bc).

The sum over the panels of the phase is formed for each cell of lam_bc before the minimum over the cells is taken.
S_m is tabulated at r = k / RADII and the midpoints of ANGLES cells of lam_bc, less sum_n n c_n r^n times the half width
of a cell; D_m likewise with 2 sum_n n^3 c_n^2 added.  Radii are rounded down to the grid.  Arithmetic: binary64 with the
margins PAD and SUMPAD of check_multi_point.py; B and V_s(A_M) come from mpmath interval arithmetic as there.
Requires numpy and mpmath.  Run: uv run --locked python check_shared_angle.py
"""
import time
from fractions import Fraction as Fr
from math import comb, pi
import numpy as np
import check_mercator_range as cmr
import check_transition as ct
import check_multi_point as cm

S_C = (Fr(61, 100), Fr(31, 50)); INTERVALS, PANELS = 4, 512
RADII, ANGLES, WIDTH = 2048, 1024, 1 / 8
STEP = cm.GRID // RADII


def angle_tables():
    """for each degree: lower bounds of S_m at (r = k / RADII, cell of lam_bc), upper bounds of D_m on the cells"""
    r = np.arange(RADII + 1) / RADII
    lam_bc = (np.arange(ANGLES) + 0.5) * pi / ANGLES; half = pi / (2 * ANGLES)
    out = []
    for m in cm.DEGREES:
        c = np.array([comb(2 * m, m + n) / comb(2 * m, m) for n in range(1, m + 1)]); n = np.arange(1, m + 1)
        w = 1 + np.cos(np.outer(lam_bc, n))
        den = cm.hi(2 * cm.weighted_sum(w, (n * c) ** 2) + 2 * np.sum(n**3 * c**2) * half)
        assert np.all(den > 0)
        powers = r[:, None] ** n
        low = cm.lo(cm.weighted_sum((powers * c)[:, None, :], w[None, :, :]) - cm.weighted_sum(powers, n * c)[:, None] * half)
        out.append((np.maximum(low, 0.0), den))
    return out


def shared(box, s_lo, s_hi, panels, single, tables, upper):
    """lower bound of zonal variance + azimuthal bound with one lam_bc - V_{s_hi}(A_M) on one box of (xi_b, xi_c)"""
    zonal, indices = cm.zonal_and_indices(np.array([box]), 2, s_lo, s_hi, panels)
    a, c = indices[0, 0] // STEP, indices[1, 0] // STEP                                    # (panels,), on the grid of RADII
    best = np.repeat(single[np.maximum(a, c) * STEP][:, None], ANGLES, axis=1)             # (panels, angles)
    for low, den in tables:
        excess = np.maximum(cm.lo(low[a] + low[c] - 2), 0.0)
        best = np.maximum(best, cm.lo(excess**2 / den[None, :]))
    azimuthal = float(np.min(best.mean(axis=0))) / 8 - cm.SUMPAD
    return float(zonal[0]) + azimuthal - cm.SUMPAD - upper


def run(single, pair, tables):
    rows = []; panels = cm.phase_panels(PANELS)
    for i in range(INTERVALS):
        s_lo = S_C[0] + (S_C[1] - S_C[0]) * i / INTERVALS; s_hi = S_C[0] + (S_C[1] - S_C[0]) * (i + 1) / INTERVALS
        upper = cmr.up(ct.mercator(s_hi, True))
        fl, fh = np.nextafter(float(s_lo), 0.0), np.nextafter(float(s_hi), 1.0)
        for k in (2, 3, 4):
            pending = [tuple((-1.0, 1.0) for _ in range(k))]; leaves = used = 0; worst = 1.0; depth = 0
            while pending:
                following = []
                for start in range(0, len(pending), 256):
                    chunk = pending[start:start + 256]
                    gap = cm.bounds_b(np.array(chunk), k, fl, fh, panels, single, pair, upper)
                    for box, g in zip(chunk, gap):
                        g = float(g)
                        if g <= 0 and k == 2 and max(b[1] - b[0] for b in box) <= WIDTH:
                            g = max(g, shared(box, fl, fh, panels, single, tables, upper)); used += 1
                        if g > 0: leaves += 1; worst = min(worst, g); continue
                        j = max(range(k), key=lambda j: box[j][1] - box[j][0]); mid = (box[j][0] + box[j][1]) / 2
                        assert box[j][0] < mid < box[j][1]
                        for half in ((box[j][0], mid), (mid, box[j][1])):
                            child = box[:j] + (half,) + box[j + 1:]
                            if cm.feasible(child, k): following.append(child)
                pending = following; depth += 1
                assert depth <= 40 and len(pending) <= 400000, ("unresolved", s_lo, s_hi, k)
            rows.append((k, leaves, worst, used))
            print(f"  s in [{s_lo}, {s_hi}], kappa = {k}: {leaves} boxes, {used} evaluations with one lam_bc, smallest lower bound {worst:.6e}", flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable Python assertions")
    import mpmath
    start = time.monotonic()
    print(f"numpy {np.__version__}, mpmath {mpmath.__version__}; {INTERVALS} intervals of s in [{S_C[0]}, {S_C[1]}], {PANELS} panels; one lam_bc: radii at multiples of 1/{RADII}, {ANGLES} cells of lam_bc, boxes of width <= {WIDTH}", flush=True)
    single = np.array([cmr.down(cmr.iv.mpf(v)) for v in cmr.table()]); pair = cm.pair_table(); tables = angle_tables()
    assert np.all(np.diff(single) >= 0) and np.all(np.diff(pair) >= 0)
    rows = run(single, pair, tables)
    for k in (2, 3, 4):
        sel = [r for r in rows if r[0] == k]
        print(f"kappa = {k}: {sum(r[1] for r in sel)} boxes, smallest lower bound {min(r[2] for r in sel):.6e}")
    print(f"all: {sum(r[1] for r in rows)} boxes, {sum(r[3] for r in rows)} evaluations with one lam_bc, smallest lower bound {min(r[2] for r in rows):.6e}")
    assert cmr.iv.sin(cmr.exact(Fr(3831, 100)) * cmr.PI / 180).b < cmr.exact(S_C[1]).a < cmr.iv.sin(cmr.exact(Fr(3832, 100)) * cmr.PI / 180).a
    print("sin 38.31 deg < 31/50 < sin 38.32 deg")
    print(f"{time.monotonic() - start:.0f} s")
    print("PASS")
