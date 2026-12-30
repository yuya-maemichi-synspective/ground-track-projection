"""Floating point: how far the lower bounds of classification.md section 2 and mode-bounds.md sections 2 and 3 reach across the attainment
gap. For several s: the smallest value over the band points of L_{s,2}, L_{s,3}, L_{s,4} less the variance of Mercator;
for two band points with one cone point in each cap, the projection bound L^P_s with 6, 12 and 24 modes on a grid of
the two band ordinates, minimized over the longitude difference: its smallest value less Mercator, the part of the
grid where it does not exceed Mercator, the interval of the longitude difference where it does not at two equatorial
points, and its value at the band points of the minimizer of the equatorial-pair family against the minimum of that
family; last, the smallest L_{s,3} and L_{s,4} less Mercator on a finer set of s. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_survey.py.

    uv run --locked python conformal/occupancy_gap_survey.py > conformal/occupancy_gap_survey.log
"""
import numpy as np
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq
from numerics.conformal.checks import occupancy_pole_triangle_check as pt

if __name__ == "__main__":
    rng = np.random.default_rng(20261208); XI = np.linspace(-1, 1, 21); LAM_BC = np.linspace(0, np.pi, 721)
    for s in (0.65, 0.68, 0.70, 0.72, 0.74, 0.76, 0.77, 0.7788):
        v_mercator = pt.mercator(s); rho, c, v_pair_min = eq.minimum(s); the = np.arccos(c)
        print(f"\ns = {s}  V_s(A_M) = {v_mercator:.6f}  min_Ce V_s - V_s(A_M) = {v_pair_min - v_mercator:+.6f}  minimizer: theta = {np.degrees(the):.2f} deg, cap latitude {np.degrees(np.arcsin(np.tanh(-np.log(rho)))):.2f} deg", flush=True)
        for k in (2, 3, 4):
            v, arg = mp.smallest(s, k, rng); print(f"  L_(s,{k}) - V_s(A_M): smallest {v - v_mercator:+.6f} at xi = {np.round(arg, 3)}", flush=True)
        for modes in (6, 12, 24):
            best = (9, None); fail = []
            for i, xb in enumerate(XI):
                for xc in XI[: i + 1]:
                    if xb + xc < 0: continue                      # (b, c) -> (-c, -b) is the reflection in the equator
                    zonal, gram = pt.projection_terms(s, np.arctanh(s * xb * (1 - 1e-12)), np.arctanh(s * xc * (1 - 1e-12)), modes)
                    tot = sum(np.maximum(a + cc + 2 * d * np.cos(n * LAM_BC), 0) / n**2 for n, (a, cc, d) in enumerate(gram, 1)); j = tot.argmin()
                    v = zonal + tot[j] / 8 - v_mercator
                    if v < best[0]: best = (v, (round(xb, 2), round(xc, 2), round(np.degrees(LAM_BC[j]), 1)))
                    if v <= 0: fail.append((round(xb, 2), round(xc, 2)))
            zonal, gram = pt.projection_terms(s, 0.0, 0.0, modes)
            tot = zonal + sum(np.maximum(a + cc + 2 * d * np.cos(n * LAM_BC), 0) / n**2 for n, (a, cc, d) in enumerate(gram, 1)) / 8 - v_mercator
            bad = np.degrees(LAM_BC[tot <= 0]); at = np.interp(2 * the, LAM_BC, tot) + v_mercator
            print(f"  L^P, {modes:2d} modes: smallest - V_s(A_M) {best[0]:+.6f} at (xi_b, xi_c, lam_bc) = {best[1]}; grid points at or below V_s(A_M): {len(fail)}" + (f", |xi| up to {max(max(abs(a), abs(b)) for a, b in fail):.1f}" if fail else "")
                  + f"; two equatorial points: at or below V_s(A_M) for lam_bc in " + (f"[{bad.min():.2f}, {bad.max():.2f}] deg" if len(bad) else "no lam_bc") + f"; at the longitude difference 2 theta of the minimizer min_Ce V_s - L^P = {v_pair_min - at:.6f}", flush=True)
    print("\nsmallest L_(s,3) and L_(s,4) less V_s(A_M)")
    for s in (0.655, 0.66, 0.665, 0.67, 0.675, 0.68, 0.685, 0.69):
        v_mercator = pt.mercator(s); print(f"  s = {s}: " + "  ".join(f"{mp.smallest(s, k, rng)[0] - v_mercator:+.6f}" for k in (3, 4)), flush=True)
