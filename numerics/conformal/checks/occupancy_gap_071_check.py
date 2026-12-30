"""Floating point: at s = 0.71, the bounds of mode-bounds.md sections 4 to 6 less the variance of Mercator at one
configuration of each class, with the functions of the notes. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_071_check.py.

    uv run --locked python conformal/occupancy_gap_071_check.py > conformal/occupancy_gap_071_check.log
"""
import numpy as np
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks import occupancy_gap_three_band_check as three
from numerics.conformal.checks import occupancy_gap_four_band_check as four
from numerics.conformal.checks.occupancy_gap_two_band_check import LP

if __name__ == "__main__":
    s = 0.71; v_mercator = pt.mercator(s); r = np.radians
    print(f"s = {s}, V_s(A_M) = {v_mercator:.10f}")
    print(f"two band points at xi = +-0.798, 180 deg: L^P 24 modes {LP(s, 0.798, -0.798, np.pi) - v_mercator:+.10f}, L_(s,2) {sum(mp.joint(s, [0.798, -0.798])) - v_mercator:+.10f}")
    print(f"three band points at xi = -0.325, 120 deg apart: 5 modes {three.bound(s, [-0.325] * 3, r(120), r(240), 5) - v_mercator:+.10f}")
    print(f"four band points at xi = +-0.27, pairs antipodal, staggered by 90 deg: 4 modes {four.bound(s, [0.27, -0.27, 0.27, -0.27], r([0, 90, 180, 270]), 4) - v_mercator:+.10f}")
