"""Floating point: across the attainment gap, the minima of the equatorial-pair family and of the pole-triangle
family against the variance of Mercator. No enclosure is computed.

    uv run --locked python occupancy_gap_margin_check.py > occupancy_gap_margin_check.log
"""
import numpy as np
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq
from numerics.conformal.checks import occupancy_pole_triangle_check as pt

if __name__ == "__main__":
    print("s  inclination  V_s(A_M)  min_Ce V_s - V_s(A_M)  inf_Ctri V_s - V_s(A_M)")
    for s in (0.65, 0.70, 0.74, 0.76, 0.77, 0.778, 0.7788):
        m = pt.mercator(s)
        print(f"{s:.4f}  {np.degrees(np.arcsin(s)):.2f}  {m:.6f}  {eq.minimum(s)[2] - m:.6f}  {pt.minimum(s)[0] - m:.6f}")
