"""Floating point: the bounds for two cone points in the band and one in each cap across the lower part of the
attainment gap, off the grid of occupancy_gap_survey.py. The projection bound L^P_s with 24 modes at one point off
that grid; then, by descent from random starts over the two band ordinates and the longitude difference, the smallest
value less the variance of Mercator of L^P_s alone and of the larger of L^P_s and L_{s,2}. No enclosure is computed.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_two_band_check.py.

    uv run --locked python conformal/occupancy_gap_two_band_check.py > conformal/occupancy_gap_two_band_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_pole_triangle_check as pt

def LP(s, xb, xc, lam_bc, modes=24):
    return pt.projection_bound(s, np.arctanh(s * xb), np.arctanh(s * xc), modes, lam_bc=lam_bc)[0]

if __name__ == "__main__":
    rng = np.random.default_rng(20261208)
    s = 0.65; print(f"1. s = 0.65, (xi_b, xi_c) = (0.975, -0.975), longitude difference 145 deg: L^P - V_s(A_M) = {LP(s, 0.975, -0.975, np.radians(145)) - pt.mercator(s):+.8f}")
    print("2. smallest value less V_s(A_M) over (xi_b, xi_c, longitude difference), 60 descents each")
    for s in (0.62, 0.635, 0.65, 0.66, 0.67, 0.68, 0.69, 0.70):
        v_mercator = pt.mercator(s); out = []
        for name, f in (("L^P", lambda x: LP(s, x[0], x[1], x[2])), ("max(L^P, L_(s,2))", lambda x: max(LP(s, x[0], x[1], x[2]), sum(mp.joint(s, [x[0], x[1]]))))):
            g = lambda x: f((np.clip(x[0], -0.999999, 0.999999), np.clip(x[1], -0.999999, 0.999999), x[2]))
            best = (9.0, None)
            for _ in range(60):
                x0 = np.array([rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0, np.pi)])
                r = minimize(g, x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=3000))
                if r.fun < best[0]: best = (r.fun, r.x)
            x = best[1]; out.append(f"{name} {best[0] - v_mercator:+.6f} at ({np.clip(x[0], -1, 1):+.3f}, {np.clip(x[1], -1, 1):+.3f}, {np.degrees(x[2]) % 360:.1f} deg)")
        print(f"   s = {s}: " + "; ".join(out), flush=True)
    print("3. the larger of the two bounds less V_s(A_M) beyond 0.70, 30 descents each")
    for s in (0.71, 0.72, 0.73):
        v_mercator = pt.mercator(s); best = (9.0, None)
        g = lambda x: max(LP(s, np.clip(x[0], -0.999999, 0.999999), np.clip(x[1], -0.999999, 0.999999), x[2]), sum(mp.joint(s, [np.clip(x[0], -0.999999, 0.999999), np.clip(x[1], -0.999999, 0.999999)])))
        for _ in range(30):
            r = minimize(g, np.array([rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0, np.pi)]), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=3000))
            if r.fun < best[0]: best = (r.fun, r.x)
        x = best[1]; print(f"   s = {s}: {best[0] - v_mercator:+.6f} at ({np.clip(x[0], -1, 1):+.3f}, {np.clip(x[1], -1, 1):+.3f}, {np.degrees(x[2]) % 360:.1f} deg)", flush=True)
    print("4. the two bounds less V_s(A_M) at three points")
    for s, x, lam_bc in ((0.65, 0.975, 145.0), (0.70, 0.947, 180.0), (0.70, 0.790, 180.0)):
        v_mercator = pt.mercator(s); print(f"   s = {s}, xi = ({x:+.3f}, {-x:+.3f}), {lam_bc:.0f} deg: L_(s,2) {sum(mp.joint(s, [x, -x])) - v_mercator:+.8f}  L^P {LP(s, x, -x, np.radians(lam_bc)) - v_mercator:+.8f}")
