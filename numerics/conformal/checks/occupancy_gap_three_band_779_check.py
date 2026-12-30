"""Floating point: the finite sum F_20 of mercator-limit.md, three cone points in the band and one in the northern
cap, for 0.77 <= s <= 0.779. The largest derivatives of T = artanh(s sin U) in the phase at s = 0.779; second
differences of F_20 in each band phase and in s against the constants 32 and 860; the smallest value of the projection
bound with 20 modes less V_s(A_M) at five values of s, the critical inclination s_e = 0.778818 among them. No enclosure is
computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_three_band_779_check.py.

    uv run --locked python conformal/checks/occupancy_gap_three_band_779_check.py > conformal/checks/occupancy_gap_three_band_779_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import bound
from numerics.conformal.checks.occupancy_gap_three_band_077_check import F20

if __name__ == "__main__":
    rng = np.random.default_rng(20261210); disk = lambda: np.sqrt(rng.uniform()) * np.exp(1j * rng.uniform(0, 2 * np.pi))
    print("1. derivatives of T in the phase at s = 0.779, 20001 phases")
    s = 0.779; U = np.linspace(-np.pi / 2, np.pi / 2, 20001); x = s * np.sin(U)
    d1 = s * np.cos(U) / (1 - x * x); d2 = x * (2 * s * s - 1 - x * x) / (1 - x * x) ** 2
    print(f"   largest |dT/dU| {np.abs(d1).max():.4f} (bound 0.7975); largest |d2T/dU2| {np.abs(d2).max():.4f} (bound 3.06)")
    print("2. second differences of F_20, step 1e-3, 300 random points with 0.771 <= s <= 0.778")
    top = [-9.0, -9.0]; h = 1e-3
    for k in range(300):
        s = rng.uniform(0.771, 0.778); U = rng.uniform(-np.pi / 2 + h, np.pi / 2 - h, 3); th, ps = rng.uniform(0, 2 * np.pi, 2); z = disk()
        if k % 3 == 0 and abs(U[0]) < 1.5: U[1] = U[0] + rng.uniform(-2 * h, 2 * h)
        if k % 7 == 0: z = z / abs(z)
        g0 = F20(s, U, th, ps, z)
        for j in range(3):
            e = np.zeros(3); e[j] = h; top[0] = max(top[0], (F20(s, U + e, th, ps, z) + F20(s, U - e, th, ps, z) - 2 * g0) / h**2)
        top[1] = max(top[1], (F20(s + h, U, th, ps, z) + F20(s - h, U, th, ps, z) - 2 * g0) / h**2)
    print(f"   largest in a band phase {top[0]:.2f} (constant 32); in s {top[1]:.2f} (constant 860)")
    print("3. smallest value of the projection bound with 20 modes less V_s(A_M), 30 descents each; the margin of the enclosure is 2^-12 = 0.000244")
    for s in (0.77, 0.775, 0.778, 0.778818, 0.779):
        v_mercator = pt.mercator(s); best = (9.0, None)
        for _ in range(30):
            r = minimize(lambda x: bound(s, np.clip(x[:3], -0.999999, 0.999999), x[3], x[4], 20), np.r_[rng.uniform(-1, 1, 3), rng.uniform(0, 2 * np.pi, 2)], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=6000))
            if r.fun < best[0]: best = (r.fun, r.x)
        x = best[1]; print(f"   s = {s}: {best[0] - v_mercator:+.6f} at xi {np.round(np.clip(x[:3], -1, 1), 3)}, longitudes {np.round(np.degrees(x[3:]) % 360, 1)}", flush=True)
