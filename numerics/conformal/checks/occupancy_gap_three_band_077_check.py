"""Floating point: the finite sum F_20 of mercator-limit.md for three cone points in the band and one in the northern
cap, coded from the note with the cap point as a coefficient in the closed unit disk. The projection bound at the
points of diagnostic_three_band_077.py; F_20 against the projection bound at random points; second differences of F_20 in
each band phase and in s against the constants 80 and 1200; the smallest value of the projection bound with 20 modes
at s = 0.77 and at the inclination 50.2842 deg. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_three_band_077_check.py.

    uv run --locked python conformal/occupancy_gap_three_band_077_check.py > conformal/occupancy_gap_three_band_077_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase, bound

def F20(s, U, theta, psi, z, N=20):
    """Var f_3 + sum_{n<=N} ||S_n||^2 / (8 n^2) - V_s(A_M), band points at the phases U, cap coefficient z."""
    ts = np.arctanh(s * np.sin(np.asarray(U)) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = sum(np.abs(T - t) for t in ts) / 4 - T / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2
    for n in range(1, N + 1):
        S = sum(np.exp(1j * n * a) * np.exp(-n * np.abs(T - t)) for a, t in zip((0.0, theta, psi), ts)) + z**n * np.exp(n * (T - beta))
        total += (w @ np.abs(S) ** 2) / (8 * n * n)
    return total - pt.mercator(s)

if __name__ == "__main__":
    rng = np.random.default_rng(20261208); sf = np.sin(np.radians(50.2842)); disk = lambda: np.sqrt(rng.uniform()) * np.exp(1j * rng.uniform(0, 2 * np.pi))
    third = 2 * np.pi / 3; xi = [-0.335] * 3
    print("1. xi = (-0.335, -0.335, -0.335), longitudes 0, 120, 240 deg: projection bound less V_s(A_M)")
    for name, s in (("s = 0.77", 0.77), (f"s = {sf:.8f}", sf)):
        v_mercator = pt.mercator(s)
        print(f"   {name}: 5 modes {bound(s, xi, third, 2 * third, 5) - v_mercator:+.10f}, 20 modes {bound(s, xi, third, 2 * third, 20) - v_mercator:+.10f}, F_20 with the cap point at the pole {F20(s, np.arcsin(xi), third, 2 * third, 0):+.10f}")
    print("2. F_20 less the projection bound with 20 modes, 200 random points with the cap coefficient in the unit disk")
    worst = 9.0
    for k in range(200):
        s = rng.uniform(0.72, 0.77); U = rng.uniform(-np.pi / 2, np.pi / 2, 3); th, ps = rng.uniform(0, 2 * np.pi, 2); z = 0 if k % 10 == 0 else disk()
        worst = min(worst, F20(s, U, th, ps, z) - (bound(s, np.sin(U), th, ps, 20) - pt.mercator(s)))
    print(f"   smallest difference {worst:.2e}")
    print("3. second differences of F_20, step 1e-3, 300 random points")
    top = [-9.0, -9.0]; h = 1e-3
    for k in range(300):
        s = rng.uniform(0.721, 0.769); U = rng.uniform(-np.pi / 2 + h, np.pi / 2 - h, 3); th, ps = rng.uniform(0, 2 * np.pi, 2); z = disk()
        if k % 3 == 0 and abs(U[0]) < 1.5: U[1] = U[0] + rng.uniform(-2 * h, 2 * h)
        if k % 7 == 0: z = z / abs(z)
        g0 = F20(s, U, th, ps, z)
        for j in range(3):
            e = np.zeros(3); e[j] = h; top[0] = max(top[0], (F20(s, U + e, th, ps, z) + F20(s, U - e, th, ps, z) - 2 * g0) / h**2)
        top[1] = max(top[1], (F20(s + h, U, th, ps, z) + F20(s - h, U, th, ps, z) - 2 * g0) / h**2)
    print(f"   largest in a band phase {top[0]:.2f} (constant 80); in s {top[1]:.2f} (constant 1200)")
    print("4. smallest value of the projection bound with 20 modes less V_s(A_M), 30 descents each")
    for name, s in (("s = 0.77", 0.77), (f"s = {sf:.8f}", sf)):
        v_mercator = pt.mercator(s); best = (9.0, None)
        for _ in range(30):
            r = minimize(lambda x: bound(s, np.clip(x[:3], -0.999999, 0.999999), x[3], x[4], 20), np.r_[rng.uniform(-1, 1, 3), rng.uniform(0, 2 * np.pi, 2)], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=6000))
            if r.fun < best[0]: best = (r.fun, r.x)
        x = best[1]; print(f"   {name}: {best[0] - v_mercator:+.6f} at xi {np.round(np.clip(x[:3], -1, 1), 3)}, longitudes {np.round(np.degrees(x[3:]) % 360, 1)}", flush=True)
