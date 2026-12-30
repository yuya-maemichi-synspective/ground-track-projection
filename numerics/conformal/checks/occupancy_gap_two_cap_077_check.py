"""Floating point: the finite sum F_40 of mercator-limit.md for two cone points in the band and one in each cap,
coded from the note with the cap points as coefficients in the closed unit disk. The two bounds at the points of
diagnostic_two_cap_077.py; F_40 against the larger of the two bounds at random points; second differences of F_40 in each
band phase and in s against the constants 120 and 1100; the smallest value of the larger bound at the inclination
50.2842 deg. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_two_cap_077_check.py.

    uv run --locked python conformal/occupancy_gap_two_cap_077_check.py > conformal/occupancy_gap_two_cap_077_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase
from numerics.conformal.checks.occupancy_gap_mode_consistency_check import coupled

def F40(s, vb, vc, lam_bc, wn, ws, N=40):
    """Var f_2 + sum_{n<=N} ||B_n + K_n(wn^n, ws^n)||^2 / (8 n^2) - V_s(A_M), band points at the phases vb, vc."""
    ts = np.arctanh(s * np.sin(np.array([vb, vc])) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = np.abs(T - ts[0]) / 4 + np.abs(T - ts[1]) / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2
    for n in range(1, N + 1):
        S = (np.exp(-n * np.abs(T - ts[0])) + np.exp(1j * n * lam_bc) * np.exp(-n * np.abs(T - ts[1]))
             + wn**n * np.exp(n * (T - beta)) + ws**n * np.exp(-n * (T + beta)))
        total += (w @ np.abs(S) ** 2) / (8 * n * n)
    return total - pt.mercator(s)

def larger(s, vb, vc, lam_bc):
    xb, xc = np.sin(vb), np.sin(vc); p, c = coupled(s, xb, xc, lam_bc)
    return max(p + c, sum(mp.joint(s, [xb, xc]))) - pt.mercator(s)

if __name__ == "__main__":
    rng = np.random.default_rng(20261208); sf = np.sin(np.radians(50.2842)); disk = lambda: np.sqrt(rng.uniform()) * np.exp(1j * rng.uniform(0, 2 * np.pi))
    print("1. both band points on the equator, 127.2 deg")
    for name, s in (("s = 0.77", 0.77), (f"s = {sf:.8f}", sf)):
        p, c = coupled(s, 0.0, 0.0, np.radians(127.2)); v_mercator = pt.mercator(s)
        print(f"   {name}: projection less V_s(A_M) {p - v_mercator:+.10f}, correction {c:.10f}, sum {p + c - v_mercator:+.10f}")
    print("2. F_40 less the larger of the two bounds, 200 random points with the cap coefficients in the unit disk")
    worst = 9.0
    for k in range(200):
        s = rng.uniform(0.72, 0.77); vb, vc = rng.uniform(-np.pi / 2, np.pi / 2, 2); lam_bc = rng.uniform(0, 2 * np.pi)
        wn, ws = (0, 0) if k % 10 == 0 else (disk(), disk()); worst = min(worst, F40(s, vb, vc, lam_bc, wn, ws) - larger(s, vb, vc, lam_bc))
    print(f"   smallest difference {worst:.6f}")
    print("3. second differences of F_40, step 1e-3, 300 random points")
    top = [-9.0, -9.0, -9.0]; h = 1e-3
    for k in range(300):
        s = rng.uniform(0.721, 0.769); vb, vc = rng.uniform(-np.pi / 2 + h, np.pi / 2 - h, 2); lam_bc = rng.uniform(0, 2 * np.pi); wn, ws = disk(), disk()
        if k % 3 == 0: vc = vb + rng.uniform(-2 * h, 2 * h) if abs(vb) < 1.5 else vc
        if k % 7 == 0: wn, ws = wn / abs(wn), ws / abs(ws)
        g = lambda ds=0, db=0, dc=0: F40(s + ds, vb + db, vc + dc, lam_bc, wn, ws); g0 = g()
        for i, d in enumerate((dict(db=h), dict(dc=h), dict(ds=h))):
            top[i] = max(top[i], (g(**d) + g(**{a: -b for a, b in d.items()}) - 2 * g0) / h**2)
    print(f"   largest in the phase of b {top[0]:.2f}, of c {top[1]:.2f} (constant 120); in s {top[2]:.2f} (constant 1100)")
    print(f"4. s = {sf:.8f}: smallest value of the larger bound, 30 descents")
    best = (9.0, None)
    for _ in range(30):
        r = minimize(lambda x: larger(sf, *np.clip(x[:2], -1.57, 1.57), x[2]), np.array([rng.uniform(-1.5, 1.5), rng.uniform(-1.5, 1.5), rng.uniform(0, np.pi)]), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=3000))
        if r.fun < best[0]: best = (r.fun, r.x)
    x = best[1]; print(f"   {best[0]:+.6f} at xi = ({np.sin(x[0]):+.3f}, {np.sin(x[1]):+.3f}), {np.degrees(x[2]) % 360:.1f} deg")
