"""Floating point: the bound of mode-bounds.md for two cone points in the band and one in each cap that couples
the cap coefficients of the first two modes, coded from the note. The bound and its parts at the point of
diagnostic_two_cap_consistency_072.py; a test of the bound against the variance at random configurations; then the smallest value less the
variance of Mercator of the larger of this bound and L_{s,2}, over the two band ordinates and the longitude
difference, by descent from random starts, for several s. No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_mode_consistency_check.py.

    uv run --locked python conformal/occupancy_gap_mode_consistency_check.py > conformal/occupancy_gap_mode_consistency_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase

def coupled(s, xb, xc, lam_bc, N=24):
    """Return (projection bound with N modes, correction from modes 1 and 2), with h = artanh s."""
    ts = np.arctanh(s * np.clip(np.array([xb, xc]), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = np.abs(T - ts[0]) / 4 + np.abs(T - ts[1]) / 4 - np.log(np.cosh(T))
    total = w @ f**2 - (w @ f) ** 2; a = {}; gam = {}
    for n in range(1, N + 1):
        L = np.stack([np.exp(n * (T - beta)), np.exp(-n * (T + beta))], axis=1)
        B = np.exp(-n * np.abs(T - ts[0])) + np.exp(1j * n * lam_bc) * np.exp(-n * np.abs(T - ts[1]))
        G = (L * w[:, None]).T @ L; coef = np.linalg.solve(G, (L * w[:, None]).T @ B)
        total += (w @ np.abs(B - L @ coef) ** 2) / (8 * n * n)
        if n <= 2: a[n] = -coef; gam[n] = np.linalg.eigvalsh(G)[0] / (8 * n * n)
    corr = sum(abs(a[1][k] ** 2 - a[2][k]) ** 2 / ((1 + abs(a[1][k])) ** 2 / gam[1] + 1 / gam[2]) for k in range(2))
    return total, corr

if __name__ == "__main__":
    rng = np.random.default_rng(20261208)
    s = 0.72; v_mercator = pt.mercator(s); p, c = coupled(s, 0.807, -0.807, np.pi)
    print(f"1. s = 0.72, xi = (0.807, -0.807), 180 deg: projection less V_s(A_M) {p - v_mercator:+.10f}, correction {c:.10f}, sum less V_s(A_M) {p + c - v_mercator:+.10f}, L_(s,2) less V_s(A_M) {sum(mp.joint(s, [0.807, -0.807])) - v_mercator:+.10f}")
    print("2. the variance less the corrected bound, 12 random configurations with a cone point in each cap")
    worst = 9.0
    for _ in range(12):
        s = rng.uniform(0.66, 0.78); xb, xc = rng.uniform(-1, 1, 2); lam_bc, ln, ls = rng.uniform(0, 2 * np.pi, 3); lo = np.degrees(np.arcsin(s)) + 0.3
        latn, lats = rng.uniform(lo, 90), -rng.uniform(lo, 90)
        v = oc.variance(s, [(s * xb, 0.0), (s * xc, lam_bc), (np.sin(np.radians(latn)), ln), (np.sin(np.radians(lats)), ls)]); p, c = coupled(s, xb, xc, lam_bc); worst = min(worst, v - p - c)
        print(f"   s {s:.3f} caps {latn:5.1f} {lats:6.1f}: variance {v:.6f}  projection {p:.6f}  correction {c:.6f}")
    print(f"   smallest variance less corrected bound: {worst:.6f}")
    print("3. smallest value less V_s(A_M) of the larger of the corrected bound and L_(s,2), 40 descents each")
    for s in (0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.7788):
        v_mercator = pt.mercator(s); best = (9.0, None)
        def g(x):
            xb, xc = np.clip(x[:2], -0.999999, 0.999999); p, c = coupled(s, xb, xc, x[2]); return max(p + c, sum(mp.joint(s, [xb, xc])))
        for _ in range(40):
            r = minimize(g, np.array([rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0, np.pi)]), method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=3000))
            if r.fun < best[0]: best = (r.fun, r.x)
        x = best[1]; p, c = coupled(s, *np.clip(x[:2], -0.999999, 0.999999), x[2])
        print(f"   s = {s}: {best[0] - v_mercator:+.6f} at ({np.clip(x[0], -1, 1):+.3f}, {np.clip(x[1], -1, 1):+.3f}, {np.degrees(x[2]) % 360:.1f} deg); there projection {p - v_mercator:+.6f}, correction {c:.6f}", flush=True)
