"""Floating point: the lower bound of mode-bounds.md for three cone points in the closed band and one in a cap,
coded from the note. For random configurations, the bound with N modes against the variance from the general
evaluation; then the smallest value of the bound less the variance of Mercator over the three band ordinates and the
two longitude differences, by descent from random starts, for N = 5 and N = 20 and several s. No enclosure is computed.

    uv run --locked python occupancy_gap_three_band_check.py > occupancy_gap_three_band_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_pole_triangle_check as pt

X, W = np.polynomial.legendre.leggauss(48)
def phase(s, ts):
    cuts = sorted({-np.pi / 2, np.pi / 2} | {float(np.arcsin(np.clip(np.tanh(t) / s, -1, 1))) for t in ts})
    u = np.concatenate([(a + b) / 2 + (b - a) / 2 * X for a, b in zip(cuts[:-1], cuts[1:]) if b > a])
    w = np.concatenate([(b - a) / 2 * W for a, b in zip(cuts[:-1], cuts[1:]) if b > a]) / np.pi
    return np.arctanh(s * np.sin(u)), w
def bound(s, xi, theta, psi, N):
    ts = np.arctanh(s * np.clip(np.asarray(xi), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = -np.log(np.cosh(T)) - T / 4 + sum(np.abs(T - t) for t in ts) / 4
    total = w @ f**2 - (w @ f) ** 2; lam = (0.0, theta, psi)
    for n in range(1, N + 1):
        E = np.exp(n * (T - beta)); h = sum(np.exp(-n * np.abs(T - t)) * np.exp(1j * n * l) for t, l in zip(ts, lam))
        b = (w @ (h * E)) / (w @ E**2); total += (w @ np.abs(h - b * E) ** 2) / (8 * n * n)
    return total

if __name__ == "__main__":
    rng = np.random.default_rng(20261208)
    print("1. bound with 5 and 20 modes against the variance, 12 random configurations with the fourth point in the northern cap")
    worst = 9.0
    for _ in range(12):
        s = rng.uniform(0.65, 0.78); xi = rng.uniform(-1, 1, 3); th, ps, lc = rng.uniform(0, 2 * np.pi, 3)
        latc = rng.uniform(np.degrees(np.arcsin(s)) + 0.5, 90.0)
        v = oc.variance(s, [(s * xi[0], 0.0), (s * xi[1], th), (s * xi[2], ps), (np.sin(np.radians(latc)), lc)])
        b5, b20 = bound(s, xi, th, ps, 5), bound(s, xi, th, ps, 20); worst = min(worst, v - b20)
        print(f"   s {s:.3f} cap latitude {latc:5.1f}: variance {v:.6f}  bound 5 modes {b5:.6f}  20 modes {b20:.6f}")
    print(f"   smallest variance less bound: {worst:.6f}")
    print("2. smallest bound less Mercator, 40 descents for each entry; theorem: at least 73325 / 2^28 = 0.000273 for 5 modes on [0.65, 0.70]")
    for s in (0.65, 0.675, 0.70, 0.72, 0.74, 0.76, 0.7788):
        v_mercator = pt.mercator(s); out = []
        for N in (5, 20):
            best = (9.0, None)
            for _ in range(40):
                x0 = np.concatenate([rng.uniform(-1, 1, 3), rng.uniform(0, 2 * np.pi, 2)])
                r = minimize(lambda x: bound(s, np.clip(x[:3], -1, 1), x[3], x[4], N), x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=4000))
                if r.fun < best[0]: best = (r.fun, r.x)
            x = best[1]; out.append(f"{N} modes {best[0] - v_mercator:+.6f} at xi {np.round(np.sort(np.clip(x[:3], -1, 1)), 3)}, longitudes {np.round(np.degrees(x[3:]) % 360, 1)}")
        print(f"   s = {s}: " + "; ".join(out), flush=True)
