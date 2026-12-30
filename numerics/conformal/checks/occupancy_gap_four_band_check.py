"""Floating point: the lower bound for four cone points in the closed band, the variance truncated to N modes in
longitude, coded from the note. For random configurations, the bound with 4 modes against the variance from the
general evaluation; then the smallest value of the bound less the variance of Mercator over the four band ordinates
and the three longitude differences, by descent from random starts, for N = 4 and N = 12 and several s. No enclosure
is computed.

    uv run --locked python occupancy_gap_four_band_check.py > occupancy_gap_four_band_check.log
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
def bound(s, xi, lam, N):
    ts = np.arctanh(s * np.clip(np.asarray(xi), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts)
    f = -np.log(np.cosh(T)) + sum(np.abs(T - t) for t in ts) / 4
    total = w @ f**2 - (w @ f) ** 2
    for n in range(1, N + 1):
        h = sum(np.exp(-n * np.abs(T - t)) * np.exp(1j * n * l) for t, l in zip(ts, lam)); total += (w @ np.abs(h) ** 2) / (8 * n * n)
    return total

if __name__ == "__main__":
    rng = np.random.default_rng(20261208)
    print("1. bound with 4 modes against the variance, 10 random configurations with four points in the band")
    worst = 9.0
    for _ in range(10):
        s = rng.uniform(0.65, 0.78); xi = rng.uniform(-0.98, 0.98, 4); lam = np.concatenate([[0.0], rng.uniform(0, 2 * np.pi, 3)])
        v = oc.variance(s, [(s * x, l) for x, l in zip(xi, lam)]); b4 = bound(s, xi, lam, 4); worst = min(worst, v - b4)
        print(f"   s {s:.3f}: variance {v:.6f}  bound 4 modes {b4:.6f}")
    print(f"   smallest variance less bound: {worst:.6f}")
    print("2. smallest bound less Mercator, 60 descents for each entry; theorem: at least 1048598 / 2^28 = 0.003906 for 4 modes on [0.65, 0.70]")
    for s in (0.65, 0.675, 0.70, 0.74, 0.7788):
        v_mercator = pt.mercator(s); out = []
        for N in (4, 12):
            best = (9.0, None)
            for _ in range(60):
                x0 = np.concatenate([rng.uniform(-1, 1, 4), rng.uniform(0, 2 * np.pi, 3)])
                r = minimize(lambda x: bound(s, np.clip(x[:4], -1, 1), np.concatenate([[0.0], x[4:]]), N), x0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-12, maxfev=6000))
                if r.fun < best[0]: best = (r.fun, r.x)
            x = best[1]; o = np.argsort(np.clip(x[:4], -1, 1)); lam = np.degrees(np.concatenate([[0.0], x[4:]]))[o]
            out.append(f"{N} modes {best[0] - v_mercator:+.6f} at xi {np.round(np.clip(x[:4], -1, 1)[o], 3)}, longitudes {np.round((lam - lam[0]) % 360, 1)}")
        print(f"   s = {s}: " + "; ".join(out), flush=True)
