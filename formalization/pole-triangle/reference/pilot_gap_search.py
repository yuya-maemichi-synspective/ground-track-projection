"""Pilot of the global search for p2 configurations of small variance.

    uv run --locked python pilot_gap_search.py              # both parts below; about 8 minutes
    uv run --locked python pilot_gap_search.py 0.7 200      # descents at one inclination, 200 starts

1. Descents of the variance of four cone points from random starts, at six inclinations of the attainment gap and two
   above it. Coordinates of a descent: the four latitudes, bounded by 1.55 rad (88.81 degrees), and three longitudes,
   the first being 0. For each distinct end value the output gives one end point, with longitudes relative to the
   southernmost point, the smallest angular separation of two cone points, and the number of descents with that value
   to 2e-6.
2. The configurations with one cone point at a pole and three on a parallel, 120 degrees apart: the minimum over the
   latitude of the parallel against Mercator, the minimum of the equatorial-pair family and the minimum of the two-ring
   family; the inclinations at which they are equal; the eigenvalues of the Hessian in two Cartesian coordinates of the
   pole point and the ordinates and longitudes of the three others, by central differences of step 0.002.

Needs NumPy and SciPy. The variance is evaluated by a 96-point Gauss-Legendre rule on each piece of the phase between
the ordinates of the cone points inside the band, graded at both ends of a piece. A pole is represented by the
ordinate 25, and Mercator by two cone points at each of the ordinates 20 and -20.
"""
import sys
import numpy as np
from scipy.optimize import minimize, minimize_scalar, brentq
from scipy.special import spence, roots_legendre

PI = np.pi
GX, GW = roots_legendre(96)
PHI = lambda v: (v - v**3 + 0.6 * v**5 - v**7 / 7) * 35 / 16
DPHI = lambda v: (1 - v * v) ** 3 * 35 / 16
li2 = lambda z: spence(1.0 - np.asarray(z, dtype=complex))


def variance(s, t, lam):
    """the variance of ln k for cone points of weight 1/2 at Mercator ordinates t and longitudes lam"""
    t = np.asarray(t, float); lam = np.asarray(lam, float)
    cuts = sorted({-PI / 2, PI / 2} | {float(np.arcsin(np.tanh(tj) / s)) for tj in t if abs(np.tanh(tj)) < s})
    U = []; W = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        U.append((a + b) / 2 + (b - a) / 2 * PHI(GX)); W.append((b - a) / 2 * DPHI(GX) * GW / PI)
    U = np.concatenate(U); w = np.concatenate(W); T = np.arctanh(s * np.sin(U))
    d = np.abs(T[None, :] - t[:, None])
    f = d.sum(axis=0) / 4 - np.log(np.cosh(T))
    az = sum(li2(np.exp(-2 * d[j])).real for j in range(4)) / 8
    for j in range(4):
        for l in range(j + 1, 4):
            az = az + li2(np.exp(-d[j] - d[l] + 1j * (lam[j] - lam[l]))).real / 4
    return w @ (f * f) - (w @ f) ** 2 + w @ az


def mercator(s): return variance(s, [20, 20, -20, -20], [0, 1, 2, 3])


def family(s):
    """the minimum of the equatorial-pair family: cone points (0, +-theta) and ordinates +-t_c on the meridian pi, outside the band"""
    f = lambda x: variance(s, [0, 0, -np.log(x[0]), np.log(x[0])], [x[1], -x[1], PI, PI]); top = (1 - s) / np.sqrt(1 - s * s)
    return min(minimize(f, [r0 * top, th], method="L-BFGS-B", bounds=[(1e-9, top), (0.0, PI)], options=dict(ftol=1e-15, gtol=1e-10)).fun for r0, th in ((0.5, 1.0), (0.05, 1.4), (0.9, 0.8)))


def triangle(s):
    """one cone point at the south pole and three at the ordinate t, 120 degrees apart: minimum over t"""
    r = minimize_scalar(lambda t: variance(s, [-25, t, t, t], [0, 0, 2 * PI / 3, 4 * PI / 3]), bounds=(0.01, 1.2), method="bounded", options=dict(xatol=1e-11))
    return r.fun, r.x


def two_ring(s):
    """two rings of two cone points at the ordinates +-t: the minimum with separated rings, for s >= 0.78"""
    return minimize_scalar(lambda t: variance(s, [t, t, -t, -t], [0, PI, PI / 2, 3 * PI / 2]), bounds=(0.05, 1.5), method="bounded", options=dict(xatol=1e-11)).fun


def triangle_hessian(s):
    v, t = triangle(s); q0 = np.array([0, 0, t, t, t, 0, 2 * PI / 3, 4 * PI / 3]); h = 2e-3; E = np.eye(8) * h; H = np.zeros((8, 8))
    def full(q):
        e = max(np.hypot(q[0], q[1]), 1e-12)
        return variance(s, [np.log(np.tan(e / 2)), q[2], q[3], q[4]], [np.arctan2(q[1], q[0]), q[5], q[6], q[7]])
    f0 = full(q0)
    for i in range(8):
        H[i, i] = (full(q0 + E[i]) - 2 * f0 + full(q0 - E[i])) / h**2
        for j in range(i):
            H[i, j] = H[j, i] = (full(q0 + E[i] + E[j]) - full(q0 + E[i] - E[j]) - full(q0 - E[i] + E[j]) + full(q0 - E[i] - E[j])) / (4 * h * h)
    return np.linalg.eigvalsh(H)


def V(s, z):
    return variance(s, np.arctanh(np.sin(z[:4])), np.r_[0.0, z[4:]])


def run(s, n):
    rng = np.random.default_rng(int(round(s * 1e4)))
    v_mercator = mercator(s); v_pair_min = family(s)
    print(f"s = {s}: band edge {np.degrees(np.arcsin(s)):.2f} deg, Mercator {v_mercator:.8f}, minimum of the equatorial-pair family {v_pair_min:.8f}", flush=True)
    B = [(-1.55, 1.55)] * 4 + [(-7, 7)] * 3; found = []
    for _ in range(n):
        z0 = np.r_[np.arcsin(rng.uniform(-1, 1, 4)), rng.uniform(0, 2 * PI, 3)]
        r = minimize(lambda z: V(s, z), z0, method="L-BFGS-B", bounds=B, options=dict(maxiter=400, ftol=1e-13, gtol=1e-8))
        o = np.argsort(r.x[:4]); lat = r.x[:4][o]; lon = np.r_[0.0, r.x[4:]][o]
        xyz = np.c_[np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
        sep = min(np.degrees(np.arccos(np.clip(xyz[i] @ xyz[j], -1, 1))) for i in range(4) for j in range(i))
        found.append((r.fun, np.degrees(lat), np.degrees(lon - lon[0]) % 360, sep, r.nit))
    found.sort(key=lambda a: a[0]); vals = np.array([f[0] for f in found])
    print(f"   {n} descents; smallest value minus Mercator {vals[0] - v_mercator:+.2e}; end points below Mercator: {(vals < v_mercator - 1e-9).sum()}")
    seen = []
    for f in found:
        if all(abs(f[0] - g[0]) > 2e-6 for g in seen): seen.append(f)
    for v, lat, lon, sep, nit in seen[:6]:
        print(f"   end value {v:.8f} ({v - v_mercator:+.2e} to Mercator, {v - v_pair_min:+.2e} to the family), latitudes {np.round(lat, 2)}, longitudes {np.round(lon, 2)}, "
              f"smallest separation {sep:.2f} deg, {nit} iterations, {(np.abs(vals - v) < 2e-6).sum()} descents", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 3: run(float(sys.argv[1]), int(sys.argv[2]))
    else:
        print("1. descents from random starts")
        for s in (0.64, 0.67, 0.70, 0.73, 0.76, 0.775, 0.85, 0.92): run(s, 40)
        print("2. one cone point at a pole and three on a parallel")
        lat = lambda t: np.degrees(np.arcsin(np.tanh(t)))
        for s in (0.64, 0.70, 0.76, 0.78, 0.80, 0.85, 0.90, 0.95, 0.98):
            v, t = triangle(s); ring = f"{two_ring(s):.6f}" if s >= 0.78 else "-"
            print(f"   s = {s}: value {v:.6f} with the parallel at {lat(t):.2f} deg; Mercator {mercator(s):.6f}, equatorial-pair family {family(s):.6f}, two-ring family {ring}; "
                  f"eigenvalues {np.round(triangle_hessian(s), 5)}", flush=True)
        for name, g, lo, hi in (("Mercator", mercator, 0.78, 0.79), ("the minimum of the equatorial-pair family", family, 0.80, 0.81), ("the minimum of the two-ring family", two_ring, 0.96, 0.99)):
            x = brentq(lambda s: triangle(s)[0] - g(s), lo, hi, xtol=1e-9); v, t = triangle(x)
            print(f"   equal to {name} at s = {x:.6f}, {np.degrees(np.arcsin(x)):.2f} deg, value {v:.6f}, parallel at {lat(t):.2f} deg", flush=True)
