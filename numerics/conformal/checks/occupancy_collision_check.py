"""Numerical checks behind closure.md and classification.md: configurations of four cone points of weight 1/2 with coincidences
allowed, under the occupancy measure of s = sin(iota).

A cone point is (y, lam), y = sin(latitude), y = +-1 a pole.  The variance is evaluated in the Fourier form
    V_s(A) = Var[sum_j b_j ln C_j] + 2 E[ sum_{j,l} b_j b_l Re Li2(u_j conj(u_l)) ],   b_j = 1/4,
by Gauss-Legendre quadrature in the phase on pieces split at the latitudes of the cone points, with the nodes of each
piece graded towards its two ends by the substitution x -> x^3 (10 - 15 x + 6 x^2), which absorbs the logarithmic and
square-root behaviour there.

1. The evaluation against occupancy_kernel.sigma; the configuration (N, N, S, S) against the Mercator variance.
2. Exterior configurations: V_s(A) against V_s(A_M) + (b_S - b_N)^2 Var T + azimuthal part; random samples.
3. Splitting a double point in longitude: on a parallel inside the band and at the turning latitude, against the
   leading terms -h theta^2 ln(1/theta) and -(4 pi c / 3) theta^(3/2) of K(theta) - K(0).
4. Splitting a double point outside the band: the change of V_s(A) against (eps^2 / 4) Re(v^2 H(w)); the first variation.
5. The power-sum inequality on random samples.
6. s <= 3/10: configurations with a point in the closed band against the Mercator variance.
7. Two cone points in one cap outside the band: V_s(A) against V_s(A_M) / 2, random samples.
8. The member of phase 3/5 of the two-ring family against V_s(A_M) / 2 for 9/10 <= s <= 1.
9. The polar orbit: moving a cone point from the pole to a large ordinate, against -(16 b b_N / pi) t exp(-t).
10. Exploration: the best configuration with a double point at the north pole (three positions), against Mercator and
    against the minimum of the two-ring family.
11. Two cone points north of the band and one in the closed band: the lower bound B of the projection argument against
    the variance, random samples; the signs of D_n and L_n; B against the upper bound U of the minimum.
12. The bound of the azimuthal part by one cone point in the closed band: the trigonometric test inequality on random
    samples, L_s(xi) against V_s(A_M) at s = 113/200, and the largest s at which min L_s still exceeds V_s(A_M).
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_collision_check.py.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.special import spence, roots_legendre
from numerics.conformal.checks import occupancy_kernel as ok
from numerics.conformal.checks import occupancy_tworing as tw
from numerics.conformal.checks import occupancy_tworing_phase as ph

PI = np.pi
_X, _W = roots_legendre(160); _X = (_X + 1) / 2; _W = _W / 2
GX, GW = _X**3 * (10 - 15 * _X + 6 * _X * _X), _W * 30 * _X * _X * (1 - _X) ** 2          # graded nodes and weights on [0, 1]
li2 = lambda z: spence(1.0 - np.asarray(z, dtype=complex))


def nodes(s, ys):
    """1 - X, 1 + X at phases in [-pi/2, pi/2] and weights of total mass 1, X = s sin u; the pieces are split where X
    crosses a cone-point latitude, and 1 -+ X is formed from the distance to the end of the interval, as in occupancy_kernel"""
    cuts = sorted({-PI / 2, PI / 2, 0.0} | {float(np.arcsin(y / s)) for y in ys if abs(y) < s}); omx, opx, w = [], [], []
    for a, b in zip(cuts, cuts[1:]):
        u = a + (b - a) * GX; lo, hi = 1 - s * np.sin(u), 1 + s * np.sin(u)
        if b == PI / 2: lo = (1 - s) + 2 * s * np.sin((b - a) * GX[::-1] / 2) ** 2                 # 1 - g(x) = g(1 - x) and the nodes are symmetric
        if a == -PI / 2: hi = (1 - s) + 2 * s * np.sin((b - a) * GX / 2) ** 2
        omx.append(lo); opx.append(hi); w.append((b - a) * GW)
    return np.concatenate(omx), np.concatenate(opx), np.concatenate(w) / PI


def fields(s, pts, grid):
    """ln C_j and u_j on the grid; rows are cone points"""
    omx, opx, _ = grid; lnC, U = [], []
    for y, lam in pts:
        omy, opy = 1 - y, 1 + y; above = omx <= omy                                              # X >= y
        C = np.where(above, opx * omy, opy * omx); num = np.where(above, omx * opy, omy * opx)
        lnC.append(np.log(C)); U.append(np.sqrt(num / C) * np.exp(1j * lam))
    return np.array(lnC), np.array(U)


def parts(s, pts):
    """(zonal variance, azimuthal part) of the configuration"""
    grid = nodes(s, [p[0] for p in pts]); w = grid[2]; lnC, U = fields(s, pts, grid); b = 1 / len(pts)
    f = b * lnC.sum(axis=0); zonal = w @ (f * f) - (w @ f) ** 2
    az = 2 * b * b * sum((w @ li2(U[j] * np.conj(U[l])).real) for j in range(len(pts)) for l in range(len(pts)))
    return zonal, az


def variance(s, pts): return sum(parts(s, pts))
def mercator(s): return tw.mercator_variance(s)[1]
def y_of(t): return np.tanh(t)
def unit(y, lam): c = np.sqrt(max(0.0, 1 - y * y)); return np.array([c * np.cos(lam), c * np.sin(lam), y])


if __name__ == "__main__":
    rng = np.random.default_rng(20261205)
    N, S = (1.0, 0.0), (-1.0, 0.0)

    print("1. the evaluation against the kernel quadrature; (N, N, S, S) against the Mercator variance")
    worst = 0.0
    for s in (0.3, 0.6, 0.9, 1.0):
        pts = [(0.2 * s, 0.3), (-0.5 * s, 1.9), ((1 + s) / 2 if s < 1 else 0.95, 3.0), (1.0, 0.0)]
        ref = ok.sigma([unit(*p) for p in pts], [0.5] * 4, inc_deg=np.degrees(np.arcsin(s))) ** 2
        worst = max(worst, abs(variance(s, pts) - ref))
        print(f"   s = {s}: V_s(N, N, S, S) - V_s(A_M) = {variance(s, [N, N, S, S]) - mercator(s):+.1e}")
    print(f"   largest |V_s(A) - kernel quadrature| on four mixed configurations: {worst:.1e}")

    print("\n2. all cone points outside the band: V_s(A) - [V_s(A_M) + (b_S - b_N)^2 Var T + azimuthal part], and V_s(A) - V_s(A_M)")
    worst, least = 0.0, np.inf
    for s in (0.3, 0.6, 0.9):
        g = nodes(s, []); T = np.log(g[1] / g[0]) / 2; varT = g[2] @ (T * T)
        for _ in range(200):
            pts = [(np.sign(rng.uniform(-1, 1)) * rng.uniform(s + 1e-3, 1.0) if rng.random() > 0.2 else rng.choice([-1.0, 1.0]), rng.uniform(0, 2 * PI)) for _ in range(4)]
            z, az = parts(s, pts); bn = sum(0.25 for p in pts if p[0] > 0)
            worst = max(worst, abs(z - (mercator(s) + (1 - 2 * bn) ** 2 * varT))); least = min(least, z + az - mercator(s))
    print(f"   600 samples at s = 0.3, 0.6, 0.9: largest |zonal - V_s(A_M) - (b_S - b_N)^2 Var T| = {worst:.1e}; smallest V_s(A) - V_s(A_M) = {least:+.2e}")

    print("\n3. K(theta) - K(0) for two cone points on one parallel, over its leading term")
    from numerics.conformal.checks import occupancy_pair as op
    for inc, lat, name in ((60.0, 20.0, "inside the band"), (60.0, 60.0, "at the turning latitude"), (30.0, 30.0, "at the turning latitude")):
        s = np.sin(np.radians(inc)); row = []
        for th in (1e-1, 1e-2, 1e-3, 1e-4):
            d = op.expect(lambda R: float(op.phi(R, th, 0) - op.phi(R, 0.0, 0)), lat, lat, inc)
            lead = -op.density(lat, inc) * th * th * np.log(1 / th) if lat < inc else -4 * PI / 3 * np.sqrt(1 - s * s) / (PI * np.sqrt(2 * s)) * th**1.5
            row.append(f"{d / lead:.4f}" + (f" ({(d - lead) / th**2:+.3f})" if lat < inc else ""))
        print(f"   iota = {inc}, latitude {lat} ({name}): ratio at theta = 1e-1 ... 1e-4" + (" (and the remainder over theta^2)" if lat < inc else "") + ": " + ", ".join(row))

    print("\n4. a double point outside the band at w = exp(-t + i lam): change of V_s(A) under w -> w +- eps v against (eps^2 / 4) Re(v^2 H(w))")
    s = 0.6; beta = np.arctanh(s); wd = np.exp(-(beta + 0.4)) * np.exp(0.7j); rest = [(0.3, 2.1), (-0.45, 4.0)]
    def point(w): return (np.tanh(-np.log(abs(w))), float(np.angle(w)))
    g = nodes(s, [p[0] for p in rest]); w8 = g[2]; T = np.log(g[1] / g[0]) / 2; _, U = fields(s, [point(wd), point(wd)] + rest, g)
    z = np.exp(T)[None, :] * wd * np.conj(U); psi = z / (1 - z) + np.log(1 - z); H = (w8 @ psi.sum(axis=0)) / wd**2
    first = (w8 @ (-np.log(1 - z)).sum(axis=0)) / wd
    e0 = variance(s, [point(wd), point(wd)] + rest)
    for ang in (0.0, PI / 4, PI / 2, -np.angle(H) / 2 + PI / 2):
        v = np.exp(1j * ang); eps = 2e-3; e1 = variance(s, [point(wd + eps * v), point(wd - eps * v)] + rest)
        print(f"   v = exp({ang:+.4f} i): change / eps^2 = {(e1 - e0) / eps**2:+.6f}, Re(v^2 H) / 4 = {(v * v * H).real / 4:+.6f}")
    eps = 1e-4; num = [(variance(s, [point(wd + eps * d), point(wd)] + rest) - variance(s, [point(wd - eps * d), point(wd)] + rest)) / (2 * eps) for d in (1.0, 1j)]
    print(f"   one point moved: derivative of V_s(A) along 1 and i: {num[0]:+.7f}, {num[1]:+.7f}; Re and -Im of the coefficient / 4: {first.real / 4:+.7f}, {-first.imag / 4:+.7f}")

    print("\n5. the power-sum inequality F >= (ln 2)^2 / sum_{k=1..4} r^(-2k), F = sum_n |A_n|^2 / n^2, r = max |u_j|")
    least = np.inf
    for _ in range(20000):
        uu = rng.uniform(0, 1, 4) ** rng.uniform(0.3, 3) * np.exp(2j * PI * rng.uniform(0, 1, 4))
        if rng.random() < 0.3: uu[1] = -uu[0] * rng.uniform(0.8, 1.2)
        if rng.random() < 0.3: uu[1:4] = uu[0] * np.exp(2j * PI * np.arange(1, 4) / 4) * rng.uniform(0.9, 1.1, 3)
        uu = uu / max(1.0, np.abs(uu).max()); r = np.abs(uu).max(); n = np.arange(1, 400)
        F = (np.abs((uu[:, None] ** n).sum(axis=0)) ** 2 / n**2).sum(); least = min(least, F * sum(r ** (-2.0 * k) for k in range(1, 5)) / np.log(2) ** 2)
    print(f"   20000 samples, among them near-opposite pairs and near-squares: smallest F / bound = {least:.3f}")

    print("\n6. s <= 3/10: a cone point in the closed band")
    for s in (0.1, 0.2, 0.3):
        least = np.inf
        for _ in range(300):
            pts = [(rng.uniform(-s, s), rng.uniform(0, 2 * PI))] + [(rng.uniform(-1, 1), rng.uniform(0, 2 * PI)) for _ in range(3)]
            least = min(least, parts(s, pts)[1])
        sq = [(0.0, k * PI / 2) for k in range(4)]
        print(f"   s = {s}: smallest azimuthal part on 300 samples {least:.3e}, of the square {parts(s, sq)[1]:.3e}; bound {np.log(2)**2 / 8 / sum(((1 + s) / (1 - s)) ** (2 * k) for k in range(1, 5)):.3e}; V_s(A_M) = {mercator(s):.3e}")

    print("\n7. two cone points in the north cap outside the band (or at the north pole for s = 1): V_s(A) over V_s(A_M) / 2")
    for s in (0.3, 0.6, 0.9, 1.0):
        least = np.inf
        for _ in range(300):
            cap = [(rng.uniform(s + 1e-3, 1.0) if s < 1 else 1.0, rng.uniform(0, 2 * PI)) for _ in range(2)]
            pts = cap + [(rng.uniform(-1, 1), rng.uniform(0, 2 * PI)) for _ in range(2)]
            least = min(least, parts(s, pts)[0] / (mercator(s) / 2))
        print(f"   s = {s}: smallest zonal variance over V_s(A_M) / 2 on 300 samples: {least:.4f}")

    print("\n8. the member of phase 3/5 of the two-ring family: F_hat(s, 3/5) - V_s(A_M) / 2")
    hat = lambda s: tw.two_ring_variance(s, ph.t_of(s, 0.6))[0]
    print("   " + "; ".join(f"s = {s}: {hat(s) - mercator(s) / 2:+.6f}" for s in (0.9, 0.92, 0.95, 0.98, 0.999, 1.0)))
    print("   d/ds by differences: " + "; ".join(f"s = {s}: {((hat(s + 1e-5) - mercator(s + 1e-5) / 2) - (hat(s - 1e-5) - mercator(s - 1e-5) / 2)) / 2e-5:+.4f}" for s in (0.9, 0.95, 0.99)) + "; bound -0.1")

    print("\n9. polar orbit: a cone point moved from the north pole to ordinate t; change of V_s(A) over -(16 b b_N / pi) t exp(-t), b = 1/4")
    for name, others, bn in (("N with three points in the band", [(0.3, 0.0), (-0.2, 2.0), (-0.6, 4.0)], 0.25), ("N, N with two points in the band", [N, (0.1, 1.0), (-0.5, 3.5)], 0.5)):
        e0 = variance(1.0, [N] + others); row = []
        for t in (3.0, 4.0, 6.0, 8.0, 10.0):
            de = variance(1.0, [(y_of(t), 0.5)] + others) - e0; lead = -(16 * 0.25 * bn / PI) * t * np.exp(-t); row.append(f"{de / lead:.4f} ({(de - lead) * np.exp(t):+.4f})")
        print(f"   {name}: ratio at t = 3, 4, 6, 8, 10 (and the remainder times exp(t)): " + ", ".join(row))

    print("\n10. exploration: double point at the north pole and two further cone points (y_b, y_c, longitude difference), best of 40 starts")
    for s in (0.6, 0.8, 0.85, 0.9, 0.95, 0.99):
        def obj(p):
            if abs(p[0]) >= 1 or abs(p[1]) >= 1: return 10.0
            return variance(s, [N, N, (p[0], 0.0), (p[1], p[2])])
        best = min((minimize(obj, [rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0, 2 * PI)], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-12, "maxiter": 800}) for _ in range(40)), key=lambda r: r.fun)
        yb, yc, lam_bc = best.x; em = mercator(s)
        line = f"   s = {s}: V_s(A) = {best.fun:.8f} at latitudes {np.degrees(np.arcsin(yb)):+.3f}, {np.degrees(np.arcsin(yc)):+.3f} deg, longitude difference {np.degrees(lam_bc) % 360:.2f} deg; V_s(A_M) = {em:.8f}"
        if s > 0.6944:
            w0 = __import__("scipy.optimize", fromlist=["brentq"]).brentq(lambda w: ph.normalized_slope(s, w), 1e-3, 0.75, xtol=1e-13)
            line += f"; minimum of the two-ring family {tw.two_ring_variance(s, ph.t_of(s, w0))[0]:.8f}"
        print(line)

    print("\n11. two cone points north of the band, b in the closed band, c anywhere: V - B >= 0, D_n >= 0, L_n >= 0; and B - U")
    def projection_bound(s, yb, yc):
        """B and (D_1, D_2, L_1, L_2); yc beyond the band or at a pole is allowed"""
        g = nodes(s, [y for y in (yb, yc) if abs(y) < s]); omx, opx, w = g; H = opx / omx; T = np.log(H) / 2; M = -np.log(omx * opx) / 2
        def point(y):
            if y >= 1: return np.zeros_like(T), -T                                                    # north pole: g = 0, hinge -T up to a constant
            if y <= -1: return np.zeros_like(T), np.zeros_like(T)
            t = np.arctanh(y); v = np.exp(-t); return np.minimum(v, 1 / (v * H)), np.maximum(t - T, 0)
        (gb, fb), (gc, fc) = point(yb), point(yc); f = -M + (fb + fc) / 2; zonal = w @ (f * f) - (w @ f) ** 2; d, l = [], []
        for n in (1, 2):
            ww = w * H**n; tot = ww.sum(); a, b = gb**n, gc**n; a = a - (ww @ a) / tot; b = b - (ww @ b) / tot
            d.append(ww @ (a * b)); l.append(ww @ ((a - b) ** 2))
        return zonal + (l[0] + l[1] / 4 + min(d)) / 8, d + l
    def upper(s):
        best = mercator(s)
        if s >= 0.815: best = min(best, tw.two_ring_variance(s, ph.t_of(s, 267 / 500))[0])
        return best
    for s in (0.25, 0.5, 0.8, 53 / 64, 0.87, 29 / 32):
        slack, signs, margin = np.inf, np.inf, np.inf; U = upper(s)
        for _ in range(400):
            yb = rng.uniform(-s, s); yc = rng.uniform(-1, 1) if rng.random() > 0.15 else rng.choice([-1.0, 1.0])
            caps = [(rng.uniform(s + 1e-3, 1.0) if rng.random() > 0.2 else 1.0, rng.uniform(0, 2 * PI)) for _ in range(2)]
            B, parts_ = projection_bound(s, yb, yc); V = variance(s, caps + [(yb, rng.uniform(0, 2 * PI)), (yc, rng.uniform(0, 2 * PI))])
            slack = min(slack, V - B); signs = min(signs, min(parts_)); margin = min(margin, B - U)
        print(f"   s = {s:.6f}: on 400 samples smallest V - B = {slack:+.2e}, smallest of D_1, D_2, L_1, L_2 = {signs:+.1e}, smallest B - U = {margin:+.2e} (U = {U:.6f})")
    grid_s = (53 / 64, 0.85, 0.875, 0.9); best = np.inf
    for s in grid_s:
        for xb in np.linspace(-1, 1, 81):
            for xc in np.linspace(-1, 1, 81):
                best = min(best, projection_bound(s, s * xb, s * xc)[0] - upper(s))
    print(f"   smallest B - U on an 81 x 81 grid of (xi_b, xi_c) at s = 53/64, 0.85, 0.875, 0.9, with the floating variance of the competitor: {best:+.3e}")

    print("\n12. the bound through one cone point of the closed band")
    from math import comb
    from scipy.optimize import brentq
    coef = {m: np.array([comb(2 * m, m + n) / comb(2 * m, m) for n in range(1, m + 1)]) for m in (32, 40)}
    def b_poly(r, m): c = coef[m]; n = np.arange(1, m + 1); return np.maximum((c * r**n).sum() - 1.5, 0) ** 2 / ((n * c) ** 2).sum()
    def b0(r): return np.log(2) ** 2 * r**8 / (1 + r**2 + r**4 + r**6)
    least = {0: np.inf, 32: np.inf, 40: np.inf}; neg = np.inf
    for _ in range(20000):
        uu = rng.uniform(0, 1, 4) ** rng.uniform(0.2, 3) * np.exp(2j * PI * rng.uniform(0, 1, 4))
        if rng.random() < 0.4: uu[1:] = uu[0] * np.exp(1j * (PI + rng.normal(0, 0.3, 3))) * rng.uniform(0.5, 1.0, 3) / max(abs(uu[0]), 0.5)
        uu = uu / max(1.0, np.abs(uu).max()); n = np.arange(1, 600); An = (uu[:, None] ** n).sum(axis=0); F = (np.abs(An) ** 2 / n**2).sum()
        for r in np.abs(uu):
            least[0] = min(least[0], F - b0(r))
            for m in (32, 40): least[m] = min(least[m], F - b_poly(r, m))
        z = rng.uniform(0, 1) ** 0.3 * np.exp(2j * PI * rng.uniform()); neg = min(neg, min(1 + 2 * (coef[m] * z ** np.arange(1, m + 1)).sum().real for m in (32, 40)))
    print(f"   20000 samples of four u_j: smallest F - B_0, F - B_32, F - B_40 over the four moduli: {least[0]:+.3e}, {least[32]:+.3e}, {least[40]:+.3e}; smallest value of the harmonic test functions on the disk {neg:+.2e}")
    def L(s, xi):
        g = nodes(s, [s * xi]); T = np.log(g[1] / g[0]) / 2; r = np.exp(-np.abs(T - np.arctanh(s * xi)))
        return (g[2] @ np.array([max(b0(v), b_poly(v, 32), b_poly(v, 40)) for v in r])) / 8
    xs = np.linspace(0, 1, 41); s0 = 113 / 200; vals = [L(s0, x) for x in xs]
    print(f"   s = 113/200: L_s(xi) on 41 values of xi between {min(vals):.7f} (at xi = {xs[int(np.argmin(vals))]:.3f}) and {max(vals):.7f}; V_s(A_M) = {mercator(s0):.7f}")
    print("   L_s(0) at s = 0.3, 0.45, 0.565, 0.6: " + ", ".join(f"{L(x, 0.0):.6f}" for x in (0.3, 0.45, 0.565, 0.6)) + "; V_s(A_M): " + ", ".join(f"{mercator(x):.6f}" for x in (0.3, 0.45, 0.565, 0.6)))
    stop = brentq(lambda x: min(L(x, v) for v in (0.0, 0.01, 0.02, 0.05)) - mercator(x), 0.5, 0.6, xtol=1e-6)
    print(f"   min L_s = V_s(A_M) at s = {stop:.5f} ({np.degrees(np.arcsin(stop)):.3f} deg): the reach of this bound")
    for s in (0.565, 0.7, 0.8):
        best = np.inf
        for _ in range(400):
            pts = [(rng.uniform(-s, s), rng.uniform(0, 2 * PI))] + [(rng.uniform(-1, 1), rng.uniform(0, 2 * PI)) for _ in range(3)]
            best = min(best, variance(s, pts))
        sq = variance(s, [(0.0, k * PI / 2) for k in range(4)])
        print(f"   s = {s}: smallest variance on 400 random configurations with a point in the band {best:.5f}, of the square {sq:.5f}; V_s(A_M) = {mercator(s):.5f}")
