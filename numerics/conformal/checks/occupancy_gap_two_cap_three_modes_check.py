"""Floating point: the bound of mode-bounds.md, section 4, that couples the cap coefficients of the first three
modes, for two cone points in the band and one in each cap, coded from the note. The bound and its parts at the band
points of the equatorial-pair family; the variance less the bound at random configurations; the lower bound on a
square of the disk and a cell of the longitude difference, as section 8 states it, against sampled values; the finite
sum F_40 less the bound at random points; second differences of F_40 against the constants 49 and 740; the smallest
value of the larger of the bound and L_(s,2), less V_s(A_M). No enclosure is computed. Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_gap_two_cap_three_modes_check.py.

    uv run --locked python conformal/checks/occupancy_gap_two_cap_three_modes_check.py > conformal/checks/occupancy_gap_two_cap_three_modes_check.log
"""
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_equatorial_pair_check as ep
from numerics.conformal.checks import occupancy_multi_point_check as mp
from numerics.conformal.checks import occupancy_pole_triangle_check as pt
from numerics.conformal.checks.occupancy_gap_three_band_check import phase
from numerics.conformal.checks.occupancy_gap_two_cap_077_check import F40

GRID = (np.linspace(0, 1, 41)[:, None] * np.exp(1j * np.linspace(0, 2 * np.pi, 121)[None, :-1])).ravel()

def projection(s, xb, xc, lam_bc, N=40):
    """projection bound with N modes; for n <= 3 the coefficients the projection chooses, (north, south), and q_n"""
    ts = np.arctanh(s * np.clip(np.array([xb, xc]), -1, 1) * (1 - 1e-13)); T, w = phase(s, ts); beta = np.arctanh(s)
    f = np.abs(T - ts[0]) / 4 + np.abs(T - ts[1]) / 4 - np.log(np.cosh(T)); total = w @ f**2 - (w @ f) ** 2; Z = []; q = []
    for n in range(1, N + 1):
        K = np.stack([np.exp(n * (T - beta)), np.exp(-n * (T + beta))], axis=1)
        B = np.exp(-n * np.abs(T - ts[0])) + np.exp(1j * n * lam_bc) * np.exp(-n * np.abs(T - ts[1]))
        G = (K * w[:, None]).T @ K; coef = np.linalg.solve(G, (K * w[:, None]).T @ B); total += (w @ np.abs(B - K @ coef) ** 2) / (8 * n * n)
        if n <= 3: Z.append(-coef); q.append(np.linalg.eigvalsh(G)[0] / (8 * n * n))
    return total, Z, q

def disk_minimum(q, c):
    """smallest value over the closed unit disk of sum q_n |w^n - c_n|^2, by a polar grid and a descent"""
    cost = lambda z: sum(q[n] * np.abs(z ** (n + 1) - c[n]) ** 2 for n in range(3))
    z0 = GRID[np.argmin(cost(GRID))]
    r = minimize(lambda v: cost(complex(v[0], v[1]) / max(1.0, abs(complex(v[0], v[1])))), [z0.real, z0.imag], method="Nelder-Mead", options=dict(xatol=1e-10, fatol=1e-16))
    return min(r.fun, cost(z0))

def three(s, xb, xc, lam_bc, N=40):
    """(projection bound, coupling term of the first three modes)"""
    total, Z, q = projection(s, xb, xc, lam_bc, N)
    return total, sum(disk_minimum(q, [Z[n][k] for n in range(3)]) for k in range(2))

def square_bound(q, c, eps, w0, eta):
    """the lower bound of section 8 on the square with centre w0 and half-diagonal eta"""
    m = abs(w0) + eta; e = [w0 ** (n + 1) - c[n] for n in range(3)]; d = [abs(v) for v in e]
    g = sum(q[n] * d[n] ** 2 for n in range(3)); grad = 2 * sum(q[n] * e[n] * np.conj((n + 1) * w0**n) for n in range(3))
    K = q[0] * 2 + q[1] * (8 * m**2 + 4 * (m**2 + abs(c[1]))) + q[2] * (18 * m**4 + 12 * m * (m**3 + abs(c[2])))
    far = sum(q[n] * eps[n] * (d[n] + (n + 1) * m**n * eta) for n in range(3))
    return g - abs(grad) * eta - K * eta**2 / 2 - 2 * far

if __name__ == "__main__":
    rng = np.random.default_rng(20261210)
    print("1. band points of the equatorial-pair family: projection bound with 40 modes less V_s(A_M); two-mode term of the earlier lemma; three-mode term; sum")
    for s in (0.77, 0.775, 0.777, 0.7775, 0.778):
        v_mercator = pt.mercator(s); rho, c, v_pair_min = ep.minimum(s); lam_bc = 2 * np.arccos(c); p, Z, q = projection(s, 0.0, 0.0, lam_bc)
        two = sum(abs(Z[0][k] ** 2 - Z[1][k]) ** 2 / ((1 + abs(Z[0][k])) ** 2 / q[0] + 1 / q[1]) for k in range(2)); t3 = sum(disk_minimum(q, [Z[n][k] for n in range(3)]) for k in range(2))
        print(f"   s = {s}: {p - v_mercator:+.6f}; {two:.6f}; {t3:.6f}; {p + t3 - v_mercator:+.6f}; min_Ce V_s - V_s(A_M) = {v_pair_min - v_mercator:+.6f}; q = {q[0]:.5f}, {q[1]:.5f}, {q[2]:.5f}", flush=True)
    print("2. the variance less the three-mode bound, 12 random configurations with a cone point in each cap")
    worst = 9.0
    for _ in range(12):
        s = rng.uniform(0.70, 0.78); xb, xc = rng.uniform(-1, 1, 2); lam_bc, ln, ls = rng.uniform(0, 2 * np.pi, 3); lo = np.degrees(np.arcsin(s)) + 0.3
        latn, lats = rng.uniform(lo, 90), -rng.uniform(lo, 90)
        v = oc.variance(s, [(s * xb, 0.0), (s * xc, lam_bc), (np.sin(np.radians(latn)), ln), (np.sin(np.radians(lats)), ls)]); p, t3 = three(s, xb, xc, lam_bc); worst = min(worst, v - p - t3)
    print(f"   smallest difference {worst:.6f}")
    print("3. the bound on a square and a cell of the longitude difference, against 400 sampled values each, 300 random cases")
    worst = 9.0
    for _ in range(300):
        q = rng.uniform(0.001, 0.02, 3); l = rng.uniform(-1, 1, 3); r = rng.uniform(-1, 1, 3); lam_bc_0 = rng.uniform(0, np.pi); h = rng.choice([np.pi / 32, np.pi / 512, np.pi / 2048])
        c = [l[n] + r[n] * np.exp(1j * (n + 1) * lam_bc_0) for n in range(3)]; eps = [abs(r[n]) * (n + 1) * h for n in range(3)]
        half = rng.choice([0.5, 0.1, 0.01, 0.001]); w0 = rng.uniform(-1, 1) + 1j * rng.uniform(-1, 1); lower = square_bound(q, c, eps, w0, half * np.sqrt(2))
        w = w0 + half * (rng.uniform(-1, 1, 400) + 1j * rng.uniform(-1, 1, 400)); lam_bc = lam_bc_0 + h * rng.uniform(0, 1, 400)
        val = sum(q[n] * np.abs(w ** (n + 1) - (l[n] + r[n] * np.exp(1j * (n + 1) * lam_bc))) ** 2 for n in range(3)); worst = min(worst, val.min() - lower)
    print(f"   smallest sampled value less the bound {worst:.3e}")
    print("4. F_40 less the three-mode bound, 200 random points with the cap coefficients in the unit disk")
    disk = lambda: np.sqrt(rng.uniform()) * np.exp(1j * rng.uniform(0, 2 * np.pi)); worst = 9.0
    for k in range(200):
        s = rng.uniform(0.77, 0.7775); vb, vc = rng.uniform(-np.pi / 2, np.pi / 2, 2); lam_bc = rng.uniform(0, 2 * np.pi); p, t3 = three(s, np.sin(vb), np.sin(vc), lam_bc)
        worst = min(worst, F40(s, vb, vc, lam_bc, disk(), disk()) - (p + t3 - pt.mercator(s)))
    print(f"   smallest difference {worst:.2e}")
    print("5. second differences of F_40, step 1e-3, 300 random points with 0.771 <= s <= 0.7765")
    top = [-9.0, -9.0]; h = 1e-3
    for k in range(300):
        s = rng.uniform(0.771, 0.7765); vb, vc = rng.uniform(-np.pi / 2 + h, np.pi / 2 - h, 2); lam_bc = rng.uniform(0, 2 * np.pi); wn, ws = disk(), disk()
        if k % 3 == 0: vc = vb + rng.uniform(-2 * h, 2 * h)
        if k % 7 == 0: wn, ws = wn / abs(wn), ws / abs(ws)
        g0 = F40(s, vb, vc, lam_bc, wn, ws)
        top[0] = max(top[0], (F40(s, vb + h, vc, lam_bc, wn, ws) + F40(s, vb - h, vc, lam_bc, wn, ws) - 2 * g0) / h**2, (F40(s, vb, vc + h, lam_bc, wn, ws) + F40(s, vb, vc - h, lam_bc, wn, ws) - 2 * g0) / h**2)
        top[1] = max(top[1], (F40(s + h, vb, vc, lam_bc, wn, ws) + F40(s - h, vb, vc, lam_bc, wn, ws) - 2 * g0) / h**2)
    print(f"   largest in a band phase {top[0]:.2f} (constant 49); in s {top[1]:.2f} (constant 740)")
    print("6. smallest value less V_s(A_M) of the larger of the three-mode bound and L_(s,2), 12 descents each; the margin of the enclosure is 2^-15 = 0.0000305")
    for s in (0.77, 0.775, 0.777, 0.7775, 0.778):
        v_mercator = pt.mercator(s); rho, c, v_pair_min = ep.minimum(s); best = (9.0, None)
        def g(x):
            xb, xc = np.clip(x[:2], -0.999999, 0.999999); p, t3 = three(s, xb, xc, x[2]); return max(p + t3, sum(mp.joint(s, [xb, xc])))
        starts = [np.array([0.0, 0.0, 2 * np.arccos(c)])] + [np.array([rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(0, np.pi)]) for _ in range(11)]
        for x0 in starts:
            r = minimize(g, x0, method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-10, maxfev=600))
            if r.fun < best[0]: best = (r.fun, r.x)
        x = best[1]; print(f"   s = {s}: {best[0] - v_mercator:+.6f} at ({np.clip(x[0], -1, 1):+.3f}, {np.clip(x[1], -1, 1):+.3f}, {np.degrees(x[2]) % 360:.1f} deg)", flush=True)
