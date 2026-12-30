"""Numerical checks behind mode-bounds.md section 2: the bound of the azimuthal part through two cone points
and the joint bound of the variance for k cone points in the closed band.

1. The inequality sum |A_n|^2 / n^2 >= T_m(r_1, r_2, delta) for every pair of four random numbers of the disk.
2. B_pair(r) = max_m min_delta T_m(r, r, delta) on a grid of delta, and where the minimum over delta sits.
3. Random generalized configurations with k = 2, 3, 4 cone points in the closed band and at most one in each cap: the
   zonal part against Var f_k, the azimuthal part against E max(B(r_(1)), B_pair(r_(2))) / 8, the variance against J.
4. The smallest value of the bound of two points (azimuthal only) and of J_{s,k} over the latitudes, against V_s(A_M).
5. Two cone points in the band with one longitude difference lam_bc for all ordinates: min_{lam_bc} E B*(T, lam_bc) against
   the bound of 3 and against the variance of random configurations; its smallest value over the latitudes.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_multi_point_check.py.
"""
from math import comb
import numpy as np
from scipy.optimize import minimize
from numerics.conformal.checks import occupancy_collision_check as oc

PI = np.pi
DEGREES = (32, 40)
COEF = {m: np.array([comb(2 * m, m + n) / comb(2 * m, m) for n in range(1, m + 1)]) for m in DEGREES}
LN2 = np.log(2.0)


def two_point(m, r1, r2, delta):
    c = COEF[m]; n = np.arange(1, m + 1); w = 1 + np.cos(n * delta)
    num = max(np.sum(c * (r1**n + r2**n) * w) - 2, 0.0)
    return num * num / (2 * np.sum(n * n * c * c * w))


def single(r):
    r = np.asarray(r, dtype=float); out = LN2**2 * r**8 / (1 + r**2 + r**4 + r**6)
    for m in DEGREES:
        c = COEF[m]; n = np.arange(1, m + 1)
        out = np.maximum(out, np.maximum((r[..., None] ** n) @ c - 1.5, 0) ** 2 / np.sum(n * n * c * c))
    return out


DELTA = np.linspace(0, PI, 4001); RGRID = np.linspace(0, 1, 2001)


def pair_table():
    best = np.zeros(len(RGRID)); where = np.zeros(len(RGRID))
    for m in DEGREES:
        c = COEF[m]; n = np.arange(1, m + 1); w = 1 + np.cos(np.outer(DELTA, n))
        value = np.maximum(2 * (RGRID[:, None] ** n * c) @ w.T - 2, 0) ** 2 / (2 * w @ (n * n * c * c))
        k = value.argmin(axis=1); v = value[np.arange(len(RGRID)), k]
        where = np.where(v > best, DELTA[k], where); best = np.maximum(best, v)
    return best, where


PAIR, WHERE = pair_table()
def pair(r): return np.interp(r, RGRID, PAIR)


def band_fields(s, xis, grid):
    """T on the grid and the radii exp(-|T - t_j|) of the band points tanh t_j = s xi_j"""
    omx, opx, w = grid; T = 0.5 * np.log(opx / omx); t = np.arctanh(s * np.asarray(xis))
    return T, np.exp(-np.abs(T[None, :] - t[:, None])), t


def joint(s, xis, tilt=None):
    """(Var f_k, azimuthal bound) for band points xis; tilt = (n_S - n_N) / 4, by default -1/4 for k = 3 and 0 otherwise"""
    grid = oc.nodes(s, [s * x for x in xis]); w = grid[2]; T, r, t = band_fields(s, xis, grid)
    if tilt is None: tilt = -0.25 if len(xis) == 3 else 0.0
    f = np.abs(T[None, :] - t[:, None]).sum(axis=0) / 4 + tilt * T - np.log(np.cosh(T))
    r = np.sort(r, axis=0)
    return w @ (f * f) - (w @ f) ** 2, w @ np.maximum(single(r[-1]), pair(r[-2])) / 8


THETA = np.linspace(0, PI, 361)
ANGLE = {m: 1 + np.cos(np.outer(THETA, np.arange(1, m + 1))) for m in DEGREES}


def shared(s, xis, tilt=0.0):
    """(Var f_2, min_{lam_bc} E B*(T, lam_bc) / 8, minimizing lam_bc) for two band points"""
    grid = oc.nodes(s, [s * x for x in xis]); w = grid[2]; T, r, t = band_fields(s, xis, grid)
    f = np.abs(T[None, :] - t[:, None]).sum(axis=0) / 4 + tilt * T - np.log(np.cosh(T))
    F = np.repeat(np.maximum(single(r[0]), single(r[1]))[:, None], len(THETA), axis=1)
    for m in DEGREES:
        c = COEF[m]; n = np.arange(1, m + 1)
        num = np.maximum(((r[0][:, None] ** n + r[1][:, None] ** n) * c) @ ANGLE[m].T - 2, 0)
        F = np.maximum(F, num * num / (2 * ANGLE[m] @ (n * n * c * c)))
    mean = w @ F; i = int(np.argmin(mean))
    return w @ (f * f) - (w @ f) ** 2, mean[i] / 8, THETA[i]


def smallest(s, k, rng, starts=12):
    """smallest J_{s,k} found over the latitudes (k = 0: the azimuthal bound of two points alone)"""
    kk = k or 2
    def cost(x):
        z, a = joint(s, np.tanh(x)); return a if k == 0 else z + a
    best = np.inf
    for _ in range(starts):
        res = minimize(cost, rng.normal(0, 1.0, kk), method="Nelder-Mead", options={"xatol": 1e-6, "fatol": 1e-12, "maxiter": 4000})
        if res.fun < best: best, arg = res.fun, np.sort(np.tanh(res.x))
    return best, arg


if __name__ == "__main__":
    rng = np.random.default_rng(20261205)
    print("1. two-point inequality, 20000 random choices of four numbers, all six pairs, m = 32, 40, sum truncated at n = 300")
    n = np.arange(1, 301); worst = np.inf; active = 0
    for trial in range(20000):
        mode = trial % 4
        r = rng.uniform(0, 1, 4) ** (0.25 if mode else 1.0); lam = rng.uniform(0, 2 * PI, 4)
        if mode == 2: lam[1] = lam[0] + PI + rng.normal(0, 0.05); r[1] = r[0]
        if mode == 3: lam[1] = lam[0] + rng.normal(0, 0.3); r[2:] = rng.uniform(0, 0.3, 2)
        u = r * np.exp(1j * lam); left = np.sum(np.abs((u[:, None] ** n).sum(axis=0)) ** 2 / n**2)
        for a in range(4):
            for b in range(a + 1, 4):
                for m in DEGREES:
                    right = two_point(m, r[a], r[b], lam[a] - lam[b])
                    if right > 1e-9: worst = min(worst, left / right); active += 1
    print(f"   smallest left side over right side {worst:.4f} over {active} cases with a positive right side")

    print("2. B_pair on 4001 values of delta")
    for r0 in (0.6, 0.65, 0.7, 0.8, 0.9, 1.0):
        i = int(round(r0 * 2000)); print(f"   r = {r0}: B_pair = {PAIR[i]:.6f}, minimum at delta/pi = {WHERE[i] / PI:.4f}; B = {float(single(r0)):.6f}")
    print(f"   smallest r with B_pair > 0: {RGRID[np.argmax(PAIR > 0)]:.4f}; B_pair nondecreasing: {bool(np.all(np.diff(PAIR) >= -1e-15))}")

    print("3. random generalized configurations, 300 for each k and s")
    for s in (0.59, 0.61, 0.7):
        beta = np.arctanh(s); em = oc.mercator(s)
        for k, caps in ((2, (1, 1)), (3, (1, 0)), (4, (0, 0))):
            dz = 0.0; da = np.inf; dv = np.inf
            for _ in range(300):
                xis = rng.uniform(-1, 1, k); pts = [(s * x, rng.uniform(0, 2 * PI)) for x in xis]
                if caps[0]: pts.append((1.0, 0.0) if rng.random() < 0.3 else (np.tanh(beta + rng.exponential(0.5)), rng.uniform(0, 2 * PI)))
                if caps[1]: pts.append((-1.0, 0.0) if rng.random() < 0.3 else (-np.tanh(beta + rng.exponential(0.5)), rng.uniform(0, 2 * PI)))
                zonal, az = oc.parts(s, pts); z, a = joint(s, xis, tilt=(caps[1] - caps[0]) / 4)
                dz = max(dz, abs(zonal - z)); da = min(da, az - a); dv = min(dv, zonal + az - z - a)
            print(f"   s = {s}, k = {k}: zonal part against Var f_k within {dz:.1e}; smallest azimuthal part minus its bound {da:.3e}; smallest V - J {dv:.3e}; V_s(A_M) = {em:.6f}")

    print("4. smallest bound over the latitudes minus V_s(A_M) (k = 0: two points, azimuthal bound alone)")
    for s in (0.59, 0.60, 0.61, 0.62, 0.625, 0.63, 0.64, 0.65):
        em = oc.mercator(s); row = []
        for k in (0, 2, 3, 4):
            v, arg = smallest(s, k, rng); row.append(f"k = {k}: {v - em:+.3e} at xi = ({', '.join(f'{x:+.3f}' for x in arg)})")
        print(f"   s = {s}: " + "; ".join(row))

    print("5. two band points with one longitude difference, 361 values of lam_bc")
    for s in (0.61, 0.62):
        worst = np.inf; gain = np.inf; gap = np.inf
        for _ in range(200):
            xis = rng.uniform(-1, 1, 2); z, a, lam_bc = shared(s, xis); z0, a0 = joint(s, xis)
            gain = min(gain, a - a0)
            pts = [(s * x, lam) for x, lam in zip(xis, rng.uniform(0, 2 * PI, 2))] + [(1.0, 0.0), (-1.0, 0.0)]
            zonal, az = oc.parts(s, pts); gap = min(gap, zonal + az - z - a)
        print(f"   s = {s}: smallest (bound with one lam_bc) - (bound of 3) {gain:.3e}; smallest V - bound {gap:.3e} on 200 random configurations")
    for s in (0.61, 0.62, 0.63, 0.64):
        em = oc.mercator(s); best = np.inf
        for _ in range(4):
            res = minimize(lambda x: sum(shared(s, np.tanh(x))[:2]), rng.normal(0, 0.3, 2), method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-11, "maxiter": 600})
            if res.fun < best: best, arg = res.fun, np.sort(np.tanh(res.x))
        z, a, lam_bc = shared(s, arg); z0, a0 = joint(s, arg)
        print(f"   s = {s}: smallest Var f_2 + bound with one lam_bc minus V_s(A_M) {best - em:+.3e} at xi = ({arg[0]:+.3f}, {arg[1]:+.3f}), lam_bc/pi = {lam_bc / PI:.3f}; bound of 3 there minus V_s(A_M) {z0 + a0 - em:+.3e}")
