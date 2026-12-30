"""Floating point: the classes of p2 configurations at s = 23/25 against V_REF = 0.0270943, for minimizers-at-23-25.md,
section 2, with the general evaluation occupancy_collision_check.variance of the variance, which shares no code with
formalization/minimizer-identity-920/. No enclosure is computed.

1. The pole-triangle member with the parallel at xi = 3677/10000 and its neighbours at 0.3660 and 0.3694.
2. Four cone points in the closed band: the smallest variance over 1500 random configurations and over 6 descents from the
   best of them.
3. Two in the band and one in each cap: the same.
4. Three in the band and one in the northern cap, outside the set H of the note (all three band phases in
   [-0.5584, -0.1948] and the two differences of longitude within (1.9144, 2.2580) x (4.0252, 4.3688), in either
   order): the same.
5. The Hessian at the pole-triangle member in the coordinates (t_1, t_2, t_3, lam_2, lam_3, x, y), zeta = x + i y
   = exp(beta - t_c + i lam_c) for the cap point, by central differences, with its eigenvalues.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_identity_920_check.py.

    uv run --locked python conformal/checks/occupancy_identity_920_check.py > conformal/checks/occupancy_identity_920_check.log
"""
import numpy as np
from numerics.conformal.checks import occupancy_collision_check as oc
from scipy.optimize import minimize

S = 0.92
V_REF = 0.0270943
BETA = np.arctanh(S)
PHASES = (-0.5584, -0.1948)
ANGLES = ((1.9144, 2.2580), (4.0252, 4.3688))


def variance(points):
    """points: (sin(latitude), longitude) of the four cone points"""
    return oc.variance(S, [(float(np.clip(y, -1 + 1e-12, 1 - 1e-12)), float(lam)) for y, lam in points])


def band(u):
    return S * np.sin(u)  # sin(latitude) of a band point of phase u


def cap(v, north=True):
    y = S + (1 - S) * v  # v in (0, 1]
    return y if north else -y


def member(xi):
    return [(-S * xi, 0.0), (-S * xi, 2 * np.pi / 3), (-S * xi, 4 * np.pi / 3), (1.0, 0.0)]


def in_hole(u, lam):
    order = np.argsort(u); us = np.asarray(u)[order]; ls = np.asarray(lam)[order]
    th = (ls[1] - ls[0]) % (2 * np.pi); ps = (ls[2] - ls[0]) % (2 * np.pi)
    phases = all(PHASES[0] <= x <= PHASES[1] for x in us)
    box = lambda a, b: ANGLES[0][0] < a < ANGLES[0][1] and ANGLES[1][0] < b < ANGLES[1][1]
    return phases and (box(th, ps) or box(ps, th))


def build(kind, p):
    """a configuration of the class from unconstrained parameters, and whether it lies in the hole"""
    sq = lambda x: 1 / (1 + np.exp(-x))
    if kind == 4:
        u = np.pi * (sq(p[:4]) - 0.5); lam = np.concatenate(([0.0], p[4:7]))
        return [(band(a), b) for a, b in zip(u, lam)], False
    if kind == 2:
        u = np.pi * (sq(p[:2]) - 0.5)
        return [(band(u[0]), 0.0), (band(u[1]), p[2]), (cap(sq(p[3])), p[4]), (cap(sq(p[5]), False), p[6])], False
    u = np.pi * (sq(p[:3]) - 0.5); lam = np.array([0.0, p[3], p[4]])
    return [(band(a), b) for a, b in zip(u, lam)] + [(cap(sq(p[5])), p[6])], in_hole(u, lam)


def survey(kind, samples, descents, rng):
    def value(p):
        pts, hole = build(kind, p)
        return 1.0 if hole else variance(pts)
    start = rng.normal(0, 1.5, (samples, 7)); start[:, 2 if kind == 2 else 3:] *= 2.5
    vals = np.array([value(p) for p in start]); best = np.argsort(vals)[:descents]
    ends = [minimize(value, start[i], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-11, "maxiter": 2500}).fun for i in best]
    return vals.min(), min(ends)


if __name__ == "__main__":
    rng = np.random.default_rng(920)
    print(f"s = {S}, V_REF = {V_REF}")
    print("1. pole-triangle members: " + ", ".join(f"xi = {xi}: {variance(member(xi)):.10f}" for xi in (0.3660, 0.3677, 0.3694)))
    for kind, label, margin in ((4, "2. four in the band", 2.0**-12), (2, "3. two in the band, one in each cap", 2.0**-17),
                                (3, "4. three in the band, outside H", 0.0)):
        lo, end = survey(kind, 1500, 6, rng)
        print(f"{label}: smallest of 1500 random {lo:.6f}, smallest after 6 descents {end:.6f};"
              f" less V_REF: {end - V_REF:+.6f} (statement of the note: above {margin:.2e})", flush=True)

    t0 = np.arctanh(-S * 0.3677)

    def chart(c):
        t = c[:3]; lam = (0.0, c[3], c[4]); z = complex(c[5], c[6])
        if abs(z) < 1e-300:
            tc, lc = 40.0, 0.0
        else:
            tc, lc = BETA - np.log(abs(z)), np.angle(z)
        return variance([(np.tanh(a), b) for a, b in zip(t, lam)] + [(np.tanh(tc), lc)])

    c0 = np.array([t0, t0, t0, 2 * np.pi / 3, 4 * np.pi / 3, 0.0, 0.0]); h = np.array([2e-3] * 5 + [2e-2] * 2); H = np.zeros((7, 7))
    for i in range(7):
        for j in range(i, 7):
            ei = np.eye(7)[i] * h[i]; ej = np.eye(7)[j] * h[j]
            H[i, j] = H[j, i] = (chart(c0 + ei + ej) - chart(c0 + ei - ej) - chart(c0 - ei + ej) + chart(c0 - ei - ej)) / (4 * h[i] * h[j])
    print("5. eigenvalues of the Hessian at the member, central differences: " + " ".join(f"{v:.4f}" for v in np.linalg.eigvalsh(H)))
    print("   formalization/minimizer-identity-920/identity_local_920.log, midpoint of the box: 0.0147 0.01625 0.03656 0.05201 0.07201 0.13741 0.26975")
