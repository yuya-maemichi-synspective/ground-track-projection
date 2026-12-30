"""Numerical checks behind equatorial-pair-family.md: the p2 configurations with two cone points on the equator at
longitudes +-theta and two at Mercator ordinates +-t_c on the meridian pi, rho = exp(-t_c), c = cos(theta).

1. The formula for the variance of the family against the general evaluation of occupancy_collision_check.
2. The extension W(p, q, v): midpoint convexity on random pairs of points of the cone v^2 <= p q; monotonicity in v.
3. The coefficients A, B, C at the pole configuration against quadrature and finite differences; the zero of
   4 A B - C^2; the cap-edge bound.
4. The minimum of the family: position, value, against Mercator and against the minimum of the two-ring family;
   the zeros of the differences.
5. The supporting-hyperplane bound at the two anchors of the note.
6. The Hessian of the variance in the eight coordinates (t_j, lambda_j) at the minimum of the family, by central
   differences of the general evaluation: its blocks under the two reflections.
7. The same two-parameter family with the cap points allowed inside the band, by the general evaluation: the smallest
   variance found from starts inside and outside the band.
8. The minimizer near the zero of 4 A B - C^2: rho and c against the square root of the distance in s, and the
   constant K = Delta_P' / (8 a J_P) of the note.
9. The blocks of the Hessian at the minimizer near the three zeros of their determinants.
10. The pole configuration: Hessian in the coordinates (t_1, t_2, lambda_1, lambda_2, Re w_N, Im w_N, Re w_S, Im w_S)
    by central differences, against the blocks of the note.
11. The pole configuration against Mercator and against the two-ring family.
12. Below the third degeneracy s_3: descent of the general evaluation from the minimizer of the family displaced along
    the mixed tilt; amplitude, variance and Hessian of the minimum found, against the constants of the note.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_equatorial_pair_check.py.
"""
import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import spence, roots_legendre
from numerics.conformal.checks import occupancy_collision_check as oc
from numerics.conformal.checks import occupancy_competitor_check as cc
from numerics.conformal.checks import occupancy_tworing as tw
from numerics.conformal.checks import occupancy_tworing_phase as ph

PI = np.pi
li2 = lambda z: spence(1.0 - np.asarray(z, dtype=complex))
UX, UW = roots_legendre(48); UX = (UX + 1) / 2; UW = UW / 2


def configuration(rho, c):
    y = (1 - rho * rho) / (1 + rho * rho); th = np.arccos(c)
    return [(0.0, th), (0.0, -th), (y, PI), (-y, PI)]


def W(s, p, q, v):
    """the convex extension: the variance of the family for v = sqrt(p q)"""
    Z, omx, opx, w = cc.half_grid(s); R = omx / opx
    f = (3 * np.log(opx) + np.log(omx)) / 4
    logint = lambda arg: (np.log(arg(UX)) / UX) @ UW                                   # integral over u of ln(arg(u)) / u
    eq = np.array([-0.5 * logint(lambda u: (1 - r * u) ** 2 * ((1 + r * u) ** 2 - 4 * r * u * q)) for r in R]) / 4
    cross = lambda r: -0.25 * logint(lambda u: 1 + 2 * v * r * u + p * r * r * u * u)
    caps = (li2(p / R).real + li2(p * R).real) / 8
    return (w @ (f * f) - (w @ f) ** 2 + w @ (eq + caps + np.array([cross(r) for r in R])) + li2(p).real / 4 + cross(1.0))


def family(s, rho, c): return W(s, rho * rho, c * c, rho * c)


def coefficients(s):
    d = np.sqrt(1 - s * s); J = 2 * np.arctan(d / s) / (PI * d); Jp = (s * J - 2 / PI) / d**2
    return (1 - 2 * s / PI) / 4, 1 / (2 * d) - 0.25 - s * Jp / 2, J


def pole_determinant(s): A, B, C = coefficients(s); return 4 * A * B - C * C


def minimum(s):
    cap = np.sqrt((1 - s) / (1 + s)); best = None
    for x0 in ((0.4 * cap, 0.4), (0.8 * cap, 0.7), (0.1 * cap, 0.1)):
        r = minimize(lambda x: family(s, x[0], x[1]), x0, bounds=[(1e-9, cap), (0.0, 1.0)], method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-11})
        if best is None or r.fun < best.fun: best = r
    return best.x[0], best.x[1], best.fun


def gradient(s, p, q, v, h=1e-6):
    return [(W(s, p + h, q, v) - W(s, p - h, q, v)) / (2 * h), (W(s, p, q + h, v) - W(s, p, q - h, v)) / (2 * h), (W(s, p, q, v + h) - W(s, p, q, v - h)) / (2 * h)]


def hessian_blocks(s, rho, c, h=2e-4):
    t0 = np.array([0.0, 0.0, -np.log(rho), np.log(rho)]); l0 = np.array([np.arccos(c), -np.arccos(c), PI, PI]); x0 = np.concatenate([t0, l0])
    f = lambda x: oc.variance(s, [(np.tanh(x[j]), x[4 + j]) for j in range(4)])
    e = np.eye(8); z = np.sqrt(2)
    groups = {"family": [(e[2] - e[3]) / z, (e[4] - e[5]) / z], "latitude shifts": [(e[0] + e[1]) / z, (e[2] + e[3]) / z],
              "mixed tilt": [(e[0] - e[1]) / z, (e[6] - e[7]) / z], "twist": [(e[4] + e[5] - e[6] - e[7]) / 2], "rotation": [(e[4] + e[5] + e[6] + e[7]) / 2]}
    basis = [b for g in groups.values() for b in g]; n = len(basis); H = np.zeros((n, n)); f0 = f(x0)
    for i in range(n):
        H[i, i] = (f(x0 + h * basis[i]) - 2 * f0 + f(x0 - h * basis[i])) / h**2
        for j in range(i):
            H[i, j] = H[j, i] = (f(x0 + h * (basis[i] + basis[j])) - f(x0 + h * (basis[i] - basis[j])) - f(x0 - h * (basis[i] - basis[j])) + f(x0 - h * (basis[i] + basis[j]))) / (4 * h * h)
    out = {}; k = 0; offblock = 0.0
    for name, g in groups.items():
        m = len(g); out[name] = np.linalg.eigvalsh(H[k:k + m, k:k + m]); 
        offblock = max(offblock, np.abs(H[k:k + m, :k]).max() if k else 0.0); k += m
    return out, offblock


def pole_hessian(s, h=2e-3):
    """Hessian of the variance at A_P in (t_1, t_2, lambda_1, lambda_2, Re w_N, Im w_N, Re w_S, Im w_S)"""
    def f(x):
        pts = [(np.tanh(x[0]), PI / 2 + x[2]), (np.tanh(x[1]), -PI / 2 + x[3])]
        for re, im, sign in ((x[4], x[5], 1.0), (x[6], x[7], -1.0)):
            m = re * re + im * im; pts.append((sign * (1 - m) / (1 + m), np.arctan2(im, re) if m > 0 else 0.0))
        return oc.variance(s, pts)
    e = np.eye(8); H = np.zeros((8, 8)); f0 = f(np.zeros(8))
    for i in range(8):
        H[i, i] = (f(h * e[i]) - 2 * f0 + f(-h * e[i])) / h**2
        for j in range(i):
            H[i, j] = H[j, i] = (f(h * (e[i] + e[j])) - f(h * (e[i] - e[j])) - f(-h * (e[i] - e[j])) + f(-h * (e[i] + e[j]))) / (4 * h * h)
    return H


def pole_blocks(s):
    """the blocks of the Hessian at A_P in the orthonormal coordinates of the note"""
    A, B, C = coefficients(s); Z, omx, opx, w = cc.half_grid(s); R = omx / opx
    M = w @ np.log(opx); G = -(w @ np.log(omx * opx)) / 2; J = 2 / np.sqrt(1 - s * s) - 1; K = (1 + w @ R**2) / 2
    d = -0.25 + (np.log(8 * s) - M + G) / (2 * PI * s)
    return (np.array([[A, -C / 2], [-C / 2, B]]), np.array([[d, (1 - w @ R) / 4], [(1 - w @ R) / 4, (J + K - 1) / 4]]), d + s * (w @ Z) / 4, (J - K - 1) / 4, (J + K + 1) / 4)


def general(s, x): return oc.variance(s, [(np.tanh(x[j]), x[4 + j]) for j in range(4)])


def hessian_general(s, x0, h=2e-4):
    e = np.eye(8); H = np.zeros((8, 8)); f0 = general(s, x0)
    for i in range(8):
        H[i, i] = (general(s, x0 + h * e[i]) - 2 * f0 + general(s, x0 - h * e[i])) / h**2
        for j in range(i):
            H[i, j] = H[j, i] = (general(s, x0 + h * (e[i] + e[j])) - general(s, x0 + h * (e[i] - e[j])) - general(s, x0 - h * (e[i] - e[j])) + general(s, x0 - h * (e[i] + e[j]))) / (4 * h * h)
    return H


if __name__ == "__main__":
    rng = np.random.default_rng(20261205)
    print("1. formula of the family against the general evaluation")
    for s, rho, c in ((0.5, 0.3, 0.2), (0.7, 0.25, 0.6), (0.78, 1 / np.sqrt(31), 0.4), (0.85, 0.1, 0.3), (0.9, 0.02, 0.05)):
        print(f"   s = {s}, rho = {rho:.4f}, c = {c}: {family(s, rho, c):.12f}, difference {family(s, rho, c) - oc.variance(s, configuration(rho, c)):+.1e}")
    print(f"   pole configuration A_P at s = 0.8: W(0, 0, 0) = {W(0.8, 0, 0, 0):.12f}, general evaluation {oc.variance(0.8, [(0.0, PI / 2), (0.0, -PI / 2), (1.0, 0.0), (-1.0, 0.0)]):.12f}")

    print("2. convexity of W on the cone v^2 <= p q, 400 random pairs at each s; monotonicity in v")
    for s in (0.3, 0.6, 0.78, 0.9):
        cap = (1 - s) / (1 + s); worst = np.inf; slope = -np.inf
        for _ in range(400):
            pts = []
            for _ in range(2):
                p, q = rng.uniform(0, cap), rng.uniform(0, 1); pts.append((p, q, rng.uniform(0, np.sqrt(p * q))))
            a, b = np.array(pts[0]), np.array(pts[1]); m = (a + b) / 2
            worst = min(worst, (W(s, *a) + W(s, *b)) / 2 - W(s, *m))
            slope = max(slope, gradient(s, *a)[2] if a[0] > 1e-3 and a[2] > 1e-3 else -1.0)
        print(f"   s = {s}: smallest (W(a) + W(b)) / 2 - W((a + b) / 2) = {worst:+.2e}; largest dW/dv = {slope:+.4f}")

    print("3. the pole configuration")
    for s in (0.3, 0.6, 0.9, 0.95):
        A, B, C = coefficients(s); Z, omx, opx, w = cc.half_grid(s); R = omx / opx; h = 1e-5
        quad = ((1 - 2 * s / PI) / 4, (4 / np.sqrt(1 - s * s) - 1 - w @ R**2) / 8, (1 + w @ R) / 2)
        fd = ((W(s, 0, h, 0) - W(s, 0, 0, 0)) / h, (W(s, h, 0, 0) - W(s, 0, 0, 0)) / h, -(W(s, h, h, h) - W(s, h, h, 0)) / h)
        print(f"   s = {s}: A, B, C = {A:.6f}, {B:.6f}, {C:.6f}; by quadrature {quad[0]:.6f}, {quad[1]:.6f}, {quad[2]:.6f}; one-sided differences of W {fd[0]:.5f}, {fd[1]:.5f}, {fd[2]:.5f}; 4AB - C^2 = {4 * A * B - C * C:+.6f}")
    sP = brentq(pole_determinant, 0.85, 0.95, xtol=1e-13)
    print(f"   zero of 4AB - C^2: s = {sP:.10f}, {np.degrees(np.arcsin(sP)):.4f} deg; values at 0.90320, 0.90322: {pole_determinant(0.90320):+.3e}, {pole_determinant(0.90322):+.3e}; derivative {(pole_determinant(sP + 1e-6) - pole_determinant(sP - 1e-6)) / 2e-6:.4f}")
    for s in (0.1, 0.5, 0.78, 0.9):
        Z, omx, opx, w = cc.half_grid(s); R = omx / opx; p = (1 - s) / (1 + s); r = np.sqrt(p)
        ok = p / R < 1 - 1e-13
        edge = w[ok] @ (-np.log(1 - p / R[ok])) + w @ (-np.log(1 - p * R)) - 2 * np.log(1 - p) - 2 * np.log(1 + r) - 2 * (w @ np.log(1 + r * R))
        print(f"   cap-edge bound at s = {s}: {edge:.4f}")

    print("4. the minimum of the family")
    print("   s      rho       c         latitude  theta    minimum    V_s(A_M)   two-ring min")
    for s in (0.2, 0.4, 0.62, 0.7, 0.75, 0.778, 0.779, 0.78, 0.8, 0.83, 0.85, 0.88, 0.9, 0.903, 0.91, 0.95):
        rho, c, val = minimum(s) if s < sP else (0.0, 0.0, W(s, 0, 0, 0))
        ring = f"{cc.two_ring_minimum(s):.6f}" if s > 0.70 else "    -   "
        lat = np.degrees(np.arcsin((1 - rho * rho) / (1 + rho * rho)))
        print(f"   {s:<6} {rho:.6f}  {c:.6f}  {lat:7.3f}  {np.degrees(np.arccos(c)):7.3f}  {val:.6f}   {oc.mercator(s):.6f}   {ring}")
    fmin = lambda s: (minimum(s)[2] if s < sP else W(s, 0, 0, 0))
    s_e = brentq(lambda s: fmin(s) - oc.mercator(s), 0.77, 0.79, xtol=1e-10)
    print(f"   family minimum = V_s(A_M) at s = {s_e:.6f}, {np.degrees(np.arcsin(s_e)):.4f} deg; arcsin(0.779) = {np.degrees(np.arcsin(0.779)):.4f} deg")
    s_r = brentq(lambda s: fmin(s) - cc.two_ring_minimum(s), 0.9, 0.98, xtol=1e-9)
    print(f"   family minimum = two-ring minimum at s = {s_r:.6f}, {np.degrees(np.arcsin(s_r)):.3f} deg")
    print(f"   A_P - V_s(A_M) at s = 0.75, 0.78, 0.8, 0.9, 0.99: " + ", ".join(f"{W(s, 0, 0, 0) - oc.mercator(s):+.5f}" for s in (0.75, 0.78, 0.8, 0.9, 0.99)))

    print("5. supporting-hyperplane bound of the family minimum at the anchors")
    for s, rho, c in ((0.778, 0.19321, 0.441), (0.779, 0.19243, 0.44)):
        p, q, v = rho * rho, c * c, rho * c; g = gradient(s, p, q, v); lam = -g[2]; ep, eq = g[0] - lam * v / (2 * p), g[1] - lam * v / (2 * q)
        cap = (1 - s) / (1 + s); low = W(s, p, q, v) + min(ep * (-p), ep * (cap - p)) + min(eq * (-q), eq * (1 - q))
        print(f"   s = {s}: W - V_s(A_M) = {W(s, p, q, v) - oc.mercator(s):+.6e}, residuals e_p, e_q = {ep:+.2e}, {eq:+.2e}, lower bound of the minimum minus V_s(A_M) = {low - oc.mercator(s):+.6e}; minimum minus V_s(A_M) = {minimum(s)[2] - oc.mercator(s):+.6e}")

    print("6. Hessian in (t_j, lambda_j) at the minimum of the family, central differences")
    for s in (0.2, 0.3, 0.35, 0.4, 0.5, 0.62, 0.7, 0.778, 0.779, 0.85, 0.9):
        rho, c, _ = minimum(s); blocks, off = hessian_blocks(s, rho, c)
        print(f"   s = {s}: " + "; ".join(f"{k} " + ", ".join(f"{v:+.5f}" for v in vals) for k, vals in blocks.items()) + f"; largest entry between blocks {off:.1e}")

    print("7. the family with t_c >= 0 unrestricted, general evaluation, Nelder-Mead from four starts")
    for s in (0.3, 0.62, 0.778, 0.9):
        beta = np.arctanh(s); rho, c, val = minimum(s)
        g = lambda x: oc.variance(s, [(0.0, abs(x[1])), (0.0, -abs(x[1])), (np.tanh(abs(x[0])), PI), (-np.tanh(abs(x[0])), PI)])
        best = min((minimize(g, x0, method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-13}) for x0 in ((-np.log(rho), np.arccos(c)), (0.5 * beta, 1.0), (0.9 * beta, 0.6), (0.2 * beta, 1.4))), key=lambda r: r.fun)
        print(f"   s = {s}: restricted minimum {val:.8f} at t_c = {-np.log(rho):.4f} (beta = {beta:.4f}); smallest found {best.fun:.8f} at t_c = {abs(best.x[0]):.4f}, theta = {np.degrees(abs(best.x[1])):.3f} deg")

    print("8. near the zero of 4AB - C^2")
    for ds in (4e-3, 1e-3, 2.5e-4):
        rho, c, _ = minimum(sP - ds); print(f"   s_P - s = {ds:.1e}: rho = {rho:.6f}, c = {c:.6f}, rho / sqrt(s_P - s) = {rho / np.sqrt(ds):.4f}, c / sqrt(s_P - s) = {c / np.sqrt(ds):.4f}, c / rho = {c / rho:.4f}; C / (2A) = {coefficients(sP)[2] / (2 * coefficients(sP)[0]):.4f}")
    A, B, C = coefficients(sP); eta = C / (2 * A); dP = (pole_determinant(sP + 1e-6) - pole_determinant(sP - 1e-6)) / 2e-6
    J = [(W(sP, p, p * eta * eta, p * eta) - W(sP, 0, 0, 0) - p * (B + A * eta * eta - C * eta)) / p**2 for p in (4e-3, 2e-3, 1e-3)]
    print(f"   J_P from p = 4e-3, 2e-3, 1e-3: {J[0]:.4f}, {J[1]:.4f}, {J[2]:.4f}; K = Delta_P' / (8 a J_P) = {dP / (8 * A * J[2]):.4f}, sqrt(K) = {np.sqrt(dP / (8 * A * J[2])):.4f}; eta_P sqrt(K) = {eta * np.sqrt(dP / (8 * A * J[2])):.4f}")

    print("9. blocks at the minimizer near the zeros of the determinants: eigenvalues of latitude shifts; mixed tilt; number of negative eigenvalues modulo rotation")
    for s in (0.05, 0.10, 0.1192, 0.1197, 0.121, 0.1228, 0.1234, 0.13, 0.25, 0.3598, 0.3618, 0.45):
        rho, c, _ = minimum(s); blocks, _ = hessian_blocks(s, rho, c); neg = sum(int(v < 0) for k, vals in blocks.items() if k != "rotation" for v in vals)
        ls, mt = blocks["latitude shifts"], blocks["mixed tilt"]
        print(f"   s = {s}: {ls[0]:+.6f}, {ls[1]:+.6f}; {mt[0]:+.6f}, {mt[1]:+.6f}; index {neg}; determinants / p: {ls[0] * ls[1] / rho**2:+.6f}, {mt[0] * mt[1] / rho**2:+.6f}")

    print("10. Hessian at A_P in regular coordinates, central differences; blocks of the note")
    z = np.sqrt(2); e = np.eye(8)
    names = {"alpha, X+": [(e[2] - e[3]) / z, (e[4] + e[6]) / z], "tau, Y-": [(e[0] - e[1]) / z, (e[5] - e[7]) / z], "t1 + t2": [(e[0] + e[1]) / z], "X-": [(e[4] - e[6]) / z], "Y+ with rotation": [(e[2] + e[3]) / z, (e[5] + e[7]) / z]}
    for s in (0.85, 0.9, 0.9032, 0.92, 0.95, 0.99):
        H = pole_hessian(s); out = []
        for name, basis in names.items():
            Bm = np.array(basis); out.append(f"{name}: " + ", ".join(f"{v:+.5f}" for v in (Bm @ H @ Bm.T).ravel()))
        b1, b2, s1, s2, s3 = pole_blocks(s)
        ev = np.linalg.eigvalsh(H)
        print(f"   s = {s}: " + "; ".join(out))
        print(f"      note: alpha, X+: {b1[0, 0]:+.5f}, {b1[0, 1]:+.5f}, {b1[1, 0]:+.5f}, {b1[1, 1]:+.5f}; tau, Y-: {b2[0, 0]:+.5f}, {b2[0, 1]:+.5f}, {b2[1, 0]:+.5f}, {b2[1, 1]:+.5f}; scalars {s1:+.5f}, {s2:+.5f}, {s3:+.5f}; eigenvalues of the Hessian: " + ", ".join(f"{v:+.5f}" for v in ev))

    print("11. A_P against Mercator and the two-ring family")
    for s in (0.79, 0.795, 0.8, 0.9, 0.935, 0.94, 0.944, 0.95, 0.97, 0.997):
        vp = W(s, 0, 0, 0); print(f"   s = {s}: V(A_P) = {vp:.6f}, V_s(A_M) - V(A_P) = {oc.mercator(s) - vp:+.6f}, V(A_P) - two-ring minimum = {vp - cc.two_ring_minimum(s):+.6f}, V(A_P) - member of phase 5/8 = {vp - tw.two_ring_variance(s, ph.t_of(s, 0.625))[0]:+.6f}")

    print("12. below the third degeneracy: descent from the minimizer of the family displaced along the mixed tilt")
    s3 = 0.36077560625
    for ds in (0.016, 0.008, 0.004, 0.002):
        s = s3 - ds; rho, c, val = minimum(s); th = np.arccos(c); tc = -np.log(rho); out = []
        for sign in (1.0, -1.0):
            x0 = np.array([0.0, 0.0, tc, -tc, th, -th, PI, PI]) + sign * 0.05 * np.array([0.074, -0.074, 0, 0, 0, 0, 1.0, -1.0])
            res = minimize(lambda x: general(s, x), x0, method="BFGS", options={"gtol": 1e-11})
            res = minimize(lambda x: general(s, x), res.x, method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-16, "maxiter": 6000})
            x = res.x; a = (x[6] - x[7]) / 2; out.append((a, (x[0] - x[1]) / 2 / a, res.fun - val, x))
        a, zeta, drop, x = out[0]; ev = np.linalg.eigvalsh(hessian_general(s, x))
        qp = 2 * (-drop / ds**2) / (a * a / ds); cred = qp / (2 * a * a / ds)
        print(f"   s_3 - s = {ds}: a = {a:+.5f} and {out[1][0]:+.5f}, a / sqrt(s_3 - s) = {abs(a) / np.sqrt(ds):.4f}, zeta = {zeta:.4f}, V - min_Ce V_s = {drop:.4e} and {out[1][2]:.4e}, (V - min_Ce V_s) / (s - s_3)^2 = {drop / ds**2:.4f}; implied Q' = {qp:.4f}, C_red = {cred:.5f}; Hessian eigenvalues {', '.join(f'{v:+.5f}' for v in ev[:4])}, ...")
