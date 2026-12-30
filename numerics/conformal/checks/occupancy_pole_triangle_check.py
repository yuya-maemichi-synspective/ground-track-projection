"""Numerical checks behind pole-triangle-family.md and behind the two-cap projection of mode-bounds.md
section 3. The formulas are coded from the notes; the general variance is that of occupancy_symmetry_breaking_check.

1. F_s(t), the variance of one cone point at the south pole and three at the ordinate t, against the general variance.
2. The derivative F_s'(t) against central differences; the difference F_s(t) - F_s(-t) against (3/4) E[T |T - t|].
3. The minimum over t at nine inclinations, against Mercator, the minimum of the equatorial-pair family and the minimum
   of the two-ring family; the three inclinations at which the values are equal; the zeros of F_s' inside the band.
4. The Hessian: F'' / 3 and the 3 x 3 block against the Hessian of the general variance by central differences, in two
   Cartesian coordinates of the pole point and the ordinates and longitudes of the three others.
5. The two-cap projection bound: its margin over Mercator at s = 0.64 with both band points on the equator, and the
   bound against the variance of random configurations with two cone points in the band and one in each cap.
Run from the top of the archive as: uv run --locked python numerics/conformal/checks/occupancy_pole_triangle_check.py; about one minute.
"""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import spence
from numerics.conformal.checks import occupancy_symmetry_breaking_check as sb
from numerics.conformal.checks import occupancy_equatorial_pair_check as eq

PI = np.pi
li2 = lambda x: spence(1.0 - x)
POLE = -25.0                                   # ordinate standing for the south pole in the general variance


def track(s, t):
    """nodes T and weights of the phase, cut at the ordinate t when it is inside the band, with T - t free of cancellation"""
    cuts = [-PI / 2, PI / 2]; inside = abs(np.tanh(t)) < s
    if inside: Ut = float(np.arcsin(np.tanh(t) / s)); cuts.insert(1, Ut)
    T = []; W = []; D = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        U = (a + b) / 2 + (b - a) / 2 * sb.PHI(sb.GX); T.append(np.arctanh(s * np.sin(U))); W.append((b - a) / 2 * sb.DPHI(sb.GX) * sb.GW / PI)
        D.append(np.arctanh(2 * s * np.cos((U + Ut) / 2) * np.sin((U - Ut) / 2) / (1 - s * np.sin(U) * np.tanh(t))) if inside else T[-1] - t)
    return np.concatenate(T), np.concatenate(W), np.concatenate(D)


def F(s, t):
    T, w, D = track(s, t); f = (T + 3 * np.abs(D)) / 4 - np.log(np.cosh(T)); f = f - w @ f
    return w @ (f * f) + w @ li2(np.exp(-6 * np.abs(D))) / 8


def dF(s, t):
    T, w, D = track(s, t); e = -np.sign(D); f = (T + 3 * np.abs(D)) / 4 - np.log(np.cosh(T)); f = f - w @ f
    return 1.5 * (w @ (f * e)) + 0.75 * (w @ (e * np.log(-np.expm1(-6 * np.abs(D)))))


def mercator(s): q = s / (1 + np.sqrt(1 - s * s)); return li2(q**4) / 2


def minimum(s):
    t = brentq(lambda t: dF(s, t), 1e-3, 0.5 * np.arctanh(s), xtol=1e-14); return F(s, t), t


def two_ring(s):
    return minimize_scalar(lambda t: sb.variance(s, [t, t, -t, -t], [0, PI, PI / 2, 3 * PI / 2]), bounds=(0.05, 1.5), method="bounded", options=dict(xatol=1e-11)).fun


def block(s, t):
    """F'' / 3 and the entries of the 3 x 3 block in the coordinates (Re w, C . dt, S . dlambda)"""
    T, w, D = track(s, t); e = -np.sign(D); r = np.exp(-np.abs(D)); R = r * r; N = 1 + R + R * R; P = (1 - R * R) / N; m = w @ e
    second = (dF(s, t + 1e-5) - dF(s, t - 1e-5)) / 2e-5; b = (w @ P - m * m) / 8; c = np.sqrt(1.5) / 4
    return second / 3, np.array([[(w @ np.exp(-2 * T)) / 4, -c * (w @ (np.exp(-T) * r * e)), -c * (w @ (np.exp(-T) * r))],
                                 [-c * (w @ (np.exp(-T) * r * e)), second / 3 - 3 * b, 0.375 * (w @ (e * R / N))],
                                 [-c * (w @ (np.exp(-T) * r)), 0.375 * (w @ (e * R / N)), 0.375 * (1 - w @ P)]])


def hessian(s, t, h=2e-3):
    q0 = np.array([0, 0, t, t, t, 0, 2 * PI / 3, 4 * PI / 3]); E = np.eye(8) * h; H = np.zeros((8, 8))
    def V(q):
        a = max(np.hypot(q[0], q[1]), 1e-12)
        return sb.variance(s, [np.log(a), q[2], q[3], q[4]], [np.arctan2(q[1], q[0]), q[5], q[6], q[7]])
    v0 = V(q0)
    for i in range(8):
        H[i, i] = (V(q0 + E[i]) - 2 * v0 + V(q0 - E[i])) / h**2
        for j in range(i):
            H[i, j] = H[j, i] = (V(q0 + E[i] + E[j]) - V(q0 + E[i] - E[j]) - V(q0 - E[i] + E[j]) + V(q0 - E[i] - E[j])) / (4 * h * h)
    return np.linalg.eigvalsh(H)


def projection_terms(s, tb, tc, modes):
    """Var f_2 and the Gram numbers a_b, a_c, d of each mode, with the phase cut at both ordinates"""
    cuts = sorted({-PI / 2, PI / 2} | {float(np.arcsin(np.tanh(v) / s)) for v in (tb, tc)}); U = []; W = []
    for a, b in zip(cuts[:-1], cuts[1:]):
        U.append((a + b) / 2 + (b - a) / 2 * sb.PHI(sb.GX)); W.append((b - a) / 2 * sb.DPHI(sb.GX) * sb.GW / PI)
    U = np.concatenate(U); w = np.concatenate(W); T = np.arctanh(s * np.sin(U))
    f = (np.abs(T - tb) + np.abs(T - tc)) / 4 - np.log(np.cosh(T)); zonal = w @ f**2 - (w @ f) ** 2; gram = []
    for n in range(1, modes + 1):
        C = np.cosh(n * T); S = np.sinh(n * T); g = []
        for v in (tb, tc):
            r = np.exp(-n * np.abs(T - v)); g.append(r - (w @ (r * C)) / (w @ (C * C)) * C - (w @ (r * S)) / (w @ (S * S)) * S)
        gram.append((w @ g[0] ** 2, w @ g[1] ** 2, w @ (g[0] * g[1])))
    return zonal, gram


def projection_bound(s, tb, tc, modes, lam_bc=None):
    zonal, gram = projection_terms(s, tb, tc, modes); lam_bc_grid = np.linspace(0, PI, 20001) if lam_bc is None else np.array([lam_bc])
    total = sum(np.maximum(a + c + 2 * d * np.cos(n * lam_bc_grid), 0) / n**2 for n, (a, c, d) in enumerate(gram, 1))
    return zonal + total.min() / 8, lam_bc_grid[total.argmin()]


if __name__ == "__main__":
    print("1. F_s(t) against the general variance; 2. its derivative against central differences, and the reflection")
    worst = [0.0, 0.0, 0.0]
    for s in (0.64, 0.85, 0.98):
        beta = np.arctanh(s)
        for x in (-1.4, -0.45, 0.0, 0.45, 0.9, 1.4):
            t = x * beta; v = F(s, t); g = sb.variance(s, [POLE, t, t, t], [0, 0, 2 * PI / 3, 4 * PI / 3]); h = 1e-5
            fd = (F(s, t + h) - F(s, t - h)) / (2 * h); T, w, D = track(s, abs(t)); refl = 0.75 * (w @ (T * np.abs(D)))
            worst = [max(worst[0], abs(v - g)), max(worst[1], abs(dF(s, t) - fd)), max(worst[2], abs(F(s, abs(t)) - F(s, -abs(t)) - refl))]
            print(f"   s = {s}, t / beta = {x:+.2f}: F = {v:.9f}, general variance {g:.9f}, F' = {dF(s, t):+.9f}, difference quotient {fd:+.9f}")
        T9, w9, _ = track(s, 9.0); varT = w9 @ T9**2
        print(f"   s = {s}: F' at 0.999 and 1.001 of the northern edge {dF(s, 0.999 * beta):+.6f}, {dF(s, 1.001 * beta):+.6f}; the southern edge {dF(s, -0.999 * beta):+.6f}, {dF(s, -1.001 * beta):+.6f}; "
              f"F'(0) = {dF(s, 0.0):+.9f} against -3 E|T| / 8 = {-0.375 * (track(s, 0.0)[1] @ np.abs(track(s, 0.0)[0])):+.9f}; "
              f"limits V_s(A_M) + Var T / 4 = {mercator(s) + varT / 4:.6f}, V_s(A_M) + Var T = {mercator(s) + varT:.6f}, F(9) = {F(s, 9.0):.6f}, F(-9) = {F(s, -9.0):.6f}")
    print(f"   largest differences: variance {worst[0]:.1e}, derivative {worst[1]:.1e}, reflection {worst[2]:.1e}"); assert worst[0] < 1e-11 and worst[1] < 1e-7 and worst[2] < 1e-12

    print("3. the minimum of the family")
    for s in (0.64, 0.70, 0.76, 0.78, 0.80, 0.85, 0.90, 0.95, 0.98):
        v, t = minimum(s)
        print(f"   s = {s}: t = {t:.9f}, latitude {np.degrees(np.arcsin(np.tanh(t))):.4f} deg, inf_Ctri V_s = {v:.9f}; Mercator {mercator(s):.6f}, equatorial-pair {eq.minimum(s)[2]:.6f}, "
              f"two-ring {two_ring(s) if s >= 0.78 else float('nan'):.6f}; V_s(A_M) + s^2/8 = {mercator(s) + s * s / 8:.6f}", flush=True)
    for name, g, lo, hi in (("Mercator", mercator, 0.78, 0.79), ("the minimum of the equatorial-pair family", lambda s: eq.minimum(s)[2], 0.80, 0.81), ("the minimum of the two-ring family", two_ring, 0.96, 0.99)):
        x = brentq(lambda s: minimum(s)[0] - g(s), lo, hi, xtol=1e-10); v, t = minimum(x)
        print(f"   equal to {name} at s = {x:.8f}, {np.degrees(np.arcsin(x)):.2f} deg, value {v:.8f}, parallel at {np.degrees(np.arcsin(np.tanh(t))):.2f} deg", flush=True)

    print("   zeros of F' on 400 ordinates in (0, beta)")
    for s in (0.62, 0.64, 0.70, 0.78, 0.85, 0.90, 0.95, 0.98):
        beta = np.arctanh(s); xs = np.linspace(0.002, 0.9995, 400) * beta; g = np.array([dF(s, x) for x in xs]); found = []
        for i in np.flatnonzero(np.sign(g[:-1]) != np.sign(g[1:])):
            r = brentq(lambda t: dF(s, t), xs[i], xs[i + 1], xtol=1e-12); found.append(f"latitude {np.degrees(np.arcsin(np.tanh(r))):.2f} deg, F = {F(s, r):.6f}")
        T9, w9, _ = track(s, 9.0)
        print(f"   s = {s}: {len(found)} zeros: {'; '.join(found)}; turning latitude {np.degrees(np.arcsin(s)):.2f} deg, V_s(A_M) + Var T / 4 = {mercator(s) + (w9 @ T9**2) / 4:.6f}", flush=True)

    print("4. the Hessian at the minimum: F'' / 3 and the eigenvalues of the block, against the eight eigenvalues by central differences")
    worst = 0.0
    for s in (0.64, 0.78, 0.85, 0.95, 0.99):
        v, t = minimum(s); scalar, B = block(s, t); ev = np.linalg.eigvalsh(B); expected = np.sort(np.r_[0.0, scalar, ev, ev]); found = hessian(s, t)
        worst = max(worst, np.abs(expected - found).max())
        print(f"   s = {s}: F''/3 = {scalar:.6f}, block entries ww, wt, wl, tt, tl, ll = {B[0, 0]:.6f}, {B[0, 1]:.6f}, {B[0, 2]:.6f}, {B[1, 1]:.6f}, {B[1, 2]:.6f}, {B[2, 2]:.6f}; "
              f"block eigenvalues {', '.join(f'{x:.6f}' for x in ev)}; leading minors {B[0, 0]:.4f}, {np.linalg.det(B[:2, :2]):.5f}, {np.linalg.det(B):.6f}; largest difference to the eight {np.abs(expected - found).max():.1e}", flush=True)
    assert worst < 5e-4

    print("5. the two-cap projection bound")
    for modes in (2, 6):
        v, lam_bc = projection_bound(0.64, 0.0, 0.0, modes)
        print(f"   s = 0.64, both band points on the equator, {modes} modes: bound minus Mercator {v - mercator(0.64):+.6f}, minimum over lam_bc at {np.degrees(lam_bc):.2f} deg")
    rng = np.random.default_rng(20261207); gaps = []
    for _ in range(60):
        s = rng.uniform(0.3, 0.95); beta = np.arctanh(s); tb, tc = np.arctanh(s * rng.uniform(-1, 1, 2)); tn = beta + rng.exponential(0.5); ts = -beta - rng.exponential(0.5); lam = rng.uniform(0, 2 * PI, 4)
        gaps.append(sb.variance(s, [tb, tc, tn, ts], lam) - projection_bound(s, tb, tc, 6, lam_bc=lam[0] - lam[1])[0])
    print(f"   60 random configurations with two cone points in the band and one in each cap: variance minus the bound with six modes at the longitude difference of the configuration between {min(gaps):.2e} and {max(gaps):.2e}")
    assert min(gaps) > 0
